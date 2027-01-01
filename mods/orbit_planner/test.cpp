#include "mission.hpp"
#include "burn_interval.hpp"
#include "relative.hpp"
#include "review_queue.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <future>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace orbit_planner;
void near(double actual,double expected) {
    if (!(std::abs(actual-expected)<1.e-8)) throw std::runtime_error("Unexpected transfer solution");
}
template<class F> void rejects(F fn) {
    try { fn(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("Invalid transfer was accepted");
}

void review_order() {
    using namespace std::chrono_literals;
    const auto coordinator=std::this_thread::get_id();
    std::promise<void> refill;
    auto signal=refill.get_future();
    std::vector<int> order;
    std::atomic<bool> overtook{false};
    auto result=[&](int i) {
        if (std::this_thread::get_id()==coordinator) throw std::runtime_error("Review on caller");
        return [&,i]{
            if (std::this_thread::get_id()!=coordinator) throw std::runtime_error("Publish on worker");
            order.push_back(i);
        };
    };
    detail::ReviewQueue pool(2);
    // Worker two must be able to start a third job while rank zero waits.
    pool.submit([&]{overtook=signal.wait_for(3s)==std::future_status::ready; return result(0);});
    pool.submit([&]{return result(1);});
    if (pool.take(3)) throw std::runtime_error("Blocked behind earlier candidate");
    pool.submit([&]{refill.set_value(); return result(2);});
    while (auto ready=pool.take(0)) {
        if (ready->error) std::rethrow_exception(ready->error);
        ready->publish();
    }
    if (!overtook || order!=std::vector<int>{0,1,2})
        throw std::runtime_error("Incorrect ordered publication");

    pool.submit([]()->Publish{throw std::invalid_argument("bad trial");});
    auto failed=pool.take(0);
    if (!failed || !failed->error) throw std::runtime_error("Missing rejection");
    rejects([&]{std::rethrow_exception(failed->error);});
    pool.submit([]()->Publish{throw std::runtime_error("deadline");});
    auto fatal=pool.take(0);
    if (!fatal || !fatal->error) throw std::runtime_error("Missing deadline");
    try {
        std::rethrow_exception(fatal->error);
    } catch (const std::runtime_error& e) {
        if (std::string(e.what())!="deadline") throw;
    }
}
}
int main() {
    try {
        review_order();
        // Quarter-orbit and long-way arcs with analytic circular solutions.
        const double pi=std::acos(-1.);
        // A 60 degree free turn requires rp = mu / v-infinity squared.
        const auto free_turn=match_flyby({2.,0.,0.},{1.,std::sqrt(3.),0.},40.,2.,20.);
        near(free_turn.radius_m,10.);
        near(free_turn.turn_rad,pi/3.);
        near(free_turn.correction_m_s,0.);
        const auto limited=match_flyby({2.,0.,0.},{1.,std::sqrt(3.),0.},40.,14.,20.);
        near(limited.radius_m,14.);
        if (limited.maximum_rad>=limited.turn_rad || limited.correction_m_s<=0.)
            throw std::runtime_error("Required turn above limit was free");
        const auto distant=match_flyby({2.,0.,0.},{3.,0.,0.},40.,2.,20.);
        near(distant.radius_m,20.);
        near(distant.mismatch_m_s,1.);
        rejects([]{match_flyby({},{1.,0.,0.},1.,1.,2.);});
        rejects([]{match_flyby({1.,0.,0.},{1.,0.,0.},1.,3.,2.);});
        for (const double sign:{-1.,1.}) {
            const auto arc=lambert({1.,0.,0.},{0.,sign,0.},{0.,0.,1.},sign>0 ? pi/2. : 1.5*pi,1.);
            near(arc.leave[0],0.);
            near(arc.leave[1],1.);
            near(arc.arrive[0],-sign);
            near(arc.arrive[1],0.);
        }
        rejects([]{lambert({1.,0.,0.},{2.,0.,0.},{0.,0.,1.},3.,1.);});
        for (double angle:{1.e-5,1.e-6,1.e-7,1.e-8}) {
            const double r=1.e13,mu=1.3271244e20,v=std::sqrt(mu/r);
            auto arc=lambert({r,0.,0.},{r*std::cos(angle),r*std::sin(angle),0.},
                             {0.,0.,1.},angle*r/v,mu);
            if (std::hypot(arc.leave[0],arc.leave[1]-v)>.002)
                throw std::runtime_error("Lost precision on a short circular arc");
        }
        for (double epoch:{10.,86400.,1.e7,1.e8,6.e8}) {
            const double ve=1200.*9.80665;
            for (int i=1;i<=100;++i) {
                const double impulse=-12000.*ve*std::expm1(-.01*i/ve);
                const double dt=impulse/(120000.*(1.-1.e-8));
                for (auto interval:{burn_interval(epoch,dt,0.,epoch+1.),burn_interval(epoch-dt,dt,0.,epoch)})
                    if (impulse/interval.duration>120000.) throw std::runtime_error("Epoch rounding exceeds rating");
            }
        }
        // Circular orbits provide exact solutions for arbitrary full turns.
        for (std::size_t turns:{1u,2u,7u}) {
            LambertOptions options;
            options.min_revs=turns;
            options.max_revs=turns;
            options.retrograde=true;
            const auto secs=(2.*turns+.5)*pi;
            const auto arcs=solve_lambert({1.,0.,0.},{0.,1.,0.},{0.,0.,1.},secs,1.,options);
            const auto circle=std::find_if(arcs.begin(),arcs.end(),[](const auto& a){
                return std::abs(a.leave[0])<1.e-8 && std::abs(a.leave[1]-1.)<1.e-8;
            });
            if (circle==arcs.end() || !circle->branch.prograde || circle->branch.revolutions!=turns)
                throw std::runtime_error("Missing circular multi-revolution branch");
            near(circle->arrive[0],-1.);
            near(circle->minimum_radius_m,1.);
            near(circle->branch.sweep_rad,secs);
            near(circle->residual_s,0.);
            if (std::count_if(arcs.begin(),arcs.end(),[](const auto& x){return x.branch.prograde;})!=2)
                throw std::runtime_error("Missing second root");
            if (!solve_lambert({1.,0.,0.},{0.,1.,0.},{0.,0.,1.},.1,1.,options).empty())
                throw std::runtime_error("Impossible winding accepted");
            options.minimum_radius_m=1.01;
            if (!solve_lambert({1.,0.,0.},{0.,1.,0.},{0.,0.,1.},secs,1.,options).empty())
                throw std::runtime_error("Periapsis floor ignored");
        }
        const auto half=lambert({1.,0.,0.},{-1.,0.,0.},{0.,0.,1.},pi,1.);
        near(half.leave[1],1.);
        near(half.arrive[1],-1.);
        LambertOptions reverse;
        reverse.prograde=false;
        reverse.retrograde=true;
        const auto retro=solve_lambert({1.,0.,0.},{0.,-1.,0.},{0.,0.,1.},pi/2.,1.,reverse);
        if (retro.size()!=1 || retro[0].branch.prograde) throw std::runtime_error("Wrong orbit direction");
        near(retro.front().leave[1],-1.);
        const Row craft{1.,0.,0.,0.,1.,0.},target{0.,1.,0.,-1.,0.,0.};
        const auto times=phasing_times(craft,target,1.,0.,4.*pi);
        if (times.empty()) throw std::runtime_error("Missing phasing dates");
        near(times.front(),1.5*pi);
        const auto seeds=meeting_seeds({craft,target,craft,craft,{},{},1.,4.*pi},{});
        if (std::none_of(seeds.begin(),seeds.end(),[](const auto& s){
            return s.kind==SeedKind::Phasing && s.branch.revolutions==2;
        })) throw std::runtime_error("Missing same-point phasing ellipse");
        Matrix a{};
        for (int i=0;i<6;++i) a[i][5-i]=i+1.;
        const auto v=correction(a,{1.,4.,9.,16.,25.,36.});
        for (int i=0;i<6;++i) near(v[i],6.-i);
        rejects([]{correction({},{});});
        rejects([]{solve({},[]{});});
        if (search_workers(1)!=1 || search_workers(0)<1 || search_workers(0)>8 ||
            search_workers(16)>16) throw std::runtime_error("Invalid worker limit");
        const auto cores=std::max(1u,std::thread::hardware_concurrency());
        if (search_workers(17)!=std::min(cores,17u) || search_workers(256)!=std::min(cores,256u))
            throw std::runtime_error("Planner worker limit or hardware clamp changed");
        rejects([]{search_workers(257);});
    } catch (const std::exception& e) {
        std::cerr<<"Orbital planner: "<<e.what()<<'\n';
        return 1;
    }
}
