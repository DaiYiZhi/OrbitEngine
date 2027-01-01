// Independent Earth-orbit trials. Pass the same verified Rail and Jolt to
// every run. The output is in job order, regardless of completion order.
#include <orbit/batch.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main(int argc,char** argv) {
    using namespace orbit;
    try {
        if (argc!=7) throw std::invalid_argument(
            "Usage: world_batch RAIL JOLT JOBS SHIPS WORKERS LANES");
        auto number=[](const char* s,unsigned limit) {
            std::size_t n{};
            const auto value=std::stoul(s,&n);
            if (s[n] || value>limit) throw std::invalid_argument("Invalid batch size");
            return static_cast<unsigned>(value);
        };
        const auto jobs=number(argv[3],1000000), ships=number(argv[4],40000);
        BatchOptions options{number(argv[5],1000000),0,number(argv[6],max_gravity_threads)};
        if (!jobs || !ships) throw std::invalid_argument("Expected jobs and ships");
        WorldSpec spec;
        spec.mode=Mode::Rail;
        spec.rail_path=argv[1];
        spec.gravity_threads=options.threads_per_world;
        spec.window_s=600.;
        const auto sky=World(spec).state();
        const auto& earth=sky.rows.at(std::find(sky.ids.begin(),sky.ids.end(),"earth")-sky.ids.begin());
        std::vector<BodySpec> bodies(ships);
        for (unsigned i=0;i<ships;++i) {
            auto& body=bodies[i];
            body.id="probe-"+std::to_string(i);
            body.position_m={earth[0]+7100000.+100.*i,earth[1],earth[2]};
            body.velocity_m_s={earth[3],earth[4]+7500.,earth[5]};
            body.inertial_mass_kg=12000.;
            body.radius_m=.5;
        }
        spec.contacts=true;
        spec.jolt_executable=argv[2];
        World source(spec,bodies);
        const auto point=source.checkpoint();
        struct Result { double time; Row state; std::size_t contacts; };
        std::vector<Result> results(jobs);
        const auto start=std::chrono::steady_clock::now();
        const auto done=WorldBatch::fork(point,jobs,options,[&](std::size_t i,World& w) {
            const auto end=360.+i%16;
            w.schedule_many({Impulse{"probe-0",10.,{0.,.001*(i+1),0.},{}}});
            const auto progress=w.advance_to(end);
            const auto s=w.state();
            if (progress.time_s!=end || s.rows.size()!=sky.rows.size()+ships ||
                w.events(0,"impulse").size()!=1) throw std::runtime_error("Incomplete job");
            results[i]={s.time_s,s.rows[sky.rows.size()],w.events(0,"contact.begin").size()};
        });
        const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        if (done!=jobs || source.time_s()!=0. || !source.events().empty())
            throw std::runtime_error("Invalid batch result");
        std::cerr<<"jobs="<<done<<" workers="<<WorldBatch::concurrency(jobs,options)
                 <<" wall_s="<<seconds<<" jobs_per_s="<<jobs/seconds<<'\n';
        std::cout<<std::setprecision(17)<<"job,time_s,contacts,x,y,z,vx,vy,vz\n";
        for (std::size_t i=0;i<results.size();++i) {
            const auto& result=results[i];
            std::cout<<i<<','<<result.time<<','<<result.contacts;
            for (auto x:result.state) std::cout<<','<<x;
            std::cout<<'\n';
        }
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
