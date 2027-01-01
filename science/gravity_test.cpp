#include <orbit/engine.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <utility>

namespace {
using namespace orbit;

void check(bool result,const char* why) {
    if (!result) throw std::runtime_error(why);
}
template<class Fn> void reject(Fn operation) {
    try { operation(); } catch (const std::exception&) { return; }
    throw std::runtime_error("Invalid gravity configuration was accepted");
}

BodySpec body(std::string id,double m,Vec3 x,Vec3 v={}) {
    BodySpec b;
    b.id=std::move(id);
    b.gravity_mass_kg=m;
    b.inertial_mass_kg=m>0?m:1.;
    b.position_m=x;
    b.velocity_m_s=v;
    return b;
}

void compare(const State& a,const State& b,bool exact) {
    check(a.time_s==b.time_s && a.ids==b.ids && a.mass_kg==b.mass_kg,"Inconsistent state metadata");
    if (exact) check(a.rows==b.rows,"CPU gravity changed with thread count");
    for (size_t i=0;i<a.rows.size();++i) for (size_t j=0;j<6;++j) {
        const double scale=std::max({1.,std::abs(a.rows[i][j]),std::abs(b.rows[i][j])});
        check(std::abs(a.rows[i][j]-b.rows[i][j])<1.e-11*scale,"Reference trajectory mismatch");
    }
}

WorldSpec direct(unsigned threads) {
    WorldSpec spec;
    spec.gravity_backend=GravityBackend::Direct;
    spec.gravity_threads=threads;
    return spec;
}

void systems(GravityBackend backend) {
    // Include sizes below and above a four-lane group, uneven tails, and
    // mixed source/tracer order. Only the positive masses exert gravity.
    for (unsigned count:{2u,4u,7u,8u,19u,33u,65u}) {
        std::vector<BodySpec> bodies;
        for (unsigned j=0;j<count;++j) {
            const double t=.69*j;
            const double m=j%5==1 ? 0. : 1e12*(1+j);
            bodies.push_back(body("p"+std::to_string(j),m,
                                  {100.*j,200.*std::cos(t),300.*std::sin(t)},
                                  {.05*t,std::sin(.1*t),.3}));
        }
        WorldSpec plain;
        plain.softening_m=count%2 ? .25 : 0.;
        auto one=plain, many=plain;
        one.gravity_backend=GravityBackend::Direct;
        many.gravity_backend=backend;
        many.gravity_threads=backend==GravityBackend::Direct?4:1;
        World baseline(plain,bodies),serial(one,bodies),parallel(many,bodies);
        for (const double time:{.01,.05,.1,.25}) {
            baseline.advance_to(time);
            serial.advance_to(time);
            parallel.advance_to(time);
            compare(baseline.state(),parallel.state(),false);
            compare(serial.state(),parallel.state(),backend==GravityBackend::Direct);
        }
        auto fork=World::fork(parallel.checkpoint());
        parallel.advance_to(.3);
        fork.advance_to(.3);
        compare(parallel.state(),fork.state(),true);
    }
}

void tiny_source(GravityBackend backend) {
    auto config=direct(backend==GravityBackend::Direct?3:1);
    config.gravity_backend=backend;
    config.ias15_step=Ias15Step::Global;
    // No other gravitational sources. A dropped 1e-15 kg particle would
    // erase the entire signal. Other tracers cross both AVX and tail paths.
    std::vector<BodySpec> objects;
    for (int i=0;i<10;++i) objects.push_back(body("t"+std::to_string(i),0.,{double(i+1)*1e-6,0.,0.}));
    objects.insert(objects.begin()+3,body("tiny",1e-15,{}));
    World w(config,objects);
    w.advance_to(.5);
    const auto s=w.state();
    check(s.rows[3]==Row{},"Zero-mass tracers affected a source");
    check(std::abs(s.rows[0][3]+.5*6.67430e-14)<1e-20,"Very small gravity source was dropped");
    check(s.rows.back()[3]<0,"Tail particle missed the source");
    w.remove_many({w.handle("tiny")});
    const auto coast=w.state();
    w.advance_to(.6);
    check(coast.rows[0][3]==w.state().rows[0][3],"Removed source retained in the force queue");
    Force thrust;
    thrust.body_id="t9";
    thrust.start_s=.6;
    thrust.duration_s=.2;
    thrust.acceleration=true;
    thrust.vector={0.,1.,0.};
    w.schedule_many({thrust});
    w.advance_to(.8);
    check(std::abs(w.state().rows.back()[4]-.2)<1e-13,"No-source optimization dropped a force");
}

void mixed_inputs(GravityBackend backend) {
    WorldSpec spec;
    spec.gravity_backend=backend;
    const std::vector<BodySpec> objects{
        body("a",0.,{500.,10.,0.},{0.,4.,0.}),body("source",1e13,{}),
        body("b",0.,{500.,10.,0.},{0.,4.,0.}),body("small",1.e7,{200.,0.,0.})};
    World ref({},objects), accelerated(spec,objects);
    Force f;
    f.body_id="a"; f.reference_body_id="small"; f.frame=Frame::RTN;
    f.vector={.2,.1,0.}; f.duration_s=1.;
    for (auto* w:{&ref,&accelerated}) {
        w->schedule_many({f,Impulse{"b",.25,{0.,0.,1.},{}}});
        w->advance_to(.25);
    }
    compare(ref.state(),accelerated.state(),false);
    check(accelerated.sample_ranges({{.25,2,1}})[0][5]==0.,"Wrong impulse left limit");
    auto copy=World::fork(accelerated.checkpoint());
    for (auto* w:{&ref,&accelerated,&copy}) {
        w->spawn_many({body("late",2.e14,{-400.,0.,0.})});
        w->advance_to(.8);
    }
    compare(ref.state(),accelerated.state(),false);
    compare(accelerated.state(),copy.state(),true);
}

void force_and_rollback() {
    World w(direct(2));
    w.advance_to(1.);
    std::vector<BodySpec> bodies;
    for (unsigned i=0;i<8;++i) bodies.push_back(body(std::to_string(i),1e7,{double(i),0.,0.}));
    w.spawn_many(bodies);
    Force load;
    load.body_id="0";
    load.start_s=1.;
    load.duration_s=.125;
    load.acceleration=true;
    load.vector={0.,1.,0.};
    w.schedule_many({load});
    w.advance_to(1.125);
    const auto accepted=w.state();
    check(accepted.rows[0][4]>.12,"Applied acceleration missing");
    load.body_id="4";
    load.reference_body_id="4";
    load.start_s=1.25;
    load.frame=Frame::RTN;
    reject([&]{w.schedule_many({load});});
    compare(w.state(),accepted,true);

    World broken(direct(2),bodies);
    broken.advance_to(.1);
    const auto trajectory=broken.sample({.05});
    const auto point=broken.state();
    load.reference_body_id="3";
    load.start_s=.1;
    broken.schedule_many({load});
    reject([&]{broken.advance_to(.2);});
    compare(broken.state(),point,true);
    check(broken.sample({.05})==trajectory,"Rollback lost previous sample");
}

void settings() {
    check(gravity_info({},20).implementation=="rebound-basic","Reference backend must be the default");
    check(gravity_info(direct(4),65).threads==4,"Wrong CPU thread count");
    check(gravity_info(direct(4),3).threads==1,"Small rosters need one lane group");
    reject([]{World w(direct(0));});
    check(gravity_info(direct(65),260).threads==65,"Old Direct thread limit retained");
    check(gravity_info(direct(1024),4096).threads==1024,"Direct thread ceiling");
    reject([]{World w(direct(1025));});
    WorldSpec rail;
    rail.mode=Mode::Rail;
    rail.gravity_threads=1024;
    check(gravity_info(rail,65536).threads==1024 && gravity_info(rail,5000).threads==78,
          "Rail thread ceiling or work partition changed");
    rail.gravity_threads=1025;
    reject([&]{gravity_info(rail,65536);});
    auto cfg=direct(2);
    cfg.mode=Mode::Rail;
    reject([&]{gravity_info(cfg,1);});
    cfg.mode=Mode::NBody;
    cfg.gravity_backend=GravityBackend::OpenCL;
    reject([&]{gravity_info(cfg,1);});
    cfg.gravity_backend=GravityBackend::CUDA;
    reject([&]{gravity_info(cfg,1);});
    cfg.gravity_backend=GravityBackend::Reference;
    reject([&]{gravity_info(cfg,1);});
}
} // namespace

int main(int argc,char** argv) {
    try {
        if (argc==2 && (std::string(argv[1])=="--opencl" || std::string(argv[1])=="--cuda")) {
            WorldSpec gpu;
            gpu.gravity_backend=std::string(argv[1])=="--cuda" ? GravityBackend::CUDA : GravityBackend::OpenCL;
            try {
                std::cout<<gravity_info(gpu,8).device<<'\n';
            } catch (const std::runtime_error& e) {
                std::cerr<<e.what()<<'\n';
                if (std::string(e.what()).find("OpenCL unavailable:")==0) return 77;
                if (std::string(e.what()).find("CUDA unavailable:")==0) return 77;
                throw;
            }
            systems(gpu.gravity_backend);
            tiny_source(gpu.gravity_backend);
            mixed_inputs(gpu.gravity_backend);
        } else {
            check(argc==1,"Unexpected argument");
            settings();
            tiny_source(GravityBackend::Direct);
            mixed_inputs(GravityBackend::Direct);
            systems(GravityBackend::Direct);
            force_and_rollback();
        }
        std::cout<<"PASS independent direct-gravity comparisons\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
