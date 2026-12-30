#include <orbit/host.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace orbit;
namespace {
using Files=std::vector<std::filesystem::path>;
#define CHECK(x) do { if (!(x)) throw std::runtime_error(#x); } while(false)
template<class Fn> void rejects(Fn fn) {
    try { fn(); } catch (const std::exception&) { return; }
    throw std::runtime_error("Invalid control was accepted");
}
void near(double a,double b,double tol=1.e-9) { CHECK(std::abs(a-b)<tol); }

BodySpec probe() {
    BodySpec body;
    body.id="ship";
    body.inertial_mass_kg=1000.;
    body.inertia_kg_m2=Tensor{1.,1.,1.,0.,0.,0.};
    return body;
}
void enable(Host& host,const std::string& name) {
    const auto h=host.handle("ship");
    if (name=="sunlight") host.command(name,"force",h,{0.,100.,0.});
    else if (name=="attitude")
        host.command(name,"hold",h,{0.,0.,std::sin(.25),std::cos(.25),2.,1.});
    else {
        const auto args=host.command(name,"preview",h,{1000.,0.,0.,1000./9.80665,900.,3.});
        CHECK(args.size()>=2);
        near(args[1],host.state().mass_kg.at(0)-3.);
        rejects([&]{host.command(name,"confirm",h,{args[0],0.});});
        host.command(name,"confirm",h,{args[0],1.});
        rejects([&]{host.command(name,"confirm",h,{args[0],1.});});
    }
}
void channels() {
    World w({}, {probe()});
    Force force;
    force.body_id="ship";
    force.duration_s=5.;
    force.channel={"environment","pressure"};
    force.vector={0.,100.,0.};
    auto second=force;
    second.channel.name="wind"; second.vector={100.,0.,0.};
    w.schedule_many({force,second});
    auto handle=w.handle("ship");
    auto other=World::fork(w.checkpoint());
    rejects([&]{other.cancel_channel_at(handle,force.channel,2.);});
    w.cancel_channel_at(handle,force.channel,2.);
    w.cancel_at("ship",3.); // direct inputs only
    w.advance_to(5.);
    const auto row=w.state().rows.front();
    near(row[3],.5);
    near(row[4],.2);
    auto end=w.events(0,"force.end");
    CHECK(end.size()==2 && end[0].time_s==2. && end[0].channel==force.channel);
    force.start_s=6.; force.mass_kg=Polynomial{1000.,-1.,0.};
    second.start_s=6.; second.mass_kg=force.mass_kg;
    rejects([&]{w.schedule_many({force,second});});
}
void combinations(const std::filesystem::path& root) {
    const std::vector<std::string> names{"attitude","propulsion","sunlight"};
    for (unsigned mask=0;mask<8;++mask) {
        Files files;
        for (int i=2;i>=0;--i) if (mask&(1u<<i)) files.push_back(root/names[i]);
        Host host;
        host.load(files);
        host.spawn_many({probe()});
        CHECK(host.mods().size()==files.size());
        for (const auto& name:host.mods()) enable(host,name);
        auto h=host.handle("ship");
        host.step_ticks(10);
        const auto s=host.state();
        near(s.mass_kg[0],mask&2 ? 999.5 : 1000.);
        CHECK((s.rows[0][3]>0.)==bool(mask&2));
        CHECK((s.rows[0][4]>0.)==bool(mask&4));
        CHECK((s.angular_velocity_rad_s[0][2]>0.)==bool(mask&1));
        for (const auto& name:host.mods()) {
            const auto result=host.command(name,"status",h);
            CHECK(result[0]==1 && result[1]==(name=="attitude"?10.:1.) && result[2]==10.);
        }
        auto stale=h;
        ++stale.generation;
        const auto batch=host.observe({{"sunlight",h},{"attitude",stale},{"propulsion",h},{"attitude",h}});
        CHECK(batch.state.rows==s.rows && batch.state.revision==s.revision && batch.readings.size()==4);
        CHECK(!batch.readings[1] && host.revision()==s.revision);
        CHECK(bool(batch.readings[0])==bool(mask&4) && bool(batch.readings[2])==bool(mask&2)
              && bool(batch.readings[3])==bool(mask&1));
        if (mask!=7) continue;
        CHECK(*batch.readings[0]==host.command("sunlight","status",h));
        CHECK(*batch.readings[3]==host.command("attitude","status",h));
        auto point=host.checkpoint();
        auto exact=Host::fork(point);
        rejects([&]{exact.command("sunlight","disable",h);});
        host.step_ticks(30);
        exact.step_ticks(30);
        const auto a=host.state(), b=exact.state();
        CHECK(a.rows==b.rows && a.mass_kg==b.mass_kg && a.orientations_xyzw==b.orientations_xyzw);
        near(a.mass_kg[0],998.);
        for (const auto& disabled:names) {
            auto branch=Host::fork(point);
            branch.disable(disabled);
            CHECK(branch.mods().size()==2);
            rejects([&]{branch.command(disabled,"status",branch.handle("ship"));});
            branch.step_ticks(30);
            const auto r=branch.state();
            near(r.mass_kg[0],disabled=="propulsion" ? 999.5 : 998.);
            if (disabled=="propulsion") near(r.rows[0][3],s.rows[0][3]);
            else near(r.rows[0][3],a.rows[0][3]);
            if (disabled=="sunlight") near(r.rows[0][4],s.rows[0][4]);
            else CHECK(r.rows[0][4]>s.rows[0][4]);
            if (disabled=="attitude") near(r.angular_velocity_rad_s[0][2],s.angular_velocity_rad_s[0][2]);
            else near(r.angular_velocity_rad_s[0][2],a.angular_velocity_rad_s[0][2]);
            auto revoke=branch.events(0,"input.revoked");
            // The 50 ms attitude segment already ended exactly at 0.5 s.
            // Both one-second forces are still active at that boundary.
            if (disabled=="attitude") CHECK(revoke.empty());
            else CHECK(revoke.size()==1 && revoke.front().channel.source==disabled);
        }
        host.disable("sunlight");
        host.disable("propulsion");
        host.disable("attitude");
        host.remove_many({h});
        host.step_ticks();
        CHECK(host.mods().empty() && host.state().rows.empty());
        auto middle=Host::fork(point);
        middle.advance_to(.525);
        const auto omega=middle.state().angular_velocity_rad_s[0];
        middle.disable("attitude");
        const auto revoked=middle.events(0,"input.revoked");
        CHECK(revoked.size()==1 && revoked[0].channel.source=="attitude");
        middle.advance_to(.75);
        near(middle.state().angular_velocity_rad_s[0][2],omega[2]);
        near(middle.state().mass_kg[0],999.25);
    }
}
void pressure(const std::filesystem::path& root) {
    BodySpec sun;
    sun.id="sun";
    auto ship=probe();
    ship.position_m[0]=2.*149597870700.;
    Host host({}, {ship,sun});
    host.load({root/"sunlight"});
    auto h=host.handle("ship");
    host.command("sunlight","enable",h,{4.,2.});
    host.step_ticks(20);
    near(host.state().rows[0][3],.002);
    host.remove_many({host.handle("sun")});
    const auto before=host.command("sunlight","status",h);
    rejects([&]{host.step_ticks();});
    CHECK(host.time_s()==1. && host.command("sunlight","status",h)==before);
    host.disable("sunlight");
    host.step_ticks();
    near(host.time_s(),1.05);
}
void rollback(const std::filesystem::path& root) {
    WorldSpec spec;
    spec.contacts=true; spec.jolt_executable="/proc/self/exe";
    auto ship=probe(); ship.radius_m=1.;
    auto b=ship; b.id="second"; b.position_m[0]=20.;
    Host host(spec,{ship,b});
    host.load({root/"propulsion",root/"attitude",root/"sunlight"});
    for (const auto& name:host.mods()) enable(host,name);
    const auto state=host.state();
    rejects([&]{host.step_ticks();});
    CHECK(host.time_s()==0. && host.events().empty() && host.state().mass_kg==state.mass_kg);
    CHECK(host.state().orientations_xyzw==state.orientations_xyzw);
    for (const auto& name:host.mods())
        CHECK(host.command(name,"status",host.handle("ship"))==std::vector<double>({1.,0.,0.}));
}

void authorization(const std::filesystem::path& root) {
    Host host;
    host.load({root/"propulsion"});
    const auto h=host.spawn_many({probe()}).front();
    const auto preview=host.command("propulsion","preview",h,{1000.,0.,0.,1000./9.80665,900.,2.});
    auto trial=Host::fork(host.checkpoint());
    rejects([&]{trial.command("propulsion","confirm",trial.handle("ship"),{preview[0],1.});});
    host.command("propulsion","confirm",h,{preview[0],1.});
    host.step_ticks(1);
    near(host.state().mass_kg[0],999.95);
    trial.step_ticks(1);
    near(trial.state().mass_kg[0],1000.);
    auto branch=Host::fork(host.checkpoint());
    branch.disable("propulsion");
    branch.step_ticks(2);
    near(branch.state().mass_kg[0],999.95);
    host.step_ticks(2);
    near(host.state().mass_kg[0],999.85);
    auto massive=probe();
    massive.id="primary";
    massive.gravity_mass_kg=1000.;
    auto source=host.spawn_many({massive}).front();
    rejects([&]{host.command("propulsion","preview",source,{1000.,0.,0.,300.,900.,2.});});
}

void passive_coast(const std::filesystem::path& root) {
    Host h({}, {probe()});
    h.load({root/"sunlight"});
    CHECK(h.passive() && Host::fork_forecast(h.checkpoint()).mods().empty());
    enable(h,"sunlight");
    h.step_ticks();
    h.command("sunlight","disable",h.handle("ship"));
    CHECK(h.passive()); // confirmed disable settled the partial window
    auto trial=Host::fork_forecast(h.checkpoint());
    CHECK(trial.mods().empty());
    trial.advance_to(1.);
    h.coast_to(1.);
    CHECK(h.passive());
    near(h.state().rows.at(0)[4],.005);
    near(trial.state().rows.at(0)[4],.005);
    Force a;
    a.body_id="ship"; a.start_s=2.; a.duration_s=1.; a.vector={1.,0.,0.};
    auto b=a;
    b.body_id="missing";
    const auto before=h.revision();
    rejects([&]{h.schedule_many({"sunlight","fake"},{a});});
    rejects([&]{h.schedule_many({"app","x"},{a,b});});
    CHECK(h.revision()==before);
    h.coast_to(5.);
    near(h.state().rows[0][3],0.);
    enable(h,"sunlight");
    h.step_ticks();
    near(h.state().rows[0][4],.010);
}

void mixed_coast(const std::filesystem::path& root) {
    Host h({}, {probe()});
    h.load({root/"sunlight",root/"attitude"});
    enable(h,"sunlight");
    auto exact=Host::fork(h.checkpoint());
    auto no_contact=Host::fork(h.checkpoint());
    exact.advance_to(1.);
    h.coast_to(1.);
    no_contact.coast_orbit_to(1.);
    const auto counts=[](Host& w,const char* id) {
        return w.command(id,"status",w.handle("ship"));
    };
    CHECK(counts(exact,"attitude")==std::vector<double>({0.,20.,20.}));
    for (auto* w:{&h,&no_contact}) {
        CHECK(counts(*w,"sunlight")==std::vector<double>({1.,1.,1.}));
        CHECK(counts(*w,"attitude")==std::vector<double>({0.,0.,1.}));
        near(w->state().rows[0][4],exact.state().rows[0][4],1.e-13);
        CHECK(w->events().size()==2 && w->events()[1].time_s==1.);
    }
    // Force renewal stays on its original clock even when an input
    // boundary interrupts the coast. An idle controller receives the jump.
    h.schedule_many({"app","course"},{Impulse{"ship",1.25,{.1,0.,0.},999.}});
    h.coast_to(1.5);
    CHECK(counts(h,"sunlight")[1]==2. && h.events(0,"impulse").size()==1);
    CHECK(counts(h,"attitude")==std::vector<double>({0.,0.,3.}));
    auto copy=Host::fork(h.checkpoint());
    h.coast_to(2.);
    copy.coast_to(2.);
    CHECK(h.state().rows==copy.state().rows && counts(h,"sunlight")[1]==2.);
    CHECK(h.events(0,"force.end").size()==2 && h.state().mass_kg[0]==999.);
    enable(h,"attitude");
    h.coast_to(2.125);
    CHECK(counts(h,"attitude")[1]==3. && h.state().angular_velocity_rad_s[0][2]>0.);
    h.command("attitude","stop",h.handle("ship"));
    CHECK(h.events(0,"input.revoked").size()==1);
    h.coast_to(3.);
    CHECK(counts(h,"attitude")[1]==3. && counts(h,"sunlight")[1]==3.);
    h.step_ticks(2);
    CHECK(counts(h,"attitude")[1]==5. && counts(h,"sunlight")[1]==4.);

    // An intermediate request may not shift a still-pending 50 ms clock.
    Host partial({}, {probe()});
    partial.load({root/"sunlight",root/"attitude"});
    enable(partial,"sunlight");
    partial.coast_to(.025);
    partial.advance_to(.05);
    CHECK(counts(partial,"attitude")[1]==0.);
    partial.advance_to(.075);
    CHECK(counts(partial,"attitude")[1]==1.);
}

void mixed_contact(const std::filesystem::path& root) {
    auto ship=probe();
    ship.radius_m=.5;
    auto other=ship;
    other.id="target";
    other.position_m[0]=5.;
    other.velocity_m_s[0]=-10.;
    WorldSpec spec;
    spec.contacts=true;
    for (bool fail:{false,true}) {
        if (fail) spec.jolt_executable="/proc/self/exe";
        Host h(spec,{ship,other});
        h.load({root/"sunlight",root/"attitude"});
        enable(h,"sunlight");
        auto before=h.state();
        // The longer trial is ambiguous. Restore first, then check the
        // original 50 ms knots with real Jolt or a truncated reply.
        if (fail) {
            rejects([&]{h.coast_to(1.);});
            CHECK(h.time_s()==0. && h.state().rows==before.rows && h.events().empty());
            CHECK(h.command("sunlight","status",h.handle("ship"))==std::vector<double>({1.,0.,0.}));
            continue;
        }
        auto reference=Host::fork(h.checkpoint());
        reference.advance_to(1.);
        h.coast_to(1.);
        const auto a=h.events(), b=reference.events();
        CHECK(a.size()==3 && a.size()==b.size() && h.state().rows==reference.state().rows);
        CHECK(a[1].kind=="contact.begin" && a[1].time_s>.39 && a[1].time_s<.41);
        for (std::size_t i=0;i<a.size();++i)
            CHECK(a[i].sequence==b[i].sequence && a[i].bodies==b[i].bodies && a[i].kind==b[i].kind &&
                  a[i].time_s==b[i].time_s && a[i].channel==b[i].channel);
        CHECK(h.command("sunlight","status",h.handle("ship"))==std::vector<double>({1.,1.,20.}));
    }
}
void rated_control(const std::filesystem::path& root) {
    Host host({}, {probe()});
    host.load({root/"attitude"});
    const auto h=host.handle("ship");
    const Vec3 torque{.5,.5,.5}, speed{.04,.04,.04};
    rejects([&]{host.set_rotation_limits(h,{torque,speed,-.1});});
    host.set_rotation_limits(h,{torque,speed,.075});
    host.command("attitude","hold",h,{0.,0.,1.,0.});
    host.step_ticks();
    CHECK(host.events(0,"torque.begin").empty());
    auto fork=Host::fork(host.checkpoint());
    rejects([&]{fork.set_rotation_limits(h,{torque,speed,0.});});
    for (auto* w:{&host,&fork}) {
        w->step_ticks();
        near(w->events(0,"torque.begin").at(0).time_s,.075);
        near(w->state().angular_velocity_rad_s[0][2],.025*.15*std::acos(-1.));
        w->step_ticks(10);
        near(w->state().angular_velocity_rad_s[0][2],.04);
        // Manual gains cannot bypass the physical ratings.
        w->command("attitude","hold",w->handle("ship"),{0.,0.,0.,1.,1.e6,1.e6});
        w->step_ticks();
        near(w->state().angular_velocity_rad_s[0][2],.015);
    }
    CHECK(host.state().orientations_xyzw==fork.state().orientations_xyzw);
    host.command("attitude","stop",h);
    host.step_ticks();
    host.remove_many({h});
    const auto replacement=host.spawn_many({probe()}).at(0);
    host.command("attitude","hold",replacement,{0.,0.,1.,0.,1.,0.});
    host.step_ticks();
    near(host.state().angular_velocity_rad_s[0][2],.05*std::acos(-1.));
}

void optional_contacts(const std::filesystem::path& root) {
    WorldSpec spec;
    spec.contacts=true;
    auto a=probe(),b=a;
    b.id="target";
    a.position_m[0]=-3.;
    a.velocity_m_s[0]=1.;
    b.radius_m=a.radius_m=.5;
    Host live(spec,{a,b});
    live.load({root/"attitude"});
    auto normal=Host::fork(live.checkpoint());
    normal.coast_to(6.);
    CHECK(normal.events(0,"contact.begin").size()==1);
    live.coast_orbit_to(6.);
    CHECK(live.events(0,"contact.begin").empty() && live.state().rows==normal.state().rows);
    live.schedule_many({"course","return"},{Impulse{"ship",7.,{-2.,0.,0.},999.}});
    live.coast_orbit_to(8.);
    CHECK(live.state().mass_kg[0]==999. && live.events(0,"impulse").size()==1);
    live.coast_to(14.);
    CHECK(live.events(0,"contact.begin").size()==1);
    CHECK(std::abs(live.events(0,"contact.begin").front().time_s-10.)<1.e-6);
    auto controlled=Host::fork(live.checkpoint());
    enable(controlled,"attitude");
    auto reference=Host::fork(controlled.checkpoint());
    controlled.coast_orbit_to(14.25);
    reference.coast_to(14.25);
    CHECK(controlled.state().orientations_xyzw==reference.state().orientations_xyzw);
}
void dense_samples(const std::filesystem::path& root) {
    WorldSpec spec;
    spec.window_s=.75;
    Host live(spec,{probe()});
    live.load({root/"attitude"});
    Force burn;
    burn.body_id="ship"; burn.start_s=0.; burn.duration_s=2.;
    burn.vector={100.,0.,0.}; burn.mass_kg=Polynomial{1000.,-1.,-.25};
    live.schedule_many({"app","propulsion"},{burn,Impulse{"ship",2.,{.1,0.,0.},990.}});
    auto start=live.checkpoint();
    auto reference=Host::fork_forecast(start,ContactQuery{});
    auto branch=Host::fork_forecast(start,ContactQuery{});
    std::vector<Row> rows;
    std::vector<double> masses;
    rejects([&]{live.sample_window(0.,3.,rows,masses);});
    for (double t:{0.,.25,.7,1.,1.99,2.,2.001,3.}) {
        while (!branch.sample_window(t,3.,rows,masses)) {}
        reference.advance_to(t);
        const auto state=reference.state();
        near(masses.at(0),state.mass_kg[0],1.e-12);
        for (int k=0;k<6;++k) near(rows.at(0)[k],state.rows[0][k],1.e-11);
    }
    rejects([&]{branch.sample_window(.1,3.,rows,masses);});
    CHECK(live.time_s()==0. && live.state().mass_kg[0]==1000.);
}
void idle_receipts(const std::filesystem::path& root) {
    Host h({}, {probe()});
    h.load({root/"attitude"});
    const auto ship=h.handle("ship");
    enable(h,"attitude");
    h.advance_to(.025);
    h.command("attitude","stop",ship);
    CHECK(h.passive() && h.events(0,"input.revoked").size()==1);
    auto tick=h.command("attitude","status",ship);
    h.coast_to(100.);
    CHECK(h.command("attitude","status",ship)[1]==tick[1]);
    for (int i=0;i<120;++i) {
        h.schedule_many({"app","impulses"},{Impulse{"ship",101.+i,{.1,0.,0.},{}}});
        auto cursor=h.coast_to(101.+i).last_sequence;
        h.discard_events_through(cursor);
        rejects([&]{h.events(cursor-1);});
    }
    CHECK(h.command("attitude","status",ship)[2]==tick[2]+120.);
}
void exact_tank(const std::filesystem::path& root) {
    Host h({}, {probe()});
    h.load({root/"propulsion"});
    const auto ship=h.handle("ship");
    const double dry=1000.-2000./(9.80665*300.);
    rejects([&]{h.command("propulsion","preview",ship,{1000.,0.,0.,300.,dry+.0001,2.});});
    auto t=h.command("propulsion","preview",ship,{1000.,0.,0.,300.,dry,2.});
    h.command("propulsion","confirm",ship,{t[0],1.});
    h.advance_to(.5);
    auto copy=Host::fork(h.checkpoint());
    for (auto* f:{&h,&copy}) {
        f->coast_to(3.);
        CHECK(f->state().mass_kg[0]>=dry && f->passive());
        near(f->state().mass_kg[0],dry,1.e-12);
    }
}
void event_history(const std::filesystem::path& root) {
    Host host;
    host.load({root/"sunlight"});
    host.spawn_many({probe()});
    const auto first=host.events().at(0);
    host.discard_events_through(first.sequence);
    // The pending creation must survive until the mod receives its first batch.
    CHECK(host.events().size()==1);
    enable(host,"sunlight");
    const auto cursor=host.step_ticks().last_sequence;
    CHECK(cursor==2);
    host.discard_events_through(cursor);
    CHECK(host.events(cursor).empty());
    rejects([&]{host.events(0);});
    host.disable("sunlight");
    CHECK(host.events(cursor).at(0).sequence==cursor+1);
    host.discard_events_through(cursor+1);
    host.remove_many({host.handle("ship")});
    CHECK(host.events(cursor+1).at(0).sequence==cursor+2);
}
} // namespace

int main(int argc,char** argv) {
    if (argc==2 && std::string(argv[1])=="--flight-frames") {
        std::cout.write("TOG_FLT1",8).flush();
        char header[12];
        std::cin.read(header,sizeof(header));
        return 0;
    }
    CHECK(argc==2);
    channels();
    combinations(argv[1]);
    pressure(argv[1]);
    rollback(argv[1]);
    authorization(argv[1]);
    rated_control(argv[1]);
    passive_coast(argv[1]);
    mixed_coast(argv[1]);
    mixed_contact(argv[1]);
    dense_samples(argv[1]);
    optional_contacts(argv[1]);
    idle_receipts(argv[1]);
    exact_tank(argv[1]);
    event_history(argv[1]);
}
