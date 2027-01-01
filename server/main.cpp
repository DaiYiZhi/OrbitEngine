// Private, single-writer sandbox. A connection owns its world. The first stdout
// line is a credential for the launching process, never a public health probe.
#include "websocket.hpp"
#include <orbit/application.hpp>
#include "rail_metadata.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#ifdef _WIN32
#include "sha256.hpp"
#else
#include <openssl/crypto.h>
#include <openssl/evp.h>
#endif
#include <stdexcept>

namespace {
using namespace std::chrono_literals;
using namespace orbit;
using local::Clock;
using the_orbit_game_rail::Json;
using the_orbit_game_rail::JsonParser;

constexpr char protocol[] = "orbit.sandbox.v1";
constexpr std::size_t max_topics = 16;

struct Options {
    WorldSpec spec;
    std::filesystem::path application;
    std::vector<std::filesystem::path> mods;
    bool allow_disable = false;
    local::Limits limits;
    DesktopSettings::Values settings;
};

void require(bool valid, const char* error) {
    if (!valid) throw std::invalid_argument(error);
}

void read_performance(const std::filesystem::path& path,Options& out) {
    std::ifstream file(path,std::ios::binary|std::ios::ate);
    const std::streamoff length=file.tellg();
    require(length>0 && length<=65536,"Expected a performance.json file up to 64 KiB");
    std::string bytes(static_cast<std::size_t>(length),'\0');
    require(bool(file.seekg(0).read(bytes.data(),length)),"Cannot read performance.json");
    if (bytes.compare(0,3,"\xef\xbb\xbf")==0) bytes.erase(0,3);
    const auto doc=JsonParser(bytes).parse();
    require(doc.kind=='o',"Expected a performance.json object");
    for (const auto& [section,fields]:doc.object) {
        require(fields.kind=='o',"Expected performance settings object");
        if (section=="applications") {
            const auto it=fields.object.find(out.application.filename().u8string());
            if (it==fields.object.end()) continue;
            require(it->second.kind=='o',"Expected application settings object");
            for (const auto& [key,value]:it->second.object) {
                require(value.integer && value.numeric()>=0. && value.numeric()<=UINT32_MAX,
                        "Expected unsigned application setting");
                out.settings.emplace(key,static_cast<std::size_t>(value.numeric()));
            }
            continue;
        }
        require(section=="transport","Unknown performance.json section");
        for (const auto& [key,value]:fields.object) {
            const auto number=[&](std::size_t maximum) {
                if (!value.integer || value.numeric()<1. || value.numeric()>maximum)
                    throw std::invalid_argument("Invalid performance.json transport."+key);
                return static_cast<std::size_t>(value.numeric());
            };
            if (key=="frame_mib") out.limits.frame_bytes=number(local::frame_ceiling>>20)<<20;
            else if (key=="request_kib") out.limits.request_bytes=number(16384)<<10;
            else if (key=="receipt_mib") out.limits.receipt_bytes=number(1024)<<20;
            else if (key=="receipt_count") out.limits.receipt_count=number(1000000);
            else throw std::invalid_argument("Unknown performance.json transport."+key);
        }
    }
}

Options options(int argc, std::filesystem::path::value_type** argv) {
    Options result;
    std::filesystem::path performance;
    for (int i=1; i<argc; ++i) {
        const auto arg = std::filesystem::path(argv[i]).u8string();
        if (arg == "--mod" && i+1<argc) result.mods.emplace_back(argv[++i]);
        else if (arg=="--performance" && i+1<argc && performance.empty())
            performance=argv[++i];
        else if (arg=="--application" && i+1<argc && result.application.empty())
            result.application=argv[++i];
        else if (arg == "--jolt" && i+1<argc) {
            result.spec.contacts = true;
            result.spec.jolt_executable = argv[++i];
            require(!result.spec.jolt_executable.empty(), "Expected Jolt executable");
        } else if (arg == "--allow-disable") result.allow_disable = true;
        else throw std::invalid_argument("Usage: orbit_server [--performance JSON] [--application PACKAGE] [--mod PACKAGE]... [--jolt EXE] [--allow-disable]");
    }
    if (!performance.empty()) read_performance(performance,result);
    return result;
}

std::string quote(std::string_view value) {
    std::string s = "\"";
    for (unsigned char c : value) {
        if (c < 32) throw std::invalid_argument("Control character in identifier");
        if (c == '"' || c == '\\') s += '\\';
        s += static_cast<char>(c);
    }
    return s+'"';
}

std::string num(double x) {
    char buf[64];
    const auto r = std::to_chars(buf, buf+sizeof(buf), x, std::chars_format::general);
    require(std::isfinite(x) && r.ec == std::errc{}, "Invalid numeric output");
    return {buf, r.ptr};
}

template<class Range, class Encode> std::string list(const Range& range, Encode encode,
                                                    std::size_t limit=local::frame_ceiling) {
    std::string s = "[";
    for (const auto& item : range) {
        if (s.size() != 1) s += ',';
        s += encode(item);
        if (s.size() > limit) throw std::length_error("Output limit");
    }
    return s+']';
}

template<class Range> std::string numbers(const Range& values) { return list(values, num); }

const std::string& identifier(const Json& input) {
    const auto& s = input.string();
    require(!s.empty() && s.size() <= 128 &&
            std::none_of(s.begin(), s.end(), [](unsigned char c) { return c < 32; }), "Invalid ID");
    return s;
}

std::uint64_t integer(const Json& input) {
    const auto v = input.numeric();
    require(v >= 0 && v <= 9007199254740991. && std::floor(v) == v, "Invalid integer");
    return static_cast<std::uint64_t>(v);
}

template<std::size_t N> void read_vector(const Json& obj, const char* key, std::array<double,N>& out) {
    if (!obj.object.count(key)) return;
    const auto& data = obj.at(key);
    require(data.kind == 'a' && data.array.size() == N, "Incorrect array dimension");
    for (std::size_t j=0; j<N; ++j) out[j] = data.array[j].numeric();
}

BodySpec body_spec(const Json& obj) {
    BodySpec b;
    b.id = identifier(obj.at("id"));
    for (const auto& pair : obj.object) {
        const auto& name = pair.first;
        if (name == "radius_m") b.radius_m = pair.second.numeric();
        else if (name == "inertial_mass_kg") b.inertial_mass_kg = pair.second.numeric();
        else if (name == "gravity_mass_kg") b.gravity_mass_kg = pair.second.numeric();
        else if (name == "position_m") read_vector(obj, "position_m", b.position_m);
        else if (name == "velocity_m_s") read_vector(obj, "velocity_m_s", b.velocity_m_s);
        else if (name == "shape_center_m") read_vector(obj, "shape_center_m", b.shape_center_m);
        else if (name == "orientation_xyzw") read_vector(obj, "orientation_xyzw", b.orientation_xyzw);
        else if (name == "angular_velocity_rad_s") read_vector(obj, "angular_velocity_rad_s", b.angular_velocity_rad_s);
        else if (name == "inertia_kg_m2") read_vector(obj, "inertia_kg_m2", b.inertia_kg_m2.emplace());
        else require(name == "id", "Unsupported body property");
    }
    return b;
}

std::string fingerprint(std::string_view data) {
#ifdef _WIN32
    orbit::platform::Sha256 sha;
    sha.update(data.data(), data.size());
    return sha.finish();
#else
    std::array<unsigned char,EVP_MAX_MD_SIZE> sha{};
    unsigned n = 0;
    if (EVP_Digest(data.data(), data.size(), sha.data(), &n, EVP_sha256(), nullptr) != 1 || n != 32)
        throw std::runtime_error("Receipt digest unavailable");
    return {reinterpret_cast<const char*>(sha.data()), n};
#endif
}

bool authenticated(std::string_view auth, std::string_view key) {
    if (auth.size() != key.size()) return false;
#ifdef _WIN32
    volatile unsigned difference = 0;
    for (std::size_t i=0; i<key.size(); ++i)
        difference |= static_cast<unsigned char>(key[i] ^ auth[i]);
    return difference == 0;
#else
    return CRYPTO_memcmp(key.data(), auth.data(), key.size()) == 0;
#endif
}

struct Receipt { std::string hash, reply; };
struct AppError { std::string message; };
constexpr char kin1[]="the_orbit_game.kinematics.v1";
constexpr char kin2[]="the_orbit_game.kinematics.v2";

// KIN2 has a fixed column order. A uniform column occupies one row. Compare
// bytes so signed zeros round-trip too. No catalog data is cached across frames.
template<class T>
void column(std::string& bytes,unsigned& flags,unsigned bit,const std::vector<T>& rows) {
    if (rows.empty()) return;
    const bool uniform=rows.size()>1 && std::all_of(rows.begin()+1,rows.end(),[&](const auto& row) {
        return !std::memcmp(&row,&rows.front(),sizeof(T));
    });
    if (uniform) flags|=bit;
    bytes.append(reinterpret_cast<const char*>(rows.data()),sizeof(T)*(uniform ? 1 : rows.size()));
}

void binary_columns(const State& state,bool angular,const std::vector<std::size_t>& staged,
                    std::string& header,std::string& bytes) {
    static_assert(sizeof(Vec3)==24 && sizeof(Quaternion)==32 && sizeof(Tensor)==48);
    unsigned flags=angular ? 1 : 0;
    column(bytes,flags,2,state.mass_kg);
    if (angular) {
        column(bytes,flags,4,state.orientations_xyzw);
        column(bytes,flags,8,state.centers_m);
        column(bytes,flags,16,state.angular_velocity_rad_s);
        column(bytes,flags,32,state.angular_momentum_kg_m2_s);
        if (!staged.empty()) {
            header+=",\"inertia_ids\":"+list(staged,[&](auto i) {
                bytes.append(reinterpret_cast<const char*>(state.inertia_kg_m2.at(i).data()),sizeof(Tensor));
                return quote(state.ids.at(i));
            });
        }
    }
    header+=",\"kin2_flags\":"+std::to_string(flags);
}

class Session {
    local::Socket& socket;
    const Options& config;
    const std::string instance = local::token();
    const std::string identity = ",\"stream_instance_id\":" + quote(instance);
    Host host;
    std::shared_ptr<Application> app;
    std::vector<std::size_t> staged_rotors;
    std::map<std::string,Receipt> receipts;
    std::vector<StatusTopic> topics;
    const bool packed, batch_events;
    bool angular = true;
    std::uint32_t topology = 1;
    std::uint64_t frame = 0, event_cursor = 0, published_events = 0;
    std::size_t receipt_bytes=0;
    bool pending = false, paused = true;
    double time_scale=1., until_s=0., work_s=.05;
    std::uint64_t query_sequence=0;
    bool seek_reports=false, unpublished=false;
    // A seek can publish several event batches before the next KIN1.
    bool trajectory_break=false;
    Clock::time_point next_snapshot{};
    std::uint64_t control_sequence=0;
    Receipt last_control;
    std::string deferred, deferred_id;
    Clock::time_point ack_by{}, next_tick{};

    std::string stamp(const Host& source,bool replacing) const {
        return identity + ",\"metadata_revision\":" + std::to_string(topology+replacing) +
               ",\"frame_sequence\":" + std::to_string(frame+replacing) + ",\"t\":" + num(source.time_s()) +
               ",\"context_revision\":" + std::to_string(source.revision()) +
               ",\"origin_revision\":0,\"motion_revision\":" + std::to_string(source.revision());
    }
    std::string stamp() const { return stamp(host,false); }

    std::string catalog_frame(const Host& source,const State& state,std::vector<std::size_t>& rotors,
                              const DesktopSettings::Describe& describe={}) const {
        std::size_t i = 0;
        rotors.clear();
        const auto specs=source.specification();
        const auto roster = list(state.ids, [&](const std::string& id) {
            const auto& spec = specs.at(i);
            require(spec.id==id,"Catalog order mismatch");
            if (state.rotational[i] && !spec.mass_stages.empty()) rotors.push_back(i);
            const auto info=describe ? describe(id) : app ? app->describe(id) : Presentation{id,"{\"dynamic\":true}"};
            return "{\"idx\":" + std::to_string(i++) + ",\"id\":" + quote(info.name) + ",\"body_id\":" + quote(id) +
                   ",\"generation\":" + std::to_string(source.handle(id).generation) +
                   ",\"r\":" + num(spec.radius_m) + ",\"m\":" + num(spec.gravity_mass_kg) +
                   ",\"tags\":"+info.tags+"}";
        },config.limits.frame_bytes);
        return "{\"type\":\"init\"" + stamp(source,bool(describe)) + ",\"protocol\":" + quote(protocol) +
                    ",\"application\":"+quote(config.application.filename().u8string())+
                    (dynamic_cast<QueryBlocks*>(app.get()) ? ",\"query_blocks\":1" : "")+
                    (app && app->permits("control.stream",{},{},{}) ? ",\"control_stream\":1" : "")+
                    ",\"mods\":" + list(source.mods(), quote) + ",\"commands\":" + list(source.commands(), quote) +
                    ",\"subscription\":{\"version\":1,\"topics\":[\"mod.status\"],\"max_topics\":" +
                    std::to_string(max_topics) + ",\"angular\":true}" +
                    ",\"position_scale\":1,\"G\":6.67430e-11,"
                    "\"units\":{\"position\":\"m\",\"velocity\":\"m/s\",\"mass\":\"kg\",\"time\":\"s\"},"
                    "\"kinematic_format\":"+quote(packed ? kin2 : kin1)+
                    (batch_events ? ",\"event_batches\":1" : "")+
                    ",\"frame_credit\":1,\"seek_reports\":1,\"frame_wait\":1,"
                    "\"contacts\":" + (config.spec.contacts ? "true" : "false") +
                    ",\"can_disable_mod\":" + (config.allow_disable && !app ? "true" : "false") +
                    ",\"bodies\":" + roster + "}";
    }

    void timing(bool failed=false) {
        socket.text("{\"type\":\"runtime_timing\"" + stamp() + ",\"time_scale\":"+num(time_scale)+
                    ",\"until_s\":"+num(until_s)+",\"paused\":"+(paused ? "true" : "false")+
                    (failed ? ",\"error\":\"step_failed\"}" : "}"));
    }

    bool advance_clock() {
        // Adapt the work per publication, never the requested multiplier.
        // Slow integration must still leave the client opportunities to pause.
        const auto begin=host.time_s();
        const auto span=until_s>0. ? until_s-begin : time_scale/20.;
        const auto dt=std::min(span,work_s);
        const auto target=until_s>0. && dt==span ? until_s : begin+dt;
        require(std::isfinite(target) && target>begin,"Clock resolution exhausted");
        const auto start=Clock::now();
        bool finished;
        if (app && app->permits("clock.advance",{},{},{})) {
            const auto result=app->request(host,"clock.advance","{\"args\":{\"until_s\":"+num(target)+
                                           ",\"seek_s\":"+num(until_s)+"}}",false);
            require(result.error.empty() && !result.replaced,"Application clock failed");
            finished=JsonParser(result.json).parse().at("finished").kind=='t';
        } else {
            finished=(until_s==0. && time_scale==1. && dt==.05 ?
                      host.step_ticks(1) : host.coast_to(target)).coverage_end;
        }
        const double elapsed=std::chrono::duration<double>(Clock::now()-start).count();
        work_s=std::max(.05,(host.time_s()-begin)*std::clamp(.025/std::max(1.e-6,elapsed),.2,4.));
        return finished || (until_s>0. && host.time_s()>=until_s);
    }

    void events() {
        std::string items;
        unsigned count=0;
        const auto flush=[&] {
            if (count) socket.text("{\"type\":\"flight.events\""+identity+",\"events\":["+items+"]}");
            items.clear();
            count=0;
        };
        for (const auto& e : host.events(event_cursor)) {
            if (e.kind=="impulse") trajectory_break=true;
            auto s = "{\"sequence\":" +
                     std::to_string(++published_events) + ",\"time_s\":" + num(e.time_s) + ",\"kind\":" + quote(e.kind) +
                     ",\"bodies\":" + list(e.bodies, quote) + ",\"shapes\":" + list(e.shapes, quote);
            if (e.kind == "contact.begin") s += ",\"source\":\"Jolt\"";
            if (!e.channel.source.empty() || !e.channel.name.empty())
                s += ",\"channel\":{\"source\":" + quote(e.channel.source) +
                     ",\"name\":" + quote(e.channel.name) + "}";
            s+='}';
            if (batch_events) {
                if (count==256 || items.size()+s.size()+1>65536) flush();
                if (count++) items+=',';
                items+=s;
            } else socket.text("{\"type\":\"flight.event\""+identity+",\"event\":"+s+"}");
            event_cursor = e.sequence;
        }
        flush();
        host.discard_events_through(event_cursor);
    }

    std::string readings(const Observation& frame_data) const {
        std::size_t index=0;
        // A topic always invokes the advertised status verb, never a caller-
        // supplied action. The values belong to the enclosing committed frame.
        return list(topics, [&](const StatusTopic& t) {
            const auto id = "{\"topic\":\"mod.status\",\"mod_id\":" + quote(t.mod) +
                            ",\"body\":{\"id\":" + quote(t.handle.id) + ",\"generation\":" +
                            std::to_string(t.handle.generation) + "}";
            const auto& result=frame_data.readings.at(index++);
            if (!result) return id + ",\"ok\":false,\"error\":\"status_unavailable\"}";
            return id + ",\"ok\":true,\"result\":" + numbers(*result) + "}";
        });
    }

    std::string state_frame(const Host& source,const State& state,const std::vector<std::size_t>& rotors,
                            const Observation* observation) const {
        const bool replacing=!observation;
        const auto vectors = [](const auto& v) { return numbers(v); };
        auto header = "{\"type\":\"state\"" + stamp(source,replacing);
        std::string columns;
        if (packed) binary_columns(state,angular,rotors,header,columns);
        else header+=",\"mass_kg\":"+numbers(state.mass_kg);
        header+=!replacing && trajectory_break ? ",\"trajectory_break\":true" : ",\"trajectory_break\":false";
        if (app) header+=source.passive() ? ",\"controllers_active\":false" : ",\"controllers_active\":true";
        if (!packed && angular)
            header += ",\"orientation_xyzw\":" + list(state.orientations_xyzw, vectors) +
                      ",\"centers_m\":" + list(state.centers_m,vectors) +
                      ",\"angular_velocity_rad_s\":" + list(state.angular_velocity_rad_s, vectors) +
                      ",\"angular_momentum_kg_m2_s\":" + list(state.angular_momentum_kg_m2_s, vectors);
        if (!packed && angular && !rotors.empty()) {
            header+=",\"inertia_kg_m2\":{";
            for (auto i:rotors) {
                if (i!=rotors.front()) header+=',';
                header+=quote(state.ids[i])+":"+numbers(state.inertia_kg_m2[i]);
            }
            header+='}';
        }
        if (observation && !topics.empty()) header += ",\"subscription\":{\"version\":1,\"topics\":" + readings(*observation) + "}";
        header += '}';
        // Both formats use the same prefix and aligned Cartesian rows.
        static_assert(sizeof(Row) == 48 && std::numeric_limits<double>::is_iec559);
        const std::uint32_t offset = static_cast<std::uint32_t>((24+header.size()+7) & ~std::size_t(7));
        const std::uint32_t fields[] = {topology+replacing, static_cast<std::uint32_t>(state.rows.size()),
                                        static_cast<std::uint32_t>(header.size()), offset};
        std::string packet = packed ? "TOG_KIN2" : "TOG_KIN1";
        packet.reserve(offset+state.rows.size()*sizeof(Row)+columns.size());
        packet.append(reinterpret_cast<const char*>(fields), sizeof(fields));
        packet += header;
        packet.resize(offset, '\0');
        if (!state.rows.empty()) packet.append(reinterpret_cast<const char*>(state.rows.data()), state.rows.size()*48);
        packet+=columns;
        return packet;
    }

    bool fits_catalog(const Host& candidate,const DesktopSettings::Describe& describe) const {
        std::vector<std::size_t> rotors;
        const auto state=candidate.state();
        try {
            return catalog_frame(candidate,state,rotors,describe).size()<=config.limits.frame_bytes &&
                   state_frame(candidate,state,rotors,nullptr).size()<=config.limits.frame_bytes;
        } catch (const std::length_error&) { return false; }
    }

    void publish(bool new_catalog) {
        const auto observation=host.observe(topics);
        if (new_catalog) socket.text(catalog_frame(host,observation.state,staged_rotors));
        socket.binary(state_frame(host,observation.state,staged_rotors,&observation));
        trajectory_break=false;
        unpublished=false;
        next_snapshot=Clock::now()+400ms;
        pending = true;
        ack_by = Clock::now()+6s;
    }

    Handle handle(const Json& input) {
        const auto& target = input.at("body");
        const auto h = host.handle(identifier(target.at("id")));
        require(h.generation == integer(target.at("generation")), "Stale generation");
        return h;
    }

    std::string subscribe(const Json& input) {
        const auto& requests = input.at("topics");
        require(integer(input.at("version")) == 1 && requests.kind == 'a' &&
                requests.array.size() <= max_topics, "Invalid subscription");
        const auto flag = input.object.count("angular") ? input.at("angular").kind : 't';
        require(flag == 't' || flag == 'f', "Expected an angular flag");
        const auto commands = host.commands();
        std::vector<StatusTopic> next;
        for (const auto& request : requests.array) {
            require(request.object.size() == 3 && request.at("topic").string() == "mod.status",
                    "Unsupported topic");
            const auto& id = identifier(request.at("mod_id"));
            require(std::find(commands.begin(), commands.end(), id+".status") != commands.end(),
                    "Unavailable status command");
            const auto target = handle(request);
            require(std::none_of(next.begin(), next.end(), [&](const auto& t) {
                return t.mod == id && t.handle.id == target.id;
            }), "Duplicate status topic");
            next.push_back({id, target});
        }
        topics.swap(next);
        angular = flag == 't';
        return ",\"version\":1,\"topic_count\":" + std::to_string(topics.size()) +
               ",\"angular\":" + (angular ? "true" : "false");
    }

    std::string apply(const std::string& name, const Json& input,const std::string& raw) {
        // Replacement worlds may reuse body IDs and generation numbers.
        if (app) require(input.object.count("metadata_revision"),"Missing topology revision");
        if (input.object.count("basis_frame_sequence"))
            require(integer(input.at("basis_frame_sequence")) == frame, "Stale frame");
        if (input.object.count("metadata_revision"))
            require(integer(input.at("metadata_revision")) == topology, "Stale topology");
        if (input.object.count("basis_context_revision"))
            require(integer(input.at("basis_context_revision")) == host.revision(), "Stale context");
        if (app && name!="app.command" && name!="subscribe" && name!="mod.command")
            require(app->permits(name,{},{},{}),"Application owns this command");
        if (name == "runtime_timing") {
            const bool set_pause=input.object.count("paused");
            const bool seek=input.object.count("until_s");
            require(set_pause || seek || input.object.count("time_scale"),"Empty clock command");
            const auto scale=input.object.count("time_scale") ? input.at("time_scale").numeric() : time_scale;
            require(std::isfinite(scale) && scale>0.,"Invalid scale");
            const auto flag=set_pause ? input.at("paused").kind : (paused ? 't' : 'f');
            require(flag=='t' || flag=='f',"Expected pause flag");
            double end=0.;
            if (seek) {
                end=input.at("until_s").numeric();
                require(paused && !pending && std::isfinite(end) && end>host.time_s(),"Invalid clock target");
            }
            seek_reports=seek && input.object.count("seek_reports") && integer(input.at("seek_reports"))==1;
            until_s=end;
            time_scale=scale;
            paused=!seek && flag=='t';
            work_s=.05;
            next_tick=Clock::now()+(seek ? 0ms : 50ms);
            return {};
        }
        require(!pending, "Acknowledge the previous frame");
        if (name == "subscribe") return subscribe(input);
        if (app && name=="app.command") {
            const auto& verb=identifier(input.at("verb"));
            require(verb!="clock.advance","Internal clock operation");
            auto result=app->request(host,verb,raw,paused);
            if (!result.error.empty()) throw AppError{std::move(result.error)};
            require(result.json.size()+1024<config.limits.frame_bytes,"Application response exceeds frame limit");
            if (result.replaced) {
                until_s=0.;
                time_scale=1.;
                work_s=.05;
                topics.clear();
                event_cursor=0;
                trajectory_break=false;
                ++topology;
            }
            return ",\"result\":"+result.json;
        }
        if (name == "body.spawn") {
            auto body = body_spec(input.at("body"));
            body.epoch_s = host.time_s();
            const auto handles = host.spawn_many({body});
            ++topology;
            return ",\"body\":{\"id\":" + quote(body.id) + ",\"generation\":" +
                   std::to_string(handles.at(0).generation) + "}";
        }
        if (name == "body.remove") {
            const auto h = handle(input);
            host.remove_many({h});
            topics.erase(std::remove_if(topics.begin(), topics.end(), [&](const auto& t) {
                return t.handle.id == h.id;
            }), topics.end());
            ++topology;
            return {};
        }
        if (name == "clock.step") {
            const auto ticks = integer(input.at("ticks"));
            require(paused && ticks >= 1 && ticks <= 200, "Expected 1-200 paused ticks");
            host.step_ticks(ticks);
            return {};
        }
        if (name == "mod.command") {
            const auto& params = input.at("args");
            require(params.kind == 'a' && params.array.size() <= 64, "Expected bounded numeric arguments");
            std::vector<double> args;
            for (const auto& arg : params.array) args.push_back(arg.numeric());
            const auto& id = identifier(input.at("mod_id"));
            const auto& verb = identifier(input.at("verb"));
            const auto h = handle(input);
            require(!app || app->permits(name,id,verb,h.id),"Disabled in this application");
            const auto result = host.command(id, verb, h, args);
            require(result.size() <= 256, "Mod result limit");
            return ",\"result\":" + numbers(result);
        }
        if (name == "mod.disable" && config.allow_disable) {
            const auto& id = identifier(input.at("mod_id"));
            host.disable(id);
            topics.erase(std::remove_if(topics.begin(), topics.end(), [&](const auto& t) {
                return t.mod == id;
            }), topics.end());
            ++topology;
            return {};
        }
        throw std::invalid_argument("Command not available");
    }

    void receive(const std::string& raw) {
        const auto input = JsonParser(raw).parse();
        const auto& type = input.at("type").string();
        if (type == "kinematic_received") {
            if (input.at("stream_instance_id").string() == instance && integer(input.at("frame_sequence")) == frame) {
                pending = false;
                if (!deferred.empty()) {
                    auto next=std::move(deferred);
                    deferred.clear();
                    deferred_id.clear();
                    receive(next);
                }
            }
            return;
        }
        require(type == "command", "Unexpected packet");
        const auto& request = identifier(input.at("request_id"));
        const auto& name = identifier(input.at("command"));
        const auto prefix = "{\"type\":\"command_ack\",\"request_id\":" + quote(request) +
                            ",\"command\":" + quote(name);
        auto reject = [&](const char* code) {
            socket.text(prefix + stamp() + ",\"ok\":false,\"error\":" + quote(code) + "}");
        };
        if (input.at("stream_instance_id").string() != instance) return reject("stale_session");
        // The next publication may overtake a request even if the client
        // already returned its previous credit. Defer only at explicit opt-in,
        // never bypass permission, sequence, receipt or basis validation.
        if (pending && !deferred_id.empty() && request==deferred_id)
            return reject(raw==deferred?"frame_pending":"request_conflict");
        if (pending && name!="runtime_timing" && !input.object.count("control_sequence") &&
            input.object.count("wait_for_frame") && input.at("wait_for_frame").kind=='t') {
            if (!deferred.empty()) return reject("frame_pending");
            deferred=raw;
            deferred_id=request;
            return;
        }
        // Read-only pages use a monotonic cursor, independent of the durable
        // action receipts. Never retain a fleet's entire trajectory in receipts.
        if (name=="app.query") {
            try {
                const auto seq=integer(input.at("query_sequence"));
                const auto& verb=identifier(input.at("verb"));
                require(app && !pending && seq>query_sequence && request=="query-"+std::to_string(seq) &&
                        integer(input.at("metadata_revision"))==topology &&
                        app->permits(name,{},verb,{}),"Invalid query");
                query_sequence=seq;
                std::string block;
                auto* source=dynamic_cast<QueryBlocks*>(app.get());
                const bool binary=source && input.object.count("accept_block") && input.at("accept_block").kind=='t';
                auto result=binary ? source->block_query(host,verb,raw,paused,block,&Host::sample_window) :
                                     app->request(host,verb,raw,paused);
                if (!result.error.empty()) return reject(result.error.c_str());
                require(!result.replaced,"Invalid query response");
                const auto head=prefix+stamp()+",\"ok\":true,\"result\":"+result.json+"}";
                if (block.empty()) {
                    require(head.size()<=config.limits.frame_bytes,"Invalid query response");
                    socket.text(head);
                } else {
                    const auto offset=(head.size()+23u)&~std::size_t{7};
                    require(offset+block.size()<=config.limits.frame_bytes,"Query block too large");
                    const std::uint32_t fields[]={static_cast<std::uint32_t>(head.size()),static_cast<std::uint32_t>(offset)};
                    std::string message("TOG_QRY1",8);
                    message.reserve(offset+block.size());
                    message.append(reinterpret_cast<const char*>(fields),sizeof(fields));
                    message+=head;
                    message.resize(offset,0);
                    message+=block;
                    socket.binary(message);
                }
            } catch (const std::exception&) { return reject("query_rejected"); }
            return;
        }
        if (request.rfind("query-",0)==0) return reject("request_conflict");
        const auto hash = fingerprint(raw);
        const bool control=input.object.count("control_sequence");
        if (control) {
            try {
                const auto seq=integer(input.at("control_sequence"));
                require(app && seq>0 && request=="control-"+std::to_string(seq) &&
                        integer(input.at("metadata_revision"))==topology &&
                        app->permits("control.stream",{},{},{}),"Unknown control stream");
                if (seq==control_sequence && hash==last_control.hash) return socket.text(last_control.reply);
                if (seq<=control_sequence) return reject("stale_control");
                if (name!="runtime_timing") {
                    require(name=="mod.command" && app->permits("control.setpoint",
                        identifier(input.at("mod_id")),identifier(input.at("verb")),handle(input).id),"Not a setpoint");
                    // A live frame can overtake a queued command. Keep one
                    // intent until that frame is acknowledged, without changing
                    // the world or taking control of the user's pause state.
                    if (pending) {
                        if (!deferred.empty()) return reject("control_pending");
                        deferred=raw;
                        return;
                    }
                }
                control_sequence=seq;
            } catch (const std::exception&) { return reject("control_rejected"); }
        } else if (request.rfind("control-",0)==0) return reject("request_conflict");
        if (auto found = receipts.find(request); found != receipts.end()) {
            if (found->second.hash != hash) return reject("request_conflict");
            return socket.text(found->second.reply);
        }
        // Never evict a receipt and then accidentally re-execute an old command.
        const bool pause_only=name=="runtime_timing" && input.object.count("paused") &&
            input.at("paused").kind=='t' && !input.object.count("until_s") && !input.object.count("time_scale");
        // Legacy clients with an exhausted journal can always stop the clock.
        const bool saturated=receipts.size()>=config.limits.receipt_count || receipt_bytes>=config.limits.receipt_bytes;
        if (!control && saturated && !pause_only) return reject("request_limit");
        const auto previous = topology;
        const auto time = host.time_s();
        bool ok = true;
        std::string extra;
        try {
            extra = apply(name, input,raw);
        } catch (const AppError& error) {
            extra=",\"error\":"+quote(error.message);
            ok=false;
        } catch (const std::exception&) {
            // Native errors can include local paths. Keep those off the wire.
            extra = ",\"error\":\"command_rejected\"";
            ok = false;
        }
        const bool changed = (ok && name != "runtime_timing") || time != host.time_s() ||
                             (unpublished && !seek_reports);
        if (changed) ++frame;
        const auto reply = prefix + stamp() + (ok ? ",\"ok\":true" : ",\"ok\":false") + extra + "}";
        if (control) last_control={hash,reply};
        else if (!saturated) {
            receipts.emplace(request, Receipt{hash, reply});
            receipt_bytes+=reply.size();
        }
        socket.text(reply);
        events();
        if (ok && name=="runtime_timing") timing();
        if (changed) publish(previous != topology);
    }

public:
    Session(local::Socket& socket, const Options& options,const Json& hello)
        : socket(socket), config(options), host(options.spec),
          packed(hello.object.count("kinematic_format") && hello.at("kinematic_format").string()==kin2),
          batch_events(hello.object.count("event_batches") && integer(hello.at("event_batches"))==1) {
        host.load(config.mods);
        if (!config.application.empty())
            app=load_application(config.application,config.spec,config.mods);
        if (auto* settings=dynamic_cast<DesktopSettings*>(app.get()))
            settings->configure_desktop(config.limits.frame_bytes,config.settings,
                [this](const Host& candidate,const DesktopSettings::Describe& describe) {
                    return fits_catalog(candidate,describe);
                });
    }

    void run() {
        frame = 1;
        publish(true);
        while (!local::stopping()) {
            const auto now = Clock::now();
            if (pending && now >= ack_by) return socket.close(1008);
            if (!pending && !paused && now >= next_tick) {
                try {
                    if (advance_clock()) {
                        paused=true;
                        until_s=0.;
                        timing();
                    }
                } catch (const std::exception&) {
                    // Retain the committed prefix and the session so the
                    // caller can revoke an invalid input and resume.
                    paused=true;
                    until_s=0.;
                    timing(true);
                }
                if (!paused && until_s>0. && seek_reports && Clock::now()<next_snapshot) {
                    // This is a progress hint, never a credited kinematic
                    // state. Check for pause between every application batch.
                    unpublished=true;
                    events();
                    socket.text("{\"type\":\"seek_progress\""+stamp()+",\"until_s\":"+num(until_s)+"}");
                    next_tick=Clock::now();
                    if (auto request=socket.receive(next_tick+1ms)) receive(*request);
                    continue;
                }
                ++frame;
                events();
                publish(false);
                // A stalled peer consumes no new simulation time or unbounded queue.
                next_tick = until_s>0. ? Clock::now() : std::max(next_tick+50ms, Clock::now());
                continue;
            }
            const auto deadline = pending ? ack_by : (paused ? now+60s : next_tick);
            if (auto request = socket.receive(deadline)) receive(*request);
        }
    }
};

void serve(local::Socket& client, const Options& config, const std::string& key) {
    client.upgrade();
    const auto deadline = Clock::now()+5s;
    while (Clock::now() < deadline) {
        const auto packet = client.receive(deadline);
        if (!packet) continue;
        const auto json = JsonParser(*packet).parse();
        const auto& auth = json.at("auth").string();
        if (!authenticated(auth, key) ||
            (json.object.count("protocol") && json.at("protocol").string() != protocol)) break;
        Session session(client,config,json);
        session.run();
        return;
    }
    client.close(1008);
}
} // namespace

#ifdef _WIN32
int wmain(int argc, wchar_t** argv) {
#else
int main(int argc, char** argv) {
#endif
    try {
        const std::uint32_t marker = 1;
        require(*reinterpret_cast<const unsigned char*>(&marker) == 1, "KIN1 requires little endian");
        const auto config = options(argc, argv);
        const auto key = local::token();
        local::Listener listener;
        std::cout << "{\"port\":" << listener.port() << ",\"path\":\"/flight\",\"protocol\":\""
                  << protocol << "\",\"frame_bytes\":" << config.limits.frame_bytes
                  << ",\"request_bytes\":" << config.limits.request_bytes
                  << ",\"key\":\"" << key << "\"}\n" << std::flush;
        while (!local::stopping()) {
            const auto fd = listener.accept();
            if (fd == local::invalid_socket) break;
            local::Socket socket(fd,config.limits);
            try { serve(socket, config, key); }
            catch (const std::invalid_argument&) { socket.close(1007); }
            catch (const std::exception&) { socket.close(1011); }
        }
        return 0;
    } catch (const std::exception& error) {
        if (local::stopping()) return 0;
        std::cerr << "orbit_server: " << error.what() << '\n';
        return 1;
    }
}
