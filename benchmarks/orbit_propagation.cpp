// OrbitEngine orbital propagation benchmark (typical orbits + large fleets).
// Pure public SDK consumer (orbit::engine, orbit::host, orbit::WorldBatch).
//
// In-tree managed WSL build (from repository root):
//   cmake --build <build> --target orbit_propagation
//
// Standalone build against an installed Release/RelWithDebInfo SDK:
//   g++ -std=c++17 -O3 -DNDEBUG -g -fno-omit-frame-pointer -Wall -Wextra -Werror
//       -I<sdk>/include -L<sdk>/lib -Wl,-rpath,<sdk>/lib
//       "engine src/benchmarks/orbit_propagation.cpp"
//       -lorbit_host -lorbit_engine -lpthread -lquadmath -o orbit_propagation
//
// Run (SHA-256 is auto-computed if omitted):
//   ./orbit_propagation --de440 <de440.trk> [--day1 <flight-day1.trk>] [--out <results.json>]
//   ./orbit_propagation --help

#include <orbit/batch.hpp>
#include <orbit/engine.hpp>
#include <orbit/host.hpp>
#if __has_include(<orbit/format/rail_interpolation.h>)
#include <orbit/format/rail_interpolation.h>
#include <orbit/format/rail_metadata.h>
#else
#include "rail_interpolation.h"
#include "rail_metadata.h"
#endif

#include <quadmath.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

using namespace orbit;
namespace fs = std::filesystem;
using Q = __float128;
using Q3 = std::array<Q, 3>;
using Q6 = std::array<Q, 6>;

constexpr double kG = 6.67430e-11;
constexpr double kPi = 3.14159265358979323846;

double now_mono_s() {
    timespec ts{};
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return double(ts.tv_sec) + double(ts.tv_nsec) * 1e-9;
}

double now_cpu_s() {
    timespec ts{};
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
    return double(ts.tv_sec) + double(ts.tv_nsec) * 1e-9;
}

std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 4);
    for (unsigned char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default: out.push_back(char(c)); break;
        }
    }
    return out;
}

std::string fmt_d(double v) {
    if (!std::isfinite(v)) return "null";
    std::ostringstream oss;
    oss << std::setprecision(17) << v;
    return oss.str();
}

std::string format_horizon_label(double sec) {
    if (std::abs(sec - 3600.0) < 1e-6) return "1h";
    if (std::abs(sec - 21600.0) < 1e-6) return "6h";
    if (std::abs(sec - 86400.0) < 1e-6) return "1d";
    if (std::abs(sec - 172800.0) < 1e-6) return "2d";
    if (std::abs(sec - 259200.0) < 1e-6) return "3d";
    if (std::abs(sec - 604800.0) < 1e-6) return "7d";
    if (std::abs(sec - 1296000.0) < 1e-6) return "15d";
    if (std::abs(sec - 2592000.0) < 1e-6) return "30d";
    const double rounded = std::round(sec);
    if (std::abs(sec - rounded) < 1e-6) return std::to_string(static_cast<long long>(rounded)) + "s";
    std::ostringstream oss;
    oss << std::setprecision(9) << sec << "s";
    return oss.str();
}

// ---------------------------------------------------------------------------
// Self-contained FIPS 180-4 SHA-256 so callers can omit --de440-sha/--day1-sha
// while still hitting OrbitEngine's VerifiedRail mmap cache.
// ---------------------------------------------------------------------------
class Sha256 {
public:
    Sha256() { reset(); }

    void reset() {
        h_ = {0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
              0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u};
        bits_ = 0;
        buf_len_ = 0;
    }

    void update(const std::uint8_t* data, std::size_t len) {
        bits_ += static_cast<std::uint64_t>(len) * 8u;
        while (len > 0) {
            const std::size_t take = std::min(len, std::size_t(64) - buf_len_);
            std::memcpy(buf_.data() + buf_len_, data, take);
            buf_len_ += take;
            data += take;
            len -= take;
            if (buf_len_ == 64) {
                transform(buf_.data());
                buf_len_ = 0;
            }
        }
    }

    std::string final_hex() {
        buf_[buf_len_++] = 0x80u;
        if (buf_len_ > 56) {
            std::memset(buf_.data() + buf_len_, 0, 64 - buf_len_);
            transform(buf_.data());
            buf_len_ = 0;
        }
        std::memset(buf_.data() + buf_len_, 0, 56 - buf_len_);
        for (int i = 0; i < 8; ++i) {
            buf_[56 + i] = static_cast<std::uint8_t>((bits_ >> (56 - 8 * i)) & 0xffu);
        }
        transform(buf_.data());
        static const char kHex[] = "0123456789abcdef";
        std::string out(64, '0');
        for (int i = 0; i < 8; ++i) {
            for (int j = 0; j < 4; ++j) {
                const std::uint8_t byte = static_cast<std::uint8_t>((h_[i] >> (24 - 8 * j)) & 0xffu);
                out[static_cast<std::size_t>(i * 8 + j * 2)] = kHex[(byte >> 4) & 0x0fu];
                out[static_cast<std::size_t>(i * 8 + j * 2 + 1)] = kHex[byte & 0x0fu];
            }
        }
        return out;
    }

private:
    static std::uint32_t rotr(std::uint32_t x, unsigned n) {
        return (x >> n) | (x << (32u - n));
    }

    void transform(const std::uint8_t block[64]) {
        static constexpr std::uint32_t kK[64] = {
            0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
            0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
            0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
            0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
            0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
            0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
            0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
            0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
        };
        std::uint32_t w[64]{};
        for (int i = 0; i < 16; ++i) {
            w[i] = (std::uint32_t(block[i * 4]) << 24) |
                   (std::uint32_t(block[i * 4 + 1]) << 16) |
                   (std::uint32_t(block[i * 4 + 2]) << 8) |
                   std::uint32_t(block[i * 4 + 3]);
        }
        for (int i = 16; i < 64; ++i) {
            const std::uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            const std::uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        std::uint32_t a = h_[0], b = h_[1], c = h_[2], d = h_[3];
        std::uint32_t e = h_[4], f = h_[5], g = h_[6], hh = h_[7];
        for (int i = 0; i < 64; ++i) {
            const std::uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            const std::uint32_t ch = (e & f) ^ ((~e) & g);
            const std::uint32_t temp1 = hh + S1 + ch + kK[i] + w[i];
            const std::uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            const std::uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            const std::uint32_t temp2 = S0 + maj;
            hh = g; g = f; f = e; e = d + temp1;
            d = c; c = b; b = a; a = temp1 + temp2;
        }
        h_[0] += a; h_[1] += b; h_[2] += c; h_[3] += d;
        h_[4] += e; h_[5] += f; h_[6] += g; h_[7] += hh;
    }

    std::array<std::uint32_t, 8> h_{};
    std::array<std::uint8_t, 64> buf_{};
    std::uint64_t bits_ = 0;
    std::size_t buf_len_ = 0;
};

std::string sha256_bytes(const void* data, std::size_t len) {
    Sha256 h;
    h.update(static_cast<const std::uint8_t*>(data), len);
    return h.final_hex();
}

std::string sha256_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot open file for SHA-256: " + path);
    Sha256 h;
    std::vector<char> buf(1 << 20);
    while (in) {
        in.read(buf.data(), static_cast<std::streamsize>(buf.size()));
        const auto got = in.gcount();
        if (got > 0) h.update(reinterpret_cast<const std::uint8_t*>(buf.data()), static_cast<std::size_t>(got));
    }
    return h.final_hex();
}

void self_test_sha256() {
    const std::string digest = sha256_bytes("abc", 3);
    if (digest != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad") {
        throw std::runtime_error("SHA-256 self-test failed: " + digest);
    }
}

// ---------------------------------------------------------------------------
// Minimal Hermite v2 Rail reader in memory for initial states and __float128
// GBS reference integration (exact same Hermite polynomials & G as OrbitEngine).
// ---------------------------------------------------------------------------
struct RailBodyInfo {
    std::string id;
    double mass_kg = 0.0;
    double radius_m = 0.0;
};

struct RailFile {
    std::string path;
    std::string sha256;
    std::size_t frames = 0;
    std::size_t frames_loaded = 0;
    std::size_t bodies = 0;
    double dt = 0.0;
    double start = 0.0;
    double end = 0.0;
    double metres = 1.0;
    std::vector<RailBodyInfo> info;
    std::vector<std::size_t> gravity_indices;
    std::vector<Q> mu_q;
    std::vector<double> data; // raw FP64 states [frame * bodies * 6 + body * 6 + comp]
    std::map<std::string, std::size_t> index;

    void load(const std::string& filepath, const std::string& sha, double max_time_needed_s = 0.0) {
        path = filepath;
        sha256 = sha;
        std::ifstream f(filepath, std::ios::binary);
        if (!f) throw std::runtime_error("Cannot open rail: " + filepath);
        char prefix[12];
        f.read(prefix, 12);
        std::uint32_t hlen = 0;
        std::memcpy(&hlen, prefix + 8, 4);
        if (!the_orbit_game_rail::matches_magic(prefix, true) || !hlen)
            throw std::runtime_error("Invalid Hermite v2 magic: " + filepath);
        std::string header(hlen, '\0');
        f.read(header.data(), hlen);
        the_orbit_game_rail::Metadata meta(header);
        frames = meta.frames;
        bodies = meta.bodies;
        dt = meta.dt;
        start = meta.start;
        end = meta.end;
        const auto& pos_unit = meta.json.at("units").at("position").string();
        metres = (pos_unit == "cm") ? 0.01 : (pos_unit == "km" ? 1000.0 : 1.0);
        const double rscale = meta.json.at("units").object.count("radius")
                                  ? ((meta.json.at("units").at("radius").string() == "cm") ? 0.01
                                     : (meta.json.at("units").at("radius").string() == "km" ? 1000.0 : 1.0))
                                  : metres;
        const auto& arr = meta.json.at("bodies").array;
        for (std::size_t i = 0; i < arr.size(); ++i) {
            const auto& row = arr[i];
            RailBodyInfo b;
            b.id = row.at("body_id").string();
            if (row.object.count("mass_kg")) b.mass_kg = row.at("mass_kg").numeric();
            if (row.object.count("radius")) b.radius_m = row.at("radius").numeric() * rscale;
            info.push_back(b);
            index.emplace(b.id, i);
            if (b.mass_kg > 0.0) {
                gravity_indices.push_back(i);
                mu_q.push_back(Q(kG) * Q(b.mass_kg));
            }
        }
        std::size_t load_frames = frames;
        if (max_time_needed_s > 0.0) {
            const std::size_t need = static_cast<std::size_t>(std::ceil((max_time_needed_s - start) / dt)) + 4;
            load_frames = std::min(frames, need);
        }
        data.resize(load_frames * bodies * 6);
        f.read(reinterpret_cast<char*>(data.data()), std::streamsize(data.size() * sizeof(double)));
        if (!f) throw std::runtime_error("Failed reading rail frames: " + filepath);
        frames_loaded = load_frames;
    }

    Row body_at_si(std::size_t body, double t) const {
        the_orbit_game_rail::Interval q;
        if (!the_orbit_game_rail::interval(t, frames, dt, true, start, end, q))
            throw std::runtime_error("Rail time out of range");
        if (q.left + 1 >= frames_loaded && q.u > 0.0)
            throw std::runtime_error("Rail frame not loaded");
        const double* a = data.data() + (q.left * bodies + body) * 6;
        const double* b = data.data() + (std::min(q.left + 1, frames_loaded - 1) * bodies + body) * 6;
        Row out{};
        if (!the_orbit_game_rail::evaluate(a, b, q, true, out.data()))
            throw std::runtime_error("Non-finite rail sample");
        for (double& x : out) x *= metres;
        return out;
    }

    struct IntervalCoeffs {
        std::vector<std::array<std::array<Q, 4>, 3>> c;
        Q h = 0;
        Q t0 = 0;
    };

    IntervalCoeffs interval_coeffs_q(std::size_t left) const {
        if (left + 1 >= frames_loaded) throw std::runtime_error("Interval out of loaded range");
        IntervalCoeffs ic;
        ic.t0 = Q(start + double(left) * dt);
        const double t1 = (left + 1 == frames - 1) ? end : (start + double(left + 1) * dt);
        ic.h = Q(t1 - (start + double(left) * dt));
        const Q s = Q(metres);
        ic.c.resize(gravity_indices.size());
        for (std::size_t k = 0; k < gravity_indices.size(); ++k) {
            const std::size_t bi = gravity_indices[k];
            const double* a = data.data() + (left * bodies + bi) * 6;
            const double* b = data.data() + ((left + 1) * bodies + bi) * 6;
            for (int j = 0; j < 3; ++j) {
                const Q p0 = Q(a[j]) * s;
                const Q p1 = Q(b[j]) * s;
                const Q v0 = Q(a[j + 3]) * s;
                const Q v1 = Q(b[j + 3]) * s;
                const Q d = p1 - p0;
                const Q hv0 = ic.h * v0;
                const Q hv1 = ic.h * v1;
                ic.c[k][j][0] = p0;
                ic.c[k][j][1] = hv0;
                ic.c[k][j][2] = Q(3) * d - Q(2) * hv0 - hv1;
                ic.c[k][j][3] = Q(-2) * d + hv0 + hv1;
            }
        }
        return ic;
    }

    Q3 accel_q(const IntervalCoeffs& ic, Q u, const Q3& pos) const {
        Q ax = 0, ay = 0, az = 0;
        const std::size_t m = gravity_indices.size();
        for (std::size_t k = 0; k < m; ++k) {
            const auto& cx = ic.c[k][0];
            const auto& cy = ic.c[k][1];
            const auto& cz = ic.c[k][2];
            const Q px = cx[0] + u * (cx[1] + u * (cx[2] + u * cx[3]));
            const Q py = cy[0] + u * (cy[1] + u * (cy[2] + u * cy[3]));
            const Q pz = cz[0] + u * (cz[1] + u * (cz[2] + u * cz[3]));
            const Q dx = px - pos[0];
            const Q dy = py - pos[1];
            const Q dz = pz - pos[2];
            const Q r2 = dx * dx + dy * dy + dz * dz;
            const Q inv = Q(1) / sqrtq(r2);
            const Q f = mu_q[k] * inv * inv * inv;
            ax += dx * f;
            ay += dy * f;
            az += dz * f;
        }
        return {ax, ay, az};
    }
};

// ---------------------------------------------------------------------------
// __float128 Gragg-Bulirsch-Stoer (modified midpoint + polynomial extrapolation)
// ---------------------------------------------------------------------------
template <typename AccFn>
bool gbs_step_q(Q6& y, Q t, Q H, AccFn&& acc, Q rtol, Q atol) {
    constexpr int kMaxK = 9;
    static const int kSeq[kMaxK] = {2, 4, 6, 8, 12, 16, 24, 32, 48};
    Q6 T[kMaxK][kMaxK];

    Q6 a0{};
    {
        const Q3 g = acc(t, {y[0], y[1], y[2]});
        a0 = {y[3], y[4], y[5], g[0], g[1], g[2]};
    }

    for (int k = 0; k < kMaxK; ++k) {
        const int n = kSeq[k];
        const Q h = H / Q(n);
        const Q h2 = Q(2) * h;

        Q6 z0 = y;
        Q6 z1{};
        for (int i = 0; i < 6; ++i) z1[i] = z0[i] + h * a0[i];

        for (int m = 1; m < n; ++m) {
            const Q tm = t + h * Q(m);
            const Q3 g = acc(tm, {z1[0], z1[1], z1[2]});
            const Q6 f1 = {z1[3], z1[4], z1[5], g[0], g[1], g[2]};
            Q6 z2{};
            for (int i = 0; i < 6; ++i) z2[i] = z0[i] + h2 * f1[i];
            z0 = z1;
            z1 = z2;
        }
        const Q3 gn = acc(t + H, {z1[0], z1[1], z1[2]});
        const Q6 fn = {z1[3], z1[4], z1[5], gn[0], gn[1], gn[2]};
        for (int i = 0; i < 6; ++i) T[k][0][i] = Q(0.5) * (z0[i] + z1[i] + h * fn[i]);

        for (int j = 1; j <= k; ++j) {
            const Q ratio = Q(kSeq[k]) / Q(kSeq[k - j]);
            const Q denom = ratio * ratio - Q(1);
            for (int i = 0; i < 6; ++i) {
                T[k][j][i] = T[k][j - 1][i] + (T[k][j - 1][i] - T[k - 1][j - 1][i]) / denom;
            }
        }
        if (k >= 2) {
            Q err = 0;
            for (int i = 0; i < 6; ++i) {
                const Q scale = atol + rtol * fabsq(T[k][k][i]);
                const Q e = fabsq(T[k][k][i] - T[k][k - 1][i]) / scale;
                if (e > err) err = e;
            }
            if (err <= Q(1)) {
                y = T[k][k];
                return true;
            }
        }
    }
    return false;
}

template <typename AccFn>
void gbs_integrate_interval_q(Q6& y, Q t0, Q t1, AccFn&& acc, Q rtol, Q atol) {
    Q t = t0;
    Q h = t1 - t0;
    int guard = 0;
    while (t < t1) {
        if (t + h > t1) h = t1 - t;
        Q6 trial = y;
        if (gbs_step_q(trial, t, h, acc, rtol, atol)) {
            y = trial;
            t += h;
            h *= Q(1.5);
        } else {
            h *= Q(0.5);
            if (++guard > 200000 || h <= (t1 - t0) * Q(1e-18))
                throw std::runtime_error("GBS step underflow");
        }
    }
}

void self_test_gbs_q() {
    const Q mu = Q(3.986004418e14L);
    const Q r0 = Q(7000000.0);
    const Q v0 = sqrtq(mu / r0);
    const Q omega = v0 / r0;
    const Q T = Q(86400.0);
    Q6 y = {r0, 0, 0, 0, v0, 0};
    auto acc = [&](Q, const Q3& p) -> Q3 {
        const Q r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
        const Q inv = Q(1) / sqrtq(r2);
        const Q f = -mu * inv * inv * inv;
        return {p[0] * f, p[1] * f, p[2] * f};
    };
    const int segs = 120;
    for (int i = 0; i < segs; ++i) {
        gbs_integrate_interval_q(y, T * Q(i) / Q(segs), T * Q(i + 1) / Q(segs), acc, Q(1e-20), Q(1e-22));
    }
    const Q theta = omega * T;
    const Q ex = r0 * cosq(theta), ey = r0 * sinq(theta);
    const double pos_err = double(sqrtq((y[0] - ex) * (y[0] - ex) + (y[1] - ey) * (y[1] - ey)));
    if (!(pos_err < 1e-9)) {
        throw std::runtime_error("GBS __float128 self-test failed: err=" + std::to_string(pos_err));
    }
    std::cout << "[check] GBS __float128 2-body 1d pos_err = " << std::scientific << pos_err << " m\n";
}

// ---------------------------------------------------------------------------
// Earth-Moon frame utilities & 10 typical orbits in SSB frame at t = 0
// ---------------------------------------------------------------------------
struct Vec3Util {
    static Vec3 sub(const Vec3& a, const Vec3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
    static Vec3 mul(const Vec3& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
    static double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
    static double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
    static Vec3 cross(const Vec3& a, const Vec3& b) {
        return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    }
};

double solve_l1_x(double mu) {
    double lo = 0.5, hi = 1.0 - mu - 1e-4;
    for (int i = 0; i < 80; ++i) {
        const double x = 0.5 * (lo + hi);
        const double x1 = x + mu, x2 = x - (1.0 - mu);
        const double f = x - (1.0 - mu) / (x1 * x1) + mu / (x2 * x2);
        if (f > 0.0) hi = x; else lo = x;
    }
    return 0.5 * (lo + hi);
}

struct OrbitCase {
    std::string key;
    std::string label;
    Vec3 pos;
    Vec3 vel;
};

struct EarthMoonFrame {
    Vec3 rE, vE, rM, vM, rB, vB;
    Vec3 xhat, yhat, zhat;
    double L, Ldot, omega, muE, muM, muStar, rE_surf, rM_surf;

    Row synodic_to_ssb(const std::array<double, 6>& s) const {
        const double xi = s[0], eta = s[1], zeta = s[2];
        const double xid = s[3], etad = s[4], zetad = s[5];
        Row out{};
        for (int j = 0; j < 3; ++j) {
            const double rho = xi * xhat[j] + eta * yhat[j] + zeta * zhat[j];
            const double vr = (xid - eta) * xhat[j] + (etad + xi) * yhat[j] + zetad * zhat[j];
            out[j] = rB[j] + L * rho;
            out[3 + j] = vB[j] + Ldot * rho + L * omega * vr;
        }
        return out;
    }

    Row kepler_body(const Vec3& r0, const Vec3& v0, double mu,
                    double a, double e, double inc_rad, double raan_rad, double argp_rad, double nu_rad,
                    bool use_em_plane) const {
        const Vec3 ex = use_em_plane ? xhat : Vec3{1, 0, 0};
        const Vec3 ey = use_em_plane ? yhat : Vec3{0, 1, 0};
        const Vec3 ez = use_em_plane ? zhat : Vec3{0, 0, 1};
        const double p = a * (1.0 - e * e);
        const double r = p / (1.0 + e * std::cos(nu_rad));
        const double xp = r * std::cos(nu_rad), yp = r * std::sin(nu_rad);
        const double fac = std::sqrt(mu / p);
        const double vxp = -fac * std::sin(nu_rad), vyp = fac * (e + std::cos(nu_rad));
        const double cO = std::cos(raan_rad), sO = std::sin(raan_rad);
        const double cw = std::cos(argp_rad), sw = std::sin(argp_rad);
        const double ci = std::cos(inc_rad), si = std::sin(inc_rad);
        const double P1 = cO * cw - sO * sw * ci, P2 = sO * cw + cO * sw * ci, P3 = sw * si;
        const double Q1 = -cO * sw - sO * cw * ci, Q2 = -sO * sw + cO * cw * ci, Q3 = cw * si;
        Row out{};
        for (int j = 0; j < 3; ++j) {
            const double rx = (P1 * xp + Q1 * yp) * ex[j] + (P2 * xp + Q2 * yp) * ey[j] + (P3 * xp + Q3 * yp) * ez[j];
            const double vx = (P1 * vxp + Q1 * vyp) * ex[j] + (P2 * vxp + Q2 * vyp) * ey[j] + (P3 * vxp + Q3 * vyp) * ez[j];
            out[j] = r0[j] + rx;
            out[3 + j] = v0[j] + vx;
        }
        return out;
    }
};

EarthMoonFrame build_em_frame(const RailFile& rail) {
    EarthMoonFrame f;
    const auto iE = rail.index.at("earth");
    const auto iM = rail.index.at("moon");
    const Row e = rail.body_at_si(iE, 0.0);
    const Row m = rail.body_at_si(iM, 0.0);
    f.rE = {e[0], e[1], e[2]}; f.vE = {e[3], e[4], e[5]};
    f.rM = {m[0], m[1], m[2]}; f.vM = {m[3], m[4], m[5]};
    f.muE = kG * rail.info[iE].mass_kg;
    f.muM = kG * rail.info[iM].mass_kg;
    f.muStar = f.muM / (f.muE + f.muM);
    f.rE_surf = rail.info[iE].radius_m > 0 ? rail.info[iE].radius_m : 6378137.0;
    f.rM_surf = rail.info[iM].radius_m > 0 ? rail.info[iM].radius_m : 1737400.0;
    for (int j = 0; j < 3; ++j) {
        f.rB[j] = (1.0 - f.muStar) * f.rE[j] + f.muStar * f.rM[j];
        f.vB[j] = (1.0 - f.muStar) * f.vE[j] + f.muStar * f.vM[j];
    }
    const Vec3 R = Vec3Util::sub(f.rM, f.rE);
    const Vec3 V = Vec3Util::sub(f.vM, f.vE);
    f.L = Vec3Util::norm(R);
    f.Ldot = Vec3Util::dot(R, V) / f.L;
    const Vec3 h = Vec3Util::cross(R, V);
    const double hn = Vec3Util::norm(h);
    f.xhat = Vec3Util::mul(R, 1.0 / f.L);
    f.zhat = Vec3Util::mul(h, 1.0 / hn);
    f.yhat = Vec3Util::cross(f.zhat, f.xhat);
    f.omega = hn / (f.L * f.L);
    return f;
}

double check_min_surface_clearance(const RailFile& rail, const WorldSpec& base_spec,
                                   const OrbitCase& oc, double horizon_s) {
    WorldSpec spec = base_spec;
    spec.window_s = std::max(30.0, horizon_s);
    const auto iE = rail.index.at("earth");
    const auto iM = rail.index.at("moon");
    const Row e0 = rail.body_at_si(iE, 0.0);
    spec.origin = Origin{0.0, {e0[0], e0[1], e0[2]}, {e0[3], e0[4], e0[5]}};
    BodySpec b;
    b.id = "sat";
    b.position_m = Vec3Util::sub(oc.pos, spec.origin->position_ssb_m);
    b.velocity_m_s = Vec3Util::sub(oc.vel, spec.origin->velocity_ssb_m_s);
    b.inertial_mass_kg = 1000.0;
    b.gravity_mass_kg = 0.0;
    World w(spec, {b});
    double min_alt = std::numeric_limits<double>::infinity();
    const double chunk_s = 3600.0;
    const int samples_per_chunk = 30;
    double t = 0.0;
    while (t < horizon_s) {
        const double next = std::min(horizon_s, t + chunk_s);
        const auto prog = w.advance_to(next);
        if (prog.time_s != next) throw std::runtime_error("Clearance check incomplete for " + oc.key);
        std::vector<double> ts;
        ts.reserve(samples_per_chunk + 1);
        for (int i = 0; i <= samples_per_chunk; ++i)
            ts.push_back(t + (next - t) * double(i) / samples_per_chunk);
        const auto samples = w.sample(ts);
        const auto sslot = samples[0].size() - 1;
        for (std::size_t i = 0; i < samples.size(); ++i) {
            const Row& rs = samples[i][sslot];
            const Row& re = samples[i][iE];
            const Row& rm = samples[i][iM];
            const double dE = Vec3Util::norm(Vec3Util::sub({rs[0], rs[1], rs[2]}, {re[0], re[1], re[2]})) - rail.info[iE].radius_m;
            const double dM = Vec3Util::norm(Vec3Util::sub({rs[0], rs[1], rs[2]}, {rm[0], rm[1], rm[2]})) - rail.info[iM].radius_m;
            min_alt = std::min(min_alt, std::min(dE, dM));
        }
        t = next;
    }
    return min_alt;
}

std::vector<OrbitCase> build_typical_orbits(const RailFile& rail, const WorldSpec& de440_spec,
                                            double clearance_horizon_s) {
    const auto em = build_em_frame(rail);
    const double mu = em.muStar;
    const double xL1 = solve_l1_x(mu);
    std::cout << "[init] Earth-Moon L=" << em.L / 1000.0 << " km, mu*=" << std::setprecision(10)
              << mu << ", xL1=" << xL1 << "\n";

    std::vector<OrbitCase> cases;
    auto push_row = [&](const std::string& key, const std::string& label, const Row& r) {
        cases.push_back({key, label, {r[0], r[1], r[2]}, {r[3], r[4], r[5]}});
    };

    // 1. LEO: alt 400 km, e=0.001, i=51.6 deg
    {
        const double a = (em.rE_surf + 400e3) / (1.0 - 0.001);
        push_row("LEO", "LEO", em.kepler_body(em.rE, em.vE, em.muE, a, 0.001, 51.6 * kPi / 180.0, 0.3, 0.1, 0.0, true));
    }
    // 2. GEO: r=42164 km, e=0.0005, i=0.1 deg
    {
        push_row("GEO", "GEO", em.kepler_body(em.rE, em.vE, em.muE, 42164e3, 0.0005, 0.1 * kPi / 180.0, 0.0, 0.0, 0.5, true));
    }
    // 3. LLO: lunar alt 100 km, e=0.01, polar i=90 deg
    {
        const double a = (em.rM_surf + 100e3) / (1.0 - 0.01);
        push_row("LLO", "LLO", em.kepler_body(em.rM, em.vM, em.muM, a, 0.01, 90.0 * kPi / 180.0, 0.2, 0.0, 0.0, true));
    }
    // 4. GTO: hp=250 km, ha=35786 km, i=28.5 deg
    {
        const double rp = em.rE_surf + 250e3;
        const double ra = em.rE_surf + 35786e3;
        const double a = 0.5 * (rp + ra);
        const double e = (ra - rp) / (ra + rp);
        push_row("GTO", "GTO", em.kepler_body(em.rE, em.vE, em.muE, a, e, 28.5 * kPi / 180.0, 0.4, 0.2, 0.0, true));
    }
    // 5. Earth Escape: rp=300 km, v_inf=2.5 km/s
    {
        const double rp = em.rE_surf + 300e3;
        const double vinf = 2500.0;
        const double vp = std::sqrt(vinf * vinf + 2.0 * em.muE / rp);
        Row r{};
        for (int j = 0; j < 3; ++j) {
            r[j] = em.rE[j] + rp * em.xhat[j];
            r[3 + j] = em.vE[j] - vp * em.yhat[j];
        }
        push_row("Escape", "地球逃逸", r);
    }
    // 6-9. Verified Earth-Moon CR3BP periodic initial conditions (mu* = 0.012150929564,
    // half-period residuals 1e-14..1e-16), with small dvy guard for clearance safety.
    auto add_cr3bp_safe = [&](const std::string& key, const std::string& label,
                              const std::array<double, 6>& syn) {
        const std::vector<double> offsets = {0.0, -2e-4, 2e-4, -1e-3, 1e-3, -3e-3, 3e-3};
        double best_alt = -1e30;
        OrbitCase best{key, label, {}, {}};
        for (double dvy : offsets) {
            auto s = syn;
            s[4] += dvy;
            const Row r = em.synodic_to_ssb(s);
            OrbitCase cand{key, label, {r[0], r[1], r[2]}, {r[3], r[4], r[5]}};
            try {
                const double alt = check_min_surface_clearance(rail, de440_spec, cand, clearance_horizon_s);
                if (alt > 200e3) {
                    std::cout << "[init] " << std::setw(12) << key << " dvy=" << std::scientific
                              << std::setprecision(2) << dvy << " min_alt=" << std::fixed
                              << std::setprecision(1) << alt / 1000.0 << " km\n";
                    cases.push_back(cand);
                    return;
                }
                if (alt > best_alt) { best_alt = alt; best = cand; }
            } catch (...) {}
        }
        if (best_alt > 0.0) {
            cases.push_back(best);
            return;
        }
        throw std::runtime_error("Failed finding safe initial state for " + key);
    };
    add_cr3bp_safe("L1_Halo", "L1 Halo",
                   {0.82338341600, 0.0, 0.02210000000, 0.0, 0.13406628498, 0.0});
    add_cr3bp_safe("L1_Lyapunov", "L1 Lyapunov",
                   {0.82400000000, 0.0, 0.0, 0.0, 0.12000012550401432, 0.0});
    add_cr3bp_safe("L1_Axial", "L1 Axial",
                   {0.7921472480963964, 0.0, 0.0, 0.0, 0.40147149178118535, 0.18000000000});
    add_cr3bp_safe("DRO", "DRO",
                   {1.0 - mu - 0.18, 0.0, 0.0, 0.0, 0.5168973066165174, 0.0});
    // 10. Lunar Flyby: Earth perigee 300 km, apogee 405,000 km, scan arg of perigee for perilune near 5,000 km
    {
        const double rp = em.rE_surf + 300e3;
        const double ra = 405000e3;
        const double a = 0.5 * (rp + ra);
        const double e = (ra - rp) / (ra + rp);
        const auto iE = rail.index.at("earth");
        const auto iM = rail.index.at("moon");
        const int scan_days = std::max(1, int(std::ceil(std::min(12.0 * 86400.0, clearance_horizon_s) / 86400.0)));
        OrbitCase best{"Lunar_Flyby", "月球借力", {}, {}};
        double best_score = 1e30;
        double best_perilune = 0.0;
        for (int k = 0; k < 180; ++k) {
            const double argp = k * 2.0 * kPi / 180.0;
            const Row cand_row = em.kepler_body(em.rE, em.vE, em.muE, a, e, 2.0 * kPi / 180.0, 0.0, argp, 0.0, true);
            WorldSpec spec = de440_spec;
            spec.window_s = double(scan_days) * 86400.0;
            spec.origin = Origin{0.0, em.rE, em.vE};
            BodySpec b;
            b.id = "sat";
            b.position_m = Vec3Util::sub({cand_row[0], cand_row[1], cand_row[2]}, em.rE);
            b.velocity_m_s = Vec3Util::sub({cand_row[3], cand_row[4], cand_row[5]}, em.vE);
            b.inertial_mass_kg = 1000.0;
            World w(spec, {b});
            double min_m = 1e30, min_e = 1e30;
            for (int day = 0; day < scan_days; ++day) {
                const double t0 = double(day) * 86400.0;
                const double t1 = std::min(clearance_horizon_s, t0 + 86400.0);
                if (t1 <= t0) break;
                w.advance_to(t1);
                std::vector<double> ts;
                for (int i = 0; i <= 40; ++i) ts.push_back(t0 + (t1 - t0) * i / 40.0);
                const auto samp = w.sample(ts);
                const auto sslot = samp[0].size() - 1;
                for (std::size_t i = 0; i < samp.size(); ++i) {
                    const auto& rs = samp[i][sslot];
                    const auto& rm = samp[i][iM];
                    const auto& re = samp[i][iE];
                    min_m = std::min(min_m, Vec3Util::norm(Vec3Util::sub({rs[0], rs[1], rs[2]}, {rm[0], rm[1], rm[2]})));
                    min_e = std::min(min_e, Vec3Util::norm(Vec3Util::sub({rs[0], rs[1], rs[2]}, {re[0], re[1], re[2]})));
                }
            }
            if (min_m > em.rM_surf + 200e3 && min_e > em.rE_surf + 100e3) {
                const double score = std::abs(min_m - 5000e3);
                if (score < best_score) {
                    best_score = score;
                    best_perilune = min_m;
                    best.pos = {cand_row[0], cand_row[1], cand_row[2]};
                    best.vel = {cand_row[3], cand_row[4], cand_row[5]};
                }
            }
        }
        std::cout << "[init] Lunar Flyby min_moon_dist = " << best_perilune / 1000.0 << " km\n";
        if (best_score > 5e8) throw std::runtime_error("Failed finding safe Lunar Flyby");
        cases.push_back(best);
    }

    for (const auto& oc : cases) {
        const double min_alt = check_min_surface_clearance(rail, de440_spec, oc, clearance_horizon_s);
        std::cout << "[check] " << std::setw(14) << oc.key << " min_surface_alt = "
                  << std::fixed << std::setprecision(1) << min_alt / 1000.0 << " km\n";
        if (min_alt <= 0.0)
            throw std::runtime_error("Orbit hits surface within horizon: " + oc.key);
    }
    return cases;
}

// ---------------------------------------------------------------------------
// Fleet generators matching stress-cislunar.json 8-shell distribution
// ---------------------------------------------------------------------------
std::vector<BodySpec> build_fleet(const RailFile& rail, const std::string& kind,
                                  std::size_t count, std::uint32_t seed,
                                  std::vector<double>* out_periods = nullptr,
                                  const Origin* origin = nullptr) {
    const auto iE = rail.index.at("earth");
    const auto iM = rail.index.at("moon");
    const Row e0 = rail.body_at_si(iE, 0.0);
    const Row m0 = rail.body_at_si(iM, 0.0);
    const double rE_rad = rail.info[iE].radius_m > 0 ? rail.info[iE].radius_m : 6378137.0;
    const double rM_rad = rail.info[iM].radius_m > 0 ? rail.info[iM].radius_m : 1737400.0;
    const double muE = kG * rail.info[iE].mass_kg;
    const double muM = kG * rail.info[iM].mass_kg;

    std::mt19937 rng(seed);
    auto uni = [&](double lo, double hi) {
        return lo + (hi - lo) * (double(rng()) / 4294967296.0);
    };

    struct Shell { bool moon; double lo_km, hi_km, weight; };
    std::vector<Shell> shells;
    double inc_lo = 0.0, inc_hi = 125.0;
    if (kind == "cislunar") {
        // Exact ratios from engine src/mods/orbit_game/levels/stress-cislunar.json (5000 total)
        shells.reserve(8);
        shells.push_back({false, 320, 2000, 1200.0 / 5000.0});
        shells.push_back({false, 2100, 32000, 850.0 / 5000.0});
        shells.push_back({false, 33000, 39000, 500.0 / 5000.0});
        shells.push_back({false, 40000, 110000, 600.0 / 5000.0});
        shells.push_back({false, 111000, 300000, 650.0 / 5000.0});
        shells.push_back({true, 100, 1200, 500.0 / 5000.0});
        shells.push_back({true, 1300, 7500, 400.0 / 5000.0});
        shells.push_back({true, 8000, 38000, 300.0 / 5000.0});
    } else if (kind == "leo") {
        shells.push_back({false, 400, 1200, 1.0});
        inc_hi = 98.0;
    } else if (kind == "geo") {
        shells.push_back({false, 35780, 35790, 1.0});
        inc_hi = 5.0;
    } else {
        throw std::invalid_argument("Unknown fleet kind: " + kind);
    }

    std::vector<std::size_t> counts(shells.size(), 0);
    std::size_t assigned = 0;
    for (std::size_t i = 0; i < shells.size(); ++i) {
        counts[i] = std::size_t(std::floor(count * shells[i].weight));
        assigned += counts[i];
    }
    for (std::size_t i = 0; assigned < count; ++i, ++assigned)
        counts[i % shells.size()] += 1;

    std::vector<BodySpec> bodies;
    bodies.reserve(count);
    if (out_periods) out_periods->clear();
    std::size_t id = 1;
    for (std::size_t si = 0; si < shells.size(); ++si) {
        const auto& sh = shells[si];
        const Row& c = sh.moon ? m0 : e0;
        const double crad = sh.moon ? rM_rad : rE_rad;
        const double mu = sh.moon ? muM : muE;
        const std::size_t n = counts[si];
        for (std::size_t k = 0; k < n; ++k, ++id) {
            const double alt_km = uni(sh.lo_km, sh.hi_km);
            const double rad = crad + alt_km * 1000.0;
            const double speed = std::sqrt(mu / rad);
            const double inc = uni(inc_lo, inc_hi) * kPi / 180.0;
            const double node = uni(0.0, 2.0 * kPi);
            const double phase = uni(0.0, 2.0 * kPi);
            const Vec3 u{std::cos(node), std::sin(node), 0.0};
            const Vec3 v{-std::sin(node) * std::cos(inc), std::cos(node) * std::cos(inc), std::sin(inc)};
            BodySpec b;
            b.id = "SC-" + std::to_string(id);
            b.inertial_mass_kg = 1000.0;
            b.gravity_mass_kg = 0.0;
            for (int j = 0; j < 3; ++j) {
                const double rdir = u[j] * std::cos(phase) + v[j] * std::sin(phase);
                const double vdir = v[j] * std::cos(phase) - u[j] * std::sin(phase);
                b.position_m[j] = rad * rdir + c[j] - (origin ? origin->position_ssb_m[j] : 0.0);
                b.velocity_m_s[j] = speed * vdir + c[3 + j] - (origin ? origin->velocity_ssb_m_s[j] : 0.0);
            }
            bodies.push_back(std::move(b));
            if (out_periods) out_periods->push_back(2.0 * kPi * rad / speed);
        }
    }
    return bodies;
}

// ---------------------------------------------------------------------------
// Timing helpers
// ---------------------------------------------------------------------------
struct Stats {
    std::vector<double> wall_ms;
    std::vector<double> cpu_ms;
    double mean_wall_ms = 0, median_wall_ms = 0, p95_wall_ms = 0, min_wall_ms = 0, max_wall_ms = 0;
    double mean_cpu_ms = 0, median_cpu_ms = 0;

    void finalize() {
        auto sw = wall_ms;
        auto sc = cpu_ms;
        std::sort(sw.begin(), sw.end());
        std::sort(sc.begin(), sc.end());
        mean_wall_ms = std::accumulate(sw.begin(), sw.end(), 0.0) / sw.size();
        mean_cpu_ms = std::accumulate(sc.begin(), sc.end(), 0.0) / sc.size();
        median_wall_ms = sw[sw.size() / 2];
        median_cpu_ms = sc[sc.size() / 2];
        p95_wall_ms = sw[std::min(sw.size() - 1, std::size_t(std::ceil(0.95 * sw.size())) - 1)];
        min_wall_ms = sw.front();
        max_wall_ms = sw.back();
    }
};

template <typename SetupFn, typename RunFn>
Stats bench_adaptive(SetupFn&& setup, RunFn&& run, int warmup = 2, int min_rounds = 11,
                     double min_total_ms = 25.0, int max_rounds = 200) {
    for (int i = 0; i < warmup; ++i) {
        auto ctx = setup();
        run(ctx);
    }
    Stats st;
    double total_ms = 0.0;
    for (int r = 0; r < max_rounds; ++r) {
        auto ctx = setup();
        const double w0 = now_mono_s();
        const double c0 = now_cpu_s();
        run(ctx);
        const double dw = (now_mono_s() - w0) * 1000.0;
        const double dc = (now_cpu_s() - c0) * 1000.0;
        st.wall_ms.push_back(dw);
        st.cpu_ms.push_back(dc);
        total_ms += dw;
        if (r + 1 >= min_rounds && total_ms >= min_total_ms) break;
    }
    st.finalize();
    return st;
}

void write_stats_json(std::ostream& os, const Stats& s) {
    os << "{\"mean_wall_ms\":" << fmt_d(s.mean_wall_ms)
       << ",\"median_wall_ms\":" << fmt_d(s.median_wall_ms)
       << ",\"p95_wall_ms\":" << fmt_d(s.p95_wall_ms)
       << ",\"min_wall_ms\":" << fmt_d(s.min_wall_ms)
       << ",\"max_wall_ms\":" << fmt_d(s.max_wall_ms)
       << ",\"mean_cpu_ms\":" << fmt_d(s.mean_cpu_ms)
       << ",\"median_cpu_ms\":" << fmt_d(s.median_cpu_ms)
       << ",\"samples\":" << s.wall_ms.size() << "}";
}

void print_usage(const char* argv0) {
    std::cout << "Usage: " << argv0 << " --de440 <rail.trk> [options]\n"
              << "Options:\n"
              << "  --de440, --rail <path>        Primary Hermite v2 .trk ephemeris (required)\n"
              << "  --de440-sha, --rail-sha <hex> Optional SHA-256 (auto-computed if omitted)\n"
              << "  --day1 <path>                 Optional secondary 10-body .trk rail for ablation\n"
              << "  --day1-sha <hex>              Optional SHA-256 for --day1 (auto-computed if omitted)\n"
              << "  --out <path>                  Optional JSON output path (stdout only if omitted)\n"
              << "  --suite <all|typical|fleet|ablation>  Benchmark suite (default: all)\n"
              << "  --skip-ref                    Skip __float128 GBS reference in typical suite\n"
              << "  --fleet <all|cislunar|leo|geo>        Fleet filter in fleet suite (default: all)\n"
              << "  --arch <substring>            Filter fleet arch (world_adv, world_coast, batch_adv_srt, batch_coast_srt)\n"
              << "  --only-ships <N>              Run only ship count N in fleet suite\n"
              << "  --only-horizon <seconds>      Run only this propagation horizon in typical/fleet\n"
              << "  --warmup <W>                  Override warmup iterations\n"
              << "  --rounds <R>                  Override timed iterations (deterministic count)\n"
              << "  -h, --help                    Show this help message\n";
}

} // namespace

int main(int argc, char** argv) {
    try {
        std::string de440_path, de440_sha, day1_path, day1_sha, out_path;
        std::string suite = "all";
        std::string fleet_filter = "all";
        std::string arch_filter;
        bool skip_ref = false;
        std::size_t only_ships = 0;
        double only_horizon = 0.0;
        int warmup_override = -1;
        int rounds_override = -1;

        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            if (a == "-h" || a == "--help") {
                print_usage(argv[0]);
                return 0;
            } else if ((a == "--de440" || a == "--rail") && i + 1 < argc) {
                de440_path = argv[++i];
            } else if ((a == "--de440-sha" || a == "--rail-sha") && i + 1 < argc) {
                de440_sha = argv[++i];
            } else if (a == "--day1" && i + 1 < argc) {
                day1_path = argv[++i];
            } else if (a == "--day1-sha" && i + 1 < argc) {
                day1_sha = argv[++i];
            } else if (a == "--out" && i + 1 < argc) {
                out_path = argv[++i];
            } else if (a == "--suite" && i + 1 < argc) {
                suite = argv[++i];
            } else if (a == "--skip-ref") {
                skip_ref = true;
            } else if (a == "--fleet" && i + 1 < argc) {
                fleet_filter = argv[++i];
            } else if (a == "--arch" && i + 1 < argc) {
                arch_filter = argv[++i];
            } else if (a == "--only-ships" && i + 1 < argc) {
                const long long v = std::stoll(argv[++i]);
                if (v <= 0) throw std::invalid_argument("--only-ships must be positive");
                only_ships = static_cast<std::size_t>(v);
            } else if (a == "--only-horizon" && i + 1 < argc) {
                only_horizon = std::stod(argv[++i]);
                if (!(only_horizon > 0.0) || !std::isfinite(only_horizon))
                    throw std::invalid_argument("--only-horizon must be finite and positive");
            } else if (a == "--warmup" && i + 1 < argc) {
                warmup_override = std::stoi(argv[++i]);
                if (warmup_override < 0) throw std::invalid_argument("--warmup must be >= 0");
            } else if (a == "--rounds" && i + 1 < argc) {
                rounds_override = std::stoi(argv[++i]);
                if (rounds_override <= 0) throw std::invalid_argument("--rounds must be positive");
            } else {
                throw std::invalid_argument("Unknown or incomplete arg: " + a);
            }
        }

        if (de440_path.empty()) throw std::invalid_argument("Missing required --de440 / --rail <path>");
        if (suite != "all" && suite != "typical" && suite != "fleet" && suite != "ablation")
            throw std::invalid_argument("Invalid --suite: " + suite);
        if (fleet_filter != "all" && fleet_filter != "cislunar" && fleet_filter != "leo" && fleet_filter != "geo")
            throw std::invalid_argument("Invalid --fleet: " + fleet_filter);

        const bool run_typical = (suite == "all" || suite == "typical");
        const bool run_fleet = (suite == "all" || suite == "fleet");
        const bool run_ablation = (suite == "all" || suite == "ablation");

        self_test_sha256();
        if (de440_sha.empty()) {
            std::cout << "[hash] Computing SHA-256 for " << de440_path << " ...\n";
            de440_sha = sha256_file(de440_path);
            std::cout << "[hash] primary sha256 = " << de440_sha << "\n";
        }
        if (!day1_path.empty() && day1_sha.empty()) {
            std::cout << "[hash] Computing SHA-256 for " << day1_path << " ...\n";
            day1_sha = sha256_file(day1_path);
            std::cout << "[hash] day1 sha256 = " << day1_sha << "\n";
        }
        if (run_typical && !skip_ref) self_test_gbs_q();

        const std::vector<double> default_horizons = {
            3600.0, 21600.0, 86400.0, 172800.0, 259200.0, 604800.0, 1296000.0, 2592000.0
        };
        const std::vector<double> active_horizons =
            (only_horizon > 0.0) ? std::vector<double>{only_horizon} : default_horizons;
        std::vector<std::string> active_hlabels;
        active_hlabels.reserve(active_horizons.size());
        for (double h : active_horizons) active_hlabels.push_back(format_horizon_label(h));

        double max_needed_s = 3600.0;
        if (run_typical || run_fleet) {
            max_needed_s = std::max(max_needed_s, active_horizons.back());
        }
        if (run_typical && only_horizon <= 0.0) {
            max_needed_s = std::max(max_needed_s, 31.0 * 86400.0);
        }

        std::cout << "[load] Loading primary rail (up to " << std::fixed << std::setprecision(1)
                  << max_needed_s << " s) ...\n";
        RailFile de440;
        de440.load(de440_path, de440_sha, max_needed_s);
        std::cout << "[load] primary: bodies=" << de440.bodies << " grav_sources=" << de440.gravity_indices.size()
                  << " dt=" << de440.dt << "s frames=" << de440.frames << " loaded=" << de440.frames_loaded
                  << " scale=" << de440.metres << "m\n";

        RailFile day1;
        const bool have_day1 = run_ablation && !day1_path.empty();
        if (have_day1) {
            day1.load(day1_path, day1_sha, 86400.0);
            std::cout << "[load] day1: bodies=" << day1.bodies << " grav_sources=" << day1.gravity_indices.size()
                      << " dt=" << day1.dt << "s frames=" << day1.frames << " scale=" << day1.metres << "m\n";
        }

        WorldSpec de440_spec;
        de440_spec.mode = Mode::Rail;
        de440_spec.rail_path = de440_path;
        de440_spec.rail_sha256 = de440_sha;
        de440_spec.contacts = false;
        de440_spec.gravity_threads = 1;

        WorldSpec day1_spec;
        day1_spec.mode = Mode::Rail;
        day1_spec.rail_path = day1_path;
        day1_spec.rail_sha256 = day1_sha;
        day1_spec.contacts = false;
        day1_spec.gravity_threads = 1;

        // rail.cpp holds a single weak_ptr<VerifiedRail> ("last"). Keep the primary
        // rail pinned last so Matrix 1/2/3 reuse its verified mmap without re-hashing
        // 353 MB per shard.
        std::unique_ptr<World> keep_day1_alive;
        if (have_day1) {
            keep_day1_alive = std::make_unique<World>(day1_spec);
            (void)keep_day1_alive->time_s();
        }
        World keep_de440_alive(de440_spec);
        (void)keep_de440_alive.time_s();

        const auto em = build_em_frame(de440);
        const Origin earth_origin{0.0, em.rE, em.vE};

        std::ostringstream json_buf;
        std::ostream* jsp = nullptr;
        std::ofstream json_file;
        if (!out_path.empty()) {
            const fs::path op(out_path);
            if (op.has_parent_path()) fs::create_directories(op.parent_path());
            json_file.open(op);
            if (!json_file) throw std::runtime_error("Cannot open output json: " + out_path);
            jsp = &json_file;
        } else {
            jsp = &json_buf;
        }
        std::ostream& js = *jsp;

        js << "{\n";
        js << "\"meta\":{\"de440_bodies\":" << de440.bodies
           << ",\"de440_grav_sources\":" << de440.gravity_indices.size()
           << ",\"de440_dt_s\":" << fmt_d(de440.dt)
           << ",\"de440_sha256\":\"" << json_escape(de440_sha) << "\""
           << ",\"day1_bodies\":" << (have_day1 ? day1.bodies : 0)
           << ",\"day1_grav_sources\":" << (have_day1 ? day1.gravity_indices.size() : 0)
           << ",\"day1_dt_s\":" << fmt_d(have_day1 ? day1.dt : 0.0)
           << ",\"day1_sha256\":\"" << json_escape(have_day1 ? day1_sha : "") << "\""
           << ",\"hw_threads\":" << std::thread::hardware_concurrency() << "},\n";

        js << "\"horizons_s\":[";
        for (std::size_t i = 0; i < active_horizons.size(); ++i) js << (i ? "," : "") << fmt_d(active_horizons[i]);
        js << "],\n\"horizon_labels\":[";
        for (std::size_t i = 0; i < active_hlabels.size(); ++i) js << (i ? "," : "") << "\"" << active_hlabels[i] << "\"";
        js << "],\n\"typical_orbits\":[\n";

        auto pick_warmup = [&](int def) { return warmup_override >= 0 ? warmup_override : def; };
        auto pick_rounds = [&](int def) { return rounds_override > 0 ? rounds_override : def; };
        auto pick_min_ms = [&](double def) { return rounds_override > 0 ? 0.0 : def; };

        // ===================================================================
        // Matrix 1: 10 typical orbits x horizons (benchmark + __float128 ref)
        // ===================================================================
        if (run_typical) {
            std::cout << "\n=== Matrix 1: 10 typical orbits x " << active_horizons.size() << " horizon(s) ===\n";
            const double clearance_h = (only_horizon > 0.0) ? active_horizons.back() : 30.0 * 86400.0;
            const auto orbits = build_typical_orbits(de440, de440_spec, clearance_h);

            std::vector<std::vector<Q3>> ref_pos(orbits.size(), std::vector<Q3>(active_horizons.size()));
            if (!skip_ref) {
                std::cout << "[ref] Computing __float128 GBS reference solutions (rtol=1e-20, atol=1e-22) ...\n";
                const double ref_t0 = now_mono_s();
                std::vector<std::thread> ref_threads;
                for (std::size_t oi = 0; oi < orbits.size(); ++oi) {
                    ref_threads.emplace_back([&, oi]() {
                        Q6 y = {Q(orbits[oi].pos[0]), Q(orbits[oi].pos[1]), Q(orbits[oi].pos[2]),
                                Q(orbits[oi].vel[0]), Q(orbits[oi].vel[1]), Q(orbits[oi].vel[2])};
                        std::size_t h_idx = 0;
                        const std::size_t max_left = static_cast<std::size_t>(std::ceil((active_horizons.back() - de440.start) / de440.dt));
                        for (std::size_t left = 0; left < max_left && h_idx < active_horizons.size(); ++left) {
                            const auto ic = de440.interval_coeffs_q(left);
                            const Q t0 = ic.t0;
                            const Q t1 = ic.t0 + ic.h;
                            auto acc = [&](Q t, const Q3& p) -> Q3 {
                                const Q u = (t - t0) / ic.h;
                                return de440.accel_q(ic, u, p);
                            };
                            Q cur = t0;
                            while (h_idx < active_horizons.size() && Q(active_horizons[h_idx]) <= t1) {
                                const Q tgt = Q(active_horizons[h_idx]);
                                if (tgt > cur) {
                                    gbs_integrate_interval_q(y, cur, tgt, acc, Q(1e-20), Q(1e-22));
                                    cur = tgt;
                                }
                                ref_pos[oi][h_idx] = {y[0], y[1], y[2]};
                                ++h_idx;
                            }
                            if (cur < t1 && h_idx < active_horizons.size()) {
                                gbs_integrate_interval_q(y, cur, t1, acc, Q(1e-20), Q(1e-22));
                            }
                        }
                        if (h_idx != active_horizons.size())
                            throw std::runtime_error("Incomplete GBS reference for " + orbits[oi].key);
                    });
                }
                for (auto& th : ref_threads) th.join();
                std::cout << "[ref] Completed in " << std::fixed << std::setprecision(2) << (now_mono_s() - ref_t0) << " s\n";
            }

            const int typ_w = pick_warmup(3);
            const int typ_min_r = pick_rounds(15);
            const int typ_max_r = rounds_override > 0 ? rounds_override : 200;
            const double typ_min_ms = pick_min_ms(25.0);

            for (std::size_t oi = 0; oi < orbits.size(); ++oi) {
                const auto& oc = orbits[oi];
                js << (oi ? ",\n" : "") << "{\"key\":\"" << oc.key << "\",\"label\":\"" << json_escape(oc.label)
                   << "\",\"results\":[\n";

                WorldSpec ssb_spec = de440_spec;
                ssb_spec.window_s = std::max(30.0, active_horizons.back());
                BodySpec b_ssb;
                b_ssb.id = "sat";
                b_ssb.position_m = oc.pos;
                b_ssb.velocity_m_s = oc.vel;
                b_ssb.inertial_mass_kg = 1000.0;
                World w_ssb(ssb_spec, {b_ssb});
                Host h_ssb(ssb_spec, {b_ssb});
                const auto ckpt_w_ssb = w_ssb.checkpoint();
                const auto ckpt_h_ssb = h_ssb.checkpoint();

                WorldSpec org_spec = de440_spec;
                org_spec.window_s = std::max(30.0, active_horizons.back());
                org_spec.origin = earth_origin;
                BodySpec b_org = b_ssb;
                b_org.position_m = Vec3Util::sub(oc.pos, earth_origin.position_ssb_m);
                b_org.velocity_m_s = Vec3Util::sub(oc.vel, earth_origin.velocity_ssb_m_s);
                World w_org(org_spec, {b_org});
                Host h_org(org_spec, {b_org});
                const auto ckpt_w_org = w_org.checkpoint();
                const auto ckpt_h_org = h_org.checkpoint();

                for (std::size_t hi = 0; hi < active_horizons.size(); ++hi) {
                    const double T = active_horizons[hi];
                    double err_ssb_mm = std::numeric_limits<double>::quiet_NaN();
                    double err_org_mm = std::numeric_limits<double>::quiet_NaN();
                    if (!skip_ref) {
                        auto ws = World::fork(ckpt_w_ssb);
                        if (ws.advance_to(T).time_s != T) throw std::runtime_error("SSB incomplete");
                        const Row rs = ws.state().rows.back();
                        err_ssb_mm = 0.0;
                        for (int j = 0; j < 3; ++j)
                            err_ssb_mm = std::max(err_ssb_mm, double(fabsq(Q(rs[j]) - ref_pos[oi][hi][j])) * 1000.0);

                        auto wo = World::fork(ckpt_w_org);
                        if (wo.advance_to(T).time_s != T) throw std::runtime_error("Origin incomplete");
                        const Row ro = wo.state().rows.back();
                        err_org_mm = 0.0;
                        for (int j = 0; j < 3; ++j) {
                            const Q p_ssb = Q(ro[j]) + (Q(earth_origin.position_ssb_m[j]) + Q(earth_origin.velocity_ssb_m_s[j]) * Q(T));
                            err_org_mm = std::max(err_org_mm, double(fabsq(p_ssb - ref_pos[oi][hi][j])) * 1000.0);
                        }
                    }

                    const auto st_w_ssb = bench_adaptive(
                        [&] { return World::fork(ckpt_w_ssb); },
                        [&](World& w) { if (w.advance_to(T).time_s != T) throw std::runtime_error("incomplete"); },
                        typ_w, typ_min_r, typ_min_ms, typ_max_r);
                    const auto st_w_org = bench_adaptive(
                        [&] { return World::fork(ckpt_w_org); },
                        [&](World& w) { if (w.advance_to(T).time_s != T) throw std::runtime_error("incomplete"); },
                        typ_w, typ_min_r, typ_min_ms, typ_max_r);
                    const auto st_c_ssb = bench_adaptive(
                        [&] { return Host::fork(ckpt_h_ssb); },
                        [&](Host& h) { if (h.coast_orbit_to(T).time_s != T) throw std::runtime_error("incomplete"); },
                        typ_w, typ_min_r, typ_min_ms, typ_max_r);
                    const auto st_c_org = bench_adaptive(
                        [&] { return Host::fork(ckpt_h_org); },
                        [&](Host& h) { if (h.coast_orbit_to(T).time_s != T) throw std::runtime_error("incomplete"); },
                        typ_w, typ_min_r, typ_min_ms, typ_max_r);

                    std::cout << "  " << std::setw(12) << oc.key << " " << std::setw(5) << active_hlabels[hi];
                    if (!skip_ref) {
                        std::cout << " | err_org=" << std::scientific << std::setprecision(2) << err_org_mm << " mm"
                                  << " err_ssb=" << err_ssb_mm << " mm";
                    }
                    std::cout << " | coast_org=" << std::fixed << std::setprecision(1) << st_c_org.mean_wall_ms * 1000.0 << " us"
                              << " adv_org=" << st_w_org.mean_wall_ms * 1000.0 << " us\n" << std::flush;

                    js << (hi ? ",\n" : "") << "  {\"horizon_s\":" << fmt_d(T)
                       << ",\"label\":\"" << active_hlabels[hi] << "\""
                       << ",\"err_ssb_mm\":" << fmt_d(err_ssb_mm)
                       << ",\"err_origin_mm\":" << fmt_d(err_org_mm)
                       << ",\"adv_ssb\":"; write_stats_json(js, st_w_ssb);
                    js << ",\"adv_origin\":"; write_stats_json(js, st_w_org);
                    js << ",\"coast_ssb\":"; write_stats_json(js, st_c_ssb);
                    js << ",\"coast_origin\":"; write_stats_json(js, st_c_org);
                    js << "}";
                }
                js << "\n]}";
            }
        }
        js << "\n],\n";

        // ===================================================================
        // Matrix 2: Large fleet scaling
        // ===================================================================
        js << "\"fleet_scaling\":[\n";
        bool first_fs = true;

        auto allow_arch = [&](const std::string& arch) {
            return arch_filter.empty() || arch.find(arch_filter) != std::string::npos;
        };

        auto emit_fleet_entry = [&](const std::string& fleet_kind, std::size_t N, double T,
                                    const std::string& hlabel, const std::string& arch,
                                    int threads, int shard_size, bool orbit_only,
                                    const Stats& st, double fork_ms) {
            if (!first_fs) js << ",\n";
            first_fs = false;
            js << "{\"fleet\":\"" << fleet_kind << "\",\"ships\":" << N
               << ",\"horizon_s\":" << fmt_d(T) << ",\"horizon_label\":\"" << hlabel << "\""
               << ",\"arch\":\"" << arch << "\",\"threads\":" << threads
               << ",\"shard_size\":" << shard_size
               << ",\"orbit_only\":" << (orbit_only ? "true" : "false")
               << ",\"fork_ms\":" << fmt_d(fork_ms)
               << ",\"timing\":";
            write_stats_json(js, st);
            js << "}";
            std::cout << "  " << std::setw(8) << fleet_kind << " N=" << std::setw(4) << N
                      << " " << std::setw(5) << hlabel
                      << " " << std::setw(15) << arch << " T=" << std::setw(2) << threads
                      << " sh=" << std::setw(4) << shard_size
                      << (orbit_only ? " coast" : " adv  ")
                      << " | med=" << std::fixed << std::setprecision(2) << st.median_wall_ms << " ms"
                      << " (" << std::setprecision(2) << (st.median_wall_ms * 1000.0 / N) << " us/ship)"
                      << " cpu=" << st.median_cpu_ms << " ms\n" << std::flush;
        };

        auto run_single_world = [&](const std::string& fleet_kind, std::size_t N, double T,
                                    const std::string& hlabel, unsigned threads, bool orbit_only,
                                    int warmup, int rounds, double min_ms) {
            const std::string arch = orbit_only ? "world_coast" : "world_adv";
            if (!allow_arch(arch)) return;
            WorldSpec spec = de440_spec;
            spec.origin = earth_origin;
            spec.window_s = std::max(30.0, T);
            spec.gravity_threads = threads;
            auto bodies = build_fleet(de440, fleet_kind, N, 20270101u, nullptr, &earth_origin);
            const int w = pick_warmup(warmup);
            const int r = pick_rounds(rounds);
            const double mm = pick_min_ms(min_ms);
            if (!orbit_only) {
                World base(spec, bodies);
                const auto ckpt = base.checkpoint();
                double f0 = now_mono_s();
                auto tmp = World::fork(ckpt);
                double fork_ms = (now_mono_s() - f0) * 1000.0;
                (void)tmp;
                auto st = bench_adaptive([&] { return World::fork(ckpt); },
                                         [&](World& world) { if (world.advance_to(T).time_s != T) throw std::runtime_error("inc"); },
                                         w, r, mm, r);
                emit_fleet_entry(fleet_kind, N, T, hlabel, arch, int(threads), int(N), false, st, fork_ms);
            } else {
                Host base(spec, bodies);
                const auto ckpt = base.checkpoint();
                double f0 = now_mono_s();
                auto tmp = Host::fork(ckpt);
                double fork_ms = (now_mono_s() - f0) * 1000.0;
                (void)tmp;
                auto st = bench_adaptive([&] { return Host::fork(ckpt); },
                                         [&](Host& host) { if (host.coast_orbit_to(T).time_s != T) throw std::runtime_error("inc"); },
                                         w, r, mm, r);
                emit_fleet_entry(fleet_kind, N, T, hlabel, arch, int(threads), int(N), true, st, fork_ms);
            }
        };

        auto run_batch = [&](const std::string& fleet_kind, std::size_t N, double T,
                             const std::string& hlabel, unsigned workers, std::size_t shard_size,
                             bool sort_by_period, bool orbit_only, int warmup, int rounds, double min_ms) {
            const std::string arch = std::string(orbit_only ? "batch_coast" : "batch_adv") + (sort_by_period ? "_srt" : "");
            if (!allow_arch(arch)) return;
            std::vector<double> periods;
            auto bodies = build_fleet(de440, fleet_kind, N, 20270101u, &periods, &earth_origin);
            if (sort_by_period) {
                std::vector<std::size_t> idx(N);
                std::iota(idx.begin(), idx.end(), 0);
                std::sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return periods[a] < periods[b]; });
                std::vector<BodySpec> sorted;
                sorted.reserve(N);
                for (auto i : idx) sorted.push_back(std::move(bodies[i]));
                bodies.swap(sorted);
            }
            WorldSpec spec = de440_spec;
            spec.origin = earth_origin;
            spec.window_s = std::max(30.0, T);
            spec.gravity_threads = 1;
            std::vector<Checkpoint> w_ckpts;
            std::vector<HostCheckpoint> h_ckpts;
            const std::size_t nshards = (N + shard_size - 1) / shard_size;
            for (std::size_t first = 0; first < N; first += shard_size) {
                const std::size_t last = std::min(N, first + shard_size);
                std::vector<BodySpec> slice(bodies.begin() + static_cast<std::ptrdiff_t>(first),
                                            bodies.begin() + static_cast<std::ptrdiff_t>(last));
                if (!orbit_only) {
                    World w(spec, slice);
                    w_ckpts.push_back(w.checkpoint());
                } else {
                    Host h(spec, slice);
                    h_ckpts.push_back(h.checkpoint());
                }
            }
            const BatchOptions opts{workers, workers, 1};
            double fork_ms = 0.0;
            {
                const double f0 = now_mono_s();
                for (std::size_t idx = 0; idx < nshards; ++idx) {
                    if (!orbit_only) { auto w = World::fork(w_ckpts[idx]); (void)w; }
                    else { auto h = Host::fork(h_ckpts[idx]); (void)h; }
                }
                fork_ms = (now_mono_s() - f0) * 1000.0;
            }
            struct BatchCtx {
                std::vector<World> worlds;
                std::vector<Host> hosts;
            };
            const int w = pick_warmup(warmup);
            const int r = pick_rounds(rounds);
            const double mm = pick_min_ms(min_ms);
            auto st = bench_adaptive(
                [&] {
                    BatchCtx ctx;
                    if (!orbit_only) {
                        ctx.worlds.reserve(nshards);
                        for (std::size_t idx = 0; idx < nshards; ++idx) ctx.worlds.push_back(World::fork(w_ckpts[idx]));
                    } else {
                        ctx.hosts.reserve(nshards);
                        for (std::size_t idx = 0; idx < nshards; ++idx) ctx.hosts.push_back(Host::fork(h_ckpts[idx]));
                    }
                    return ctx;
                },
                [&](BatchCtx& ctx) {
                    const auto done = WorldBatch::run(nshards, opts, [&](std::size_t idx, std::size_t, unsigned) {
                        if (!orbit_only) {
                            if (ctx.worlds[idx].advance_to(T).time_s != T) throw std::runtime_error("batch inc");
                        } else {
                            if (ctx.hosts[idx].coast_orbit_to(T).time_s != T) throw std::runtime_error("batch inc");
                        }
                    });
                    if (done != nshards) throw std::runtime_error("incomplete batch");
                },
                w, r, mm, r);
            emit_fleet_entry(fleet_kind, N, T, hlabel, arch, int(workers), int(shard_size), orbit_only, st, fork_ms);
        };

        if (run_fleet) {
            const bool run_cis = (fleet_filter == "all" || fleet_filter == "cislunar");
            const bool run_leo = (fleet_filter == "all" || fleet_filter == "leo");
            const bool run_geo = (fleet_filter == "all" || fleet_filter == "geo");

            if (run_cis) {
                std::cout << "\n=== Matrix 2A: Cislunar fleet scaling ===\n";
                const std::vector<double> h2a = (only_horizon > 0.0)
                    ? std::vector<double>{only_horizon}
                    : std::vector<double>{3600.0, 86400.0};
                const std::vector<std::size_t> n2a = (only_ships > 0)
                    ? std::vector<std::size_t>{only_ships}
                    : std::vector<std::size_t>{1u, 16u, 64u, 256u, 1000u, 2000u, 5000u};
                for (double T : h2a) {
                    const std::string hl = format_horizon_label(T);
                    for (std::size_t N : n2a) {
                        const int wr = (N >= 2000 && T >= 86400.0) ? 1 : 2;
                        const int rd = (N >= 5000 && T >= 86400.0) ? 3 : ((N >= 2000 && T >= 86400.0) ? 5 : 7);
                        run_single_world("cislunar", N, T, hl, 1, false, wr, rd, 25.0);
                        run_single_world("cislunar", N, T, hl, 1, true, wr, rd, 25.0);
                        if (N >= 256 || !arch_filter.empty()) {
                            run_single_world("cislunar", N, T, hl, 4, true, wr, rd, 25.0);
                            run_single_world("cislunar", N, T, hl, 6, false, wr, rd, 25.0);
                            run_single_world("cislunar", N, T, hl, 6, true, wr, rd, 25.0);
                            run_single_world("cislunar", N, T, hl, 16, true, wr, rd, 25.0);
                        }
                        if (N >= 16 || !arch_filter.empty()) {
                            const std::size_t sh4 = std::min<std::size_t>(4, N);
                            if (N <= 2000) {
                                run_batch("cislunar", N, T, hl, 16, 1, true, true, wr, rd, 25.0);
                            }
                            run_batch("cislunar", N, T, hl, 16, sh4, true, false, wr, rd, 25.0);
                            run_batch("cislunar", N, T, hl, 16, sh4, true, true, wr, rd, 25.0);
                        }
                    }
                }
            }

            if (run_leo || run_geo) {
                std::cout << "\n=== Matrix 2B: Homogeneous LEO / GEO ===\n";
                std::vector<std::string> kinds;
                if (run_leo) kinds.emplace_back("leo");
                if (run_geo) kinds.emplace_back("geo");
                const double T = (only_horizon > 0.0) ? only_horizon : 86400.0;
                const std::string hl = format_horizon_label(T);
                const std::vector<std::size_t> n2b = (only_ships > 0)
                    ? std::vector<std::size_t>{only_ships}
                    : std::vector<std::size_t>{1u, 64u, 256u, 1000u, 2000u, 5000u};
                for (const std::string& kind : kinds) {
                    for (std::size_t N : n2b) {
                        const int wr = (N >= 2000) ? 1 : 2;
                        const int rd = (N >= 5000 && kind == "leo") ? 3 : 5;
                        run_single_world(kind, N, T, hl, 1, true, wr, rd, 25.0);
                        if (N >= 256 || !arch_filter.empty()) {
                            const std::size_t sh4 = std::min<std::size_t>(4, N);
                            run_single_world(kind, N, T, hl, 6, true, wr, rd, 25.0);
                            run_batch(kind, N, T, hl, 16, sh4, true, true, wr, rd, 25.0);
                        }
                    }
                }
            }

            if (run_cis && only_horizon <= 0.0 && (only_ships == 0 || only_ships == 1000)) {
                std::cout << "\n=== Matrix 2C: 1000-ship Cislunar across 1h .. 30d ===\n";
                for (std::size_t hi = 0; hi < default_horizons.size(); ++hi) {
                    const double T = default_horizons[hi];
                    const std::string hl = format_horizon_label(T);
                    const int wr = (T >= 604800.0) ? 1 : 2;
                    const int rd = (T >= 1296000.0) ? 3 : ((T >= 604800.0) ? 5 : 7);
                    run_single_world("cislunar", 1000, T, hl, 1, true, wr, rd, 25.0);
                    run_single_world("cislunar", 1000, T, hl, 6, false, wr, rd, 25.0);
                    run_single_world("cislunar", 1000, T, hl, 6, true, wr, rd, 25.0);
                    run_batch("cislunar", 1000, T, hl, 16, 4, true, false, wr, rd, 25.0);
                    run_batch("cislunar", 1000, T, hl, 16, 4, true, true, wr, rd, 25.0);
                }
            }
        }
        js << "\n],\n";

        // ===================================================================
        // Matrix 3: N = 1000, 1h Ablation (Rail windows, 10-body day1, NBody)
        // ===================================================================
        js << "\"ablation_1000_1h\":[\n";
        if (run_ablation) {
            std::cout << "\n=== Matrix 3: N=1000, 1h Ablation ===\n";
            bool first_ab = true;
            auto emit_ab = [&](const std::string& name, const Stats& st, const std::string& note) {
                if (!first_ab) js << ",\n";
                first_ab = false;
                js << "{\"name\":\"" << json_escape(name) << "\",\"note\":\"" << json_escape(note) << "\",\"timing\":";
                write_stats_json(js, st);
                js << "}";
                std::cout << "  " << std::setw(30) << name << " | med=" << std::fixed << std::setprecision(2)
                          << st.median_wall_ms << " ms (" << st.median_wall_ms << " us/ship) | " << note << "\n" << std::flush;
            };

            const double T = 3600.0;
            const auto bodies_de = build_fleet(de440, "cislunar", 1000, 20270101u, nullptr, &earth_origin);
            for (double win : {30.0, 600.0, 3600.0}) {
                WorldSpec spec = de440_spec;
                spec.origin = earth_origin;
                spec.window_s = win;
                spec.gravity_threads = 1;
                World base(spec, bodies_de);
                const auto ck = base.checkpoint();
                const int w = pick_warmup(2);
                const int r = pick_rounds(7);
                auto st = bench_adaptive([&] { return World::fork(ck); },
                                         [&](World& world) { if (world.advance_to(T).time_s != T) throw std::runtime_error("inc"); },
                                         w, r, pick_min_ms(25.0), r);
                emit_ab("rail_de440_win" + std::to_string(int(win)) + "s_1T", st, "DE440 28-body cm, World::advance_to");
            }

            if (have_day1) {
                const auto iE1 = day1.index.at("earth");
                const Row e1 = day1.body_at_si(iE1, 0.0);
                const Origin org1{0.0, {e1[0], e1[1], e1[2]}, {e1[3], e1[4], e1[5]}};
                const auto bodies_d1 = build_fleet(day1, "cislunar", 1000, 20270101u, nullptr, &org1);
                WorldSpec spec = day1_spec;
                spec.origin = org1;
                spec.window_s = 3600.0;
                spec.gravity_threads = 1;
                World base(spec, bodies_d1);
                const auto ck = base.checkpoint();
                const int w = pick_warmup(2);
                const int r = pick_rounds(7);
                auto st = bench_adaptive([&] { return World::fork(ck); },
                                         [&](World& world) { if (world.advance_to(T).time_s != T) throw std::runtime_error("inc"); },
                                         w, r, pick_min_ms(25.0), r);
                emit_ab("rail_day1_win3600s_1T", st, "flight-day1 10-body m, World::advance_to");
            } else {
                std::cout << "  [skip] --day1 not provided; skipping 10-body flight-day1 row\n";
            }

            std::vector<BodySpec> nbody_all;
            for (std::size_t i = 0; i < de440.bodies; ++i) {
                const Row r = de440.body_at_si(i, 0.0);
                BodySpec b;
                b.id = de440.info[i].id;
                b.inertial_mass_kg = de440.info[i].mass_kg > 0 ? de440.info[i].mass_kg : 1.0;
                b.gravity_mass_kg = de440.info[i].mass_kg;
                b.position_m = Vec3Util::sub({r[0], r[1], r[2]}, earth_origin.position_ssb_m);
                b.velocity_m_s = Vec3Util::sub({r[3], r[4], r[5]}, earth_origin.velocity_ssb_m_s);
                nbody_all.push_back(std::move(b));
            }
            nbody_all.insert(nbody_all.end(), bodies_de.begin(), bodies_de.end());

            {
                WorldSpec spec;
                spec.mode = Mode::NBody;
                spec.window_s = 3600.0;
                spec.gravity_backend = GravityBackend::Reference;
                World base(spec, nbody_all);
                const auto ck = base.checkpoint();
                const int w = pick_warmup(1);
                const int r = pick_rounds(5);
                auto st = bench_adaptive([&] { return World::fork(ck); },
                                         [&](World& world) { if (world.advance_to(T).time_s != T) throw std::runtime_error("inc"); },
                                         w, r, pick_min_ms(25.0), r);
                emit_ab("nbody_ref_1T", st, "REBOUND BASIC " + std::to_string(de440.gravity_indices.size()) + " src + 1000 ships");
            }

            for (unsigned th : {1u, 8u, 16u}) {
                WorldSpec spec;
                spec.mode = Mode::NBody;
                spec.window_s = 3600.0;
                spec.gravity_backend = GravityBackend::Direct;
                spec.gravity_threads = th;
                const auto info = gravity_info(spec, nbody_all.size());
                World base(spec, nbody_all);
                const auto ck = base.checkpoint();
                const int w = pick_warmup(1);
                const int r = pick_rounds(5);
                auto st = bench_adaptive([&] { return World::fork(ck); },
                                         [&](World& world) { if (world.advance_to(T).time_s != T) throw std::runtime_error("inc"); },
                                         w, r, pick_min_ms(25.0), r);
                emit_ab("nbody_direct_" + std::to_string(th) + "T", st, info.implementation);
            }

            try {
                WorldSpec spec;
                spec.mode = Mode::NBody;
                spec.window_s = 3600.0;
                spec.gravity_backend = GravityBackend::CUDA;
                const auto info = gravity_info(spec, nbody_all.size());
                World base(spec, nbody_all);
                const auto ck = base.checkpoint();
                const int w = pick_warmup(1);
                const int r = pick_rounds(3);
                auto st = bench_adaptive([&] { return World::fork(ck); },
                                         [&](World& world) { if (world.advance_to(T).time_s != T) throw std::runtime_error("inc"); },
                                         w, r, pick_min_ms(25.0), r);
                emit_ab("nbody_cuda", st, info.implementation + " " + info.device);
            } catch (const std::exception& e) {
                std::cout << "  [skip] CUDA unavailable: " << e.what() << "\n";
            }
        }
        js << "\n]\n}\n";

        if (!out_path.empty()) {
            json_file.close();
            std::cout << "\n[done] Saved JSON to " << out_path << "\n";
        } else {
            std::cout << "\n[done] Completed (no --out specified)\n";
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
}
