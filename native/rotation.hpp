#pragma once

#include <orbit/engine.hpp>
#include <cstddef>

namespace orbit::detail {

struct Interval;
struct MassCurve {
    std::size_t slot;
    double epoch, duration, stop;
    Polynomial curve;
    std::vector<double> edges;
    double at(double time) const;
};

struct AngularLoad {
    std::size_t slot;
    double start_s;
    Vec3 vector, rate;
    bool body_frame;
    // The same net force is also integrated exactly once by IAS15.
    std::optional<Vec3> point_m;
    bool mounted = false;
};

bool realizable_inertia(const Tensor&);
Vec3 rotate_vector(const Quaternion& q, const Vec3& body);
Vec3 angular_momentum(const Quaternion& q, const Tensor& inertia, const Vec3& omega);

// An interval owns the sorted loads. These iterators are only valid until
// the current window commits or rolls back.
struct AngularLoads {
    using Iterator=std::vector<AngularLoad>::const_iterator;
    Iterator first,last;
    Iterator begin() const { return first; }
    Iterator end() const { return last; }
    bool empty() const { return first==last; }
};

struct UniformRotation {
    Quaternion q,tangent{};
    double epoch,speed;
    explicit UniformRotation(const BodySpec& b)
        :UniformRotation(b.orientation_xyzw,b.angular_velocity_rad_s,b.epoch_s) {}
    UniformRotation(Quaternion initial,const Vec3& omega,double time);
    Quaternion at(double time) const;
};

struct Spin {
    Quaternion q;    // body to inertial, XYZW
    // Fixed tensor: inertial L. Co-rotating mass flow: body omega, which
    // stays continuous across mass jumps even when L changes abruptly.
    Vec3 angular;
};

// Borrowed from the current immutable layout and interval until commit.
struct RotationLaw {
    Tensor inverse;
    const BodySpec* profile = nullptr;
    const MassCurve* curve = nullptr;
    double mass = 0.;
    double mass_at(double t) const { return curve ? curve->at(t) : mass; }
};

class Rotation;

class RotationWindow {
    struct Node {
        double time;
        Spin spin;
    };
    struct Path {
        std::size_t slot,rotor;
        bool contact;
        RotationLaw law;
        AngularLoads loads;
        std::optional<UniformRotation> uniform;
        std::size_t first=0,count=0;
    };
    const Rotation* source_=nullptr;
    double begin_{},end_{},contact_rate_{};
    std::vector<Path> paths_;
    std::vector<Node> nodes_;
    friend class Rotation;
public:
    double contact_rate() const noexcept { return contact_rate_; }
    void clear() noexcept;
    Quaternion orientation(std::size_t slot, double t) const;
    void truncate(double stop);
    void add_edges(double start, double end, std::vector<double>& grid) const;
};

// Only bodies that opt into rotational dynamics occupy dynamic slots.
// The remaining bodies keep the closed-form angular velocity model.
class Rotation {
    struct Rotor {
        std::string id;
        std::size_t slot;
        bool contact;
        bool staged;
        Tensor inverse;
        Spin spin;
    };
    std::vector<Rotor> rotors_;
    bool moving_ = false;
    friend class RotationWindow;
public:
    Rotation() = default;
    Rotation(const std::vector<BodySpec>& bodies, std::size_t rails, double time);
    void rebind(const std::vector<BodySpec>& bodies, std::size_t rails, double time);
    double advance(RotationWindow& out,double begin,double stop,const Interval& interval,
                   const std::vector<BodySpec>& bodies) const;
    void commit(RotationWindow& window) noexcept;
    void properties(State& state) const;
};

} // namespace orbit::detail
