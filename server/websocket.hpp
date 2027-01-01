#pragma once

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>

namespace local {
#ifdef _WIN32
using SocketHandle = std::uintptr_t;
#else
using SocketHandle = int;
#endif
inline constexpr SocketHandle invalid_socket = static_cast<SocketHandle>(-1);
using Clock = std::chrono::steady_clock;
inline constexpr std::size_t frame_ceiling = 128 * 1024 * 1024;
struct Limits {
    std::size_t request_bytes=256 * 1024;
    std::size_t frame_bytes=8 * 1024 * 1024;
    std::size_t receipt_bytes=64 * 1024 * 1024;
    std::size_t receipt_count=4096;
};

std::string token();
bool stopping();

class Listener {
    SocketHandle fd_ = invalid_socket;
    int port_ = 0;
public:
    Listener();
    ~Listener();
    Listener(const Listener&) = delete;
    Listener& operator=(const Listener&) = delete;
    int port() const { return port_; }
    SocketHandle accept() const;
};

// One authenticated session per connection. The listener and all accepted
// descriptors are close-on-exec. A Jolt process never holds a listening port.
class Socket {
    SocketHandle fd_;
    const Limits limits_;
    bool upgraded_ = false;
    bool readable(Clock::time_point deadline) const;
    void read(void* output, std::size_t bytes, Clock::time_point deadline);
    void write(std::string_view data, Clock::time_point deadline);
    void send(unsigned opcode, std::string_view data);
    [[noreturn]] void fail(unsigned code);
public:
    Socket(SocketHandle fd,const Limits& limits) : fd_(fd),limits_(limits) {}
    ~Socket();
    Socket(const Socket&) = delete;
    Socket& operator=(const Socket&) = delete;
    void upgrade();
    std::optional<std::string> receive(Clock::time_point deadline);
    void text(std::string_view data) { send(1, data); }
    void binary(std::string_view data) { send(2, data); }
    void close(unsigned code) noexcept;
};
} // namespace local
