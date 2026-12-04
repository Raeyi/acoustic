#pragma once

#include <filesystem>
#include <string>
#include <string_view>

namespace gds2geo::io {

// Canonical identity for resource comparisons, including nonexistent leaves.
// Windows resolves directory aliases and folds case. Never use it for I/O.
[[nodiscard]] std::filesystem::path process_mutex_resource_path(const std::filesystem::path& resource);

// The identity is stable before/after creating the resource and creates no
// directories or files. Windows names span logon sessions on the same machine.
[[nodiscard]] std::string process_mutex_name(
    const std::filesystem::path& resource, std::string_view purpose = "bundle");

// Nonblocking, fileless exclusion for cooperating processes on one machine.
// Windows uses a named mutex; Linux uses an abstract Unix-domain socket.
// Instances (including moved instances) must remain on the acquiring thread.
// Abandoned Windows mutexes fail this invocation rather than trusting an
// interrupted writer's state. Existing artifact validation still runs on retry.
class ProcessMutex final {
public:
    explicit ProcessMutex(const std::filesystem::path& resource,
                          std::string_view purpose = "bundle");
    ~ProcessMutex();

    ProcessMutex(const ProcessMutex&) = delete;
    ProcessMutex& operator=(const ProcessMutex&) = delete;
    ProcessMutex(ProcessMutex&& other) noexcept;
    ProcessMutex& operator=(ProcessMutex&& other) noexcept;

private:
    void release() noexcept;

    std::string name_;
#ifdef _WIN32
    void* handle_{};
#else
    int descriptor_{-1};
#endif
};

}  // namespace gds2geo::io
