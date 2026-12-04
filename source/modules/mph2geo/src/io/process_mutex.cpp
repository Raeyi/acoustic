#include "gds2geo/io/process_mutex.hpp"

#include "gds2geo/crypto/sha256.hpp"
#include "gds2geo/io/path_safety.hpp"
#include "gds2geo/io/path_text.hpp"

#include <limits>
#include <memory>
#include <mutex>
#include <set>
#include <stdexcept>
#include <system_error>
#include <utility>
#include <vector>

#ifdef __linux__
#include <cerrno>
#include <cstddef>
#include <cstring>
#include <sys/socket.h>
#include <sys/un.h>
#include <unistd.h>
#endif

namespace gds2geo::io {
namespace {

#ifdef _WIN32
struct HandleCloser {
    void operator()(void* handle) const noexcept { CloseHandle(handle); }
};
using OwnedHandle = std::unique_ptr<void, HandleCloser>;
#endif

struct HeldNames {
    std::mutex guard;
    std::set<std::string> names;
};

HeldNames& held_names() {
    static HeldNames held;
    return held;
}

void forget_name(const std::string& name) noexcept {
    auto& held = held_names();
    const std::lock_guard<std::mutex> guard{held.guard};
    held.names.erase(name);
}

}  // namespace

std::filesystem::path process_mutex_resource_path(const std::filesystem::path& resource) {
    if (resource.empty()) throw std::invalid_argument("process mutex requires a nonempty resource path");
    require_plain_path_chain(resource, "process mutex resource");
    auto canonical = std::filesystem::weakly_canonical(std::filesystem::absolute(resource));
    while (canonical.filename().empty() && canonical.has_relative_path()) canonical = canonical.parent_path();
#ifdef _WIN32
    // Resolve the existing prefix by handle: weakly_canonical alone can retain
    // 8.3 names, SUBST drives or another spelling of the same Windows directory.
    auto existing = canonical;
    std::vector<std::filesystem::path> missing;
    while (!std::filesystem::exists(existing)) {
        missing.push_back(existing.filename());
        const auto parent = existing.parent_path();
        if (parent.empty() || parent == existing)
            throw std::runtime_error("cannot find an existing process mutex resource ancestor");
        existing = parent;
    }
    const auto raw_handle = CreateFileW(existing.c_str(), FILE_READ_ATTRIBUTES,
        FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE, nullptr,
        OPEN_EXISTING, FILE_FLAG_BACKUP_SEMANTICS, nullptr);
    if (raw_handle == INVALID_HANDLE_VALUE)
        throw std::system_error(static_cast<int>(GetLastError()), std::system_category(),
                                "cannot resolve process mutex resource");
    const OwnedHandle handle{raw_handle};
    constexpr DWORD flags = FILE_NAME_NORMALIZED | VOLUME_NAME_DOS;
    const auto required = GetFinalPathNameByHandleW(handle.get(), nullptr, 0, flags);
    if (required == 0) {
        const auto error = GetLastError();
        throw std::system_error(static_cast<int>(error), std::system_category(),
                                "cannot resolve final process mutex resource path");
    }
    std::vector<wchar_t> expanded(static_cast<std::size_t>(required) + 1U);
    const auto written = GetFinalPathNameByHandleW(handle.get(), expanded.data(),
        static_cast<DWORD>(expanded.size()), flags);
    const auto resolve_error = GetLastError();
    if (written == 0)
        throw std::system_error(static_cast<int>(resolve_error), std::system_category(),
                                "cannot read final process mutex resource path");
    if (written >= expanded.size())
        throw std::runtime_error("process mutex resource changed while resolving its final path");
    std::wstring native{expanded.data(), written};
    if (native.compare(0, 8, L"\\\\?\\UNC\\") == 0) native = L"\\\\" + native.substr(8);
    else if (native.compare(0, 4, L"\\\\?\\") == 0) native.erase(0, 4);
    canonical = std::filesystem::path{native};
    for (auto part = missing.rbegin(); part != missing.rend(); ++part) canonical /= *part;
    canonical = canonical.lexically_normal();
    while (canonical.filename().empty() && canonical.has_relative_path()) canonical = canonical.parent_path();
    require_plain_path_chain(canonical, "process mutex resource");
    native = canonical.native();
    if (native.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("process mutex resource path is too long");
    const auto length = static_cast<int>(native.size());
    const auto mapped_size = LCMapStringEx(LOCALE_NAME_INVARIANT, LCMAP_LOWERCASE,
        native.data(), length, nullptr, 0, nullptr, nullptr, 0);
    if (mapped_size == 0)
        throw std::system_error(static_cast<int>(GetLastError()), std::system_category(),
                                "cannot normalize process mutex resource case");
    std::wstring lower(static_cast<std::size_t>(mapped_size), L'\0');
    if (LCMapStringEx(LOCALE_NAME_INVARIANT, LCMAP_LOWERCASE, native.data(), length,
                     lower.data(), mapped_size, nullptr, nullptr, 0) != mapped_size)
        throw std::runtime_error("cannot normalize process mutex resource case");
    return std::filesystem::path{lower};
#else
    return canonical;
#endif
}

std::string process_mutex_name(const std::filesystem::path& resource, std::string_view purpose) {
    if (purpose.empty() || purpose.find_first_of("\r\n") != std::string_view::npos)
        throw std::invalid_argument("process mutex purpose must be a nonempty single line");
    const auto digest = crypto::sha256_hex(std::string{purpose} + "\n" + path_to_utf8(process_mutex_resource_path(resource)));
#ifdef _WIN32
    return "Global\\GDS2GEO.ProcessMutex.v1." + digest;
#else
    return "GDS2GEO.ProcessMutex.v1." + digest;
#endif
}

ProcessMutex::ProcessMutex(const std::filesystem::path& resource, std::string_view purpose)
    : name_(process_mutex_name(resource, purpose)) {
    {
        auto& held = held_names();
        const std::lock_guard<std::mutex> guard{held.guard};
        if (!held.names.insert(name_).second)
            throw std::runtime_error("process mutex resource is already locked in this process: " + path_to_utf8(resource));
    }
    try {
#ifdef _WIN32
        const auto wide_name = path_from_utf8(name_).native();
        OwnedHandle handle{CreateMutexW(nullptr, FALSE, wide_name.c_str())};
        if (!handle)
            throw std::system_error(static_cast<int>(GetLastError()), std::system_category(),
                                    "cannot create process mutex");
        const auto status = WaitForSingleObject(handle.get(), 0);
        if (status != WAIT_OBJECT_0) {
            const auto error = GetLastError();
            if (status == WAIT_ABANDONED) ReleaseMutex(handle.get());
            if (status == WAIT_ABANDONED)
                throw std::runtime_error("process mutex was abandoned by an interrupted writer; verify the case artifacts before retrying");
            if (status == WAIT_TIMEOUT)
                throw std::runtime_error("process mutex resource is already locked by another process: " + path_to_utf8(resource));
            throw std::system_error(static_cast<int>(error), std::system_category(), "cannot acquire process mutex");
        }
        handle_ = handle.release();
#elif defined(__linux__)
        const auto descriptor = ::socket(AF_UNIX, SOCK_DGRAM | SOCK_CLOEXEC, 0);
        if (descriptor < 0) throw std::system_error(errno, std::generic_category(), "cannot create process mutex socket");
        sockaddr_un address{};
        address.sun_family = AF_UNIX;
        if (name_.size() + 1U > sizeof(address.sun_path)) {
            ::close(descriptor);
            throw std::runtime_error("process mutex socket identity is too long");
        }
        // A leading NUL selects Linux's kernel-only abstract namespace.
        std::memcpy(address.sun_path + 1, name_.data(), name_.size());
        const auto size = static_cast<socklen_t>(offsetof(sockaddr_un, sun_path) + 1U + name_.size());
        if (::bind(descriptor, reinterpret_cast<const sockaddr*>(&address), size) != 0) {
            const auto error = errno;
            ::close(descriptor);
            if (error == EADDRINUSE)
                throw std::runtime_error("process mutex resource is already locked by another process: " + path_to_utf8(resource));
            throw std::system_error(error, std::generic_category(), "cannot bind process mutex socket");
        }
        descriptor_ = descriptor;
#else
        throw std::runtime_error("fileless process mutexes require Windows or Linux; refusing to run without exclusion");
#endif
    } catch (...) {
        forget_name(name_);
        name_.clear();
        throw;
    }
}

ProcessMutex::~ProcessMutex() { release(); }

ProcessMutex::ProcessMutex(ProcessMutex&& other) noexcept
    : name_(std::exchange(other.name_, std::string{})),
#ifdef _WIN32
      handle_(std::exchange(other.handle_, nullptr)) {}
#else
      descriptor_(std::exchange(other.descriptor_, -1)) {}
#endif

ProcessMutex& ProcessMutex::operator=(ProcessMutex&& other) noexcept {
    if (this != &other) {
        release();
        name_ = std::exchange(other.name_, std::string{});
#ifdef _WIN32
        handle_ = std::exchange(other.handle_, nullptr);
#else
        descriptor_ = std::exchange(other.descriptor_, -1);
#endif
    }
    return *this;
}

void ProcessMutex::release() noexcept {
#ifdef _WIN32
    if (handle_ != nullptr) {
        ReleaseMutex(handle_);
        CloseHandle(handle_);
        handle_ = nullptr;
    }
#elif defined(__linux__)
    if (descriptor_ >= 0) {
        ::close(descriptor_);
        descriptor_ = -1;
    }
#endif
    if (!name_.empty()) {
        forget_name(name_);
        name_.clear();
    }
}

}  // namespace gds2geo::io
