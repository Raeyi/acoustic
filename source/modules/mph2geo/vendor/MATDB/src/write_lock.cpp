#include "matdb/write_lock.hpp"

#include <stdexcept>
#include <system_error>
#include <utility>

#ifdef _WIN32
#    ifndef NOMINMAX
#        define NOMINMAX
#    endif
#    include <windows.h>
#else
#    include <cerrno>
#    include <fcntl.h>
#    include <sys/file.h>
#    include <unistd.h>
#endif

namespace matdb {

DatabaseWriteLock::DatabaseWriteLock(const std::filesystem::path& database_path) {
    if (database_path.empty() || database_path.filename().empty() ||
        database_path.filename() == "." || database_path.filename() == "..") {
        throw std::invalid_argument("database write lock requires a database filename");
    }
    // Resolve relative paths and existing parent aliases so cooperating
    // writers use the same sibling lock even when given different spellings.
    auto resolved = database_path;
#ifdef _WIN32
    // Win32 APIs can return a fully resolved extended-length path. MinGW's
    // absolute/weakly_canonical may treat its device prefix as a relative path.
    if (resolved.native().compare(0, 4, L"\\\\?\\") != 0)
#endif
        resolved = std::filesystem::weakly_canonical(std::filesystem::absolute(database_path));
    std::filesystem::create_directories(resolved.parent_path());
    lock_path_ = resolved;
    lock_path_ += ".lock";

#ifdef _WIN32
    const auto handle = CreateFileW(
        lock_path_.c_str(), GENERIC_READ | GENERIC_WRITE, 0, nullptr,
        OPEN_ALWAYS, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (handle == INVALID_HANDLE_VALUE) {
        const auto error = GetLastError();
        if (error == ERROR_SHARING_VIOLATION || error == ERROR_LOCK_VIOLATION) {
            throw std::runtime_error(
                "material database is already locked by another writer: " + resolved.u8string());
        }
        throw std::system_error(
            static_cast<int>(error), std::system_category(),
            "cannot acquire material database write lock: " + lock_path_.u8string());
    }
    handle_ = handle;
#else
    const int descriptor = ::open(lock_path_.c_str(), O_RDWR | O_CREAT | O_CLOEXEC, 0600);
    if (descriptor < 0) {
        throw std::system_error(
            errno, std::generic_category(),
            "cannot open material database write lock: " + lock_path_.u8string());
    }
    if (::flock(descriptor, LOCK_EX | LOCK_NB) != 0) {
        const int error = errno;
        ::close(descriptor);
        if (error == EWOULDBLOCK || error == EAGAIN) {
            throw std::runtime_error(
            "material database is already locked by another writer: " + resolved.u8string());
        }
        throw std::system_error(
            error, std::generic_category(),
            "cannot acquire material database write lock: " + lock_path_.u8string());
    }
    descriptor_ = descriptor;
#endif
}

DatabaseWriteLock::~DatabaseWriteLock() {
    release();
}

DatabaseWriteLock::DatabaseWriteLock(DatabaseWriteLock&& other) noexcept
    : lock_path_(std::move(other.lock_path_)),
#ifdef _WIN32
      handle_(std::exchange(other.handle_, nullptr)) {}
#else
      descriptor_(std::exchange(other.descriptor_, -1)) {}
#endif

DatabaseWriteLock& DatabaseWriteLock::operator=(DatabaseWriteLock&& other) noexcept {
    if (this != &other) {
        release();
        lock_path_ = std::move(other.lock_path_);
#ifdef _WIN32
        handle_ = std::exchange(other.handle_, nullptr);
#else
        descriptor_ = std::exchange(other.descriptor_, -1);
#endif
    }
    return *this;
}

void DatabaseWriteLock::release() noexcept {
#ifdef _WIN32
    if (handle_ != nullptr) {
        CloseHandle(handle_);
        handle_ = nullptr;
    }
#else
    if (descriptor_ >= 0) {
        // Closing the final descriptor releases flock; keep the inode so a
        // following writer cannot race a different lock-file generation.
        ::close(descriptor_);
        descriptor_ = -1;
    }
#endif
}

}  // namespace matdb
