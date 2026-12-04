#pragma once

#include <filesystem>

namespace matdb {

// Nonblocking, process-owned exclusive lock for a database writer. Every
// writer must acquire this lock before loading the database and retain it
// until its complete publication/rollback finishes. Readers need no lock.
// The empty sibling .lock file is persistent: never remove it to release a
// lock. Destruction or process termination releases the operating-system lock.
class DatabaseWriteLock {
public:
    explicit DatabaseWriteLock(const std::filesystem::path& database_path);
    ~DatabaseWriteLock();

    DatabaseWriteLock(const DatabaseWriteLock&) = delete;
    DatabaseWriteLock& operator=(const DatabaseWriteLock&) = delete;
    DatabaseWriteLock(DatabaseWriteLock&& other) noexcept;
    DatabaseWriteLock& operator=(DatabaseWriteLock&& other) noexcept;

    const std::filesystem::path& lock_path() const noexcept { return lock_path_; }

private:
    std::filesystem::path lock_path_;
#ifdef _WIN32
    void* handle_{nullptr};
#else
    int descriptor_{-1};
#endif

    void release() noexcept;
};

}  // namespace matdb
