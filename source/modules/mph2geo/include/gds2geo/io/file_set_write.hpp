#pragma once

#include <cstddef>
#include <filesystem>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace gds2geo::io {

struct FileSetEntry {
    std::filesystem::path source;
    std::filesystem::path destination;
};

enum class FileSetWriteStep {
    copy_source,
    verify_temporary,
    backup,
    publish,
    verify_published,
    rollback_remove_published,
    rollback_remove_temporary,
    rollback_restore,
    cleanup_backup,
    prepare_journal,
    commit_journal,
    cleanup_journal,
};

using FileSetVerifier = std::function<std::string(
    const std::vector<std::filesystem::path>& paths)>;
using FileSetFaultInjector = std::function<std::optional<std::string>(
    FileSetWriteStep step, std::size_t index)>;

struct FileSetWriteResult {
    bool written{};
    std::string error;
    std::string warning;
};

// Copy a nonempty, fixed file set from private staging to one existing output
// directory, preserving entry order. Sources must be regular files; destinations
// may be missing or regular files. Symlinks/reparse points and any pair of aliased
// source/destination identities are rejected before creating transaction files.
// The caller must keep staging stable and serialize writers to the output set.
// Path chains and the output directory identity are rechecked after callbacks
// and before filesystem operations, including rollback and backup cleanup.
// A redirected or replaced directory blocks those operations; recovery files
// remain in the original directory. These checks do not make concurrent changes
// between a check and its filesystem operation safe.
// Copying uses bounded memory. The required verifier receives the closed temporary
// set, then the published set; an empty string indicates success. Its paths have
// the same order as entries, but temporary basenames differ from final basenames.
// Fault indices are zero-based; the two set verification steps use index zero.
//
// Reported write/verification failures restore the old set, including initially
// absent files. Incomplete recovery reports exact residual paths and preserves
// backups. Exceptions propagate unchanged after successful recovery; incomplete
// recovery throws a runtime_error nesting the original exception. After final
// verification, backup-cleanup failures are warnings and do not roll back.
// This is a rollback transaction, not simultaneous visibility or crash recovery.
[[nodiscard]] FileSetWriteResult atomic_publish_file_set(
    const std::vector<FileSetEntry>& entries,
    const FileSetVerifier& verifier,
    const FileSetFaultInjector& fault_injector = {});

// Same transaction across one or more existing output directories. The caller
// must serialize writers to every destination. Each file's temporary and backup
// are siblings of its destination so rollback also works across volumes.
[[nodiscard]] FileSetWriteResult atomic_publish_file_set_across_directories(
    const std::vector<FileSetEntry>& entries,
    const FileSetVerifier& verifier,
    const FileSetFaultInjector& fault_injector = {});

struct FileSetRecoveryResult {
    bool succeeded{};
    bool recovered{};
    std::string error;
};

// GEOEDIT's optional single-directory recovery protocol, restricted to exactly
// one GEO plus mapping.json/materials.json, or the legacy matching .geo/.json
// pair and matdb.json (entry order is unrestricted).
// The caller must hold
// the directory's package ProcessMutex during recovery, reading and publication.
// A pending journal rolls back the old set; a committed journal retains the new
// set and finishes cleanup. Unknown bytes, redirected paths or damaged recovery
// evidence are preserved and reported. A successful publication removes all
// transaction files; this is process-crash recovery, not a power-loss guarantee.
// After the commit decision, a cleanup error reports written=false with a
// committed-set diagnostic: retry recovery before reading or publishing again.
[[nodiscard]] FileSetRecoveryResult recover_file_set_transaction(
    const std::filesystem::path& directory,
    const FileSetFaultInjector& fault_injector = {});

// Throws if either the fixed .geoedit-transaction.json journal or its replacement
// file remains. Readers must not consume a package awaiting recovery.
void require_no_pending_file_set_transaction(const std::filesystem::path& directory);

[[nodiscard]] FileSetWriteResult atomic_publish_recoverable_file_set(
    const std::vector<FileSetEntry>& entries,
    const FileSetVerifier& verifier,
    const FileSetFaultInjector& fault_injector = {});

}  // namespace gds2geo::io
