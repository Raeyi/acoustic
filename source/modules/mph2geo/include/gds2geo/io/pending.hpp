#pragma once

#include <filesystem>
#include <functional>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace gds2geo::io {

struct PendingResult {
    bool succeeded{};
    std::string error;
};

// A private staging directory for a multi-file import publication.
//
// Files can be staged here until commit_directory() renames the directory into a new
// or empty destination directory.  A failed or abandoned batch removes only
// its own staging directory; it never recursively removes a caller-selected
// destination.
class PendingBatch {
public:
    // Creates a unique batch below parent/.pending.  The optional batch id is
    // useful for diagnostics and must be a single path component consisting
    // of letters, digits, '.', '_' or '-'.  An empty id is generated.
    static PendingBatch create(
        const std::filesystem::path& parent,
        std::string_view batch_id = {});

    // Reserves a unique child of an existing system temporary directory.
    // Concurrent batches do not create or remove a common staging parent.
    static PendingBatch create_temporary(const std::filesystem::path& temporary_parent);

    PendingBatch();
    PendingBatch(const PendingBatch&) = delete;
    PendingBatch& operator=(const PendingBatch&) = delete;
    PendingBatch(PendingBatch&& other) noexcept;
    PendingBatch& operator=(PendingBatch&& other) noexcept;
    ~PendingBatch();

    [[nodiscard]] bool active() const noexcept { return active_; }
    [[nodiscard]] const std::filesystem::path& directory() const noexcept {
        return directory_;
    }

    // Returns the exact path inside directory() for a validated relative
    // file name.  This is intended for callers that need to pass a staged
    // path to another verifier.  It throws std::invalid_argument when the
    // relative name is absolute or escapes the batch directory. Existing
    // path components must not be symbolic links or Windows reparse points.
    [[nodiscard]] std::filesystem::path path_for(
        const std::filesystem::path& relative) const;

    [[nodiscard]] PendingResult stage_text(
        const std::filesystem::path& relative,
        std::string_view content);

    [[nodiscard]] PendingResult stage_copy(
        const std::filesystem::path& source,
        const std::filesystem::path& relative);

    // Publishes the staged directory as destination.  destination must be a
    // new path or an existing empty directory.  The staging directory is
    // consumed only after the rename succeeds; on failure the batch remains
    // active so its caller can inspect or retry it. An empty destination
    // removed before a failed rename is restored. The optional callback runs
    // immediately before rename; a nonempty error aborts publication and is
    // used to exercise compensation without relying on filesystem timing.
    [[nodiscard]] PendingResult commit_directory(
        const std::filesystem::path& destination,
        const std::function<std::string()>& before_rename = {});

    // Release ownership without deleting the batch. directory() remains
    // available for recovery diagnostics; staging and publication are disabled.
    void preserve() noexcept;

    // Explicitly discard this batch.  The destructor performs the same
    // cleanup when the batch is still active.
    void discard() noexcept;

private:
    static PendingBatch create_impl(const std::filesystem::path& parent,
                                    std::string_view batch_id, bool direct_child);
    struct State;
    std::filesystem::path pending_root_;
    std::filesystem::path directory_;
    std::unique_ptr<State> state_;
    bool active_{};

    PendingBatch(
        std::filesystem::path pending_root,
        std::filesystem::path directory,
        std::unique_ptr<State> state) noexcept;
    void prepare_target(const std::filesystem::path& target);
    void clean_pending_root() noexcept;
};

}  // namespace gds2geo::io
