#pragma once

#include "matdb/bundle.hpp"
#include "matdb/write_lock.hpp"

namespace matdb {

// Manages an existing portable material library. Every definition is retained
// in the library, including archived IDs that existing bindings can still read.
class MaterialStore {
public:
    explicit MaterialStore(const std::filesystem::path& path);
    const std::filesystem::path& path() const noexcept { return path_; }

    class PendingBatch {
    public:
        PendingBatch(const PendingBatch&) = delete;
        PendingBatch& operator=(const PendingBatch&) = delete;

        // One result ID per candidate, in input order.
        const std::vector<MaterialId>& ids() const noexcept { return ids_; }
        const MaterialLibrary& library() const noexcept { return library_; }
        bool changed() const noexcept { return changed_; }

    private:
        friend class MaterialStore;
        PendingBatch(const std::filesystem::path& path, const std::filesystem::path& archive_path,
                     std::vector<MaterialDefinition> materials);

        DatabaseWriteLock library_lock_;
        DatabaseWriteLock archive_lock_;
        MaterialLibrary library_;
        std::vector<MaterialId> ids_;
        bool changed_{};
    };

    // Match and allocate against the latest library and archive without writing
    // either one. Stage the returned library only if changed(). Keep the batch
    // alive until the caller's file-set publication or rollback completes.
    PendingBatch stage_find_or_add(std::vector<MaterialDefinition> materials) const;

    // An ID query includes archived definitions. List and name queries only
    // include selectable definitions. Name matching folds ASCII case.
    MaterialLibrary query(std::optional<MaterialId> id = std::nullopt,
                          const std::optional<std::string>& name = std::nullopt) const;

    // The candidate ID is assigned by the store or supplied by a match.
    // A match preserves the stored definition and does not rewrite the library.
    MaterialId find_or_add(MaterialDefinition material) const;
    // An evaluation change retains the old definition and returns the ID of
    // the matching or newly added definition.
    MaterialId update(MaterialId id, MaterialDefinition material) const;
    void archive(MaterialId id) const;

private:
    std::filesystem::path path_;
    std::filesystem::path archive_path_;
};

} // namespace matdb
