#pragma once

#include "matdb/model.hpp"

#include <filesystem>
#include <optional>
#include <vector>

namespace matdb {

class MaterialDatabase {
public:
    // Read schema 1/2/3; explicit saves publish schema 3. load() is read-only.
    // Simulation port parameters belong to the mesh, not this material library.
    static constexpr int kSchemaVersion = 3;

    // These APIs do not lock automatically. Writers must retain a
    // DatabaseWriteLock from before create/load through the final save or
    // transaction publication; staging files may use the same held lock.
    static MaterialDatabase create_empty(const std::filesystem::path& path);
    static MaterialDatabase load(const std::filesystem::path& path);

    // Atomically write this database to an explicitly selected destination.
    // The database keeps its original path(), so callers can stage a candidate
    // file without changing the source database or publishing it yet.
    void save_atomic_to(const std::filesystem::path& destination) const;
    void save_atomic() const;

    MaterialId append(MaterialRecord material);
    // Append at an explicitly selected future ID, permanently skipping gaps.
    // id must be >= next_id(); material.id must still be zero. This never
    // backfills or reuses historical IDs and keeps nextId > every stored ID.
    MaterialId append_at(MaterialId id, MaterialRecord material);
    // Permanently removes a material record. IDs are never reused because
    // next_id_ remains monotonic. The caller still needs to save the database
    // while holding DatabaseWriteLock.
    bool erase(MaterialId id);

    const MaterialRecord* find(
        MaterialId id,
        std::optional<MaterialDimension> dimension = std::nullopt
    ) const;

    std::vector<MaterialRecord> list() const;

    const std::filesystem::path& path() const noexcept { return path_; }
    MaterialId next_id() const noexcept { return next_id_; }
    std::size_t size() const noexcept { return materials_.size(); }
    // Version observed during load; saving a copy does not rewrite this history.
    int loaded_schema_version() const noexcept { return loaded_schema_version_; }

private:
    std::filesystem::path path_;
    MaterialId next_id_{1};
    std::vector<MaterialRecord> materials_;
    int loaded_schema_version_{kSchemaVersion};

    void validate() const;
    nlohmann::json to_json() const;
};

}  // namespace matdb
