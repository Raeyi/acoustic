#pragma once

#include <matdb/database.hpp>
#include "gds2geo/io/file_read.hpp"

#include <cstdint>
#include <cstddef>
#include <filesystem>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace gds2geo::matdb_bridge {

inline constexpr std::uintmax_t maximum_database_file_size = 16U * 1024U * 1024U;
inline constexpr std::int32_t excitation_material_id = 1;

class DatabaseReadError final : public std::runtime_error {
public:
    DatabaseReadError(io::WholeFileReadError error, const std::string& message)
        : std::runtime_error(message), error_(error) {}

    [[nodiscard]] io::WholeFileReadError error() const noexcept { return error_; }

private:
    io::WholeFileReadError error_;
};

// Bound and qualify the original database bytes, then delegate all schema and
// material semantics to MATDB. The returned database retains the original path
// and this operation does not save or rewrite it.
[[nodiscard]] ::matdb::MaterialDatabase load_database(const std::filesystem::path& path);

// Enforce GDS2GEO's database-wide naming contract for both loaded databases
// and callers supplying an already constructed native MATDB object. Read-only.
void require_unique_material_names(const ::matdb::MaterialDatabase& database);

// Canonical non-material Curve record reserved by newly generated libraries:
// id=1, name=EXCITATION, no properties/type/cross-section/optical model.
[[nodiscard]] bool is_excitation_reservation(const ::matdb::MaterialRecord& material) noexcept;

// Reserve id 1 in a never-used empty database (nextId=1), advancing nextId
// to 2. Existing records and historical allocation gaps are unchanged.
// Changes memory only. Generated batches use append_generated_materials.
void ensure_excitation_reservation(::matdb::MaterialDatabase& database);

// Plan an ordinary material's positive int32 ID. Fresh databases skip the
// reserved excitation ID; existing databases retain their allocation sequence.
[[nodiscard]] ::matdb::MaterialId planned_material_id(
    ::matdb::MaterialId first_id, std::size_t offset, bool reserve_excitation);

// Qualify names and append the planned batch through native MATDB allocation.
// Only a never-used empty database receives the reserved Curve 1 before the
// ordinary batch, including an empty batch. Existing databases retain their
// IDs/nextId, including a legacy ordinary material at id 1.
// Passing reserve_excitation=false starts a fresh material-only library at 1.
// Changes memory only; the caller owns the staging/publication transaction.
void append_generated_materials(
    ::matdb::MaterialDatabase& database, std::vector<::matdb::MaterialRecord>& generated,
    bool reserve_excitation = true);

// Name a batch before appending it. Each generated record must already carry
// its planned positive ID. Only names change; existing records are read-only.
// Reserve all original names, then distinguish collisions by dimension and
// Surface thickness, with ID suffixes as the deterministic final discriminator.
void name_generated_materials(
    std::vector<::matdb::MaterialRecord>& generated,
    const std::vector<::matdb::MaterialRecord>& existing = {});

// Write a separate model-local snapshot through native MATDB serialization.
// Preserve selected records, their IDs and the monotonic nextId, plus the
// canonical excitation reservation even when no GEO material references it.
// Arbitrary Curve records are not implicitly retained. The source is
// read-only; a missing requested ID or source/destination alias is an error.
// The destination must be caller-owned staging or protected by its write lock.
void write_material_subset(
    const std::filesystem::path& source,
    const std::set<std::int32_t>& material_codes,
    const std::filesystem::path& destination);

}  // namespace gds2geo::matdb_bridge
