#pragma once

#include "gds2geo/geoedit/topology.hpp"
#include <matdb/bundle.hpp>
#include <matdb/database.hpp>
#include <filesystem>
#include <map>
#include <stdexcept>
#include <string_view>

namespace gds2geo::material_bundle {

struct Data {
    ::matdb::MaterialLibrary materials;
    ::matdb::MaterialMapping mapping;
    double meters_per_unit{};
};

class MissingMappingEntity final : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

inline constexpr std::string_view via_volume_group_prefix{"GDS2GEO_VIA_MATERIAL_"};
using ViaVolumeMaterials = std::map<std::int32_t, ::matdb::MaterialId>;

// Newly generated GEO carries the nominal V role in reserved Physical Volume
// names. Earlier geometry keeps the equivalent dimension-3 assignment.
[[nodiscard]] ViaVolumeMaterials via_volumes(const ::matdb::MaterialMapping& mapping,
    const geoedit::Topology& topology);
void project_via_face_materials(::matdb::MaterialMapping& mapping, const geoedit::Topology& topology);

[[nodiscard]] double read_geo_dim(const std::filesystem::path& geo);
[[nodiscard]] Data load(const std::filesystem::path& geo);
void validate_topology(const ::matdb::MaterialMapping& mapping,
                       const geoedit::Topology& topology);
void validate_topology(const ::matdb::MaterialLibrary& materials,
                       const ::matdb::MaterialMapping& mapping,
                       const geoedit::Topology& topology);
// Origins are explicit producer derivations, never guesses from names/values.
// Original names affect only final definitions, never material IDs or instances.
[[nodiscard]] Data from_legacy(const ::matdb::MaterialDatabase& database,
    const geoedit::Topology& topology, double meters_per_unit,
    const std::map<::matdb::MaterialId, ::matdb::MaterialRecord>& origins = {},
    const std::map<::matdb::MaterialId, std::string>& original_names = {});

// Bind a private Physical bridge to independently evaluated final ungrouped CAD.
// Complete native geometric identity is mandatory; no spatial guessing/remapping.
// Consume the bridge so its Physical records can be cleared without a CAD copy.
[[nodiscard]] Data from_legacy(const ::matdb::MaterialDatabase& database,
    geoedit::Topology topology, const geoedit::Topology& final_topology, double meters_per_unit,
    const std::map<::matdb::MaterialId, ::matdb::MaterialRecord>& origins = {},
    const std::map<::matdb::MaterialId, std::string>& original_names = {});
[[nodiscard]] std::filesystem::path select_geo(const std::filesystem::path& directory);
void require_destination(const std::filesystem::path& directory,
                         const std::filesystem::path& model_name, bool shared_materials = false,
                         const std::filesystem::path& mapping_name = "mapping.json");
void require_no_shared_destination(const std::filesystem::path& directory);

} // namespace gds2geo::material_bundle
