#include "gds2geo/matdb/bundle.hpp"
#include "gds2geo/geoedit/native.hpp"
#include "gds2geo/io/file_read.hpp"
#include "gds2geo/io/file_set_write.hpp"
#include "gds2geo/io/path_safety.hpp"
#include "../mesh/direct_geo_source.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <cstdlib>
#include <set>
#include <stdexcept>
#include <tuple>

namespace gds2geo::material_bundle {
namespace {
void require(bool value, const std::string& message) {
    if (!value) throw std::runtime_error("material bundle: " + message);
}
void require_model_name(const std::filesystem::path& name) {
    auto stem = name.stem().u8string();
    std::transform(stem.begin(),stem.end(),stem.begin(),
        [](unsigned char c) { return c >= 'A' && c <= 'Z' ? static_cast<char>(c-'A'+'a') : static_cast<char>(c); });
    require(stem != "materials" && stem != "mapping", "materials and mapping are reserved model names");
}
::matdb::MaterialDimension dimension(int value) {
    return value == 3 ? ::matdb::MaterialDimension::Volume :
        value == 2 ? ::matdb::MaterialDimension::Surface : ::matdb::MaterialDimension::Curve;
}
bool is_via_volume(const ::matdb::EntityAssignment& assignment) {
    return assignment.dimension == 3 && assignment.type == ::matdb::MaterialType::Via;
}

void name_definitions(std::map<::matdb::MaterialId, ::matdb::MaterialDefinition>& definitions,
                      const std::map<::matdb::MaterialId, std::string>& original_names) {
    const auto preferred = [&](const auto& definition) -> const std::string& {
        const auto original = original_names.find(definition.id);
        return original == original_names.end() ? definition.name : original->second;
    };
    std::set<std::string> reserved;
    std::map<std::string, ::matdb::MaterialId> owners;
    // Reserve every real name first, including names resembling our candidates.
    // An unchanged definition owns its name before any renamed derived record.
    for (const auto& item : definitions) {
        const auto& name = preferred(item.second);
        reserved.insert(name);
        const auto owner = owners.emplace(name, item.first);
        if (!owner.second && item.second.name == name &&
            definitions.at(owner.first->second).name != name)
            owner.first->second = item.first;
    }
    for (auto& item : definitions) {
        auto name = preferred(item.second);
        if (owners.at(name) != item.first) {
            const auto base = name + "__id" + std::to_string(item.first);
            name = base;
            std::size_t suffix = 2;
            while (reserved.count(name)) name = base + "_" + std::to_string(suffix++);
            reserved.insert(name);
        }
        item.second.name = std::move(name);
    }
}
}

double read_geo_dim(const std::filesystem::path& geo) {
    io::require_plain_path_chain(geo, "geometry input");
    const auto bytes = io::read_whole_file(geo, 1024ULL*1024ULL*1024ULL);
    require(bytes.succeeded(), "cannot read geometry");
    const auto dim = mesh::detail::require_self_contained_geo(bytes.as_string_view());
    require(dim.has_value(), "GEO requires an explicit dim = <meters per unit>; (legacy // dim = <value> is also supported)");
    return *dim;
}

Data load(const std::filesystem::path& geo) {
    Data data;
    data.meters_per_unit = read_geo_dim(geo);
    const auto directory = geo.parent_path();
    for (const auto* name : {"materials.json", "mapping.json"})
        io::require_plain_path_chain(directory / name, "material bundle input");
    data.materials = ::matdb::load_materials(directory / "materials.json");
    data.mapping = ::matdb::load_mapping(directory / "mapping.json", data.meters_per_unit);
    data.mapping.validate(data.materials);
    return data;
}

ViaVolumeMaterials via_volumes(const ::matdb::MaterialMapping& mapping, const geoedit::Topology& topology) {
    std::map<std::int32_t, ::matdb::MaterialId> groups;
    for (const auto& group : topology.physical_names) {
        const std::string_view name = group.second;
        // A CSV Surface selection may have any legal layer name, including
        // this prefix. The reserved Via CAD marker belongs to dimension 3.
        if (group.first.first == 2) continue;
        if (name.substr(0, via_volume_group_prefix.size()) != via_volume_group_prefix) continue;
        const auto id = name.substr(via_volume_group_prefix.size());
        ::matdb::MaterialId material{};
        const auto parsed = std::from_chars(id.data(), id.data() + id.size(), material);
        require(group.first.first == 3 && !id.empty() && id.front() != '0' &&
                parsed.ec == std::errc{} && parsed.ptr == id.data() + id.size() && material != 0,
                "invalid reserved Via Physical Volume name");
        groups.emplace(group.first.second, material);
    }

    ViaVolumeMaterials vias;
    if (!groups.empty()) {
        std::set<std::int32_t> present_groups;
        for (const auto& entity : topology.entities) {
            if (entity.first.first != 3) continue;
            for (const auto physical : entity.second.physical) {
                const auto group = groups.find(physical);
                if (group == groups.end()) continue;
                require(vias.emplace(entity.first.second, group->second).second,
                    "CAD Volume has multiple reserved Via groups");
                present_groups.insert(physical);
            }
        }
        require(present_groups.size() == groups.size(), "reserved Via group has no CAD Volume");
    }
    for (const auto& assignment : mapping.entities) {
        if (assignment.dimension != 3) continue;
        const auto marker = vias.find(assignment.id);
        if (marker != vias.end()) {
            require(is_via_volume(assignment) && assignment.material_id == marker->second,
                "Volume mapping conflicts with its CAD Via group");
        } else if (is_via_volume(assignment)) {
            if (topology.entities.count({3, assignment.id}) != 1U)
                throw MissingMappingEntity("material bundle: Via Volume is absent from CAD");
            vias.emplace(assignment.id, assignment.material_id);
        }
    }
    return vias;
}

void project_via_face_materials(::matdb::MaterialMapping& mapping, const geoedit::Topology& topology) {
    ViaVolumeMaterials source_vias;
    std::set<std::int32_t> bound_faces;
    for (const auto& assignment : mapping.entities) {
        if (assignment.dimension == 2) bound_faces.insert(assignment.id);
        if (is_via_volume(assignment)) source_vias.emplace(assignment.id, assignment.material_id);
    }
    if (source_vias.empty()) return;

    auto& entities = mapping.entities;
    entities.erase(std::remove_if(entities.begin(), entities.end(), is_via_volume), entities.end());
    // The ordered map visits the smallest source CAD Volume tag first.
    // Existing direct face bindings have already claimed their IDs.
    for (const auto& via : source_vias) {
        const auto& boundary = topology.entities.at({3, via.first}).boundary;
        require(!boundary.empty(), "Via Volume has no CAD boundary");
        for (const auto oriented : boundary) {
            const auto face = std::abs(oriented);
            if (bound_faces.insert(face).second)
                entities.push_back({2, face, via.second, ::matdb::MaterialType::Via, {}, {}, {}, {}});
        }
    }
    std::sort(entities.begin(), entities.end(), [](const auto& first, const auto& second) {
        return std::tie(first.dimension, first.id) < std::tie(second.dimension, second.id);
    });
}

namespace {
void validate_entity_coverage(const ::matdb::MaterialMapping& mapping, const geoedit::Topology& topology,
                              const std::map<std::int32_t, ::matdb::MaterialId>& vias) {
    std::set<geoedit::EntityKey> keys;
    for (const auto& assignment : mapping.entities) {
        const geoedit::EntityKey key{assignment.dimension, assignment.id};
        if (topology.entities.count(key) != 1U)
            throw MissingMappingEntity("material bundle: mapping references an absent geometry entity");
        keys.insert(key);
    }
    for (const auto& entity : topology.entities) {
        if (entity.first.first != 3 || keys.count(entity.first)) continue;
        require(vias.count(entity.first.second) != 0U, "every non-via Volume requires an explicit material mapping");
        require(!entity.second.boundary.empty(), "via Volume has no CAD boundary");
        for (const auto signed_face : entity.second.boundary)
            require(keys.count({2, std::abs(signed_face)}) != 0U,
                    "every boundary face of a via Volume requires a material mapping");
    }
}
} // namespace

void validate_topology(const ::matdb::MaterialMapping& mapping, const geoedit::Topology& topology) {
    mapping.validate();
    validate_entity_coverage(mapping, topology, via_volumes(mapping, topology));
}

void validate_topology(const ::matdb::MaterialLibrary& materials,
                       const ::matdb::MaterialMapping& mapping,
                       const geoedit::Topology& topology) {
    mapping.validate(materials);
    const auto vias = via_volumes(mapping, topology);
    validate_entity_coverage(mapping, topology, vias);
    if (!vias.empty()) {
        std::set<::matdb::MaterialId> ids;
        for (const auto& definition : materials.materials) ids.insert(definition.id);
        for (const auto& via : vias)
            require(ids.count(via.second) != 0U, "via Volume references an unknown material ID");
    }
}

Data from_legacy(const ::matdb::MaterialDatabase& database,
    const geoedit::Topology& topology, double meters_per_unit,
    const std::map<::matdb::MaterialId, ::matdb::MaterialRecord>& origins,
    const std::map<::matdb::MaterialId, std::string>& original_names) {
    Data data;
    data.meters_per_unit = meters_per_unit;
    require(std::isfinite(meters_per_unit) && meters_per_unit > 0, "invalid geometry dim");
    data.mapping.meters_per_unit = meters_per_unit;
    std::map<::matdb::MaterialId, ::matdb::MaterialDefinition> definitions;
    for (const auto& entity : topology.entities) {
        if (entity.first.first == 0) continue;
        const ::matdb::MaterialRecord* record{};
        for (const auto physical : entity.second.physical) {
            const auto* candidate = database.find(static_cast<::matdb::MaterialId>(physical), dimension(entity.first.first));
            if (!candidate) continue; // Boundary/selection Physical groups are not materials.
            require(record == nullptr || record->id == candidate->id, "entity has conflicting source materials");
            record = candidate;
        }
        if (!record) {
            require(entity.first.first != 3, "source Volume has no material");
            continue;
        }
        ::matdb::EntityAssignment assignment;
        assignment.dimension = entity.first.first;
        assignment.id = entity.first.second;
        assignment.material_id = record->id;
        assignment.type = record->type;
        assignment.thickness = record->thickness;
        assignment.thickness_unit = record->thickness_unit;
        assignment.width = record->width;
        assignment.width_unit = record->width_unit;
        const auto origin = origins.find(record->id);
        const auto& definition = origin == origins.end() ? *record : origin->second;
        if (origin != origins.end()) {
            require(nlohmann::json(record->properties) == nlohmann::json(definition.properties),
                    "derived material properties differ from their origin");
            const auto old_optical = nlohmann::json(*record).value("optical", nlohmann::json{});
            const auto new_optical = nlohmann::json(definition).value("optical", nlohmann::json{});
            require(old_optical == new_optical, "derived material optical data differ from their origin");
        }
        assignment.material_id = definition.id;
        ::matdb::MaterialDefinition converted;
        converted.id = definition.id;
        converted.name = definition.name;
        converted.properties = definition.properties;
        converted.optical = definition.optical;
        const auto inserted = definitions.emplace(converted.id, converted);
        require(inserted.second || nlohmann::json(inserted.first->second) == nlohmann::json(converted),
                "conflicting definitions for the same material ID");
        data.mapping.entities.push_back(std::move(assignment));
    }
    name_definitions(definitions, original_names);
    for (auto& item : definitions) data.materials.materials.push_back(std::move(item.second));
    // Private Physical names are user-supplied MATDB names. Only the released
    // GEO can carry the reserved CAD role names.
    data.mapping.validate(data.materials);
    validate_entity_coverage(data.mapping, topology, {});
    return data;
}

Data from_legacy(const ::matdb::MaterialDatabase& database,
    geoedit::Topology topology, const geoedit::Topology& final_topology, double meters_per_unit,
    const std::map<::matdb::MaterialId, ::matdb::MaterialRecord>& origins,
    const std::map<::matdb::MaterialId, std::string>& original_names) {
    auto data = from_legacy(database, topology, meters_per_unit, origins, original_names);
    topology.physical_names.clear();
    for (auto& entity : topology.entities) entity.second.physical.clear();
    geoedit::verify_native_roundtrip(topology, final_topology);
    validate_topology(data.materials, data.mapping, final_topology);
    return data;
}

std::filesystem::path select_geo(const std::filesystem::path& directory) {
    io::require_plain_path_chain(directory, "geometry directory");
    require(std::filesystem::is_directory(directory), "geometry input must be a directory");
    std::filesystem::path found;
    for (const auto& entry : std::filesystem::directory_iterator(directory)) {
        if (entry.path().extension() != ".geo") continue;
        require(found.empty(), "keep exactly one GEO in a material trio directory");
        found = entry.path().filename();
    }
    require(!found.empty(), "geometry trio has no GEO");
    require_model_name(found);
    auto legacy_metadata = found;
    legacy_metadata.replace_extension(".json");
    require(!std::filesystem::exists(directory / "matdb.json") &&
            !std::filesystem::exists(directory / legacy_metadata),
            "mixed legacy and material-trio input; use separate complete directories");
    return found;
}

void require_destination(const std::filesystem::path& directory,
                         const std::filesystem::path& model_name, bool shared_materials,
                         const std::filesystem::path& mapping_name) {
    require_model_name(model_name);
    io::require_plain_path_chain(directory, shared_materials ? "shared material destination" : "material trio destination");
    if (!std::filesystem::exists(directory)) return;
    require(std::filesystem::is_directory(directory), "output must be a directory");
    if (shared_materials) io::require_no_pending_file_set_transaction(directory);
    std::size_t count{};
    for (const auto& name : {model_name, mapping_name, std::filesystem::path{"materials.json"}}) {
        const auto path = directory / name;
        io::require_plain_path_chain(path, shared_materials ? "shared material destination file" : "material trio destination file");
        if (std::filesystem::exists(path)) {
            require(std::filesystem::is_regular_file(path), "output must be a regular file");
            require(!shared_materials || name != "materials.json",
                    "local materials.json exists; choose a new directory for shared materials");
            ++count;
        }
    }
    if (shared_materials) {
        require(count == 0U || count == 2U,
                "incomplete shared output pair; preserve it and choose a new directory");
    } else {
        require(count == 0U || count == 3U, "incomplete output trio; preserve it and choose a new directory");
    }
    auto metadata = model_name;
    metadata.replace_extension(".json");
    const auto legacy_exists = [&](const std::filesystem::path& name) {
        const auto path = directory / name;
        return shared_materials ? std::filesystem::exists(std::filesystem::symlink_status(path))
                                : std::filesystem::exists(path);
    };
    require(!legacy_exists("matdb.json"), shared_materials
            ? "legacy output exists; choose a new shared output directory"
            : "legacy output exists; choose a new directory for the material trio");
    require(!legacy_exists(metadata), shared_materials
            ? "legacy model metadata exists; choose a new shared output directory"
            : "legacy model metadata exists; choose a new trio directory");
    for (const auto& entry : std::filesystem::directory_iterator(directory)) {
        auto filename = entry.path().filename().u8string();
        std::transform(filename.begin(), filename.end(), filename.begin(),
            [](unsigned char c) { return c >= 'A' && c <= 'Z' ? static_cast<char>(c-'A'+'a') : static_cast<char>(c); });
        const auto extension = std::filesystem::u8path(filename).extension();
        if (shared_materials && extension == ".msh") {
            io::require_plain_path_chain(entry.path(), "existing mesh path");
            require(std::filesystem::is_regular_file(entry.symlink_status()), "existing MSH must be a regular file");
            continue;
        }
        require((extension != ".geo" && extension != ".msh") || entry.path().filename() == model_name,
                "another GEO or MSH exists in the destination");
        require(filename.size() < 9U || filename.substr(filename.size()-9U) != ".msh.json", shared_materials
                ? "legacy mesh receipt exists; choose a new shared output directory"
                : "legacy mesh receipt exists; choose a new trio directory");
        if (shared_materials) {
            require(filename != "model.json" && filename != "em.json" && filename != "thermal.json" &&
                    filename != "model.mesh.json", "legacy model metadata exists; choose a new shared output directory");
        }
    }
}

void require_no_shared_destination(const std::filesystem::path& directory) {
    const auto mapping = std::filesystem::symlink_status(directory / "mapping.json");
    if (!std::filesystem::exists(mapping) || std::filesystem::exists(directory / "materials.json") ||
        std::filesystem::is_regular_file(directory / "matdb.json")) return;
    // A standalone mapping is not evidence that the directory is an existing
    // shared geometry package. The GEO can have any supported target filename.
    for (const auto& entry : std::filesystem::directory_iterator(directory))
        require(entry.path().extension() != ".geo", "shared material output exists; choose a separate directory");
}

} // namespace gds2geo::material_bundle
