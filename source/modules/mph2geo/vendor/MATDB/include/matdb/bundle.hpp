#pragma once

#include "matdb/model.hpp"

#include <filesystem>

namespace matdb {

// Portable material definitions contain no geometric dimension or cross-section.
struct MaterialDefinition {
    MaterialId id{};
    std::string name;
    std::map<std::string, MaterialProperty> properties;
    std::optional<OpticalModel> optical;
    void validate() const;
};

struct MaterialLibrary {
    static constexpr int kSchemaVersion = 2;
    std::vector<MaterialDefinition> materials;
    void validate() const;
    // Convenience linear search; consumers walking mesh elements should build
    // a single ID index once from the validated library/mapping snapshot.
    const MaterialDefinition* find(MaterialId id) const noexcept;
};

struct EntityAssignment {
    int dimension{};
    std::int32_t id{};
    MaterialId material_id{};
    std::optional<MaterialType> type;
    std::optional<double> thickness;
    std::string thickness_unit;
    std::optional<double> width;
    std::string width_unit;
    void validate() const;
};

struct MaterialMapping {
    static constexpr int kSchemaVersion = 2;
    std::vector<EntityAssignment> entities;
    // Schema 1 retains explicit thickness units when an old mapping is saved.
    int serialization_schema_version{kSchemaVersion};
    // Runtime binding to the paired GEO/MSH dim; never written into mapping.json.
    std::optional<double> meters_per_unit;
    void validate() const;
    void validate(const MaterialLibrary& library) const;
    const EntityAssignment* find(int dimension, std::int32_t id) const noexcept;
};

// Bounded JSON input rejects duplicate decoded keys and unknown fields.
MaterialLibrary load_materials(const std::filesystem::path& path);
// Schema 2 requires a positive finite dim from the actual paired geometry/mesh.
// Its numeric thickness is decoded into explicit metres in EntityAssignment.
// Schema 1 remains readable without dim and retains its explicit-unit encoding.
MaterialMapping parse_mapping(const nlohmann::json& json, double meters_per_unit);
MaterialMapping load_mapping(const std::filesystem::path& path,
                             std::optional<double> meters_per_unit = std::nullopt);
// Each save is atomic for one file. Callers publishing a bundle must stage and
// commit the whole file set through their own transaction/locking mechanism.
void save_materials(const MaterialLibrary& library, const std::filesystem::path& path);
void save_mapping(const MaterialMapping& mapping, const std::filesystem::path& path);

void to_json(nlohmann::json& json, const MaterialDefinition& material);
void from_json(const nlohmann::json& json, MaterialDefinition& material);
void to_json(nlohmann::json& json, const MaterialLibrary& library);
void from_json(const nlohmann::json& json, MaterialLibrary& library);
void to_json(nlohmann::json& json, const EntityAssignment& assignment);
void from_json(const nlohmann::json& json, EntityAssignment& assignment);
void to_json(nlohmann::json& json, const MaterialMapping& mapping);
void from_json(const nlohmann::json& json, MaterialMapping& mapping);

} // namespace matdb
