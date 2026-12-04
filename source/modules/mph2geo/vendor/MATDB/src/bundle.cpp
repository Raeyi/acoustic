#include "matdb/bundle.hpp"
#include "json_read.hpp"
#include "portable_json.hpp"
#include "property_units.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <limits>
#include <set>
#include <sstream>
#include <string_view>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace matdb {
namespace {
using Json = nlohmann::json;
constexpr std::size_t maximum_bytes = 64U * 1024U * 1024U;
constexpr std::size_t maximum_entities = 1000000U;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::invalid_argument(message);
}

void fields(const Json& document, std::initializer_list<std::string_view> required,
            std::initializer_list<std::string_view> optional = {}) {
    require(document.is_object(), "expected a JSON object");
    for (const auto key : required)
        require(document.contains(std::string(key)), "missing field " + std::string(key));
    for (auto it = document.begin(); it != document.end(); ++it) {
        const std::string_view key{it.key()};
        require(std::find(required.begin(), required.end(), key) != required.end() ||
                std::find(optional.begin(), optional.end(), key) != optional.end(),
                "unknown field " + it.key());
    }
}

MaterialId identifier(const Json& value, MaterialId maximum = std::numeric_limits<MaterialId>::max()) {
    require(value.is_number_integer() && (!value.is_number_unsigned() ? value.get<std::int64_t>() > 0 : value.get<MaterialId>() > 0),
            "identifier must be a positive integer");
    const auto result = value.get<MaterialId>();
    require(result <= maximum, "identifier exceeds supported range");
    return result;
}

void string_value(const std::string& value, const char* label, std::size_t maximum = 1024U) {
    require(!value.empty() && value.size() <= maximum && value.find('\0') == std::string::npos,
            std::string(label) + " must be nonempty bounded text without NUL");
}

void version(const Json& root, int expected) {
    require(root.at("schemaVersion").is_number_integer() && root.at("schemaVersion") == expected,
            "unsupported portable schemaVersion");
}

void array_limit(const Json& value, std::size_t maximum, const char* label) {
    require(value.is_array() && value.size() <= maximum, std::string(label) + " must be a bounded array");
}

MaterialProperty decode_property(const Json& json) {
    fields(json, {"unit", "model"});
    require(json.at("unit").is_string(), "property unit must be a string");
    const auto& model = json.at("model");
    require(model.is_object() && model.contains("type") && model.at("type").is_string(),
            "property model requires a string type");
    const auto type = property_model_from_string(model.at("type").get<std::string>());
    if (type == PropertyModel::Constant) {
        fields(model, {"type", "value"}, {"validMinK", "validMaxK"});
        require(model.at("value").is_number() || model.at("value").is_object(),
                "constant value must be a number or XYZ object");
    } else {
        fields(model, {"type", "coefficients"}, {"fitOffsetK", "fitScaleK", "validMinK", "validMaxK", "points"});
        array_limit(model.at("coefficients"), 1024U, "coefficients");
        for (const auto& value : model.at("coefficients"))
            require(value.is_number(), "coefficients must be numbers");
        if (model.contains("points")) {
            array_limit(model.at("points"), 1000000U, "points");
            for (const auto& point : model.at("points")) {
                fields(point, {"temperatureK", "value"});
                require(point.at("temperatureK").is_number() && point.at("value").is_number(),
                    "sample temperature and value must be numbers");
            }
        }
    }
    for (const auto* key : {"fitOffsetK", "fitScaleK", "validMinK", "validMaxK"})
        if (model.contains(key)) require(model.at(key).is_number(), std::string(key) + " must be a number");
    auto native = model;
    native.erase("type");
    native["model"] = to_string(type);
    native["unit"] = json.at("unit");
    return native.get<MaterialProperty>();
}

void size_value(const std::optional<double>& value, const std::string& unit, const char* label) {
    if (!value) { require(unit.empty(), std::string(label) + " unit without value"); return; }
    require(std::isfinite(*value) && *value > 0, std::string(label) + " must be positive finite");
    require(unit == "nm" || unit == "um" || unit == "mm" || unit == "m",
        std::string(label) + " unit must be nm, um, mm or m");
}

void read_size(const Json& root, const char* key, std::optional<double>& value, std::string& unit) {
    if (!root.contains(key)) return;
    const auto& item = root.at(key);
    fields(item, {"value", "unit"});
    require(item.at("value").is_number() && item.at("unit").is_string(), "invalid cross-section value/unit");
    value = item.at("value").get<double>();
    unit = item.at("unit").get<std::string>();
}

double thickness_scale(const std::string& unit) {
    if (unit == "nm") return 1e-9;
    if (unit == "um") return 1e-6;
    if (unit == "mm") return 1e-3;
    require(unit == "m", "thickness unit must be nm, um, mm or m");
    return 1.0;
}

double converted_thickness(double value, double source_dim, double target_dim) {
    const auto wide = static_cast<long double>(value) * source_dim / target_dim;
    require(std::isfinite(wide) && wide > 0 && wide <= std::numeric_limits<double>::max(),
        "converted thickness must be positive finite and representable");
    const auto converted = static_cast<double>(wide);
    require(std::isfinite(converted) && converted > 0,
        "converted thickness must be positive finite and representable");
    return converted;
}

MaterialMapping decode_mapping(const Json& json, std::optional<double> meters_per_unit) {
    fields(json, {"schemaVersion", "entities"});
    require(json.at("schemaVersion").is_number_integer() &&
            (json.at("schemaVersion") == 1 || json.at("schemaVersion") == MaterialMapping::kSchemaVersion),
            "unsupported portable schemaVersion");
    MaterialMapping parsed;
    parsed.serialization_schema_version = json.at("schemaVersion").get<int>();
    parsed.meters_per_unit = meters_per_unit;
    // Check the context before converting any numeric thickness.
    parsed.validate();
    array_limit(json.at("entities"), maximum_entities, "entities");
    for (const auto& item : json.at("entities")) {
        auto explicit_assignment = item;
        if (parsed.serialization_schema_version == 2 && item.contains("thickness")) {
            require(item.at("thickness").is_number(), "schema 2 thickness must be a number");
            const auto value = item.at("thickness").get<double>();
            require(std::isfinite(value) && value > 0, "thickness must be positive finite");
            explicit_assignment["thickness"] = {{"value", converted_thickness(value, *meters_per_unit, 1.0)}, {"unit", "m"}};
        }
        parsed.entities.push_back(explicit_assignment.get<EntityAssignment>());
    }
    parsed.validate();
    return parsed;
}

} // namespace

Json detail::encode_portable_property(const MaterialProperty& property) {
    Json model = property;
    model["type"] = model.at("model");
    model.erase("model");
    model.erase("unit");
    return {{"unit", property.unit}, {"model", std::move(model)}};
}

Json detail::read_json_document(const std::filesystem::path& path) {
    require(!path.empty(), "JSON path must not be empty");
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot open JSON file: " + path.u8string());
    std::string bytes;
    std::array<char,8192> block{};
    while (input) {
        input.read(block.data(), static_cast<std::streamsize>(block.size()));
        const auto count = static_cast<std::size_t>(input.gcount());
        require(count <= maximum_bytes-bytes.size(), "material bundle JSON exceeds 64 MiB");
        bytes.append(block.data(), count);
    }
    if (!input.eof()) throw std::runtime_error("failed while reading material bundle JSON");
    require(bytes.find('\0') == std::string::npos, "material bundle JSON contains a raw NUL byte");
    std::istringstream snapshot(bytes);
    return read_unique_json(snapshot);
}

void detail::write_json_document(const Json& document, const std::filesystem::path& path) {
    require(!path.empty() && !path.filename().empty(), "JSON destination must name a file");
    const auto bytes = document.dump(2) + '\n';
    require(bytes.size() <= maximum_bytes, "material bundle JSON exceeds 64 MiB");
    auto parent = path.parent_path();
    if (parent.empty()) parent = ".";
    std::filesystem::create_directories(parent);
    std::filesystem::path staging;
    const auto nonce = std::chrono::steady_clock::now().time_since_epoch().count();
    for (int attempt = 0; attempt < 100; ++attempt) {
        auto candidate = parent / path.filename();
        candidate += ".pending." + std::to_string(nonce) + "." + std::to_string(attempt);
        if (std::filesystem::create_directory(candidate)) { staging = std::move(candidate); break; }
    }
    if (staging.empty()) throw std::runtime_error("cannot create private JSON staging directory");
    const auto temporary = staging / "document.json";
    try {
        {
            std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
            if (!output) throw std::runtime_error("cannot create staged bundle JSON");
            output.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
            output.flush();
            if (!output) throw std::runtime_error("failed writing staged bundle JSON");
            output.close();
            if (!output) throw std::runtime_error("failed closing staged bundle JSON");
        }
#ifdef _WIN32
        if (!MoveFileExW(temporary.c_str(), path.c_str(), MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH))
            throw std::runtime_error("failed replacing bundle JSON (Windows error " + std::to_string(GetLastError()) + ")");
#else
        std::filesystem::rename(temporary, path);
#endif
        std::error_code ignored;
        std::filesystem::remove(staging, ignored);
    } catch (...) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
        std::filesystem::remove(staging, ignored);
        throw;
    }
}

void MaterialDefinition::validate() const {
    require(id > 0, "material id must be positive");
    string_value(name, "material name");
    require(properties.size() <= 256U, "too many material properties");
    for (const auto& entry : properties) {
        string_value(entry.first, "property name", 128U);
        entry.second.validate(entry.first);
        require(entry.second.coefficients.size() <= 1024U, "too many coefficients");
        require(!entry.second.samples || entry.second.samples->size() <= 1000000U, "too many samples");
        string_value(entry.second.unit, "property unit", 128U);
        detail::validate_standard_property_unit(entry.first, entry.second.unit);
    }
    if (optical) optical->validate();
}

void MaterialLibrary::validate() const {
    require(materials.size() <= detail::maximum_materials, "too many material definitions");
    std::set<MaterialId> ids;
    for (const auto& material : materials) {
        material.validate();
        require(ids.insert(material.id).second, "duplicate material id");
    }
}

const MaterialDefinition* MaterialLibrary::find(MaterialId id) const noexcept {
    const auto it = std::find_if(materials.begin(), materials.end(), [id](const auto& material) { return material.id == id; });
    return it == materials.end() ? nullptr : &*it;
}

void EntityAssignment::validate() const {
    require(dimension >= 1 && dimension <= 3 && id > 0 && material_id > 0, "invalid entity/material identity");
    if (type) static_cast<void>(to_string(*type));
    size_value(thickness, thickness_unit, "thickness");
    size_value(width, width_unit, "width");
    require(dimension != 3 || (!thickness && !width), "Volume assignment cannot have a cross-section");
    require(dimension == 1 || !width, "width requires a Curve assignment");
    if (dimension == 1) {
        const bool conductor = type == MaterialType::Conductor || type == MaterialType::Via;
        require(!(conductor || thickness || width) || (thickness && width), "Curve cross-section requires width and thickness");
    }
}

void MaterialMapping::validate() const {
    require(serialization_schema_version == 1 || serialization_schema_version == kSchemaVersion,
        "unsupported portable schemaVersion");
    if (meters_per_unit) require(std::isfinite(*meters_per_unit) && *meters_per_unit > 0,
        "geometry/mesh dim must be positive finite");
    require(serialization_schema_version != 2 || meters_per_unit.has_value(),
        "mapping schema 2 requires the paired GEO/MSH dim");
    require(entities.size() <= maximum_entities, "too many material entity assignments");
    std::set<std::pair<int,std::int32_t>> keys;
    for (const auto& assignment : entities) {
        assignment.validate();
        require(keys.emplace(assignment.dimension, assignment.id).second, "duplicate material entity assignment");
    }
}

void MaterialMapping::validate(const MaterialLibrary& library) const {
    validate(); library.validate();
    std::set<MaterialId> ids;
    for (const auto& material : library.materials) ids.insert(material.id);
    for (const auto& entity : entities)
        require(ids.count(entity.material_id) != 0, "mapping references an unknown material id");
}

const EntityAssignment* MaterialMapping::find(int dimension, std::int32_t id) const noexcept {
    const auto it = std::find_if(entities.begin(), entities.end(), [dimension,id](const auto& assignment) {
        return assignment.dimension == dimension && assignment.id == id;
    });
    return it == entities.end() ? nullptr : &*it;
}

void to_json(Json& json, const MaterialDefinition& material) {
    material.validate();
    Json properties = Json::object();
    for (const auto& entry : material.properties)
        properties[entry.first] = detail::encode_portable_property(entry.second);
    json = {{"id", material.id}, {"name", material.name}, {"properties", std::move(properties)}};
    if (material.optical) json["optical"] = *material.optical;
}

void from_json(const Json& json, MaterialDefinition& material) {
    fields(json, {"id", "name", "properties"}, {"optical"});
    MaterialDefinition parsed;
    parsed.id = identifier(json.at("id"));
    require(json.at("name").is_string(), "material name must be a string");
    parsed.name = json.at("name").get<std::string>();
    require(json.at("properties").is_object() && json.at("properties").size() <= 256U, "properties must be a bounded object");
    for (auto it = json.at("properties").begin(); it != json.at("properties").end(); ++it)
        parsed.properties.emplace(it.key(), decode_property(it.value()));
    if (json.contains("optical")) parsed.optical = json.at("optical").get<OpticalModel>();
    parsed.validate(); material = std::move(parsed);
}

void to_json(Json& json, const MaterialLibrary& library) {
    library.validate();
    json = {{"schemaVersion", MaterialLibrary::kSchemaVersion}, {"materials", library.materials}};
}

void from_json(const Json& json, MaterialLibrary& library) {
    fields(json, {"schemaVersion", "materials"}); version(json, MaterialLibrary::kSchemaVersion);
    array_limit(json.at("materials"), detail::maximum_materials, "materials");
    MaterialLibrary parsed;
    parsed.materials = json.at("materials").get<std::vector<MaterialDefinition>>();
    parsed.validate(); library = std::move(parsed);
}

void to_json(Json& json, const EntityAssignment& assignment) {
    assignment.validate();
    json = {{"dimension", assignment.dimension}, {"id", assignment.id}, {"materialId", assignment.material_id}};
    if (assignment.type) json["type"] = to_string(*assignment.type);
    if (assignment.thickness) json["thickness"] = {{"value",*assignment.thickness},{"unit",assignment.thickness_unit}};
    if (assignment.width) json["width"] = {{"value",*assignment.width},{"unit",assignment.width_unit}};
}

void from_json(const Json& json, EntityAssignment& assignment) {
    fields(json, {"dimension", "id", "materialId"}, {"type", "thickness", "width"});
    EntityAssignment parsed;
    parsed.dimension = static_cast<int>(identifier(json.at("dimension"),3));
    parsed.id = static_cast<std::int32_t>(identifier(json.at("id"),std::numeric_limits<std::int32_t>::max()));
    parsed.material_id = identifier(json.at("materialId"));
    if (json.contains("type")) {
        require(json.at("type").is_string(), "assignment type must be a string");
        parsed.type = material_type_from_string(json.at("type").get<std::string>());
    }
    read_size(json, "thickness", parsed.thickness, parsed.thickness_unit);
    read_size(json, "width", parsed.width, parsed.width_unit);
    parsed.validate(); assignment = std::move(parsed);
}

void to_json(Json& json, const MaterialMapping& mapping) {
    mapping.validate();
    Json entities = Json::array();
    for (const auto& assignment : mapping.entities) {
        Json encoded = assignment;
        if (mapping.serialization_schema_version == 2 && assignment.thickness) {
            // A schema 2 output must also be readable in the explicit-metre
            // runtime representation, even when the coordinate ratio fits.
            static_cast<void>(converted_thickness(*assignment.thickness,
                thickness_scale(assignment.thickness_unit), 1.0));
            encoded["thickness"] = converted_thickness(*assignment.thickness,
                thickness_scale(assignment.thickness_unit), *mapping.meters_per_unit);
        }
        entities.push_back(std::move(encoded));
    }
    json = {{"schemaVersion", mapping.serialization_schema_version}, {"entities", std::move(entities)}};
}

void from_json(const Json& json, MaterialMapping& mapping) {
    mapping = decode_mapping(json, std::nullopt);
}

MaterialLibrary load_materials(const std::filesystem::path& path) {
    return detail::read_json_document(path).get<MaterialLibrary>();
}
MaterialMapping parse_mapping(const Json& json, double meters_per_unit) { return decode_mapping(json, meters_per_unit); }
MaterialMapping load_mapping(const std::filesystem::path& path, std::optional<double> meters_per_unit) {
    return decode_mapping(detail::read_json_document(path), meters_per_unit);
}
void save_materials(const MaterialLibrary& library, const std::filesystem::path& path) {
    detail::write_json_document(Json(library), path);
}
void save_mapping(const MaterialMapping& mapping, const std::filesystem::path& path) {
    detail::write_json_document(Json(mapping), path);
}

} // namespace matdb
