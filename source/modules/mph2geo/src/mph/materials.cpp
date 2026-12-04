#include "gds2geo/mph/materials.hpp"

#include "gds2geo/crypto/sha256.hpp"
#include "gds2geo/detail/source_decimal.hpp"
#include "gds2geo/detail/terminal_text.hpp"
#include "gds2geo/io/path_safety.hpp"
#include "gds2geo/matdb/bundle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <utility>

namespace gds2geo::mph {
namespace {

using Json = nlohmann::json;
namespace decimal = gds2geo::detail::source_decimal;
constexpr std::size_t maximum_materials = 100'000U;
constexpr std::size_t maximum_entities = 1'000'000U;
constexpr std::size_t maximum_properties = 1024U;
constexpr std::string_view whitespace = " \t\r\n";

void require(bool condition, const std::string& reason) {
    if (!condition) throw std::invalid_argument(reason);
}

const Json& array(const Json& value, std::size_t maximum, const char* description) {
    require(value.is_array() && value.size() <= maximum,
            std::string(description) + " must be a bounded array");
    return value;
}

const std::string& text(const Json& value, std::size_t maximum, const char* description) {
    require(value.is_string(), std::string(description) + " must be text");
    const auto& result = value.get_ref<const std::string&>();
    require(!result.empty() && result.size() <= maximum && result.find('\0') == std::string::npos,
            std::string(description) + " must be nonempty bounded text without NUL");
    return result;
}

std::int32_t positive_tag(const Json& value, const char* description) {
    const auto permitted = value.is_number_integer() &&
                           (!value.is_number_unsigned() ? value.get<std::int64_t>() > 0 :
                                                           value.get<std::uint64_t>() > 0) &&
                           value.get<std::uint64_t>() <=
                               static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max());
    require(permitted, std::string(description) + " must be a positive int32");
    return value.get<std::int32_t>();
}

struct PropertySpec {
    std::string_view source;
    const char* name;
    std::string_view unit;
    bool tensor{};
};

// COMSOL's stored property names and MATDB's portable standard keys. A
// nonstandard output needs an explicit semantic and unit mapping.
constexpr PropertySpec property_specs[]{
    {"electricconductivity", "conductivity", "S/m", true},
    {"electricalconductivity", "conductivity", "S/m", true},
    {"relpermittivity", "relativePermittivity", "1", true},
    {"relativepermittivity", "relativePermittivity", "1", true},
    {"relpermeability", "relativePermeability", "1", true},
    {"relativepermeability", "relativePermeability", "1", true},
    {"thermalconductivity", "thermalConductivity", "W/(m*K)", true},
    {"density", "density", "kg/m^3"},
    {"heatcapacity", "specificHeat", "J/(kg*K)"},
    {"moisturediffusioncoefficient", "moistureDiffusionCoefficient", "m^2/s", true},
    {"youngsmodulus", "youngModulus", "Pa"},
    {"poissonratio", "poissonRatio", "1"},
    {"poissonsratio", "poissonRatio", "1"},
    {"thermalexpansioncoefficient", "linearThermalExpansionCoefficient", "1/K", true},
};

struct UnitVariant {
    std::string_view canonical;
    std::string_view source;
    int power{};
};

// These conversions are exact powers of ten. Scale the source decimal before
// its only conversion to binary64 so equivalent units match the same MATDB ID.
constexpr UnitVariant unit_variants[]{
    {"S/m", "mS/m", -3}, {"S/m", "S/cm", 2}, {"S/m", "kS/m", 3}, {"S/m", "MS/m", 6},
    {"W/(m*K)", "W/m/K"}, {"W/(m*K)", "W/(K*m)"},
    {"kg/m^3", "g/cm^3", 3}, {"kg/m^3", "g/m^3", -3},
    {"J/(kg*K)", "J/kg/K"}, {"J/(kg*K)", "J/(K*kg)"}, {"J/(kg*K)", "kJ/(kg*K)", 3},
    {"m^2/s", "cm^2/s", -4}, {"m^2/s", "mm^2/s", -6},
    {"Pa", "kPa", 3}, {"Pa", "MPa", 6}, {"Pa", "GPa", 9}, {"Pa", "N/m^2"},
    {"1/K", "K^-1"},
};

std::string_view trim(std::string_view value) {
    const auto start = value.find_first_not_of(whitespace);
    if (start == std::string_view::npos) return {};
    return value.substr(start, value.find_last_not_of(whitespace) - start + 1U);
}

double read_constant(std::string_view expression, std::string_view canonical_unit, bool si_units) {
    expression = trim(expression);
    const auto bracket = expression.find('[');
    const auto number = trim(expression.substr(0, bracket));
    std::string normalized;
    try {
        normalized = decimal::normalize(number);
    } catch (const std::invalid_argument&) {
        throw std::invalid_argument("unsupported expression or function '" +
            detail::escape_terminal_text(expression) + "' (a real numeric literal is required)");
    }
    int power = 0;
    if (bracket == std::string_view::npos) {
        require(canonical_unit == "1" || si_units,
                "numeric literal without an explicit unit requires the SI component unit system");
    } else {
        require(expression.back() == ']' &&
                expression.find(']', bracket + 1U) == expression.size() - 1U,
                "unsupported expression '" + detail::escape_terminal_text(expression) +
                "' (expected a single unit suffix)");
        const auto unit = trim(expression.substr(bracket + 1U, expression.size() - bracket - 2U));
        if (unit != canonical_unit) {
            const auto variant = std::find_if(std::begin(unit_variants), std::end(unit_variants),
                [&](const UnitVariant& candidate) {
                    return candidate.canonical == canonical_unit && candidate.source == unit;
                });
            require(variant != std::end(unit_variants), "unsupported unit '" +
                    detail::escape_terminal_text(unit) + "' (expected " + std::string(canonical_unit) + ")");
            power = variant->power;
        }
    }
    return decimal::to_double(power == 0 ? normalized : decimal::scale10(normalized, power));
}

::matdb::MaterialProperty convert_property(const Json& raw, const PropertySpec& spec, bool si_units) {
    const auto& values = array(raw.at("values"), 9U, "property values");
    require(values.size() == 1U || (spec.tensor && (values.size() == 3U || values.size() == 9U)),
            "unsupported property shape; expected a scalar or an eligible 3x3 tensor");
    if (const auto shape = raw.find("shape"); shape != raw.end()) {
        const bool scalar = *shape == Json::array({1, 1});
        const bool tensor = *shape == Json::array({3, 3});
        require((scalar && values.size() == 1U) || (tensor && spec.tensor),
                "unrepresentable property dimensions");
    } else {
        require(values.size() != 3U, "three components require COMSOL 3x3 shape to identify a diagonal tensor");
    }

    std::array<double, 9> components{};
    for (std::size_t i = 0; i < values.size(); ++i)
        components[i] = read_constant(text(values[i], 4096U, "property expression"), spec.unit, si_units);
    ::matdb::MaterialProperty property;
    property.unit = spec.unit;
    property.value = components.front();
    if (values.size() == 1U) return property;
    std::array<double, 3> diagonal{components[0], components[1], components[2]};
    if (values.size() == 9U) {
        for (const auto index : {1U, 2U, 3U, 5U, 6U, 7U})
            require(components[index] == 0.0, "MATDB cannot represent off-diagonal tensor entries");
        diagonal = {components[0], components[4], components[8]};
    }
    if (diagonal[0] == diagonal[1] && diagonal[0] == diagonal[2]) return property;
    require(std::string_view(spec.name) == "thermalConductivity",
            "MATDB cannot represent anisotropic " + std::string(spec.name));
    require(raw.value("globalAxes", false),
            "MATDB thermalConductivity XYZ requires confirmed global material axes");
    property.xyz_value = diagonal;
    property.value = 0.0;
    return property;
}

::matdb::MaterialDefinition read_definition(const Json& raw, const std::string& tag, bool si_units) {
    ::matdb::MaterialDefinition material;
    material.id = 1;  // A candidate ID is never used to match an existing definition.
    material.name = text(raw.at("name"), 1024U, "COMSOL material name");
    const auto description = "COMSOL material " + detail::escape_terminal_text(material.name) +
                             " (" + detail::escape_terminal_text(tag) + ")";
    for (const auto& item : array(raw.at("properties"), maximum_properties, "material properties")) {
        const auto& name = text(item.at("name"), 128U, "COMSOL property name");
        const auto spec = std::find_if(std::begin(property_specs), std::end(property_specs),
            [&](const PropertySpec& candidate) { return candidate.source == name; });
        if (spec == std::end(property_specs)) continue;

        const auto& group = text(item.at("group"), 128U, "COMSOL material group");
        try {
            auto property = convert_property(item, *spec, si_units);
            property.validate(spec->name);
            const auto inserted = material.properties.emplace(spec->name, std::move(property));
            require(inserted.second, "multiple COMSOL outputs map to " + std::string(spec->name));
        } catch (const std::exception& error) {
            throw std::invalid_argument(description + ", property " + detail::escape_terminal_text(group) +
                                        "." + detail::escape_terminal_text(name) + ": " + error.what());
        }
    }
    material.validate();
    return material;
}

std::string fingerprint(const std::filesystem::path& path) {
    std::string error;
    const auto digest = crypto::sha256_file(path, error);
    if (!digest) throw std::runtime_error(error);
    return *digest;
}

::matdb::MaterialMapping bind_material_ids(const MaterialInput& input,
                                           const std::vector<::matdb::MaterialId>& ids) {
    ::matdb::MaterialMapping result;
    result.meters_per_unit = input.dim;
    result.entities.reserve(input.entities.size());
    for (const auto& binding : input.entities) {
        if (!binding.material_index) continue;
        ::matdb::EntityAssignment assignment;
        assignment.dimension = binding.dimension;
        assignment.id = binding.geo_tag;
        assignment.material_id = ids.at(*binding.material_index);
        result.entities.push_back(std::move(assignment));
    }
    return result;
}

}  // namespace

std::vector<std::string_view> supported_material_properties() {
    std::vector<std::string_view> names;
    names.reserve(std::size(property_specs));
    for (const auto& spec : property_specs) names.push_back(spec.source);
    return names;
}

MaterialInput read_material_input(const Json& manifest) {
    MaterialInput input;
    const auto& value = manifest.at("dim");
    require(value.is_number(), "COMSOL geometry dim must be numeric");
    input.dim = value.get<double>();
    require(std::isfinite(input.dim) && input.dim > 0.0, "COMSOL geometry dim must be positive finite");
    const bool si_units = manifest.value("materialUnitSystem", std::string{}) == "SI";
    std::map<std::string, std::size_t> by_tag;
    for (const auto& item : array(manifest.at("materials"), maximum_materials, "COMSOL materials")) {
        const auto& tag = text(item.at("tag"), 128U, "COMSOL material tag");
        require(by_tag.emplace(tag, input.materials.size()).second, "duplicate COMSOL material tag");
        input.materials.push_back(read_definition(item, tag, si_units));
    }

    std::set<std::pair<int, std::int32_t>> source_keys;
    std::set<std::pair<int, std::int32_t>> geo_keys;
    std::vector<bool> used(input.materials.size(), false);
    for (const auto& item : array(manifest.at("entities"), maximum_entities, "entity correspondence")) {
        EntityBinding binding;
        binding.dimension = positive_tag(item.at("dimension"), "entity dimension");
        require(binding.dimension <= 3, "entity dimension must be 1, 2 or 3");
        binding.source_tag = positive_tag(item.at("sourceTag"), "COMSOL entity tag");
        binding.geo_tag = positive_tag(item.at("geoTag"), "Gmsh entity tag");
        require(source_keys.emplace(binding.dimension, binding.source_tag).second,
                "duplicate COMSOL entity in correspondence");
        require(geo_keys.emplace(binding.dimension, binding.geo_tag).second,
                "duplicate Gmsh entity in correspondence");
        const auto& material_tag = item.at("materialTag");
        if (!material_tag.is_null()) {
            const auto found = by_tag.find(text(material_tag, 128U, "COMSOL material assignment"));
            require(found != by_tag.end(), "COMSOL entity references an unknown material");
            binding.material_index = found->second;
            used[found->second] = true;
        }
        input.entities.push_back(binding);
    }
    require(std::find(used.begin(), used.end(), false) == used.end(),
            "COMSOL material has no entity assignment");
    std::sort(input.entities.begin(), input.entities.end(), [](const EntityBinding& a, const EntityBinding& b) {
        return std::tie(a.dimension, a.geo_tag) < std::tie(b.dimension, b.geo_tag);
    });
    return input;
}

io::FileSetWriteResult publish(
    const MaterialInput& input, const ::matdb::MaterialStore& store,
    const std::filesystem::path& library_destination, const io::PendingBatch& work,
    const std::filesystem::path& staged_geo, const std::filesystem::path& output_geo,
    const std::filesystem::path& output_mapping,
    const std::function<std::string(const std::filesystem::path&)>& verify_geo) {
    const auto geo_sha = fingerprint(staged_geo);
    const auto registration = store.stage_find_or_add(input.materials);
    io::require_plain_path_chain(library_destination, "materials library");
    {
        // Verify write access without truncating, touching, or replacing a
        // library whose entire candidate batch was already registered.
        std::fstream writable(library_destination, std::ios::in | std::ios::out | std::ios::binary);
        if (!writable) throw std::runtime_error("materials library must be writable");
    }
    const auto mapping = bind_material_ids(input, registration.ids());
    mapping.validate(registration.library());
    const auto staged_mapping = work.path_for("mph-mapping.json");
    ::matdb::save_mapping(mapping, staged_mapping);
    const auto mapping_sha = fingerprint(staged_mapping);

    std::vector<io::FileSetEntry> entries;
    auto verified_library = library_destination;
    if (registration.changed()) {
        verified_library = work.path_for("mph-materials.json");
        ::matdb::save_materials(registration.library(), verified_library);
        entries.push_back({verified_library, library_destination});
    }
    const auto library_sha = fingerprint(verified_library);
    const auto geo_index = entries.size();
    entries.push_back({staged_geo, output_geo});
    entries.push_back({staged_mapping, output_mapping});

    return io::atomic_publish_file_set_across_directories(entries, [&](const auto& paths) -> std::string {
        const auto& geo = paths.at(geo_index);
        const auto& written_mapping = paths.at(geo_index + 1U);
        const auto& library = registration.changed() ? paths.front() : library_destination;
        if (fingerprint(geo) != geo_sha || fingerprint(written_mapping) != mapping_sha ||
            fingerprint(library) != library_sha)
            return "GEO, mapping or material library changed during publication";
        const auto dim = material_bundle::read_geo_dim(geo);
        if (dim != input.dim) return "GEO dim differs from the COMSOL geometry unit";
        ::matdb::load_mapping(written_mapping, dim).validate(::matdb::load_materials(library));
        return verify_geo ? verify_geo(geo) : std::string{};
    });
}

}  // namespace gds2geo::mph
