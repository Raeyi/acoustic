#include "matdb/model.hpp"
#include "property_units.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <sstream>
#include <string_view>

namespace matdb {

namespace {

bool finite(double value) {
    return std::isfinite(value) != 0;
}

bool curve_length_unit(std::string_view unit) {
    return unit == "nm" || unit == "um" || unit == "mm" || unit == "m";
}

[[noreturn]] void invalid(const std::string& message) {
    throw std::invalid_argument(message);
}

void exact_fields(const nlohmann::json& json,
                  std::initializer_list<std::string_view> required,
                  std::initializer_list<std::string_view> optional,
                  const char* label) {
    if (!json.is_object()) invalid(std::string(label) + " must be an object");
    for (const auto key : required) {
        if (!json.contains(std::string(key)))
            invalid(std::string(label) + " requires " + std::string(key));
    }
    for (auto item = json.begin(); item != json.end(); ++item) {
        const std::string_view key{item.key()};
        if (std::find(required.begin(), required.end(), key) == required.end() &&
            std::find(optional.begin(), optional.end(), key) == optional.end()) {
            invalid(std::string(label) + " contains unknown field " + item.key());
        }
    }
}

double optical_number(const nlohmann::json& json, const char* key) {
    if (!json.at(key).is_number()) invalid(std::string("optical ") + key + " must be a number");
    return json.at(key).get<double>();
}

bool same_wavelength(double first, double second) {
    // Callers validate both positive finite operands before reaching this code.
    return std::abs(first - second) <=
        (8.0 * std::numeric_limits<double>::epsilon()) * std::max(first, second);
}

void positive_wavelength(double value) {
    if (!finite(value) || value <= 0.0)
        invalid("vacuum wavelength must be finite and greater than zero");
}

}  // namespace

void detail::validate_standard_property_unit(const std::string& name, const std::string& unit) {
    static const std::map<std::string, std::string> units{
        {"conductivity", "S/m"}, {"relativePermittivity", "1"}, {"relativePermeability", "1"},
        {"thermalConductivity", "W/(m*K)"}, {"density", "kg/m^3"}, {"specificHeat", "J/(kg*K)"},
        {"moistureDiffusionCoefficient", "m^2/s"}, {"youngModulus", "Pa"},
        {"poissonRatio", "1"}, {"linearThermalExpansionCoefficient", "1/K"},
        {"dielectricLossTangent", "1"}};
    const auto expected = units.find(name);
    if (expected != units.end() && unit != expected->second)
        invalid(name + " requires unit " + expected->second);
}

std::string to_string(MaterialDimension dimension) {
    switch (dimension) {
    case MaterialDimension::Volume:
        return "volume";
    case MaterialDimension::Surface:
        return "surface";
    case MaterialDimension::Curve:
        return "curve";
    }
    throw std::invalid_argument("unknown material dimension");
}

MaterialDimension material_dimension_from_string(const std::string& value) {
    if (value == "volume") {
        return MaterialDimension::Volume;
    }
    if (value == "surface") {
        return MaterialDimension::Surface;
    }
    if (value == "curve") {
        return MaterialDimension::Curve;
    }
    throw std::invalid_argument("material dimension must be 'volume', 'surface' or 'curve'");
}

std::string to_string(MaterialType type) {
    switch (type) {
    case MaterialType::Conductor:
        return "C";
    case MaterialType::Via:
        return "V";
    case MaterialType::Dielectric:
        return "D";
    case MaterialType::Insulator:
        return "I";
    }
    throw std::invalid_argument("unknown material type");
}

MaterialType material_type_from_string(const std::string& value) {
    if (value == "C") return MaterialType::Conductor;
    if (value == "V") return MaterialType::Via;
    if (value == "D") return MaterialType::Dielectric;
    if (value == "I") return MaterialType::Insulator;
    throw std::invalid_argument("material type must be 'C', 'V', 'D', or 'I'");
}

std::string to_string(PropertyModel model) {
    switch (model) {
    case PropertyModel::Constant:
        return "constant";
    case PropertyModel::Polynomial:
        return "polynomial";
    case PropertyModel::Exponential:
        return "exponential";
    }
    throw std::invalid_argument("unknown property model");
}

PropertyModel property_model_from_string(const std::string& value) {
    if (value == "constant") {
        return PropertyModel::Constant;
    }
    if (value == "polynomial") {
        return PropertyModel::Polynomial;
    }
    if (value == "exponential") {
        return PropertyModel::Exponential;
    }
    throw std::invalid_argument(
        "property model must be 'constant', 'polynomial' or 'exponential'"
    );
}

void MaterialProperty::validate(const std::string& property_name) const {
    const std::string prefix = property_name.empty() ? "property" : "property '" + property_name + "'";
    if (!finite(value)) {
        invalid(prefix + " has a non-finite constant value");
    }
    if (property_name == "dielectricLossTangent") {
        detail::validate_standard_property_unit(property_name, unit);
        if (model != PropertyModel::Constant || xyz_value)
            invalid(prefix + " requires a scalar constant model");
        if (value < 0.0)
            invalid(prefix + " requires a nonnegative value");
    }
    if (xyz_value) {
        if (model != PropertyModel::Constant ||
            (!property_name.empty() && property_name != "thermalConductivity"))
            invalid(prefix + " XYZ components require constant thermalConductivity");
        for (const auto component : *xyz_value)
            if (!finite(component)) invalid(prefix + " has a non-finite XYZ component");
    }
    if (!finite(fit_offset_k) || !finite(fit_scale_k) || fit_scale_k == 0.0) {
        invalid(prefix + " has an invalid fit offset or scale");
    }
    if (valid_min_k && (!finite(*valid_min_k) || *valid_min_k <= 0.0)) {
        invalid(prefix + " has a lower temperature bound that must be finite and greater than zero");
    }
    if (valid_max_k && (!finite(*valid_max_k) || *valid_max_k <= 0.0)) {
        invalid(prefix + " has an upper temperature bound that must be finite and greater than zero");
    }
    if (valid_min_k && valid_max_k && *valid_min_k > *valid_max_k) {
        invalid(prefix + " has a reversed temperature range");
    }
    if (samples) {
        if (model == PropertyModel::Constant) {
            invalid(prefix + " constant model must not contain points");
        }
        if (samples->empty()) {
            invalid(prefix + " points must not be empty");
        }
        for (const auto& sample : *samples) {
            if (!finite(sample.temperature_k) || sample.temperature_k <= 0.0) {
                invalid(prefix + " points require finite temperatureK greater than zero");
            }
            if (!finite(sample.value)) {
                invalid(prefix + " points require finite values");
            }
        }
    }

    switch (model) {
    case PropertyModel::Constant:
        if (!coefficients.empty()) {
            invalid(prefix + " constant model must not contain coefficients");
        }
        break;
    case PropertyModel::Polynomial:
        if (coefficients.empty()) {
            invalid(prefix + " polynomial model requires coefficients");
        }
        for (const double coefficient : coefficients) {
            if (!finite(coefficient)) {
                invalid(prefix + " contains a non-finite polynomial coefficient");
            }
        }
        break;
    case PropertyModel::Exponential:
        if (coefficients.size() != 2) {
            invalid(prefix + " exponential model requires [amplitude, rate]");
        }
        if (!finite(coefficients[0]) || !finite(coefficients[1]) || coefficients[0] <= 0.0) {
            invalid(prefix + " exponential coefficients are invalid");
        }
        break;
    }
}

double MaterialProperty::evaluate(double temperature_k) const {
    validate();
    if (xyz_value) {
        throw std::invalid_argument("XYZ property requires evaluate_xyz");
    }
    if (!finite(temperature_k) || temperature_k <= 0.0) {
        throw std::invalid_argument("temperature must be finite and greater than zero");
    }
    if (valid_min_k && temperature_k < *valid_min_k) {
        throw std::out_of_range("temperature is below the property's valid range");
    }
    if (valid_max_k && temperature_k > *valid_max_k) {
        throw std::out_of_range("temperature is above the property's valid range");
    }

    if (model == PropertyModel::Constant) {
        return value;
    }

    const double x = (temperature_k - fit_offset_k) / fit_scale_k;
    if (!finite(x)) {
        throw std::out_of_range("normalized temperature is not finite");
    }

    double result = 0.0;
    if (model == PropertyModel::Polynomial) {
        for (auto coefficient = coefficients.rbegin(); coefficient != coefficients.rend(); ++coefficient) {
            result = result * x + *coefficient;
        }
    } else {
        const double exponent = coefficients[1] * x;
        result = coefficients[0] * std::exp(exponent);
    }

    if (!finite(result)) {
        throw std::out_of_range("property evaluation produced a non-finite value");
    }
    return result;
}

std::array<double, 3> MaterialProperty::evaluate_xyz(double temperature_k) const {
    if (!xyz_value) {
        const auto scalar = evaluate(temperature_k);
        return {scalar, scalar, scalar};
    }
    // Share the scalar temperature/range validation without discarding XYZ.
    validate();
    auto scalar = *this;
    scalar.xyz_value.reset();
    static_cast<void>(scalar.evaluate(temperature_k));
    return *xyz_value;
}

void OpticalValidity::validate() const {
    positive_wavelength(vacuum_wavelength_min_m);
    positive_wavelength(vacuum_wavelength_max_m);
    switch (kind) {
    case OpticalValidityKind::Point:
        if (vacuum_wavelength_min_m != vacuum_wavelength_max_m)
            invalid("optical point validity requires identical wavelength endpoints");
        break;
    case OpticalValidityKind::Band:
        if (vacuum_wavelength_min_m >= vacuum_wavelength_max_m)
            invalid("optical band validity requires strictly increasing wavelength endpoints");
        break;
    default:
        invalid("unsupported optical validity kind");
    }
}

bool OpticalValidity::contains(double vacuum_wavelength_m) const {
    validate();
    positive_wavelength(vacuum_wavelength_m);
    if (kind == OpticalValidityKind::Point)
        return same_wavelength(vacuum_wavelength_m, vacuum_wavelength_min_m);
    return (vacuum_wavelength_m >= vacuum_wavelength_min_m ||
            same_wavelength(vacuum_wavelength_m, vacuum_wavelength_min_m)) &&
           (vacuum_wavelength_m <= vacuum_wavelength_max_m ||
            same_wavelength(vacuum_wavelength_m, vacuum_wavelength_max_m));
}

void OpticalModel::validate() const {
    if (!finite(n) || n <= 0.0) invalid("optical n must be finite and greater than zero");
    if (!finite(kappa) || kappa < 0.0) invalid("optical kappa must be finite and nonnegative");
    validity.validate();
    if (lossless_approximation && kappa != 0.0)
        invalid("optical losslessApproximation requires kappa=0");
    if (source.empty() || std::all_of(source.begin(), source.end(), [](unsigned char character) {
            return std::isspace(character) != 0;
        })) invalid("optical source must contain non-whitespace text");
    if (source_sha256 && (source_sha256->size() != 64U ||
        !std::all_of(source_sha256->begin(), source_sha256->end(), [](char character) {
            return (character >= '0' && character <= '9') ||
                   (character >= 'a' && character <= 'f');
        }))) invalid("optical sourceSha256 must contain 64 lowercase hexadecimal characters");
}

OpticalValue OpticalModel::evaluate_optical(double vacuum_wavelength_m) const {
    validate();
    if (!validity.contains(vacuum_wavelength_m))
        throw std::out_of_range("vacuum wavelength is outside the optical model's validity");
    return {n, kappa};
}

void OpticalModel::validate_wavelength_range(double minimum_m, double maximum_m) const {
    validate();
    positive_wavelength(minimum_m);
    positive_wavelength(maximum_m);
    if (minimum_m > maximum_m) invalid("requested optical wavelength range is reversed");
    if (validity.kind == OpticalValidityKind::Point && minimum_m != maximum_m)
        throw std::out_of_range("a single optical reference point cannot cover a nonzero wavelength band");
    if (!validity.contains(minimum_m) || !validity.contains(maximum_m))
        throw std::out_of_range("requested wavelength range is outside the optical model's validity");
}

void MaterialRecord::validate() const {
    if (id == 0) {
        invalid("material id must be greater than zero");
    }
    if (name.empty()) {
        invalid("material name must not be empty");
    }
    if (type) {
        (void)to_string(*type);
    }
    (void)to_string(dimension);
    if (dimension == MaterialDimension::Surface) {
        if (!thickness || !finite(*thickness) || *thickness <= 0.0) {
            invalid("surface material requires a positive finite thickness");
        }
        if (thickness_unit.empty()) {
            invalid("surface material requires a thickness unit");
        }
    } else if (dimension == MaterialDimension::Curve) {
        const bool conductor = type == MaterialType::Conductor || type == MaterialType::Via;
        if (conductor || thickness || !thickness_unit.empty() || width || !width_unit.empty()) {
            if (!thickness || !finite(*thickness) || *thickness <= 0.0 || thickness_unit.empty() ||
                !width || !finite(*width) || *width <= 0.0 || width_unit.empty()) {
                invalid("curve cross-section requires positive finite width and thickness with explicit units");
            }
            if (!curve_length_unit(thickness_unit) || !curve_length_unit(width_unit)) {
                invalid("curve cross-section units must be one of: nm, um, mm, m");
            }
        }
    } else if (thickness || !thickness_unit.empty()) {
        invalid(to_string(dimension) + " material must not contain a thickness");
    }
    if (dimension != MaterialDimension::Curve && (width || !width_unit.empty())) {
        invalid(to_string(dimension) + " material must not contain a width");
    }
    for (const auto& [property_name, property] : properties) {
        if (property_name.empty()) {
            invalid("material property name must not be empty");
        }
        property.validate(property_name);
    }
    if (optical) {
        if (dimension != MaterialDimension::Volume)
            invalid("optical models require a volume material");
        optical->validate();
    }
}

OpticalValue MaterialRecord::evaluate_optical(double vacuum_wavelength_m) const {
    if (!optical) invalid("material has no optical model");
    if (dimension != MaterialDimension::Volume)
        invalid("optical models require a volume material");
    return optical->evaluate_optical(vacuum_wavelength_m);
}

void to_json(nlohmann::json& json, const OpticalValidity& validity) {
    validity.validate();
    if (validity.kind == OpticalValidityKind::Point) {
        json = {{"kind", "point"}, {"vacuumWavelengthM", validity.vacuum_wavelength_min_m}};
    } else {
        json = {{"kind", "band"},
                {"vacuumWavelengthMinM", validity.vacuum_wavelength_min_m},
                {"vacuumWavelengthMaxM", validity.vacuum_wavelength_max_m}};
    }
}

void from_json(const nlohmann::json& json, OpticalValidity& validity) {
    if (!json.is_object() || !json.contains("kind")) invalid("optical validity requires kind");
    OpticalValidity parsed;
    if (json.at("kind") == "point") {
        exact_fields(json, {"kind", "vacuumWavelengthM"}, {}, "optical point validity");
        parsed.vacuum_wavelength_min_m = optical_number(json, "vacuumWavelengthM");
        parsed.vacuum_wavelength_max_m = parsed.vacuum_wavelength_min_m;
    } else if (json.at("kind") == "band") {
        exact_fields(json, {"kind", "vacuumWavelengthMinM", "vacuumWavelengthMaxM"}, {},
                     "optical band validity");
        parsed.kind = OpticalValidityKind::Band;
        parsed.vacuum_wavelength_min_m = optical_number(json, "vacuumWavelengthMinM");
        parsed.vacuum_wavelength_max_m = optical_number(json, "vacuumWavelengthMaxM");
    } else {
        invalid("optical validity kind must be point or band");
    }
    parsed.validate();
    validity = parsed;
}

void to_json(nlohmann::json& json, const OpticalModel& optical) {
    optical.validate();
    json = {{"kind", "constant_nk"}, {"symmetry", "isotropic"},
            {"relativePermeability", 1}, {"n", optical.n}, {"kappa", optical.kappa},
            {"temperatureDependence", "not_modeled"}, {"validity", optical.validity},
            {"losslessApproximation", optical.lossless_approximation}, {"source", optical.source}};
    if (optical.source_sha256) json["sourceSha256"] = *optical.source_sha256;
}

void from_json(const nlohmann::json& json, OpticalModel& optical) {
    exact_fields(json, {"kind", "symmetry", "relativePermeability", "n", "kappa",
                       "temperatureDependence", "validity", "losslessApproximation", "source"},
                 {"sourceSha256"}, "optical model");
    if (json.at("kind") != "constant_nk") invalid("only optical constant_nk is supported");
    if (json.at("symmetry") != "isotropic") invalid("only isotropic optical models are supported");
    if (optical_number(json, "relativePermeability") != 1.0)
        invalid("optical relativePermeability must equal 1");
    if (json.at("temperatureDependence") != "not_modeled")
        invalid("optical temperature dependence is not supported");
    if (!json.at("losslessApproximation").is_boolean())
        invalid("optical losslessApproximation must be a boolean");
    OpticalModel parsed;
    parsed.n = optical_number(json, "n");
    parsed.kappa = optical_number(json, "kappa");
    parsed.validity = json.at("validity").get<OpticalValidity>();
    parsed.lossless_approximation = json.at("losslessApproximation").get<bool>();
    parsed.source = json.at("source").get<std::string>();
    if (json.contains("sourceSha256")) parsed.source_sha256 = json.at("sourceSha256").get<std::string>();
    parsed.validate();
    optical = std::move(parsed);
}

void to_json(nlohmann::json& json, const TemperatureSample& sample) {
    if (!finite(sample.temperature_k) || sample.temperature_k <= 0.0 || !finite(sample.value)) {
        invalid("temperature sample must contain finite temperatureK > 0 and value");
    }
    json = nlohmann::json{
        {"temperatureK", sample.temperature_k},
        {"value", sample.value},
    };
}

void from_json(const nlohmann::json& json, TemperatureSample& sample) {
    if (!json.is_object() || !json.contains("temperatureK") || !json.contains("value")) {
        throw std::invalid_argument("temperature sample requires temperatureK and value");
    }
    sample.temperature_k = json.at("temperatureK").get<double>();
    sample.value = json.at("value").get<double>();
    if (!finite(sample.temperature_k) || sample.temperature_k <= 0.0 || !finite(sample.value)) {
        throw std::invalid_argument("temperature sample must contain finite temperatureK > 0 and value");
    }
}

void to_json(nlohmann::json& json, const MaterialProperty& property) {
    property.validate();
    json = nlohmann::json{
        {"unit", property.unit},
        {"model", to_string(property.model)},
    };
    if (property.model == PropertyModel::Constant) {
        if (property.xyz_value) {
            const auto& components = *property.xyz_value;
            json["value"] = {{"x", components[0]}, {"y", components[1]}, {"z", components[2]}};
        } else json["value"] = property.value;
    } else {
        json["coefficients"] = property.coefficients;
        json["fitOffsetK"] = property.fit_offset_k;
        json["fitScaleK"] = property.fit_scale_k;
        if (property.samples) {
            json["points"] = *property.samples;
        }
    }
    if (property.valid_min_k) {
        json["validMinK"] = *property.valid_min_k;
    }
    if (property.valid_max_k) {
        json["validMaxK"] = *property.valid_max_k;
    }
}

void from_json(const nlohmann::json& json, MaterialProperty& property) {
    if (!json.is_object()) {
        throw std::invalid_argument("material property must be an object");
    }
    property = MaterialProperty{};
    property.unit = json.value("unit", "");
    property.model = property_model_from_string(json.value("model", "constant"));
    if (json.contains("value")) {
        const auto& value = json.at("value");
        if (value.is_object()) {
            exact_fields(value, {"x", "y", "z"}, {}, "XYZ value");
            std::array<double,3> components{};
            for (std::size_t axis = 0; axis < components.size(); ++axis) {
                const char* key = axis == 0 ? "x" : axis == 1 ? "y" : "z";
                if (!value.at(key).is_number()) invalid("XYZ components must be numbers");
                components[axis] = value.at(key).get<double>();
            }
            property.xyz_value = components;
        } else property.value = value.get<double>();
    }
    if (json.contains("coefficients")) {
        property.coefficients = json.at("coefficients").get<std::vector<double>>();
    }
    property.fit_offset_k = json.value("fitOffsetK", 0.0);
    property.fit_scale_k = json.value("fitScaleK", 1.0);
    if (json.contains("validMinK")) {
        property.valid_min_k = json.at("validMinK").get<double>();
    }
    if (json.contains("validMaxK")) {
        property.valid_max_k = json.at("validMaxK").get<double>();
    }
    if (json.contains("points")) {
        property.samples = json.at("points").get<std::vector<TemperatureSample>>();
    }
    property.validate();
}

void to_json(nlohmann::json& json, const MaterialRecord& material) {
    material.validate();
    json = nlohmann::json{
        {"id", material.id},
        {"name", material.name},
        {"dimension", to_string(material.dimension)},
        {"properties", material.properties},
    };
    if (material.type) json["type"] = to_string(*material.type);
    if (material.thickness) {
        json["thickness"] = *material.thickness;
        json["thicknessUnit"] = material.thickness_unit;
    }
    if (material.width) {
        json["width"] = *material.width;
        json["widthUnit"] = material.width_unit;
    }
    if (material.optical) json["optical"] = *material.optical;
}

void from_json(const nlohmann::json& json, MaterialRecord& material) {
    if (!json.is_object()) {
        throw std::invalid_argument("material must be an object");
    }
    if (json.contains("opticalModel") || json.contains("opticalProperties")) {
        throw std::invalid_argument("legacy optical aliases are not supported; use optical");
    }
    material = MaterialRecord{};
    if (json.contains("id")) {
        material.id = json.at("id").get<MaterialId>();
    }
    material.name = json.value("name", "");
    if (json.contains("type")) {
        if (!json.at("type").is_string()) invalid("material type must be a string");
        material.type = material_type_from_string(json.at("type").get<std::string>());
    }
    material.dimension = material_dimension_from_string(json.value("dimension", "volume"));
    if (material.dimension != MaterialDimension::Curve &&
        (json.contains("width") || json.contains("widthUnit"))) {
        invalid(to_string(material.dimension) + " material must not contain width or widthUnit fields");
    }
    if (material.dimension == MaterialDimension::Curve) {
        const bool conductor = material.type == MaterialType::Conductor || material.type == MaterialType::Via;
        const bool dimensions = json.contains("width") || json.contains("widthUnit") ||
                                json.contains("thickness") || json.contains("thicknessUnit");
        if (conductor || dimensions) {
            for (const auto* field : {"width", "thickness"}) {
                if (!json.contains(field) || !json.at(field).is_number() ||
                    !finite(json.at(field).get<double>()) || json.at(field).get<double>() <= 0.0) {
                    invalid("curve cross-section requires positive finite width and thickness with explicit units");
                }
            }
            for (const auto* field : {"widthUnit", "thicknessUnit"}) {
                if (!json.contains(field) || !json.at(field).is_string() ||
                    json.at(field).get_ref<const std::string&>().empty()) {
                    invalid("curve cross-section requires positive finite width and thickness with explicit units");
                }
                if (!curve_length_unit(json.at(field).get_ref<const std::string&>())) {
                    invalid("curve cross-section units must be one of: nm, um, mm, m");
                }
            }
        }
    }
    if (json.contains("thickness") && !json.at("thickness").is_null()) {
        material.thickness = json.at("thickness").get<double>();
    }
    material.thickness_unit = json.value("thicknessUnit", "");
    if (json.contains("width")) material.width = json.at("width").get<double>();
    material.width_unit = json.value("widthUnit", "");
    if (json.contains("properties")) {
        const auto& properties = json.at("properties");
        const auto loss_tangent = properties.find("dielectricLossTangent");
        if (loss_tangent != properties.end() &&
            (!loss_tangent->contains("value") || !loss_tangent->at("value").is_number())) {
            invalid("property 'dielectricLossTangent' requires a numeric value");
        }
        material.properties = properties.get<std::map<std::string, MaterialProperty>>();
    }
    if (json.contains("optical")) {
        if (material.dimension != MaterialDimension::Volume)
            invalid("optical models require a volume material");
        material.optical = json.at("optical").get<OpticalModel>();
    }
}

}  // namespace matdb
