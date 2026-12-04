#pragma once

#include <nlohmann/json.hpp>

#include <cstdint>
#include <array>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace matdb {

using MaterialId = std::uint64_t;

enum class MaterialDimension {
    Volume,
    Surface,
    Curve,
};

// Process role, independent of the material's geometric dimension or properties.
enum class MaterialType {
    Conductor,
    Via,
    Dielectric,
    Insulator,
};

enum class PropertyModel {
    Constant,
    Polynomial,
    Exponential,
};

struct TemperatureSample {
    double temperature_k{0.0};
    double value{0.0};
};

std::string to_string(MaterialDimension dimension);
MaterialDimension material_dimension_from_string(const std::string& value);
std::string to_string(MaterialType type);
MaterialType material_type_from_string(const std::string& value);
std::string to_string(PropertyModel model);
PropertyModel property_model_from_string(const std::string& value);

struct MaterialProperty {
    std::string unit;
    PropertyModel model{PropertyModel::Constant};
    double value{0.0};
    std::vector<double> coefficients;
    double fit_offset_k{0.0};
    double fit_scale_k{1.0};
    std::optional<double> valid_min_k;
    std::optional<double> valid_max_k;
    // Original samples used to produce a fitted property.  This metadata is
    // optional so schema-v1 properties without points remain valid.
    std::optional<std::vector<TemperatureSample>> samples;
    // Constant diagonal components in global X/Y/Z order. Scalar consumers
    // must use evaluate_xyz() or explicitly reject anisotropic properties.
    std::optional<std::array<double, 3>> xyz_value;

    void validate(const std::string& property_name = {}) const;
    double evaluate(double temperature_k) const;
    std::array<double, 3> evaluate_xyz(double temperature_k) const;
};

enum class OpticalValidityKind { Point, Band };

struct OpticalValidity {
    OpticalValidityKind kind{OpticalValidityKind::Point};
    // A point has identical endpoints; a band has strictly increasing endpoints.
    double vacuum_wavelength_min_m{0.0};
    double vacuum_wavelength_max_m{0.0};

    void validate() const;
    bool contains(double vacuum_wavelength_m) const;
};

struct OpticalValue {
    double n{0.0};
    // Nonnegative extinction magnitude, independent of the solver's phasor sign.
    double kappa{0.0};
};

// The first optical model is constant_nk, isotropic, nonmagnetic (mu_r=1)
// and has no temperature model. It never consumes the electrical properties.
struct OpticalModel {
    double n{0.0};
    double kappa{0.0};
    OpticalValidity validity;
    bool lossless_approximation{false};
    std::string source;
    std::optional<std::string> source_sha256;

    void validate() const;
    OpticalValue evaluate_optical(double vacuum_wavelength_m) const;
    // Equal endpoints request one frequency. A nonzero interval requires a
    // declared band, even if its endpoints are numerically close to a point.
    void validate_wavelength_range(double minimum_m, double maximum_m) const;
};

struct MaterialRecord {
    MaterialId id{0};
    std::string name;
    MaterialDimension dimension{MaterialDimension::Volume};
    std::optional<double> thickness;
    std::string thickness_unit;
    std::map<std::string, MaterialProperty> properties;
    std::optional<OpticalModel> optical;
    // Absent for legacy/unclassified records; never inferred from properties.
    std::optional<MaterialType> type;
    // A reduced one-dimensional material retains both cross-section sizes.
    // Abstract, unclassified Curve records may omit all cross-section fields.
    std::optional<double> width;
    std::string width_unit;

    void validate() const;
    OpticalValue evaluate_optical(double vacuum_wavelength_m) const;
};

void to_json(nlohmann::json& json, const MaterialProperty& property);
void from_json(const nlohmann::json& json, MaterialProperty& property);
void to_json(nlohmann::json& json, const TemperatureSample& sample);
void from_json(const nlohmann::json& json, TemperatureSample& sample);
void to_json(nlohmann::json& json, const OpticalValidity& validity);
void from_json(const nlohmann::json& json, OpticalValidity& validity);
void to_json(nlohmann::json& json, const OpticalModel& optical);
void from_json(const nlohmann::json& json, OpticalModel& optical);
void to_json(nlohmann::json& json, const MaterialRecord& material);
void from_json(const nlohmann::json& json, MaterialRecord& material);

}  // namespace matdb
