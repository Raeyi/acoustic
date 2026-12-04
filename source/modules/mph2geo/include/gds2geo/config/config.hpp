#pragma once

#include <cstddef>
#include <cstdint>
#include <tuple>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace gds2geo::config {

enum class OutputUnit {
    nanometer,
    micrometer,
    millimeter,
    meter,
};

enum class OutputKind {
    volume,
    surface,
    ignore,
};

enum class GeometryKernel {
    opencascade,
    builtin,
};

enum class ConductorKind { none, metal, via };

struct LayerKey {
    std::int16_t layer{};
    std::int16_t data_type{};

    friend constexpr bool operator==(const LayerKey& left, const LayerKey& right) noexcept {
        return std::tie(left.layer, left.data_type) == std::tie(right.layer, right.data_type);
    }
    friend constexpr bool operator!=(const LayerKey& left, const LayerKey& right) noexcept {
        return !(left == right);
    }
    friend constexpr bool operator<(const LayerKey& left, const LayerKey& right) noexcept {
        return std::tie(left.layer, left.data_type) < std::tie(right.layer, right.data_type);
    }
    friend constexpr bool operator>(const LayerKey& left, const LayerKey& right) noexcept {
        return right < left;
    }
    friend constexpr bool operator<=(const LayerKey& left, const LayerKey& right) noexcept {
        return !(right < left);
    }
    friend constexpr bool operator>=(const LayerKey& left, const LayerKey& right) noexcept {
        return !(left < right);
    }
};

// Retained only to reject disabled expressions in programmatically constructed configuration.
enum class LayerExpressionOp { layer, unite, difference, intersection };

struct LayerExpression {
    LayerExpressionOp op{LayerExpressionOp::layer};
    // Leaves always reference original GDS layer/datatype pairs, not rule IDs.
    LayerKey key{};
    std::vector<LayerExpression> inputs;
};

struct LayerRule {
    LayerKey key;
    OutputKind output{OutputKind::ignore};
    std::optional<std::string> role;
    std::optional<std::int32_t> physical_tag;
    std::optional<std::int32_t> material_code;
    std::optional<double> z;
    std::optional<double> thickness;
    std::optional<std::int32_t> priority;
    // Disabled for new conversions, including direct programmatic construction.
    std::optional<LayerExpression> geometry{};
    ConductorKind conductor{ConductorKind::none};
    std::optional<std::int32_t> lower_metal{};
    std::optional<std::int32_t> upper_metal{};
    std::optional<std::string> source_z{};
    std::optional<std::string> source_thickness{};
};

struct AbsoluteBounds {
    double xmin{};
    double xmax{};
    double ymin{};
    double ymax{};
    double zmin{};
    double zmax{};
    std::optional<std::string> source_zmin{};
    std::optional<std::string> source_zmax{};
};

struct TopCellMarginBounds {
    double margin{};
    double zmin{};
    double zmax{};
    std::optional<std::string> source_zmin{};
    std::optional<std::string> source_zmax{};
};

struct BackgroundRule {
    std::string role;
    std::int32_t physical_tag{};
    std::int32_t material_code{};
    std::int32_t priority{};
    std::optional<AbsoluteBounds> absolute_bounds;
    std::optional<TopCellMarginBounds> top_cell_margin_bounds;
};

struct MeshSettings {
    std::optional<double> characteristic_length_min;
    std::optional<double> characteristic_length_max;
};

// Explicit opt-in mapping from process Physical identities to one solver
// material group. Ownership, priority and source rules remain unchanged.
struct MaterialMergeGroup {
    std::string role;
    std::int32_t physical_tag{};
    std::int32_t material_code{};
    std::vector<std::int32_t> source_physical_tags;
    std::uint64_t maximum_boundary_edge_uses{16'000'000U};
};

struct GeometrySettings {
    double simplification_tolerance{};
    bool merge_vertical_surfaces{};
    bool merge_vertical_curves{};
    std::vector<MaterialMergeGroup> material_merge_groups{};
    // Compact serialization only; retain the verified shared CAD boundary.
    bool compact_boxes{};
    // Exact orthogonal ownership cells, material unions and shared OCC domains.
    // Separate opt-in route; the explicit topology writer remains the default.
    bool box_boolean{};
    // Reuse proven isolated components under exact XY translations only.
    bool reuse_components{};
    // Approximate source curve chains before CAD construction.
    bool coarsen_arcs{};
    std::uint32_t arc_segments{8U};
    // Positive values select anchored polyline approximation with this maximum
    // boundary deviation in output units. Zero retains the segment-count mode.
    double arc_tolerance{};
    // Preserve independent closed solids when false; defer cross-body
    // interface partitioning and shared topology until mesh preparation.
    bool conformal_interfaces{true};
    // Omit every configured background solid from the output, preserving
    // patterned layers and the original priority ownership masks.
    bool omit_backgrounds{};
    // Select the GEO serialization kernel without changing material ownership.
    GeometryKernel kernel{GeometryKernel::opencascade};
};

struct SafetyLimits {
    std::uint64_t maximum_input_file_size{100U * 1024U * 1024U};
    // Hard work budgets, independent of the threshold selecting a streaming
    // or batched execution strategy. Explicit JSON limits always override them.
    std::uint64_t maximum_expanded_elements{2'000'000U};
    std::uint64_t maximum_expanded_coordinate_points{25'000'000U};
    std::uint64_t maximum_arrangement_vertices{10'000'000U};
    std::uint64_t maximum_arrangement_half_edges{20'000'000U};
    std::uint64_t maximum_arrangement_faces{2'000'000U};
    std::uint64_t maximum_atomic_faces{2'000'000U};
    std::uint64_t maximum_topology_entities{25'000'000U};
    std::uint64_t maximum_reference_instances{2'000'000U};
};

struct Configuration {
    std::int32_t schema_version{2};
    OutputUnit output_unit{OutputUnit::micrometer};
    std::vector<LayerRule> layers;
    std::vector<BackgroundRule> backgrounds;
    GeometrySettings geometry;
    MeshSettings mesh;
    SafetyLimits limits;
};

struct ConfigIssue {
    std::string path;
    std::string message;
};

struct LoadResult {
    std::optional<Configuration> configuration;
    std::vector<ConfigIssue> issues;

    [[nodiscard]] bool succeeded() const noexcept;
};

[[nodiscard]] LoadResult load_file(const std::filesystem::path& path);
[[nodiscard]] LoadResult parse(std::string_view json_text);
// Also used by programmatic callers, which may not pass through JSON parsing.
[[nodiscard]] std::vector<ConfigIssue> validate_material_merge_groups(
    const Configuration& configuration);
[[nodiscard]] std::vector<ConfigIssue> validate_conductors(
    const Configuration& configuration);
[[nodiscard]] std::vector<ConfigIssue> validate_box_boolean(
    const Configuration& configuration);
[[nodiscard]] const MaterialMergeGroup* find_material_merge_group(
    const Configuration& configuration,
    std::int32_t source_physical_tag) noexcept;
[[nodiscard]] std::string_view to_string(OutputUnit unit) noexcept;
[[nodiscard]] std::string_view to_string(OutputKind output) noexcept;
[[nodiscard]] std::string_view to_string(GeometryKernel kernel) noexcept;
[[nodiscard]] std::string_view to_string(ConductorKind conductor) noexcept;

}  // namespace gds2geo::config
