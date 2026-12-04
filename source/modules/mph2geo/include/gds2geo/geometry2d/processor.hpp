#pragma once

#include "gds2geo/config/config.hpp"
#include "gds2geo/gds/model.hpp"
#include "gds2geo/hierarchy/expander.hpp"

#include <cstdint>
#include <initializer_list>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

namespace gds2geo::geometry2d {

inline constexpr std::int64_t work_grid_per_dbu = 1024;
inline constexpr std::int64_t maximum_safe_coordinate = 1'000'000'000'000'000;

struct Point {
    std::int64_t x{};
    std::int64_t y{};

    friend constexpr bool operator==(const Point& left, const Point& right) noexcept {
        return std::tie(left.x, left.y) == std::tie(right.x, right.y);
    }
    friend constexpr bool operator!=(const Point& left, const Point& right) noexcept { return !(left == right); }
    friend constexpr bool operator<(const Point& left, const Point& right) noexcept {
        return std::tie(left.x, left.y) < std::tie(right.x, right.y);
    }
    friend constexpr bool operator>(const Point& left, const Point& right) noexcept { return right < left; }
    friend constexpr bool operator<=(const Point& left, const Point& right) noexcept { return !(right < left); }
    friend constexpr bool operator>=(const Point& left, const Point& right) noexcept { return !(left < right); }
};

using Contour = std::vector<Point>;

class SourceSet {
public:
    using Container = std::vector<hierarchy::SourceTrace>;
    using const_iterator = Container::const_iterator;

    SourceSet() : values_(empty_values()) {}

    SourceSet(std::initializer_list<hierarchy::SourceTrace> values)
        : values_(std::make_shared<const Container>(values)) {}

    explicit SourceSet(Container values)
        : values_(values.empty() ? empty_values()
                                 : std::make_shared<const Container>(std::move(values))) {}

    SourceSet& operator=(Container values) {
        values_ = values.empty() ? empty_values()
                                 : std::make_shared<const Container>(std::move(values));
        return *this;
    }

    [[nodiscard]] bool empty() const noexcept { return values_->empty(); }
    [[nodiscard]] std::size_t size() const noexcept { return values_->size(); }
    [[nodiscard]] const hierarchy::SourceTrace& front() const { return values_->front(); }
    [[nodiscard]] const_iterator begin() const noexcept { return values_->begin(); }
    [[nodiscard]] const_iterator end() const noexcept { return values_->end(); }
    [[nodiscard]] bool shares_storage_with(const SourceSet& other) const noexcept {
        return values_ == other.values_;
    }

private:
    [[nodiscard]] static std::shared_ptr<const Container> empty_values() {
        static const auto empty = std::make_shared<const Container>();
        return empty;
    }

    std::shared_ptr<const Container> values_;
};

struct Bounds {
    std::int64_t xmin{};
    std::int64_t xmax{};
    std::int64_t ymin{};
    std::int64_t ymax{};

    friend constexpr bool operator==(const Bounds& left, const Bounds& right) noexcept {
        return std::tie(left.xmin, left.xmax, left.ymin, left.ymax) ==
               std::tie(right.xmin, right.xmax, right.ymin, right.ymax);
    }
    friend constexpr bool operator!=(const Bounds& left, const Bounds& right) noexcept { return !(left == right); }
    friend constexpr bool operator<(const Bounds& left, const Bounds& right) noexcept {
        return std::tie(left.xmin, left.xmax, left.ymin, left.ymax) <
               std::tie(right.xmin, right.xmax, right.ymin, right.ymax);
    }
    friend constexpr bool operator>(const Bounds& left, const Bounds& right) noexcept { return right < left; }
    friend constexpr bool operator<=(const Bounds& left, const Bounds& right) noexcept { return !(right < left); }
    friend constexpr bool operator>=(const Bounds& left, const Bounds& right) noexcept { return !(left < right); }
};

struct PlanarRegion {
    Contour outer;
    std::vector<Contour> holes;
    SourceSet sources;
};

struct RuleRegions {
    config::LayerKey key;
    std::vector<PlanarRegion> regions;
};

enum class ProcessingMode { automatic, reference, optimized };

struct ProcessingOptions {
    double miter_limit{2.0};
    double arc_tolerance_grid{1.0};
    std::uint32_t maximum_arc_segments{16'384U};
    // Reference retains the original materialized union work. Optimized forces
    // the same exact reductions used automatically for large rule inputs.
    ProcessingMode mode{ProcessingMode::automatic};
    std::size_t union_batch_elements{4096U};
};

struct ArcCoarseningStatistics {
    bool enabled{};
    std::uint32_t segments{};
    std::uint64_t candidate_contours{};
    std::uint64_t changed_contours{};
    std::uint64_t rejected_contours{};
    std::uint64_t input_vertices{};
    std::uint64_t output_vertices{};
    std::uint64_t full_circle_candidates{};
    std::uint64_t partial_arc_candidates{};
    long double maximum_offset_grid{};
    std::uint64_t locally_restored_vertices{};
    std::uint64_t shared_boundary_vertices{};
    std::uint64_t z_separated_pairs{};
    std::uint64_t relation_checks{};
    // Zero denotes legacy segment-count coarsening; positive is the requested
    // source-chain/chord deviation bound for anchored polyline approximation.
    long double tolerance_grid{};
};

struct ProcessingStatistics {
    std::uint64_t expanded_elements{};
    std::uint64_t input_geometry_elements{};
    std::uint64_t normalized_element_contours{};
    std::uint64_t duplicate_geometry_elements{};
    std::uint64_t duplicate_geometry_contours{};
    std::uint64_t duplicate_arrangement_contours{};
    std::uint64_t batched_union_layers{};
    std::uint64_t union_batches{};
    std::uint64_t arrangement_input_segments{};
    std::uint64_t arrangement_candidate_pairs{};
    std::uint64_t arrangement_exact_intersections{};
    std::uint64_t arrangement_vertices{};
    std::uint64_t arrangement_atomic_edges{};
    std::uint64_t arrangement_half_edges{};
    std::uint64_t arrangement_bounded_faces{};
    std::uint64_t output_regions{};
    std::uint64_t output_contours{};
    std::uint64_t output_vertices{};
    long double maximum_quantization_error_dbu{};
    long double database_unit_in_output_units{};
    ArcCoarseningStatistics coarsening;
};

struct ProcessingError {
    std::string message;
    std::optional<config::LayerKey> layer;
    std::optional<hierarchy::SourceTrace> source;
};

struct ProcessingResult {
    std::vector<RuleRegions> rules;
    // Bounds of every normalized BOUNDARY, BOX, and PATH in the expanded top
    // cell, including unconfigured and ignored layer/datatype combinations.
    // This is the configuration-independent reference used by background
    // top_cell_margin bounds.
    std::optional<Bounds> top_cell_bounds;
    // Bounds of active (volume or surface) rule-local union output.
    std::optional<Bounds> bounds;
    ProcessingStatistics statistics;
    std::vector<std::string> warnings;
    std::optional<ProcessingError> error;
    std::optional<gds::SourceUnits> source_units;

    [[nodiscard]] bool succeeded() const noexcept;
};

// Streams leaf instances into normalized geometry while preserving all-input
// bounds, source provenance and configured hierarchy safety limits.
[[nodiscard]] ProcessingResult process_streaming(
    const gds::Library& library,
    const std::string& top_cell,
    const config::Configuration& configuration,
    ProcessingOptions options = {});

// Reprepare normalized rule-local source regions without reopening GDS. Each
// connected source region (with its holes) is a coarsening element; the same
// neighbour, priority/slab, filled-topology and final error checks used before
// the streaming union apply before rebuilding every rule union.
[[nodiscard]] ProcessingResult prepare_regions(
    const ProcessingResult& source,
    const config::Configuration& configuration);

[[nodiscard]] std::string format_error(const ProcessingError& error);

}  // namespace gds2geo::geometry2d
