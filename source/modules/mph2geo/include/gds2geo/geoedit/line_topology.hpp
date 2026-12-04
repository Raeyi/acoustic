#pragma once

#include "gds2geo/geoedit/topology.hpp"

#include <array>
#include <vector>

namespace gds2geo::geoedit {

using Coordinates = std::array<double, 3>;
// An audited edited curve tag and its original curve tag.
using CurveLineage = std::map<std::int32_t, std::int32_t>;

struct LineRequest {
    Coordinates start{}, end{};
};

struct LineNode {
    Coordinates point{};
    PointHost host;
};

struct LineSegment {
    Coordinates start{}, end{};
    // Unique lowest-dimensional base host of the open segment. Dimension -1
    // denotes a free interval, 1 an existing base edge, and 2/3 an embedding.
    PointHost host;
    // Recomputed exact request support for in-memory geometric auditing. The
    // persisted network stores endpoints/host dimension only.
    LineRequest support{};
};

struct LineAnalysis {
    // Includes explicit points, requested endpoints and all required crossing
    // points; existing base points are included only when one of these uses it.
    std::vector<LineNode> nodes;
    // Undirected, non-overlapping intervals in deterministic coordinate order.
    std::vector<LineSegment> segments;
};

[[nodiscard]] LineAnalysis analyze_lines(const Topology& base,
    const std::vector<Coordinates>& points, const std::vector<LineRequest>& lines);

// Audit a complete cumulative edit against the unedited native CAD. Geometry
// may be subdivided, but its coverage, materials and native associations must
// remain intact. Requested point/line endpoints are preserved without snapping.
SurfacePlanes verify_geometry_edits(const Topology& base, const Topology& edited,
    const std::vector<Coordinates>& points, const std::vector<LineRequest>& lines,
    CurveSupports* curves = nullptr, CurveLineage* lineage = nullptr);

} // namespace gds2geo::geoedit
