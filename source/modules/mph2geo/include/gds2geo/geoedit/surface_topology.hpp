#pragma once

#include "gds2geo/geoedit/line_topology.hpp"

namespace gds2geo::geoedit {

struct SurfaceRequest {
    std::vector<Coordinates> vertices;
};

// A finite, simple planar polygon with one outer ring. Vertices are ordered;
// closure is implicit. No snapping, planar fitting or automatic repair.
void validate_surface_request(const SurfaceRequest& request);

// Compare the native result of all cumulative surface operations with the
// unedited model. Proves each original/request domain's complete coverage,
// original material ownership, and conformal subdivision/embedding in solids.
SurfacePlanes verify_surface_edits(const Topology& base, const Topology& edited,
                                   const std::vector<SurfaceRequest>& requests,
                                   CurveSupports* curves = nullptr, CurveLineage* lineage = nullptr);

// True only when the face domain, every requested vertex and every boundary
// interval already exist, so keeping the original package is sufficient.
[[nodiscard]] bool surface_is_reused(const Topology& topology,
                                     const SurfaceRequest& request);

} // namespace gds2geo::geoedit
