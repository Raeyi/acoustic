#pragma once

#include "gds2geo/geoedit/topology.hpp"

#include <string_view>

namespace gds2geo::geoedit {

// The native .geo_unrolled export must explicitly declare every CAD edge as
// Line and every face as Plane Surface. Entity bounds alone cannot prove this.
void qualify_native_planar(Topology& topology, const std::filesystem::path& native_geo);

// Turn native curve and plane observations into bounded analytic supports.
// Existing saved supports take precedence over reconstructed child geometry.
void certify_file_geometry(Topology& topology);

// Resolve an exact analytic endpoint to its unique native topological point.
[[nodiscard]] std::array<double, 3> native_vertex_position(
    const Topology& topology, const std::array<double, 3>& point);

// Query the same staged model through the Gmsh 4.11.1 SDK and independently
// match the native entities to the bounded command-line topology snapshot.
void read_native_supports(Topology& topology, const std::filesystem::path& geo,
                          const std::filesystem::path& runtime_directory,
                          const std::filesystem::path& gmsh_directory = {});

// Infer native child ownership geometrically. This supplies proposed lineage;
// callers must subsequently run the full point/line/surface coverage audit.
// Physical membership is inherited independently of material identifiers.
[[nodiscard]] std::map<EntityKey, EntityKey> inherit_native_ownership(
    const Topology& before, Topology& after);

// Persist the current, audited native CAD as self-contained OpenCASCADE GEO.
// Precise Point coordinates and explicit Physical tags replace Gmsh's rounded
// export and implicit physical IDs. No model history or sidecar is embedded.
[[nodiscard]] std::string render_native_geometry(const Topology& topology,
    const std::filesystem::path& native_geo, double meters_per_unit);

// Exact structural identity after saving and reopening a native GEO.
void verify_native_roundtrip(const Topology& expected, const Topology& actual);

// Carry audited analytic supports for rounded native intersections in GEO
// comments. The digest binds the comments to the exact saved model.
void append_native_supports(const Topology& topology, std::string& geo);
void restore_native_supports(Topology& topology, std::string_view geo);

} // namespace gds2geo::geoedit
