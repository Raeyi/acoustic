#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace gds2geo::geoedit {

using EntityKey = std::pair<int, std::int32_t>;

struct NativeSurface {
    std::array<double, 3> origin{};
    std::array<double, 3> normal{};
    std::array<std::array<double, 3>, 2> tangents{};
};

struct PlaneSupport {
    std::array<std::array<double,3>,3> basis{};
    NativeSurface affine{};
};
using SurfacePlanes = std::map<std::int32_t,PlaneSupport>;

struct CurveSupport {
    // Certified interval endpoints correspond to the native curve's boundary
    // order. Native point coordinates themselves remain unchanged.
    std::array<std::array<double,3>,2> endpoints{};
    std::array<std::array<double,3>,2> line{};
    std::array<PlaneSupport,2> planes{};
    bool intersection{};
    // Nonzero only when the native affine line cannot be represented by
    // joining two rounded XYZ samples. In this case line[0] is its origin.
    std::array<double,3> affine_direction{};
};
using CurveSupports = std::map<std::int32_t,CurveSupport>;

struct NativeCurve {
    // Parametric endpoint evaluations, in the order of TopologyEntity::boundary.
    std::array<std::array<double, 3>, 2> endpoints{};
    std::array<double, 3> origin{};
    std::array<double, 3> direction{};
};

struct TopologyEntity {
    std::array<double, 6> bounds{};
    std::vector<std::int32_t> physical;
    std::vector<std::int32_t> boundary;
};

struct Topology {
    std::map<EntityKey, TopologyEntity> entities;
    std::map<EntityKey, std::string> physical_names;
    // Native Point In Surface/Volume constraints, keyed by actual point tag.
    std::map<std::int32_t, std::vector<EntityKey>> point_embeddings;
    // Native Line/Curve In Surface/Volume constraints, keyed by actual curve tag.
    std::map<std::int32_t, std::vector<EntityKey>> curve_embeddings;
    // Native Surface In Volume constraints. Boundary incidences remain in
    // entities; an embedded face is a two-sided interior mesh constraint.
    std::map<std::int32_t, std::vector<EntityKey>> surface_embeddings;
    bool constraints_complete{};
    // Enabled after canonical model checks, or after qualify_native_planar
    // proves every native edge is a Line and every face a Plane Surface.
    bool general_planar{};
    // In-memory certificates returned by the complete surface/line audit.
    // They retain exact supporting source planes without changing the native
    // coordinates used for exact vertex reuse and persisted CAD identity.
    SurfacePlanes surface_planes;
    CurveSupports curve_supports;
    // Native type certificates from the complete .geo_unrolled audit. An edge
    // with two endpoints alone does not prove that it is a straight Line.
    std::set<std::int32_t> straight_curves;
    std::set<std::int32_t> planar_surfaces;
    // Centers of exact Circle declarations, keyed by native curve tag.
    // An exporter-generated center is a construction point, not a CAD entity.
    std::map<std::int32_t, std::array<double, 3>> circular_curve_centers;
    // Populated only by the file-path GEOEDIT entry point from bounded native CAD.
    std::map<std::int32_t, NativeCurve> native_curves;
    std::map<std::int32_t, NativeSurface> native_surfaces;
    bool native_occ{};
    [[nodiscard]] std::int32_t maximum_point_tag() const;
};

struct PointHost {
    // -1/0: free point outside the geometry; 0/tag: reuse that exact point.
    int dimension{-1};
    std::int32_t tag{};
};

// Read the bounded ASCII MSH4.1 CAD snapshot produced by Gmsh -0. Mesh data
// must be absent or empty. Throws on malformed, incomplete or unsupported data.
// Native material trios may opt into independent Physical selections: multiple
// memberships and unnamed positive tags are retained. Legacy defaults stay strict.
[[nodiscard]] Topology read_topology(const std::filesystem::path& path,
                                    bool physical_selections = false);

// Gmsh's MSH text truncates some binary64 point coordinates to 16 digits.
// A private wrapper can export Point{tag} with Printf("%.17g"). The sidecar is
// GEOEDIT_POINTS_V1 <count>, followed by exactly count lines of tag x y z.
// It must enumerate precisely the snapshot points and differ only by numeric
// serialization rounding. The coordinates are then restored before predicates.
[[nodiscard]] Topology read_topology(const std::filesystem::path& path,
                                    const std::filesystem::path& coordinates_path,
                                    const std::filesystem::path& constraints_path = {},
                                    bool physical_selections = false);

// Optional constraints_path is a private native .geo_unrolled audit, never a
// published geometry dependency. Save it with Mesh.Format=10, then append via
// Printf this exact final nonblank line: // GEOEDIT_CONSTRAINTS_V1_END
// Point declarations must enumerate all snapshot points. Point, Line/Curve and
// Surface embeddings must reference actual entities. Missing/truncated/unknown data
// fails explicitly.

// Caller must validate the canonical GEO/JSON contract or qualify_native_planar:
// MSH Entities alone cannot distinguish straight edges from curves. Canonical
// bases are horizontal sheets/vertical prisms; qualified native CAD and audited
// surface edits also support general planar sheets and solids.
// Both paths include holes, concavity, split/shared boundaries and free points.
// Select the unique lowest-dimensional host; independent coincident entities
// are ambiguous. No physical snapping tolerance is used and coordinates never
// move. Numerically unresolved predicates fail explicitly instead of snapping.
[[nodiscard]] PointHost locate_point(const Topology& topology,
                                     const std::array<double, 3>& point);

// Compare geometric point multisets, polygonal surface rings (ignoring newly
// split collinear edges), volume boundary-face multisets and material ownership.
// OCC may renumber old entities. Exactly one ungrouped point must be added with
// the requested tag. The edited topology must include complete native embedding
// constraints; actual association must agree with the original geometric host.
void verify_point_addition(const Topology& before, const Topology& after,
                          const std::array<double, 3>& point, std::int32_t tag);

// Validate an untrusted edited package against the separately reconstructed
// unedited canonical base. Every declared edit must add one distinct point;
// no declared coordinate may already occur in the base or another edit.
void verify_point_additions(const Topology& base, const Topology& edited,
                           const std::vector<std::array<double, 3>>& points);

} // namespace gds2geo::geoedit
