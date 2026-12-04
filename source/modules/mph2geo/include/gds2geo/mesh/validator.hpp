#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace gds2geo::mesh {

struct PhysicalExpectation {
    int dimension{};
    std::int32_t tag{};
    std::string name;
    // Zero requires a nonempty group; otherwise require this exact count.
    std::size_t exact_element_count{};
};

struct ValidationOptions {
    // Callers may lower these positive hard ceilings, but not raise them.
    std::uintmax_t maximum_file_bytes{1024ULL * 1024ULL * 1024ULL};
    std::size_t maximum_nodes{2'000'000U};
    std::size_t maximum_elements{10'000'000U};
    std::size_t maximum_physical_groups{10'000U};
    std::size_t maximum_line_bytes{65'536U};
    // Set only for verified GEO Surface groups whose every member is part of
    // a Volume boundary. Standalone surfaces remain valid without this check.
    // Each marked triangle must be the exact node-tag face of one or two
    // tetrahedra; two tetrahedra must lie on opposite sides of that face.
    std::set<std::int32_t> require_volume_boundary_surface_tags;
    // If set, require an explicit MSH4.1 GDS2GEOUnits declaration with this dim.
    // Otherwise a legacy file may omit units; no implicit unit is assigned here.
    std::optional<double> expected_meters_per_unit;
    // Material-trio callers validate entity assignments separately. Physical
    // groups are optional selections (including CAD points/curves), not port
    // impedance records or material IDs. Legacy callers retain strict policy.
    bool physical_groups_are_selections{};
    // Explicit material-trio Via policy, after validating mapping against CAD.
    // These preserved Volume entities must have no Tet4; a Physical Volume
    // selection may be empty only if every one of its members is in this set.
    std::set<std::int32_t> surface_only_volume_entities;
};

struct PhysicalMeshSummary {
    int dimension{};
    std::int32_t tag{};
    std::string name;
    std::size_t element_count{};
    // Length for dimension 1, area for 2, volume for 3, in GEO coordinate units.
    double measure{};
    std::array<double, 3> minimum{};
    std::array<double, 3> maximum{};
    // Populated only for explicitly requested Volume boundary Surface groups.
    std::size_t shared_face_count{};
};

struct MeshValidationResult {
    bool valid{};
    std::string message;
    std::size_t node_count{};
    std::size_t point_count{};
    // Includes ungrouped CAD curve elements as well as excitation lines.
    std::size_t line_count{};
    std::size_t triangle_count{};
    std::size_t tetrahedron_count{};
    // Normalized mean-ratio quality: regular tetrahedron = 1, degeneration = 0.
    // Zero if there are no tetrahedra. Positive slivers are reported, not rejected.
    double min_tetrahedron_quality{};
    std::vector<PhysicalMeshSummary> groups;
    // Meters per stored coordinate unit; absent for legacy undeclared meshes.
    std::optional<double> meters_per_unit;
};

// Read-only, bounded, streaming validation of Gmsh 2.2/4.1 ASCII first-order meshes.
// Expected names/tags/dimensions must come from the already validated GEO and
// its paired MATDB, plus explicitly configured dimension-1 port groups. Checks
// exact group equality and nonempty triangles/tetrahedra for every material
// group, optionally with an exact element count. Excitation groups contain
// two-node lines whose node IDs are independent of each other and of all
// triangles/tetrahedra. Each line has one positive finite scalar in the
// PortResistanceOhm ElementData section, keyed by its element ID. Port
// attachment and configured resistance are checked by the caller.
// MSH4.1 may additionally contain ungrouped CAD Point1/Line2 elements; these
// retain ordinary shared boundary nodes and carry no port resistance data.
// MSH4.1 additionally accepts one GDS2GEOUnits dim declaration (optionally
// preceded by legacy version = 1) after
// MeshFormat or Elements/PortResistanceOhm data. Coordinates stay unchanged.
// Historical MSH2.2 excitation behavior is unchanged. Rejects other extra
// sections, unsupported element types, invalid
// IDs/references, duplicate simplices, nonfinite/degenerate/inverted elements.
// This is structural mesh validation, not FEM accuracy/convergence acceptance.
[[nodiscard]] MeshValidationResult verify_msh2(
    const std::filesystem::path& mesh_path,
    const std::vector<PhysicalExpectation>& expected_groups,
    const ValidationOptions& options = {});

}  // namespace gds2geo::mesh
