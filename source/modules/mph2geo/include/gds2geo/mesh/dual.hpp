#pragma once

#include "gds2geo/config/config.hpp"
#include "gds2geo/geometry2d/processor.hpp"
#include "gds2geo/mesh/validator.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace gds2geo::mesh {
enum class GeometryTarget { thermal, electromagnetic };
enum class ThermalMeshKind { prism, tetrahedral };
namespace detail { struct DualData; }

struct DualMeshOptions {
    // In the process output unit, not in the private meshing coordinate system.
    std::optional<double> size;
    std::size_t maximum_nodes{2'000'000U};
    std::size_t maximum_elements{10'000'000U};
    // Geometry/topology and positive-volume checks always remain enabled.
    bool optimize_mesh{true};
    bool check_mesh_quality{true};
    std::function<void(std::string_view)> progress;
    // The GDS user unit of the formal target GEO, in meters. Legacy packages
    // render in the process unit. Mesh algorithms always use their own scales.
    std::optional<double> geo_meters_per_unit;
};

struct DualMeshPlan {
    // Run Gmsh 4.11.1 on this private file with -2 -format msh2 -o planar.msh.
    // The file already supplies size/order/save settings. Its normalized XY
    // coordinates are private and are transformed back during write_dual.
    std::filesystem::path planar_geo;
    std::size_t projected_regions{};
    std::size_t thermal_z_planes{};
    std::size_t electromagnetic_z_planes{};
    // Twice the largest conductor near-field size, in the process output unit.
    // Only a suggestion for automatically cropped backgrounds; never applied
    // implicitly to a caller's explicitly specified physical domain.
    double suggested_dielectric_xy_margin{};
    std::shared_ptr<const detail::DualData> data;
};

struct DualEntity {
    std::int32_t entity{};
    std::uint64_t material{};
    std::string role;
    std::size_t element_count{};
};

struct DualMeshSummary {
    std::size_t nodes{};
    // Point1/Line2 mesh elements, distinct from CAD entity counts.
    std::size_t points{};
    std::size_t lines{};
    std::size_t triangles{};
    std::size_t quadrangles{};
    std::size_t prisms{};
    std::size_t tetrahedra{};
    double minimum_tetrahedron_quality{};
    std::vector<DualEntity> volume_entities;
    std::vector<PhysicalExpectation> physical_groups;
    std::size_t conductor_strips_repaired{};
    std::size_t conductor_nodes_removed{};
};

struct DualMeshResult {
    DualMeshSummary thermal;
    DualMeshSummary electromagnetic;
    std::int32_t thermal_boundary_physical_tag{};
};

// Both configurations address the same planar LayerKeys and output unit.
// Legacy prism mode requires thermal volumes. Tetrahedral mode also accepts
// thermal material sheets and skips the shared XY projection. The caller owns material
// adaptation: material_code binds each role to the shared MATDB. No material
// property values, ports, excitations or boundary conditions are invented here.
// Throws on invalid ownership/geometry/limits; legacy mode writes planar_geo
// inside the caller's private staging directory.
[[nodiscard]] DualMeshPlan prepare_dual(
    const geometry2d::ProcessingResult& planar,
    const config::Configuration& thermal_configuration,
    const config::Configuration& electromagnetic_configuration,
    const std::filesystem::path& workspace,
    const std::vector<PhysicalExpectation>& materials,
    const DualMeshOptions& options = {},
    ThermalMeshKind thermal_mesh_kind = ThermalMeshKind::prism);

// Resolves material ownership once for the selected target. Both targets use
// the complete reduced source before EM dielectric omission; no other target
// geometry, target-specific subdivision or target validation is performed.
[[nodiscard]] DualMeshPlan prepare_target(
    const geometry2d::ProcessingResult& planar,
    const config::Configuration& configuration,
    const std::filesystem::path& workspace,
    const std::vector<PhysicalExpectation>& materials,
    GeometryTarget target,
    const DualMeshOptions& options = {});

// Reconstructs only the internal conformal XY meshing view of a verified plan.
// The formal thermal model remains a three-dimensional volume model.
void write_planar_projection(const DualMeshPlan& plan, const std::filesystem::path& path);

// Uses one conformal XY triangulation, extrudes exact vertical thermal prisms,
// and splits each EM slab prism into three consistent first-order tetrahedra.
// Outputs independent, dense node IDs. Thermal explicit faces cover precisely
// external and unlike-material interfaces; EM material sheets are retained
// even when both adjacent bodies have the same material. Per-file writes are
// atomic; the caller publishes the complete output directory transactionally.
[[nodiscard]] DualMeshResult write_dual(
    const DualMeshPlan& plan,
    const std::filesystem::path& planar_mesh,
    const std::filesystem::path& thermal_mesh,
    const std::filesystem::path& electromagnetic_mesh);

// Legacy thermal route for saved v1/v2/v3 packages. New unified preparation
// uses the shared tetrahedral writer/importer below.
[[nodiscard]] DualMeshSummary write_thermal(
    const DualMeshPlan& plan,
    const std::filesystem::path& planar_mesh,
    const std::filesystem::path& thermal_mesh);

// Writes private, centered micrometer BRep geometry for Gmsh 4.11.1 -3.
// Material assignment is recovered from the verified ownership model after
// BooleanFragments, so OCC renumbering never changes MATDB identities.
void write_electromagnetic_geo(
    const DualMeshPlan& plan,
    const std::filesystem::path& electromagnetic_geo);

// Shared unstructured Tet4/material-Tri3 core. Each target is generated and
// validated independently from its own formal geometry model.
void write_tetrahedral_geo(const DualMeshPlan& plan, GeometryTarget target,
                          const std::filesystem::path& geometry);
[[nodiscard]] DualMeshSummary import_tetrahedral_mesh(
    const DualMeshPlan& plan, GeometryTarget target,
    const std::filesystem::path& private_mesh, const std::filesystem::path& output);

// Reads first-order ASCII MSH2 from that private geometry, validates material
// coverage and conformal sheet facets, and publishes output-unit coordinates.
[[nodiscard]] DualMeshSummary import_electromagnetic_mesh(
    const DualMeshPlan& plan,
    const std::filesystem::path& private_mesh,
    const std::filesystem::path& electromagnetic_mesh);

} // namespace gds2geo::mesh
