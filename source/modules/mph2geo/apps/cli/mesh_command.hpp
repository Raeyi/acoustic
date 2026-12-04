#pragma once

#include "gds2geo/mesh/validator.hpp"

#include <filesystem>
#include <iosfwd>
#include <optional>
#include <string>
#include <vector>

namespace gds2geo::geoedit { struct Topology; }

namespace gds2geo::cli {

// Launch the embedded MPH bridge with the same no-shell, job/timeout handling
// used for the external Gmsh worker. All child files stay in private staging.
[[nodiscard]] std::string run_mph_bridge_worker(const std::filesystem::path& python,
                                                std::vector<std::string> arguments,
                                                const std::filesystem::path& staging,
                                                std::ostream& output);

struct MeshSettings {
    std::optional<double> size;
    unsigned timeout_seconds{120U};
};

// Read the staged canonical GEO with the same bounded external Gmsh 4.11.1
// runner. The MSH4.1 result contains native CAD entities, without meshing.
// For a trusted private meshing wrapper, unit_source identifies its original
// self-contained GEO; the wrapper itself may contain an Include.
std::string gmsh_geo_path_literal(const std::filesystem::path& path);

void generate_geometry_topology(const std::filesystem::path& package,
    const std::filesystem::path& geo, const std::filesystem::path& msh,
    std::ostream& output, const std::filesystem::path& unit_source = {},
    unsigned timeout_seconds = 120U);

// File-mode GEOEDIT only. Query native CAD in a second resource-limited
// process, after the standard topology snapshots have been accepted.
void generate_geoedit_native_supports(geoedit::Topology& topology, const std::filesystem::path& geo,
                                      const std::filesystem::path& package);

[[nodiscard]] MeshSettings load_mesh_settings(const std::filesystem::path& path);
[[nodiscard]] std::vector<mesh::PhysicalExpectation> mesh_materials(const std::filesystem::path& matdb);
[[nodiscard]] mesh::ValidationOptions mesh_validation_options(
    const std::filesystem::path& geo,
    const std::vector<mesh::PhysicalExpectation>& expected);

// The input GEO and destination MSH are in a private staging directory. Gmsh is
// a separately launched runtime, discovered beside the exe, by explicit env,
// or on PATH. Only a verified 4.11.1 executable is used; no shell is involved.
[[nodiscard]] mesh::MeshValidationResult generate_mesh(
    const std::filesystem::path& package,
    const std::filesystem::path& geo,
    const std::filesystem::path& msh,
    const std::vector<mesh::PhysicalExpectation>& expected,
    const mesh::ValidationOptions& validation_options,
    const MeshSettings& settings,
    std::ostream& output);

// Triangulate the staged persistent thermal GEO for the straight thermal prisms.
// Sizing and normalization are already embedded in the exported geometry.
void generate_planar_mesh(
    const std::filesystem::path& package,
    const std::filesystem::path& geo,
    const std::filesystem::path& msh,
    std::ostream& output);

// Independently tetrahedralize a staged thermal or EM BRep. It owns the size
// field and optimization settings; import validates before publication.
void generate_tetrahedral_mesh(
    const std::filesystem::path& package,
    const std::filesystem::path& geo,
    const std::filesystem::path& msh,
    std::ostream& output, bool msh41 = false);

// Optimize an already generated private MSH once. The returned candidate must
// pass the normal CAD and material import before it can be published.
[[nodiscard]] std::filesystem::path optimize_raw_tetrahedral_mesh(
    const std::filesystem::path& package, const std::filesystem::path& raw, std::ostream& output);

inline constexpr auto optimize_tetrahedra_worker_flag = "--geo2msh-optimize-worker";
void run_tetrahedral_optimizer_worker(const std::filesystem::path& package,
    const std::filesystem::path& raw_name, const std::filesystem::path& gmsh_directory);

// Compatibility wrapper for the electromagnetic staging names.
void generate_electromagnetic_mesh(
    const std::filesystem::path& package,
    const std::filesystem::path& geo,
    const std::filesystem::path& msh,
    std::ostream& output, bool msh41 = false);

}  // namespace gds2geo::cli
