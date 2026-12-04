#pragma once

#include "gds2geo/mesh/material_trio.hpp"
#include "gds2geo/technology/importer.hpp"

#include <filesystem>
#include <iosfwd>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace gds2geo::mesh { enum class GeometryTarget; }

namespace gds2geo::cli {

struct AutomaticPaths {
    std::filesystem::path executable_directory;
    std::filesystem::path input_directory;
    std::filesystem::path output_directory;
    std::optional<std::filesystem::path> runtime_override{};
};

// Remove the one common runtime option before the command-specific parser.
// Parsing and validation never create directories. Relative runtime paths use cwd.
struct RuntimeArguments {
    std::vector<std::string> arguments;
    std::optional<std::filesystem::path> directory;
    bool informational{};

    [[nodiscard]] std::vector<char*> pointers();
};

[[nodiscard]] RuntimeArguments parse_runtime_arguments(int argc, char* argv[]);
[[nodiscard]] bool runtime_command_supported(const RuntimeArguments& arguments, std::string_view program);
// Check protected input/output/configuration identities before opening any log.
void validate_runtime_override(const RuntimeArguments& arguments, std::string_view program);

enum class MeshTarget { dual = 1, thermal = 2, electromagnetic = 3 };

[[nodiscard]] constexpr const char* mesh_program_name(MeshTarget target) {
    return target == MeshTarget::thermal ? "geo2thermal" :
        target == MeshTarget::electromagnetic ? "geo2em" : "geo2msh";
}

// Load optional gds2geo_setting.json beside the executable or in DATA/Setting/.
// Reject two settings files. Relative paths start at the executable directory,
// independent of cwd; absent settings retain input/ and output/.
// Explicit mesh paths disable settings loading while retaining exe discovery.
[[nodiscard]] AutomaticPaths automatic_paths(std::string_view executable_argument, bool read_settings = true);

// Resolve an explicit package path relative to cwd. When a stable identity is
// required, reject Windows spellings that can change upon creation.
[[nodiscard]] std::filesystem::path package_directory(const std::filesystem::path& path, bool stable_identity);

// Portable DATA/Setting layouts collect logs under DATA/runtime/;
// other layouts retain a runtime/ child. Validate paths before/after creation.
[[nodiscard]] std::filesystem::path runtime_directory(const std::filesystem::path& parent);
[[nodiscard]] std::filesystem::path runtime_directory(const AutomaticPaths& paths);

struct SourceInputRequest {
    std::filesystem::path input_gds;
    std::filesystem::path technology_file;
    std::optional<std::string> top_cell;
    // Automatic selection must remain unique until source publication.
    bool automatic_selection{};
    // Optional complete native MATDB seed; source Volume IDs must match technology.
    std::filesystem::path material_seed{};
    // Explicit portable library for GDS + CSV target generation.
    std::filesystem::path materials_library{};
};

// Read model.gds + model_info.csv.
// paths.output_directory is the source package directory; no Gmsh is launched.
[[nodiscard]] int run_automatic_source_input(
    const AutomaticPaths& paths,
    std::ostream& output,
    std::ostream& error);

struct GeometryOutput {
    std::optional<mesh::GeometryTarget> target; // Empty for the exact source package.
    std::filesystem::path directory;
    std::filesystem::path geo_name;
    bool legacy_materials{};
    std::optional<std::filesystem::path> mapping_name{};

    [[nodiscard]] const char* kind() const;
    [[nodiscard]] std::filesystem::path mapping_filename() const;
    [[nodiscard]] std::vector<std::filesystem::path> filenames(bool shared_materials) const;
};

// All requested targets share one verified source. An empty output list
// publishes the exact source to paths.output_directory.
[[nodiscard]] int run_source_input(
    const AutomaticPaths& paths,
    const SourceInputRequest& request,
    std::ostream& output,
    std::ostream& error,
    std::vector<GeometryOutput> packages = {});

// Prepare a read-only source package into a distinct destination package.
[[nodiscard]] int run_prepare_input(
    const AutomaticPaths& paths,
    std::ostream& output,
    std::ostream& error,
    MeshTarget target = MeshTarget::dual);

struct MeshFiles {
    std::filesystem::path geo;
    std::filesystem::path mapping;
    std::string msh_name;
};

struct MeshRequest {
    MeshTarget target;
    std::filesystem::path input_directory;
    std::filesystem::path output_directory;
    std::optional<mesh::MeshSizeBounds> mesh_size{}; // Explicit bounds in the target's GEO units.
    std::optional<MeshFiles> files{};
};

// Mesh previously prepared packages. Validate every input before running Gmsh
// and publish every requested output together while holding all bundle locks.
[[nodiscard]] int run_geo_input(
    const AutomaticPaths& paths,
    std::ostream& output,
    std::ostream& error,
    const std::vector<MeshRequest>& requests,
    bool explicit_target);

}  // namespace gds2geo::cli
