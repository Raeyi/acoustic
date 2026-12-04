#pragma once

#include "gds2geo/geoedit/topology.hpp"

#include <iosfwd>

namespace gds2geo::geoedit {

// Private exchange between GEOEDIT and its resource-limited CAD worker.
inline constexpr auto native_snapshot_flag = "--geoedit-native-cad-worker";
inline constexpr auto native_snapshot_name = "geoedit-native-cad.txt";
void write_native_snapshot(const Topology& topology, std::ostream& stream);
void load_native_snapshot(Topology& topology, std::istream& stream);

// Operates on a discrete mesh in the isolated GEO2MSH worker.
void optimize_native_tetrahedra(const std::filesystem::path& raw, const std::filesystem::path& candidate,
                                const std::filesystem::path& runtime_directory,
                                const std::filesystem::path& gmsh_directory);

} // namespace gds2geo::geoedit
