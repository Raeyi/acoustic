#pragma once
#include <filesystem>
#include <map>
#include <string>

namespace multipeec::mems {
// Convert the marked zero-thickness electrode sheets to conformal mechanical
// layers, returning the actual revolved top electrode area in square metres.
double prepare_mesh(const std::filesystem::path& gmsh, const std::filesystem::path& mechanical_mesh,
                    double top_thickness_m, double bottom_thickness_m, const std::map<std::string,std::string>& physical_groups);

// Each run must have a fresh output directory. The four frequency sweeps use
// the same coupled axisymmetric P2 piezoelectric, mechanical and acoustic mesh.
void run_field(const std::filesystem::path& mesh, const std::filesystem::path& simulation,
               const std::filesystem::path& materials, const std::filesystem::path& cfs,
               const std::filesystem::path& hdf5_directory, const std::filesystem::path& output);
}

