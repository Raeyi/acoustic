#pragma once

#include <filesystem>
#include <cstddef>

namespace multipeec::saw {
// Executes two independent local openCFS harmonic sweeps in a new output directory.
// The HDF5 directory contains the native HDF5 and high-level shared libraries.
void run_field(const std::filesystem::path& mesh, const std::filesystem::path& simulation,
               const std::filesystem::path& materials, const std::filesystem::path& cfs,
               const std::filesystem::path& hdf5_directory, const std::filesystem::path& output);
// Sample the two components of surface displacement for both native drive solutions.
// Samples are interpolated on the physical FreeTop edges of the P1 field mesh.
void export_surface_profile(const std::filesystem::path& field_directory, const std::filesystem::path& hdf5_directory,
                            double x_start_m, double x_end_m, std::size_t sample_count, const std::filesystem::path& output);
// Integrate positive full-depth dissipation separated by two vertical reference cuts.
void export_power_partition(const std::filesystem::path& field_directory, const std::filesystem::path& hdf5_directory,
                            double x_start_m, double x_end_m, const std::filesystem::path& output);
}
