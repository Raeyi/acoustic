#pragma once

#include <filesystem>
#include <vector>

namespace multipeec::saw {

struct Finger {
    double x_m;
    int port;  // 1 = transmit IDT, 2 = receive IDT
    int sign;  // +1 or -1 follows the physical electrode group
};

struct MeshLayout {
    double x_min_m, x_max_m;
    std::vector<Finger> fingers;
};

// Modal mass, transduction and port capacitance already include physical aperture.
struct Parameters {
    double velocity_m_s, line_mass_kg_m, force_factor_N_V, capacitance_F;
    double aperture_m, source_ohm, load_ohm, f_start_hz, f_stop_hz;
    int points, cells_per_wavelength;
};

MeshLayout read_mesh(const std::filesystem::path& msh);
Parameters read_parameters(const std::filesystem::path& simulation,
                           const std::filesystem::path& materials);
void write_decks(const MeshLayout& mesh, const Parameters& parameters,
                 const std::filesystem::path& output);

// Creates a new run directory and retains its execution status and inputs.
void export_case(const std::filesystem::path& msh,
                 const std::filesystem::path& simulation,
                 const std::filesystem::path& materials,
                 const std::filesystem::path& output);

}  // namespace multipeec::saw
