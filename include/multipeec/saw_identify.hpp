#pragma once
#include <filesystem>

namespace multipeec::saw {
// Identify a reciprocal positive-real two-port from both field admittance columns.
// Read source/load/sweep from simulation.json and create a new persistent run directory.
void identify_field_circuit(const std::filesystem::path& field_csv,
                            const std::filesystem::path& simulation_json,
                            const std::filesystem::path& output);
}
