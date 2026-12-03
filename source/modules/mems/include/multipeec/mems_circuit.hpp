#pragma once

#include <filesystem>

namespace multipeec::mems {

// Field convention (exp(+jwt)): I_into_device = Y*V + Isc*p_incident.
// All paths can be absolute. Output directories must be new.
void fit_circuit(const std::filesystem::path& field_csv,
                 const std::filesystem::path& simulation_json,
                 const std::filesystem::path& output);
void verify_circuit(const std::filesystem::path& field_csv,
                    const std::filesystem::path& simulation_json,
                    const std::filesystem::path& circuit_dir,
                    const std::filesystem::path& raw_dir,
                    const std::filesystem::path& output);

}
