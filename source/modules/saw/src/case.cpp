#include "multipeec/saw.hpp"
#include "picojson.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>

namespace multipeec::saw {
namespace fs = std::filesystem;
namespace {
using Object = picojson::object;
using Value = picojson::value;

Object json_object(const fs::path& path) {
    std::ifstream stream(path, std::ios::binary);
    if (!stream) throw std::runtime_error("Cannot open JSON: " + path.string());
    const std::string bytes((std::istreambuf_iterator<char>(stream)), {});
    Value value;
    std::string error;
    auto end = picojson::parse(value, bytes.begin(), bytes.end(), &error);
    bool trailing = std::any_of(end, bytes.end(), [](unsigned char c){ return !std::isspace(c); });
    if (stream.bad() || !error.empty() || trailing || !value.is<Object>())
        throw std::runtime_error("Invalid JSON object: " + path.string() + " " + error);
    return value.get<Object>();
}

const Value& get(const Object& object, const char* key) {
    auto it = object.find(key);
    if (it == object.end()) throw std::runtime_error(std::string("Missing field: ") + key);
    return it->second;
}

void require_text(const Object& object, const char* key, const char* expected) {
    const auto& value = get(object, key);
    if (!value.is<std::string>() || value.get<std::string>() != expected)
        throw std::runtime_error(std::string("Unsupported ") + key + " (expected " + expected + ")");
}

double positive(const Object& object, const char* key) {
    const auto& value = get(object,key);
    if (!value.is<double>() || !std::isfinite(value.get<double>()) || value.get<double>() <= 0)
        throw std::runtime_error(std::string("Expected a finite positive value for ") + key);
    return value.get<double>();
}

int count(const Object& object, const char* key) {
    const double n = positive(object,key);
    if (n != std::floor(n) || n > std::numeric_limits<int>::max())
        throw std::runtime_error(std::string("Expected a representable integer for ") + key);
    return static_cast<int>(n);
}

void record(const fs::path& path, const Object& data) {
    std::ofstream stream(path);
    stream.exceptions(std::ios::failbit | std::ios::badbit);
    stream << Value(data).serialize(true) << '\n';
    stream.close();
}
}  // namespace

Parameters read_parameters(const fs::path& simulation, const fs::path& materials) {
    const auto sim = json_object(simulation);
    const auto mat = json_object(materials);
    require_text(sim,"schema","multipeec-saw-delayline-v1");
    require_text(mat,"schema","multipeec-saw-effective-material-v1");
    require_text(sim,"units","SI");
    require_text(sim,"mechanical_termination","matched_both_ends");
    const auto& provenance = get(mat,"parameter_origin");
    if (!provenance.is<std::string>() || provenance.get<std::string>().empty())
        throw std::runtime_error("Effective material parameters need a declared origin");
    const auto& sweep_value = get(sim,"sweep");
    if (!sweep_value.is<Object>()) throw std::runtime_error("Expected sweep object");
    const auto& sweep = sweep_value.get<Object>();
    const double aperture = positive(sim,"aperture_m");
    Parameters p{positive(mat,"phase_velocity_m_s"),
        positive(mat,"modal_areal_mass_kg_m2")*aperture,
        positive(mat,"finger_force_per_aperture_N_per_V_m")*aperture,
        positive(mat,"static_capacitance_per_idt_per_aperture_F_m")*aperture,
        aperture, positive(sim,"source_ohm"), positive(sim,"load_ohm"),
        positive(sweep,"start_hz"), positive(sweep,"stop_hz"),
        count(sweep,"points"), count(sim,"cells_per_shortest_wavelength")};
    if (p.f_stop_hz <= p.f_start_hz || p.points < 3 || p.points > 1000000 ||
        p.cells_per_wavelength < 4)
        throw std::runtime_error("AC LIN requires an increasing range, 3..1000000 points and >=4 cells/wavelength");
    for (double value : {p.line_mass_kg_m, p.force_factor_N_V, p.capacitance_F})
        if (!std::isfinite(value) || value <= 0)
            throw std::runtime_error("Aperture-scaled material parameter out of range");
    return p;
}

void export_case(const fs::path& msh, const fs::path& simulation, const fs::path& materials,
                 const fs::path& output) {
    if (!fs::create_directories(output)) throw std::runtime_error("Output directory already exists");
    Object status{{"stage",Value("input")},{"status",Value("in_progress")},
                  {"model",Value("effective_single_mode_delayline_v1")}};
    const auto manifest = output / "execution.json";
    record(manifest,status);
    try {
        const auto snapshot = output / "input";
        fs::create_directory(snapshot);
        fs::copy_file(msh,snapshot/"layout.msh");
        fs::copy_file(simulation,snapshot/"simulation.json");
        fs::copy_file(materials,snapshot/"materials.json");
        auto p = read_parameters(snapshot/"simulation.json",snapshot/"materials.json");
        status["stage"] = Value("mesh");
        auto mesh = read_mesh(snapshot/"layout.msh");
        picojson::array fingers;
        for (const auto& f : mesh.fingers)
            fingers.emplace_back(Object{{"port",Value(double(f.port))},{"polarity",Value(double(f.sign))},
                                        {"x_m",Value(f.x_m)}});
        status["x_min_m"] = Value(mesh.x_min_m);
        status["x_max_m"] = Value(mesh.x_max_m);
        status["fingers"] = Value(fingers);
        status["stage"] = Value("spice_export");
        record(manifest,status);
        write_decks(mesh,p,output);
        status["status"] = Value("completed");
        record(manifest,status);
    } catch (const std::exception& error) {
        status["status"] = Value("failed");
        status["error"] = Value(error.what());
        record(manifest,status);
        throw;
    }
}
}  // namespace multipeec::saw
