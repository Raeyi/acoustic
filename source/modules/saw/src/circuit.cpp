#include "multipeec/saw.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <stdexcept>
#include <string>
#include <vector>

namespace multipeec::saw {
namespace {

struct Segment {
    double length;
    int cells;
};

struct Line {
    std::vector<Finger> fingers;
    // One segment on either side of every finger, including end boundaries.
    std::vector<Segment> segments;
    int cells = 0;
};

double positive(double value, const char* name) {
    if (!std::isfinite(value) || value <= 0) {
        throw std::invalid_argument(std::string(name) + " must be finite and positive");
    }
    return value;
}

Line discretize(const MeshLayout& mesh, const Parameters& p) {
    positive(p.velocity_m_s, "velocity_m_s");
    positive(p.line_mass_kg_m, "line_mass_kg_m");
    positive(p.force_factor_N_V, "force_factor_N_V");
    positive(p.capacitance_F, "capacitance_F");
    positive(p.aperture_m, "aperture_m");
    positive(p.source_ohm, "source_ohm");
    positive(p.load_ohm, "load_ohm");
    positive(p.f_start_hz, "f_start_hz");
    positive(p.f_stop_hz, "f_stop_hz");
    if (p.f_stop_hz <= p.f_start_hz || p.points < 3 || p.points > 1000000) {
        throw std::invalid_argument("AC LIN needs an increasing band and 3..1000000 samples");
    }
    // The LC ladder's uniform-grid cutoff is v/(pi*dx).
    if (p.cells_per_wavelength < 4) {
        throw std::invalid_argument("At least four cells per shortest wavelength are needed");
    }
    positive(mesh.x_max_m - mesh.x_min_m, "mesh propagation length");
    const double max_dx = positive(p.velocity_m_s / p.f_stop_hz / p.cells_per_wavelength,
                                   "maximum acoustic cell length");
    const auto int_limit = std::numeric_limits<int>::max();
    // The internal reader uses signed integer node, element and branch identifiers.
    // Count three components per cell, three per finger, plus the deck and terminals.
    if (mesh.fingers.size() > static_cast<std::size_t>((int_limit - 32) / 3)) {
        throw std::length_error("Finger count exceeds the SPICE element index range");
    }
    const int max_cells = (int_limit - 32 - 3 * static_cast<int>(mesh.fingers.size())) / 3;
    Line line;
    line.fingers = mesh.fingers;
    std::array<bool, 2> seen_port{};
    for (const auto& finger : line.fingers) {
        if (!std::isfinite(finger.x_m) || finger.x_m < mesh.x_min_m ||
            finger.x_m > mesh.x_max_m || (finger.port != 1 && finger.port != 2) ||
            (finger.sign != -1 && finger.sign != 1)) {
            throw std::invalid_argument("Finger needs an in-domain center, port 1/2 and sign +/-1");
        }
        seen_port[finger.port - 1] = true;
    }
    if (!seen_port[0] || !seen_port[1]) {
        throw std::invalid_argument("Two-port SAW requires at least one finger on each port");
    }
    std::sort(line.fingers.begin(), line.fingers.end(),
              [](const Finger& a, const Finger& b) { return a.x_m < b.x_m; });
    double left = mesh.x_min_m;
    for (std::size_t i = 0; i <= line.fingers.size(); ++i) {
        const double right = i == line.fingers.size() ? mesh.x_max_m : line.fingers[i].x_m;
        const double length = right - left;
        if (length == 0 && i != 0 && i != line.fingers.size()) {
            throw std::invalid_argument("Coincident finger centers cannot be ordered in a 1D SAW line");
        }
        const double count = std::ceil(length / max_dx);
        if (!std::isfinite(count) || count > max_cells - line.cells) {
            throw std::length_error("Discretization exceeds the SPICE element index range");
        }
        if (length > 0 && count < 1) {
            throw std::range_error("Acoustic segment length underflow");
        }
        line.segments.push_back({length, static_cast<int>(count)});
        line.cells += static_cast<int>(count);
        left = right;
    }
    return line;
}

// The same writer stamps every model and bench: only the terminal bindings differ.
void write_network(std::ostream& out, const Line& line, const Parameters& p, bool library) {
    const std::array<std::string, 2> negative{library ? "n1" : "0", library ? "n2" : "0"};
    const double impedance = positive(p.line_mass_kg_m * p.velocity_m_s, "matched impedance");
    const double stiffness = positive(impedance * p.velocity_m_s, "effective line stiffness");
    out << "* Line: series force [N] <-> voltage; rightward velocity [m/s] <-> current.\n"
        << "* Left/right resistors terminate both ends in m' * v. Aperture already in m', n, C0.\n"
        << "* Frequency range [Hz] " << p.f_start_hz << " to " << p.f_stop_hz << '\n'
        << "* Effective velocity [m/s] " << p.velocity_m_s << "; line mass [kg/m] "
        << p.line_mass_kg_m << "; aperture [m] " << p.aperture_m << '\n'
        << "* " << line.cells << " symmetric pi cells; length per cell set by exact finger locations.\n";
    for (int port = 1; port <= 2; ++port) {
        out << "Cport" << port << " p" << port << ' ' << negative[port - 1] << ' '
            << p.capacitance_F << '\n';
    }
    std::string node = "left_end";
    out << "Rleft " << node << " 0 " << impedance << '\n';
    int cell = 0;
    for (std::size_t i = 0; i < line.segments.size(); ++i) {
        const auto& segment = line.segments[i];
        if (segment.cells > 0) {
            const double dx = segment.length / segment.cells;
            const double mass = positive(p.line_mass_kg_m * dx, "cell series mass");
            const double half_c = positive((dx / stiffness) / 2, "half-cell compliance");
            out << "* Segment " << i + 1 << ": dx [m] " << dx << ", cells " << segment.cells << '\n';
            for (int j = 0; j < segment.cells; ++j) {
                ++cell;
                const std::string next = "a" + std::to_string(cell);
                out << "Ca" << cell << ' ' << node << " 0 " << half_c << '\n'
                    << "La" << cell << ' ' << node << ' ' << next << ' ' << mass << '\n'
                    << "Cb" << cell << ' ' << next << " 0 " << half_c << '\n';
                node = next;
            }
        }
        if (i == line.fingers.size()) break;
        const auto& finger = line.fingers[i];
        const auto id = std::to_string(i + 1);
        const auto sensor = "Vsense" + id;
        const auto mid = "m" + id;
        const auto next = "b" + id;
        const double n = finger.sign * p.force_factor_N_V;
        // V(right)-V(left)=n*Vport; I(sensor)=rightward v. The mechanical
        // source delivers n*Vport*v and the electrical dependent source absorbs it.
        out << "* Finger " << id << ": x [m] " << finger.x_m << " port "
            << finger.port << " polarity " << finger.sign << '\n'
            << sensor << ' ' << node << ' ' << mid << " 0\n"
            << "Eforce" << id << ' ' << next << ' ' << mid << " p" << finger.port
            << ' ' << negative[finger.port - 1] << ' ' << n << '\n'
            << "Fcharge" << id << " p" << finger.port << ' ' << negative[finger.port - 1]
            << ' ' << sensor << ' ' << n << '\n';
        node = next;
    }
    out << "Rright " << node << " 0 " << impedance << '\n';
}

constexpr std::array<const char*, 4> filenames{
    "saw_model.sp", "port1_y.sp", "port2_y.sp", "loaded_tx.sp"
};

void write_file(const std::filesystem::path& filename, std::size_t kind,
                const Parameters& p, const Line& line) {
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(filename);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << std::scientific
        << "* SAW two-IDT delay line, effective single-mode AC model\n";
    if (kind == 0) {
        out << "* Instantiation: Xdevice port1+ port1- port2+ port2- SAW\n"
            << ".subckt SAW p1 n1 p2 n2\n";
    } else if (kind == 3) {
        out << "* Voltage-source/load bench: V(p2)/V(src) is loaded voltage transfer.\n"
            << "Vsrc src 0 DC 0 AC 1\nRsource src p1 " << p.source_ohm
            << "\nRload p2 0 " << p.load_ohm << '\n';
    } else {
        out << "* Y matrix column " << kind << ". I_into(port k) = -I(Vpk).\n"
            << "Vp1 p1 0 DC 0 AC " << (kind == 1 ? 1 : 0) << '\n'
            << "Vp2 p2 0 DC 0 AC " << (kind == 2 ? 1 : 0) << '\n';
    }
    write_network(out, line, p, kind == 0);
    if (kind == 0) {
        out << ".ends SAW\n";
    } else {
        out << ".ac lin " << p.points << ' ' << p.f_start_hz << ' ' << p.f_stop_hz << '\n'
            << (kind == 3 ? ".print ac v(p1) v(p2) i(vsrc) v(src)\n"
                          : ".print ac i(vp1) i(vp2) v(p1) v(p2)\n")
            << ".end\n";
    }
    out.close();
}

}  // namespace

void write_decks(const MeshLayout& mesh, const Parameters& p,
                 const std::filesystem::path& output) {
    const auto line = discretize(mesh, p);
    std::filesystem::create_directories(output);
    const auto staging = output / ".saw-spice-staging";
    if (!std::filesystem::create_directory(staging)) {
        throw std::runtime_error("Deck export in progress or incomplete: " + staging.string());
    }
    std::size_t promoted = 0;
    try {
        for (const auto* name : filenames) {
            if (std::filesystem::exists(output / name)) {
                throw std::runtime_error("Will not overwrite an existing SAW deck: " +
                                         (output / name).string());
            }
        }
        for (std::size_t i = 0; i < filenames.size(); ++i) {
            write_file(staging / filenames[i], i, p, line);
        }
        for (const auto* name : filenames) {
            std::filesystem::rename(staging / name, output / name);
            ++promoted;
        }
        std::filesystem::remove(staging);
    } catch (...) {
        std::error_code ec;
        for (std::size_t i = 0; i < promoted; ++i) {
            std::filesystem::remove(output / filenames[i], ec);
        }
        for (const auto* name : filenames) {
            std::filesystem::remove(staging / name, ec);
        }
        std::filesystem::remove(staging, ec);
        throw;
    }
}

}  // namespace multipeec::saw
