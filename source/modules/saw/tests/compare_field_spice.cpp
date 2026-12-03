// Compare actual openCFS terminal admittance against an independently solved
// SPICE AC sweep. A zero or missing sample never acquires an interpolated phase.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Complex = std::complex<double>;
using Matrix = std::array<Complex, 4>;
using Table = std::vector<struct Sample>;
constexpr double pi = 3.14159265358979323846;
const double missing = std::numeric_limits<double>::quiet_NaN();
const std::array<std::string, 4> ports{"11", "12", "21", "22"};

struct Sample { double hz; Matrix s; };

std::vector<std::string> split(std::string line) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    std::istringstream in(line);
    std::vector<std::string> words;
    std::string word;
    while (std::getline(in, word, ',')) words.push_back(word);
    return words;
}

double numeric(const std::string& word) {
    std::size_t end = 0;
    double v = std::stod(word, &end);
    if (!std::isfinite(v) || end != word.size()) throw std::runtime_error("Invalid numeric field " + word);
    return v;
}

Matrix scattering(const Matrix& y, double r) {
    const Complex a = 1.0+r*y[0], b=r*y[1], c=r*y[2], d=1.0+r*y[3];
    const Complex det=a*d-b*c;
    if (!(std::abs(det)>0)) throw std::runtime_error("Singular Y-to-S conversion");
    return {2.0*d/det-1.0,-2.0*b/det,-2.0*c/det,2.0*a/det-1.0};
}

Table load(const std::filesystem::path& path, double r) {
    std::ifstream input(path);
    std::string line;
    if (!std::getline(input,line)) throw std::runtime_error("Cannot open " + path.string());
    std::map<std::string,std::size_t> columns;
    const auto headers=split(line);
    for (std::size_t i=0;i<headers.size();++i)
        if (!columns.emplace(headers[i],i).second) throw std::runtime_error("Duplicate column " + headers[i]);
    Table samples;
    while (std::getline(input,line)) {
        const auto cells=split(line);
        auto value=[&](const std::string& name) {return numeric(cells.at(columns.at(name)));};
        const double hz=value("frequency_hz");
        if (!(hz>0) || (!samples.empty() && hz<=samples.back().hz)) throw std::runtime_error("Unordered frequency grid");
        Matrix y;
        for (std::size_t p=0;p<4;++p) {
            auto key="y"+ports[p]+"_S_";
            y[p]={value(key+"real"),value(key+"imag")};
        }
        samples.push_back({hz,scattering(y,r)});
    }
    if (samples.size()<3) throw std::runtime_error("Need at least three frequency samples");
    return samples;
}

std::vector<double> unwrap(const Table& samples, std::size_t p) {
    std::vector<double> phase(samples.size(),missing);
    for (std::size_t i=0;i<samples.size();++i) {
        const auto z=samples[i].s[p];
        if (z==Complex{}) continue;
        const double principal=std::arg(z);
        phase[i]=i && std::isfinite(phase[i-1])
            ? phase[i-1]+std::remainder(principal-std::arg(samples[i-1].s[p]),2*pi)
            : principal;
    }
    return phase;
}

double delay_ns(const Table& grid, const std::vector<double>& phase, std::size_t i) {
    if (i==0 || i+1==grid.size()) return missing;
    const double left=grid[i].hz-grid[i-1].hz, right=grid[i+1].hz-grid[i].hz;
    const double slope_left=(phase[i]-phase[i-1])/left, slope_right=(phase[i+1]-phase[i])/right;
    return -1.e9/(2*pi)*(right*slope_left+left*slope_right)/(left+right);
}

void emit(std::ostream& out, double val) {
    out << ',';
    if (std::isfinite(val)) out << val;
}

void compare(const std::filesystem::path& field_path, const std::filesystem::path& replay_path,
             double r, const std::filesystem::path& destination) {
    if (!(r>0)) throw std::runtime_error("Reference resistance must be positive");
    const auto field=load(field_path,r), replay=load(replay_path,r);
    if (field.size()!=replay.size()) throw std::runtime_error("Field and SPICE grids have different lengths");
    for (std::size_t i=0;i<field.size();++i)
        if (std::abs(field[i].hz-replay[i].hz)>1.e-10*field[i].hz)
            throw std::runtime_error("Field and SPICE frequency grids differ");
    if (std::filesystem::exists(destination)) throw std::runtime_error("Comparison output already exists");
    std::ofstream out(destination);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << std::setprecision(17) << "frequency_hz";
    std::array<std::vector<double>,4> pf,ps;
    for (std::size_t p=0;p<4;++p) {
        const auto pre=",s"+ports[p]+"_";
        for (auto suffix : {"field_real","field_imag","spice_real","spice_imag","abs_complex_diff",
                            "field_db","spice_db","field_deg","spice_deg","wrapped_diff_deg",
                            "field_delay_ns","spice_delay_ns","delay_diff_ns"})
            out << pre << suffix;
        pf[p]=unwrap(field,p);
        ps[p]=unwrap(replay,p);
    }
    out << '\n';
    for (std::size_t i=0;i<field.size();++i) {
        out << field[i].hz;
        for (std::size_t p=0;p<4;++p) {
            const auto f=field[i].s[p], s=replay[i].s[p];
            const double fd=delay_ns(field,pf[p],i), sd=delay_ns(replay,ps[p],i);
            const double phase_diff=(s==Complex{} || f==Complex{}) ? missing :
                std::remainder(std::arg(s)-std::arg(f),2*pi)*180/pi;
            for (double v : {f.real(),f.imag(),s.real(),s.imag(),std::abs(s-f),
                    20*std::log10(std::abs(f)),20*std::log10(std::abs(s)),
                    pf[p][i]*180/pi, ps[p][i]*180/pi, phase_diff,fd,sd,sd-fd}) emit(out,v);
        }
        out << '\n';
    }
    out.close();
    std::cout << field.size() << " common frequency points, physical Z0 = " << r << " ohm\n";
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc!=5) throw std::runtime_error("usage: saw-compare field_y.csv spice_response.csv Z0_ohm new_comparison.csv");
        compare(argv[1],argv[2],numeric(argv[3]),argv[4]);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
