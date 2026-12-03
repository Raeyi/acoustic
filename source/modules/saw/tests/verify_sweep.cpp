// Validate three independent AC solutions of the exported SAW netlists.
// Primary inputs are internal-SPICE CSVs. Optionally compare ngspice RAWs
// from the very same decks. No device parameters are used in the checks.
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Complex = std::complex<double>;
using Names = std::array<std::string, 4>;
using Values = std::array<Complex, 4>;
struct Point { double hz; Values probe; };
using Sweep = std::vector<Point>;
const Names y_probes = {"i(vp1)", "i(vp2)", "v(p1)", "v(p2)"};
const Names load_probes = {"i(vsrc)", "v(src)", "v(p1)", "v(p2)"};
constexpr double abs_tol = 1e-12;
constexpr double rel_tol = 1e-6;

std::string normalized(std::string text) {
    const auto first = text.find_first_not_of(" \t\r\n\"");
    if (first == std::string::npos) return {};
    const auto last = text.find_last_not_of(" \t\r\n\"");
    text = text.substr(first, last - first + 1);
    for (char& ch : text) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    return text;
}

double number(const std::string& word) {
    const auto token = normalized(word);
    std::size_t end = 0;
    double value = std::stod(token, &end);
    if (end != token.size() || !std::isfinite(value))
        throw std::runtime_error("invalid number '" + word + "'");
    return value;
}

std::vector<std::string> csv_fields(const std::string& line) {
    std::istringstream input(line);
    std::vector<std::string> fields;
    std::string word;
    while (std::getline(input, word, ',')) fields.push_back(normalized(word));
    return fields;
}

std::size_t index_of(const std::vector<std::string>& names, const std::string& token) {
    auto it = std::find(names.begin(), names.end(), token);
    if (it == names.end() || std::find(it + 1, names.end(), token) != names.end())
        throw std::runtime_error("missing or duplicated column " + token);
    return static_cast<std::size_t>(it - names.begin());
}

void append(Sweep& result, const Point& p) {
    if (!(p.hz > 0) || !std::isfinite(p.hz) || (!result.empty() && !(p.hz > result.back().hz)))
        throw std::runtime_error("expected strictly increasing positive frequency");
    for (auto z : p.probe)
        if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
            throw std::runtime_error("nonfinite AC probe");
    result.push_back(p);
}

Sweep internal_csv(const std::string& path, const Names& probes) {
    std::ifstream file(path);
    std::string line;
    if (!std::getline(file, line)) throw std::runtime_error("unreadable CSV: " + path);
    const auto names = csv_fields(line);
    const auto freq = index_of(names, "frequency_hz");
    std::array<std::size_t,4> real{}, imag{};
    for (std::size_t i = 0; i < probes.size(); ++i) {
        real[i] = index_of(names, probes[i] + "_real");
        imag[i] = index_of(names, probes[i] + "_imag");
    }
    Sweep out;
    while (std::getline(file, line)) {
        if (normalized(line).empty()) continue;
        const auto values = csv_fields(line);
        if (values.size() != names.size()) throw std::runtime_error("bad CSV row: " + path);
        Point p{number(values[freq]), {}};
        for (std::size_t i = 0; i < probes.size(); ++i)
            p.probe[i] = {number(values[real[i]]), number(values[imag[i]])};
        append(out, p);
    }
    if (out.empty()) throw std::runtime_error("empty sweep: " + path);
    return out;
}

Complex raw_value(std::istream& file, bool binary) {
    if (binary) {
        double pair[2];
        if (!file.read(reinterpret_cast<char*>(pair), sizeof(pair)))
            throw std::runtime_error("truncated binary RAW");
        return {pair[0], pair[1]};
    }
    std::string token;
    if (!(file >> token)) throw std::runtime_error("truncated ASCII RAW");
    auto comma = token.find(',');
    if (comma == std::string::npos) throw std::runtime_error("expected complex RAW value");
    return {number(token.substr(0,comma)), number(token.substr(comma+1))};
}

Sweep ng_raw(const std::string& path, const Names& probes) {
    std::ifstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error("unreadable RAW: " + path);
    std::string line;
    bool ac = false, complex_plot = false, variable_table = false, data = false, binary = false;
    std::size_t count = 0, width = 0;
    std::vector<std::string> names;
    while (std::getline(file, line)) {
        auto text = normalized(line);
        if (text == "binary:" || text == "values:") {
            data = true;
            binary = text == "binary:";
            break;
        }
        if (variable_table) {
            std::istringstream row(text);
            std::size_t index;
            std::string name;
            if (!(row >> index >> name) || index != names.size())
                throw std::runtime_error("bad RAW variable table: " + path);
            names.push_back(name);
        } else if (text == "variables:") variable_table = true;
        else if (text == "plotname: ac analysis") ac = true;
        else if (text.rfind("flags:", 0) == 0) complex_plot = text.find("complex") != std::string::npos;
        else if (text.rfind("no. points:", 0) == 0) count = std::stoull(text.substr(11));
        else if (text.rfind("no. variables:", 0) == 0) width = std::stoull(text.substr(14));
    }
    if (!data || !ac || !complex_plot || !count || width != names.size())
        throw std::runtime_error("expected a complete complex AC RAW: " + path);
    auto freq = index_of(names,"frequency");
    std::array<std::size_t,4> cols{};
    for (std::size_t i=0; i<cols.size(); ++i) cols[i] = index_of(names,probes[i]);
    std::vector<Complex> row(width);
    Sweep out;
    for (std::size_t i=0; i<count; ++i) {
        std::size_t index;
        if (!binary && (!(file >> index) || index != i))
            throw std::runtime_error("bad ASCII RAW frequency index");
        for (Complex& value : row) value = raw_value(file, binary);
        Point p{row[freq].real(),{}};
        for (std::size_t j=0; j<cols.size(); ++j) p.probe[j] = row[cols[j]];
        append(out,p);
    }
    return out;
}

void same_grid(const Sweep& ref, const Sweep& sweep) {
    if (ref.size() != sweep.size()) throw std::runtime_error("sweep lengths differ");
    for (std::size_t n=0; n<ref.size(); ++n)
        if (std::abs(ref[n].hz-sweep[n].hz) > 1e-10*ref[n].hz)
            throw std::runtime_error("frequency grids differ");
}

bool close(Complex a, Complex b) {
    return std::abs(a-b) <= abs_tol+rel_tol*std::max(std::abs(a),std::abs(b));
}

void emit(std::ostream& file, Complex z) {
    file << ',' << z.real() << ',' << z.imag();
}

void verify(int argc, char** argv) {
    const bool ng_only = argc > 1 && std::string(argv[1]) == "--ng-only";
    if (ng_only) {
        --argc;
        ++argv;
    }
    if ((argc != 8 && argc != 11) || (ng_only && argc != 8))
        throw std::runtime_error("usage: saw-verify port1_ac.csv port2_ac.csv loaded_ac.csv response.csv Rs RL Z0 [port1.raw port2.raw loaded.raw]\n"
                                 "       saw-verify --ng-only port1.raw port2.raw loaded.raw response.csv Rs RL Z0");
    const double rs = number(argv[5]), rl = number(argv[6]), z0 = number(argv[7]);
    if (std::min({rs,rl,z0}) <= 0) throw std::runtime_error("resistances must be positive");
    const bool compare = argc == 11;
    std::array<Sweep,3> results, ng;
    for (int k=0;k<3;++k) {
        const auto& probes = k<2 ? y_probes : load_probes;
        results[k] = ng_only ? ng_raw(argv[1+k],probes) : internal_csv(argv[1+k],probes);
        same_grid(results[0],results[k]);
        if (compare) {
            ng[k] = ng_raw(argv[8+k],probes);
            same_grid(results[0],ng[k]);
        }
    }
    std::ofstream csv(argv[4]);
    csv.exceptions(std::ios::badbit | std::ios::failbit);
    csv << std::setprecision(17) << "frequency_hz";
    for (const char* key : {"y11_S","y12_S","y21_S","y22_S","s11","s12","s21","s22",
                           "vload_per_vsrc","vload_pred_per_vsrc"})
        csv << ',' << key << "_real," << key << "_imag";
    csv << ",hermitian_min_S,reciprocity_abs_S,load_voltage_abs_per_V,drive_ok,reciprocity_ok,passivity_ok,load_ok,dual_spice_ok\n";
    std::size_t failed = 0;
    double min_lambda = std::numeric_limits<double>::infinity();
    double max_recip = 0, max_load = 0, max_dual_ratio = 0;
    for (std::size_t n=0;n<results[0].size();++n) {
        const auto& a=results[0][n].probe;
        const auto& b=results[1][n].probe;
        const auto& load=results[2][n].probe;
        const bool drive = close(a[2],1.) && close(a[3],0.) && close(b[2],0.) &&
                           close(b[3],1.) && close(load[1],1.);
        const Complex y11=-a[0], y21=-a[1], y12=-b[0], y22=-b[1];
        const double lambda = (y11.real()+y22.real()-
            std::hypot(y11.real()-y22.real(),std::abs(y12+std::conj(y21))))/2.;
        const bool passive = lambda >= -(abs_tol+rel_tol*std::max({std::abs(y11),std::abs(y12),std::abs(y21),std::abs(y22)}));
        const bool recip = close(y12,y21);
        const Complex det=(1.+z0*y11)*(1.+z0*y22)-z0*z0*y12*y21;
        const Complex dload=(1.+rs*y11)*(1.+rl*y22)-rs*rl*y12*y21;
        if (std::abs(det)==0 || std::abs(dload)==0 || std::abs(load[1])==0)
            throw std::runtime_error("singular S or loaded network conversion");
        const Complex s11=2.*(1.+z0*y22)/det-1., s22=2.*(1.+z0*y11)/det-1.;
        const Complex s12=-2.*z0*y12/det, s21=-2.*z0*y21/det;
        const Complex v1=(1.+rl*y22)/dload, v2=-rl*y21/dload;
        const Complex actual=load[3]/load[1];
        const bool loaded = close(v2,actual) && close(v1,load[2]/load[1]) &&
                            close(-(y11*v1+y12*v2),load[0]/load[1]);
        bool dual = true;
        if (compare) {
            for (int k=0;k<3;++k)
                for (std::size_t j=0;j<4;++j) {
                    const auto native = results[k][n].probe[j], other = ng[k][n].probe[j];
                    dual &= close(native,other);
                    const double bound=abs_tol+rel_tol*std::max(std::abs(native),std::abs(other));
                    max_dual_ratio=std::max(max_dual_ratio,std::abs(native-other)/bound);
                }
        }
        failed += !(drive && passive && recip && loaded && dual);
        min_lambda=std::min(min_lambda,lambda);
        max_recip=std::max(max_recip,std::abs(y12-y21));
        max_load=std::max(max_load,std::abs(actual-v2));
        csv << results[0][n].hz;
        for (auto v : {y11,y12,y21,y22,s11,s12,s21,s22,actual,v2}) emit(csv,v);
        csv << ',' << lambda << ',' << std::abs(y12-y21) << ',' << std::abs(actual-v2)
            << ',' << drive << ',' << recip << ',' << passive << ',' << loaded << ',';
        if (compare) csv << dual;
        csv << '\n';
    }
    csv.close();
    std::cout << std::setprecision(12) << "points=" << results[0].size() << " failed_points=" << failed
              << "\nmin_hermitian_eigenvalue_S=" << min_lambda
              << "\nmax_reciprocity_abs_S=" << max_recip
              << "\nmax_loaded_transfer_abs_V_per_V=" << max_load
              << "\nabs_tolerance=" << abs_tol << " rel_tolerance=" << rel_tol << '\n';
    if (compare) std::cout << "max_dual_spice_error_over_tolerance=" << max_dual_ratio << '\n';
    else std::cout << "dual_spice_check=not_run\nprimary_engine=" << (ng_only ? "ngspice" : "internal") << '\n';
    if (failed) throw std::runtime_error("quality gate failed; see per-frequency results");
}
} // namespace

int main(int argc, char** argv) {
    try {
        verify(argc,argv);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
