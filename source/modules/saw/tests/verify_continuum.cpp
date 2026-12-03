// Independent continuous-line reference for the finite LC spatial discretization.
// The aperture-adjusted effective material parameters and actual electrode positions
// are common inputs. No element or propagation coefficient from SPICE is used.
#include "multipeec/saw.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Complex = std::complex<double>;
using Matrix = std::array<Complex,4>; // Row major, ports 1 then 2.
const std::array<std::string,4> labels = {"s11","s12","s21","s22"};

std::vector<std::string> fields(std::string line) {
    if (!line.empty() && line.back()=='\r') line.pop_back();
    std::istringstream input(line);
    std::string word;
    std::vector<std::string> parts;
    while (std::getline(input,word,',')) parts.push_back(word);
    return parts;
}

double number(const std::string& token) {
    std::size_t used;
    const double result=std::stod(token,&used);
    if (used!=token.size() || !std::isfinite(result))
        throw std::runtime_error("invalid real number: "+token);
    return result;
}

std::size_t column(const std::vector<std::string>& header, const std::string& key) {
    const auto it=std::find(header.begin(),header.end(),key);
    if (it==header.end() || std::find(it+1,header.end(),key)!=header.end())
        throw std::runtime_error("missing or ambiguous response column: "+key);
    return static_cast<std::size_t>(it-header.begin());
}

Matrix admittance(double frequency, const multipeec::saw::MeshLayout& mesh,
                  const multipeec::saw::Parameters& p) {
    const double omega=2.*std::acos(-1.)*frequency, k=omega/p.velocity_m_s;
    const double scale=p.force_factor_N_V*p.force_factor_N_V/(2.*p.line_mass_kg_m*p.velocity_m_s);
    Matrix y{};
    // A signed point force splits into left- and right-going matched waves.
    // The mechanical velocity at each receiving finger sums waves from all sources.
    for (const auto& receiver : mesh.fingers)
        for (const auto& source : mesh.fingers) {
            auto index=static_cast<std::size_t>(2*(receiver.port-1)+(source.port-1));
            const double distance=std::abs(receiver.x_m-source.x_m);
            y.at(index)+=scale*(receiver.sign*source.sign)*std::polar(1.,-k*distance);
        }
    y[0]+=Complex{0.,omega*p.capacitance_F};
    y[3]+=Complex{0.,omega*p.capacitance_F};
    return y;
}

Matrix scattering(const Matrix& y, double z0) {
    // S=(I+Z0*Y)^(-1)*(I-Z0*Y) for equal real reference impedances.
    const auto a = 1.+z0*y[0], b=z0*y[1], c=z0*y[2], d=1.+z0*y[3];
    const auto det=a*d-b*c;
    if (std::abs(det)==0.) throw std::runtime_error("singular two-port conversion");
    return {(d*(1.-z0*y[0])+b*c)/det,-2.*b/det,-2.*c/det,(a*(1.-z0*y[3])+b*c)/det};
}

void verify(int argc,char** argv) {
    if (argc!=7)
        throw std::runtime_error("usage: saw-continuum layout.msh simulation.json materials.json response.csv Z0_ohm continuum.csv");
    const auto mesh=multipeec::saw::read_mesh(argv[1]);
    const auto p=multipeec::saw::read_parameters(argv[2],argv[3]);
    const double z0=number(argv[5]);
    if (z0<=0.) throw std::runtime_error("Z0 must be positive");
    std::ifstream measured(argv[4]);
    std::string line;
    if (!std::getline(measured,line)) throw std::runtime_error("cannot read AC response CSV");
    const auto header=fields(line);
    const auto fcol=column(header,"frequency_hz");
    std::array<std::size_t,4> real{},imag{};
    for (std::size_t j=0;j<labels.size();++j) {
        real[j]=column(header,labels[j]+"_real");
        imag[j]=column(header,labels[j]+"_imag");
    }
    std::ofstream out(argv[6]);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out << std::setprecision(17) << "frequency_hz";
    for (const auto& key:labels)
        out << ',' << key << "_continuous_real," << key << "_continuous_imag,"
            << key << "_spice_real," << key << "_spice_imag," << key << "_abs_complex_difference";
    out << '\n';
    std::array<double,4> maxerr{}, refpeak{}, worst_hz{};
    int count=0;
    while (std::getline(measured,line)) {
        if (line.empty() || line=="\r") continue;
        const auto row=fields(line);
        if (row.size()!=header.size()) throw std::runtime_error("invalid AC row");
        const double f=number(row.at(fcol));
        const double expected=p.f_start_hz+(p.f_stop_hz-p.f_start_hz)*count/(p.points-1);
        if (!(f>0) || std::abs(f-expected)>1.e-10*f)
            throw std::runtime_error("frequency differs from declared linear AC grid");
        const auto s=scattering(admittance(f,mesh,p),z0);
        out << f;
        for (std::size_t j=0;j<s.size();++j) {
            const Complex actual{number(row[real[j]]),number(row[imag[j]])};
            const double delta=std::abs(actual-s[j]);
            if (!std::isfinite(delta)) throw std::runtime_error("nonfinite continuum scattering parameter");
            out << ',' << s[j].real() << ',' << s[j].imag()
                << ',' << actual.real() << ',' << actual.imag() << ',' << delta;
            if (delta>maxerr[j]) { maxerr[j]=delta; worst_hz[j]=f; }
            refpeak[j]=std::max(refpeak[j],std::abs(s[j]));
        }
        out << '\n';
        ++count;
    }
    if (count!=p.points) throw std::runtime_error("incomplete frequency sweep");
    out.close();
    std::cout << std::setprecision(12) << "reference=continuous_infinite_matched_scalar_line_point_forces\n"
              << "comparison=absolute_difference_of_complex_S\n"
              << "peak_normalization=max_f(abs(S_spice-S_continuous))/max_f(abs(S_continuous))\n"
              << "points=" << count << " normalized_threshold=not_applied\n";
    for (std::size_t j=0;j<labels.size();++j) {
        std::cout << labels[j] << " max_abs=" << maxerr[j] << " worst_hz=" << worst_hz[j]
                  << " reference_peak=" << refpeak[j] << " peak_normalized=";
        if (refpeak[j]>0.) std::cout << maxerr[j]/refpeak[j];
        else std::cout << "undefined";
        std::cout << '\n';
    }
    const auto worst=static_cast<std::size_t>(std::max_element(maxerr.begin(),maxerr.end())-maxerr.begin());
    std::cout << "all_ports_max_abs=" << maxerr[worst] << " element=" << labels[worst]
              << " worst_hz=" << worst_hz[worst] << '\n';
}
} // namespace

int main(int argc,char** argv) {
    try {
        verify(argc,argv);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
