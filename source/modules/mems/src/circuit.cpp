#include "multipeec/mems_circuit.hpp"
#include "picojson.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace multipeec::mems {
namespace {
namespace fs = std::filesystem;
using C = std::complex<double>;
using Json = picojson::value;
using Obj = picojson::object;
constexpr double pi = 3.14159265358979323846;
constexpr double open_bleed = 1e15;
constexpr double replay_tolerance = 1e-7;
const C j(0, 1);

void require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}
std::ifstream input(const fs::path& path) {
    std::ifstream in(path, std::ios::binary);
    require(in.good(), "cannot read " + path.string());
    return in;
}
std::ofstream output_file(const fs::path& path) {
    std::ofstream out(path, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << std::setprecision(17);
    return out;
}
Json read_json(const fs::path& path) {
    auto in = input(path);
    Json data;
    std::string message = picojson::parse(data, in);
    require(message.empty() && data.is<Obj>(), "invalid JSON object in " + path.string() + ": " + message);
    return data;
}
double number(const Json& obj, const std::string& key) {
    const auto& v = obj.get(key);
    require(v.is<double>() && std::isfinite(v.get<double>()), "missing/non-finite number " + key);
    return v.get<double>();
}
struct Bench { double r, c, voltage, pressure; std::string pressure_reference; };
Bench read_bench(const Json& config) {
    const auto& readout = config.get("readout");
    require(readout.is<Obj>(), "simulation.json requires readout");
    const auto& source=config.get("excitation");
    require(source.is<Obj>(), "simulation.json requires excitation");
    const auto& meaning=source.get("rx_reference");
    require(meaning.is<std::string>() && !meaning.get<std::string>().empty(), "supply excitation.rx_reference for the pressure plane");
    Bench load{number(readout,"resistance_ohm"),number(readout,"capacitance_F"),
               number(source,"tx_voltage_rms_V"),number(source,"rx_incident_pressure_rms_Pa"),meaning.get<std::string>()};
    require(load.r > 0 && load.c >= 0 && load.voltage>0 && load.pressure>0,
            "readout requires R>0, C>=0 and positive RMS excitation amplitudes");
    return load;
}
std::string trim(const std::string& v) {
    const auto a = v.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    return v.substr(a, v.find_last_not_of(" \t\r\n") - a + 1);
}
std::vector<std::string> columns(const std::string& line) {
    std::istringstream stream(line);
    std::vector<std::string> result;
    std::string value;
    while (std::getline(stream, value, ',')) result.push_back(trim(value));
    return result;
}
double parse_number(const std::string& s) {
    size_t end = 0;
    double n = std::stod(s,&end);
    require(end == s.size() && std::isfinite(n), "invalid number " + s);
    return n;
}
struct Point { double f; C y, sc, oc; bool train; };
std::vector<Point> field(const fs::path& path, const Json& config) {
    auto in = input(path);
    std::string line;
    std::getline(in, line);
    auto names = columns(line);
    const std::array<std::string,7> required{{"frequency_hz","y_S_real","y_S_imag",
        "i_sc_A_per_Pa_real","i_sc_A_per_Pa_imag","voc_V_per_Pa_real","voc_V_per_Pa_imag"}};
    std::array<size_t,7> idx{};
    for (size_t k = 0; k < idx.size(); ++k) {
        auto it = std::find(names.begin(), names.end(), required[k]);
        require(it != names.end(), "missing field column " + required[k]);
        idx[k] = static_cast<size_t>(it - names.begin());
    }
    std::vector<Point> points;
    while (std::getline(in,line)) {
        if (trim(line).empty()) continue;
        auto row = columns(line);
        std::array<double,7> d{};
        for (size_t k = 0; k < d.size(); ++k) {
            require(row.size() > idx[k], "incomplete field row");
            d[k] = parse_number(row[idx[k]]);
        }
        require(d[0] > 0 && (points.empty() || d[0] > points.back().f),
                "frequencies must increase strictly in Hz");
        require(std::abs(C(d[1],d[2])) > 0, "zero electrical admittance");
        points.push_back({d[0],{d[1],d[2]},{d[3],d[4]},{d[5],d[6]},points.size()%3 != 2});
    }
    require(points.size() >= 9, "at least nine field samples required for training and holdout");
    if (config.contains("sensor_sweep_hz")) {
        const auto& grid=config.get("sensor_sweep_hz");
        require(grid.is<Obj>(), "invalid sensor_sweep_hz");
        double start=number(grid,"start"), stop=number(grid,"stop"), step=number(grid,"step");
        require(step>0 && std::abs(points.back().f-stop)<=1e-10*stop, "field CSV does not end on the requested sweep");
        for (size_t i=0; i<points.size(); ++i)
            require(std::abs(points[i].f-(start+i*step))<=1e-10*points[i].f, "field CSV does not match the requested sweep");
    }
    return points;
}
struct Model { double f=0, q=0, c0=0, g=0, gm=0, cp=0, ip=0; };
C pole(double f, double fm, double q) {
    return 1.0/(1.0+j*q*(f/fm-fm/f));
}
C admittance(const Model& m, double f) {
    return j*(2*pi*f*m.c0) + m.g + m.gm*pole(f,m.f,m.q);
}
C short_rx(const Model& m, double f) {
    return j*(2*pi*f*m.cp) + m.ip*pole(f,m.f,m.q);
}
// Each real coefficient multiplies a complex column. Real and imaginary
// residuals enter one real normal system. At most three columns are used.
struct LeastSquares {
    int n;
    double a[3][4]{};
    explicit LeastSquares(int count) : n(count) {}
    void add(const std::array<C,3>& x, C y, double w) {
        for (int k = 0; k < n; ++k) {
            for (int l = 0; l < n; ++l) a[k][l] += w*w*std::real(std::conj(x[k])*x[l]);
            a[k][n] += w*w*std::real(std::conj(x[k])*y);
        }
    }
    bool solve(std::array<double,3>& result) {
        for (int k=0; k<n; ++k) {
            int p=k;
            for (int i=k+1; i<n; ++i) if (std::abs(a[i][k])>std::abs(a[p][k])) p=i;
            if (std::abs(a[p][k]) < 1e-14) return false;
            for (int c=k; c<=n; ++c) std::swap(a[k][c],a[p][c]);
            double pivot = a[k][k];
            for (int c=k; c<=n; ++c) a[k][c] /= pivot;
            for (int i=0; i<n; ++i) if (i!=k) {
                double factor=a[i][k];
                for (int c=k; c<=n; ++c) a[i][c] -= factor*a[k][c];
            }
        }
        for (int k=0; k<n; ++k) result[k]=a[k][n];
        return true;
    }
};
struct Fit { Model m; double score=std::numeric_limits<double>::infinity(); };
Fit candidate(const std::vector<Point>& points, double fm, double q, double fr, double yscale, double iscale) {
    LeastSquares electric(3), lossless(2), acoustic(2);
    for (const auto& p : points) if (p.train) {
        C u=j*p.f/fr, h=pole(p.f,fm,q), y=p.y/yscale, sc=p.sc/iscale;
        double wy=1/std::max(.03,std::abs(y)), wi=1/std::max(.03,std::abs(sc));
        electric.add({u,h,1.0},y,wy);
        lossless.add({u,h,0.0},y,wy);
        acoustic.add({u,h,0.0},sc,wi);
    }
    std::array<double,3> e{}, s{};
    if (!acoustic.solve(s)) return {};
    if (!electric.solve(e) || e[2] < 0) {
        e[2]=0;
        if (!lossless.solve(e)) return {};
    }
    if (e[0]<=0 || e[1]<=0) return {};
    Model m{fm,q,e[0]*yscale/(2*pi*fr),e[2]*yscale,e[1]*yscale,
            s[0]*iscale/(2*pi*fr),s[1]*iscale};
    double score=0;
    for (const auto& p : points) if (p.train) {
        score += std::norm((p.y-admittance(m,p.f))/std::max(.03*yscale,std::abs(p.y)));
        score += std::norm((p.sc-short_rx(m,p.f))/std::max(.03*iscale,std::abs(p.sc)));
    }
    return {m,score};
}
Fit identify(const std::vector<Point>& points) {
    double yscale=0, iscale=0;
    std::vector<double> seeds;
    for (const auto& p : points) if (p.train) {
        yscale=std::max(yscale,std::abs(p.y));
        iscale=std::max(iscale,std::abs(p.sc));
        seeds.push_back(p.f);
    }
    require(iscale>0 && yscale>0, "field data have no identifiable electrical or pressure response");
    double lo=std::log(seeds.front()), hi=std::log(seeds.back()), fr=std::exp((lo+hi)/2);
    const double qlo=std::log(.5), qhi=std::log(1e4);
    for (int i=0; i<=96; ++i) seeds.push_back(std::exp(lo+(hi-lo)*i/96));
    Fit best;
    auto trial = [&](double ff,double qq) {
        auto fit=candidate(points,ff,qq,fr,yscale,iscale);
        if (fit.score<best.score) best=fit;
    };
    for (double ff : seeds)
        for (int k=0; k<=24; ++k) trial(ff,std::exp(qlo+(qhi-qlo)*k/24));
    require(std::isfinite(best.score), "cannot identify positive single-mode RLC from field samples");
    double df=(hi-lo)/60, dq=(qhi-qlo)/18;
    for (int i=0; i<80 && (df>1e-12 || dq>1e-10); ++i) {
        const auto start=best;
        for (int x=-1; x<=1; ++x) for (int y=-1; y<=1; ++y) {
            double lf=std::log(start.m.f)+x*df, lq=std::log(start.m.q)+y*dq;
            if (lf>=lo && lf<=hi && lq>=qlo && lq<=qhi) trial(std::exp(lf),std::exp(lq));
        }
        if (best.score==start.score) { df*=.5; dq*=.5; }
    }
    return best;
}
void new_dir(const fs::path& path) {
    require(fs::create_directories(path), "new output directory required: " + path.string());
}
void write_decks(const fs::path& dir, const std::vector<Point>& pts, const Model& m, Bench l) {
    auto d=output_file(dir/"device.sp");
    d << "* PMUT field-fit pressure receiver, exp(+jwt). p-pr in V represents front pressure in Pa per model.json.\n"
      << "* Current at ep enters device. ep-en in V. Pressure input is a one-way probe.\n"
      << ".subckt mems_sensor ep en p pr\n"
      << "Cstatic ep cbase " << m.c0 << "\n"
      << "Estat cbase en p pr " << -m.cp/m.c0 << "\n";
    if (m.g>0) d << "Rloss ep en " << 1/m.g << "\n";
    d << "Rm ep m1 " << 1/m.gm << "\nLm m1 m2 " << m.q/(2*pi*m.f*m.gm)
      << "\nCm m2 fbase " << m.gm/(2*pi*m.f*m.q)
      << "\nEforce fbase en p pr " << -m.ip/m.gm << "\n.ends mems_sensor\n";
    for (const std::string name : {"impedance","receive_short","receive_open","receive_loaded"}) {
        auto s=output_file(dir/(name+".sp"));
        s << "PMUT " << name << " -- run ngspice -b -r " << name << ".raw " << name << ".sp\n"
          << ".include device.sp\nXpmut terminal 0 pressure 0 mems_sensor\n";
        if (name=="impedance") s << "Vpressure pressure 0 0 AC 0\nVdrive terminal 0 0 AC " << l.voltage << "\n.save i(vdrive)\n";
        else {
            s << "Vpressure pressure 0 0 AC " << l.pressure << "\n";
            if (name=="receive_short") s << "Vshort terminal 0 0 AC 0\n.save i(vshort)\n";
            else {
                if (name=="receive_open") s << "Rnumeric terminal 0 " << open_bleed << "\n";
                else {
                    s << "Rread terminal 0 " << l.r << "\n";
                    if (l.c>0) s << "Cread terminal 0 " << l.c << "\n";
                }
                s << ".save v(terminal)\n";
            }
        }
        // One AC statement per input sample preserves exact off-grid frequencies.
        for (const auto& p : pts) s << ".ac lin 1 " << p.f << " " << p.f << "\n";
        s << ".end\n";
    }
}
Json model_json(Fit fit, Bench l) {
    const auto& m=fit.m;
    Obj o;
    o["schema"]=Json(std::string("multipeec.mems.bvd-pressure.v1"));
    o["frequency_Hz"]=Json(m.f); o["Q_loaded"]=Json(m.q); o["C0_F"]=Json(m.c0);
    o["G_loss_S"]=Json(m.g); o["G_m_S"]=Json(m.gm); o["Rm_ohm"]=Json(1/m.gm);
    o["Lm_H"]=Json(m.q/(2*pi*m.f*m.gm)); o["Cm_F"]=Json(m.gm/(2*pi*m.f*m.q));
    o["background_charge_C_per_Pa"]=Json(m.cp); o["motional_current_A_per_Pa"]=Json(m.ip);
    o["readout_resistance_ohm"]=Json(l.r); o["readout_capacitance_F"]=Json(l.c);
    o["drive_voltage_rms_V"]=Json(l.voltage); o["drive_pressure_rms_Pa"]=Json(l.pressure);
    o["pressure_reference"]=Json(l.pressure_reference);
    o["open_bench_bleed_ohm"]=Json(open_bleed); o["training_objective"]=Json(fit.score);
    o["fit_inputs"]=Json(std::string("Complex Y and short-circuit I/Pa only; rows 2,5,8,... (zero-based) held out. Native open-circuit V/Pa is blind at every frequency."));
    o["scope"]=Json(std::string("One loaded motional mode plus parallel C and loss G. Pressure controls motional force and background charge. Fixed field boundary and medium; pressure input draws no acoustic flow. Mechanical mass, effective area, transformer ratio, and separate structural/radiation loss are not uniquely identified."));
    return Json(o);
}
} // namespace

void fit_circuit(const fs::path& field_csv, const fs::path& config, const fs::path& out) {
    auto settings=read_json(config);
    auto pts=field(field_csv,settings);
    auto l=read_bench(settings);
    auto fit=identify(pts);
    new_dir(out);
    write_decks(out,pts,fit.m,l);
    output_file(out/"model.json") << model_json(fit,l).serialize(true) << '\n';
}

namespace {
struct Raw {
    std::map<double,C> data;
    C at(double f) const {
        auto it=data.lower_bound(f*(1-1e-10));
        require(it!=data.end() && std::abs(it->first-f) <= 1e-10*f, "missing ngspice frequency " + std::to_string(f));
        return it->second;
    }
};
C raw_ascii(std::istream& in) {
    std::string token;
    require(bool(in>>token), "truncated ASCII RAW");
    auto parts=columns(token);
    require(parts.size()==2, "expected complex ASCII RAW value");
    return {parse_number(parts[0]),parse_number(parts[1])};
}
C raw_binary(std::istream& in) {
    double v[2]{};
    require(bool(in.read(reinterpret_cast<char*>(v),sizeof v)), "truncated binary RAW");
    require(std::isfinite(v[0]) && std::isfinite(v[1]), "non-finite binary RAW");
    return {v[0],v[1]};
}
Raw read_raw(const fs::path& file, const std::string& signal, size_t expected) {
    auto in=input(file);
    std::string line;
    std::vector<std::string> vars;
    size_t nvars=0, rows=0;
    bool ac=false, complex=false;
    Raw result;
    while (std::getline(in,line)) {
        line=trim(line);
        if (line.rfind("Plotname:",0)==0) ac=trim(line.substr(9))=="AC Analysis";
        else if (line.rfind("Flags:",0)==0) complex=line.find("complex")!=std::string::npos;
        else if (line.rfind("No. Variables:",0)==0) nvars=std::stoul(line.substr(14));
        else if (line.rfind("No. Points:",0)==0) rows=std::stoul(line.substr(11));
        else if (line=="Variables:") {
            require(nvars>1 && nvars<100000, "invalid RAW variable count");
            vars.clear();
            for (size_t i=0; i<nvars; ++i) {
                require(bool(std::getline(in,line)), "missing RAW variables");
                std::istringstream v(line);
                size_t idx; std::string name;
                require(bool(v>>idx>>name) && idx==i, "malformed RAW variable descriptor");
                std::transform(name.begin(),name.end(),name.begin(),[](unsigned char c){return static_cast<char>(std::tolower(c));});
                vars.push_back(name);
            }
        } else if (line=="Values:" || line=="Binary:") {
            require(ac && complex && vars.size()==nvars && vars[0]=="frequency", "expected complex AC RAW");
            auto it=std::find(vars.begin(),vars.end(),signal);
            require(it!=vars.end(), "missing ngspice probe " + signal);
            auto k=static_cast<size_t>(it-vars.begin());
            bool binary=line=="Binary:";
            require(rows>0 && rows<=expected && result.data.size()<=expected-rows, "excess or empty RAW results");
            for (size_t i=0; i<rows; ++i) {
                if (!binary) {
                    size_t index;
                    require(bool(in>>index) && index==i, "unexpected RAW point ordinal");
                }
                double f=0;
                C measurement;
                for (size_t v=0; v<nvars; ++v) {
                    C value=binary ? raw_binary(in) : raw_ascii(in);
                    if (v==0) f=value.real();
                    if (v==k) measurement=value;
                }
                require(f>0 && result.data.emplace(f,measurement).second, "invalid/duplicate RAW frequency");
            }
            vars.clear(); nvars=0; rows=0; ac=false; complex=false;
        }
    }
    require(result.data.size()==expected, "incomplete ngspice sweep in " + file.string());
    return result;
}
struct Errors {
    double error2=0, reference2=0, peak=0, refpeak=0;
    size_t n=0;
    void add(C value, C ref) {
        ++n; error2+=std::norm(value-ref); reference2+=std::norm(ref);
        peak=std::max(peak,std::abs(value-ref)); refpeak=std::max(refpeak,std::abs(ref));
    }
    double nrmse() const {
        require(n && reference2>0, "undefined metric for zero reference");
        return std::sqrt(error2/reference2);
    }
    Json json() const {
        Obj v;
        v["points"]=Json(double(n)); v["complex_nrmse"]=Json(nrmse());
        v["max_abs_complex_error"]=Json(peak);
        v["max_abs_error_over_peak_reference"]=Json(peak/refpeak);
        return Json(v);
    }
};
Model parse_model(const Json& d) {
    const auto& schema=d.get("schema");
    require(schema.is<std::string>() && schema.get<std::string>()=="multipeec.mems.bvd-pressure.v1", "unrecognized MEMS circuit schema");
    return {number(d,"frequency_Hz"),number(d,"Q_loaded"),number(d,"C0_F"),number(d,"G_loss_S"),
            number(d,"G_m_S"),number(d,"background_charge_C_per_Pa"),number(d,"motional_current_A_per_Pa")};
}
}

void verify_circuit(const fs::path& field_csv, const fs::path& config, const fs::path& dir,
                    const fs::path& raw_dir, const fs::path& out) {
    auto settings=read_json(config);
    auto pts=field(field_csv,settings);
    auto l=read_bench(settings);
    auto d=read_json(dir/"model.json");
    auto m=parse_model(d);
    require(l.r==number(d,"readout_resistance_ohm") && l.c==number(d,"readout_capacitance_F"),
            "readout differs from generated SPICE decks");
    require(l.voltage==number(d,"drive_voltage_rms_V") && l.pressure==number(d,"drive_pressure_rms_Pa"),
            "excitation differs from generated SPICE decks");
    auto yraw=read_raw(raw_dir/"impedance.raw","i(vdrive)",pts.size());
    auto iraw=read_raw(raw_dir/"receive_short.raw","i(vshort)",pts.size());
    auto oraw=read_raw(raw_dir/"receive_open.raw","v(terminal)",pts.size());
    auto lraw=read_raw(raw_dir/"receive_loaded.raw","v(terminal)",pts.size());
    new_dir(out);
    auto csv=output_file(out/"comparison.csv");
    csv << "frequency_hz,role";
    const std::array<std::string,4> names{"z_ohm","isc_A_per_Pa","voc_V_per_Pa","vload_V_per_Pa"};
    for (const auto& name : names) for (const std::string origin : {"field","spice","analytic_model"})
        csv << "," << origin << "_" << name << "_real," << origin << "_" << name << "_imag";
    csv << ",field_norton_open_V_per_Pa_real,field_norton_open_V_per_Pa_imag\n";
    std::array<std::array<Errors,4>,2> field_errors{};
    std::array<Errors,4> replay{};
    Errors oc_check;
    for (const auto& p : pts) {
        C yl=1/l.r+j*(2*pi*p.f*l.c), model_y=admittance(m,p.f), model_i=short_rx(m,p.f);
        const std::array<C,4> fe{1.0/p.y,p.sc,p.oc,-p.sc/(p.y+yl)};
        auto drive_current=yraw.at(p.f);
        require(std::abs(drive_current)>0, "zero ngspice impedance bench source current");
        const std::array<C,4> sp{-l.voltage/drive_current,-iraw.at(p.f)/l.pressure,
                                 oraw.at(p.f)/l.pressure,lraw.at(p.f)/l.pressure};
        const std::array<C,4> model{1.0/model_y, model_i, -model_i/(model_y+1/open_bleed), -model_i/(model_y+yl)};
        csv << p.f << "," << (p.train ? "train" : "holdout");
        for (size_t k=0; k<names.size(); ++k) {
            for (C c : {fe[k],sp[k],model[k]}) csv << "," << c.real() << "," << c.imag();
            field_errors[p.train ? 0 : 1][k].add(sp[k],fe[k]);
            replay[k].add(sp[k],model[k]);
        }
        C predicted=-p.sc/p.y;
        oc_check.add(predicted,p.oc);
        csv << "," << predicted.real() << "," << predicted.imag() << "\n";
    }
    csv.close();
    Obj root;
    bool pass=true;
    for (int i=0; i<2; ++i) {
        Obj stats;
        for (size_t k=0; k<names.size(); ++k) stats[names[k]]=field_errors[i][k].json();
        root[i==0 ? "training_field_vs_ngspice" : "holdout_field_vs_ngspice"]=Json(stats);
    }
    Obj algebra;
    for (size_t k=0; k<names.size(); ++k) {
        algebra[names[k]]=replay[k].json();
        pass=pass && replay[k].peak <= replay_tolerance*replay[k].refpeak;
    }
    root["model_vs_ngspice"]=Json(algebra);
    root["model_vs_ngspice_peak_normalized_limit"]=Json(replay_tolerance);
    root["model_vs_ngspice_pass"]=Json(pass);
    root["norton_open_vs_native_open_field"]=oc_check.json();
    root["field_load_provenance"]=Json(std::string("Native open-circuit field phasor; loaded field port prediction is -Isc/(Y+1/R+j*2*pi*f*C). All comparisons use complex phasors."));
    root["field_error_use"]=Json(std::string("Recorded model discrepancy. Holdout samples and native open receive were excluded from identification. No experimental data used."));
    output_file(out/"validation.json") << Json(root).serialize(true) << '\n';
    require(pass,"SPICE replay accuracy gate failed; see validation.json");
}
} // namespace multipeec::mems
