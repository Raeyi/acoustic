#include "multipeec/saw_identify.hpp"
#include "picojson.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <locale>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace multipeec::saw {
namespace {
namespace fs = std::filesystem;
using Z = std::complex<double>;
using Matrix = std::array<Z, 4>; // Y11, Y12, Y21, Y22 (S)
using Features = std::array<double, 6>;
using J = picojson::value;
using Obj = picojson::object;
constexpr double pi = 3.141592653589793238462643383279502884;
constexpr std::size_t direction_count = 16;
constexpr std::array<int, 7> budgets{{4, 8, 16, 24, 32, 48, 64}};

struct Sample { double f; Matrix y; };
struct Sweep { double first, last, rs, rl; int count; };
enum class Kind { conductance, capacitance, mode };
struct Atom {
    Kind kind;
    double f0, half_width, a, b;
    Z response(double f, double reference) const {
        if (kind == Kind::conductance) return 1.;
        if (kind == Kind::capacitance) return {0., f/reference};
        // Dimensionless series-RLC admittance, with unit conductance at its peak.
        const Z numerator(0., 2*half_width*f);
        return numerator/(f0*f0-f*f+numerator);
    }
};
struct Term { Atom atom; double conductance; };
using Model = std::vector<Term>;

std::ofstream writer(const fs::path& file) {
    std::ofstream stream;
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    stream.open(file);
    stream.imbue(std::locale::classic());
    stream << std::scientific << std::setprecision(17);
    return stream;
}

void write_json(const fs::path& file, const Obj& data) {
    auto stream = writer(file);
    stream << J(data).serialize(true) << '\n';
    stream.close();
}

double number(const std::string& text) {
    std::size_t end = 0;
    double value = std::stod(text, &end);
    if (!std::isfinite(value) || text.find_first_not_of(" \r\t",end) != std::string::npos)
        throw std::invalid_argument("nonfinite or invalid CSV number: " + text);
    return value;
}

std::vector<std::string> fields(const std::string& line) {
    std::istringstream input(line);
    std::string word;
    std::vector<std::string> result;
    while (std::getline(input,word,',')) {
        const auto first=word.find_first_not_of(" \r\t\"");
        const auto last=word.find_last_not_of(" \r\t\"");
        result.push_back(first==std::string::npos ? "" : word.substr(first,last-first+1));
    }
    return result;
}

Sweep read_sweep(const fs::path& file) {
    std::ifstream input(file);
    J root;
    const auto error=picojson::parse(root,input);
    if (!error.empty() || !root.is<Obj>()) throw std::runtime_error("Cannot parse simulation JSON: "+error);
    auto get=[](const J& o,const char* key) {
        const auto& v=o.get(key);
        if (!v.is<double>() || !(v.get<double>()>0) || !std::isfinite(v.get<double>()))
            throw std::invalid_argument(std::string("Expected positive ")+key);
        return v.get<double>();
    };
    const auto& grid=root.get("sweep");
    if (!grid.is<Obj>()) throw std::invalid_argument("missing sweep object");
    const double n=get(grid,"points");
    if (n<12 || n>1000000 || n!=std::floor(n))
        throw std::invalid_argument("Expected at least 12 points for outer and inner validation, and at most 1000000 for AC");
    Sweep s{get(grid,"start_hz"),get(grid,"stop_hz"),get(root,"source_ohm"),get(root,"load_ohm"),static_cast<int>(n)};
    if (s.last<=s.first) throw std::invalid_argument("AC start must precede stop");
    return s;
}

std::vector<Sample> read_field(const fs::path& csv, const Sweep& sweep) {
    std::ifstream input(csv);
    std::string line;
    if (!std::getline(input,line)) throw std::runtime_error("missing field admittance CSV");
    const auto header=fields(line);
    auto column=[&](const std::string& name) {
        const auto it=std::find(header.begin(), header.end(), name);
        if (it==header.end() || std::find(it+1,header.end(),name)!=header.end())
            throw std::runtime_error("missing or duplicated field column "+name);
        return static_cast<std::size_t>(it-header.begin());
    };
    const std::size_t freq=column("frequency_hz");
    std::array<std::size_t,8> yi{};
    std::size_t k=0;
    for (const std::string y : {"y11_S","y12_S","y21_S","y22_S"})
        for (const auto* part : {"_real","_imag"}) yi[k++]=column(y+part);
    std::vector<Sample> data;
    while (std::getline(input,line)) {
        if(line.empty())continue;
        const auto values=fields(line);
        if(values.size()!=header.size())throw std::runtime_error("partial field CSV row");
        Sample row{number(values[freq]),{}};
        const double target=sweep.first+(sweep.last-sweep.first)*data.size()/(sweep.count-1);
        if(std::abs(row.f-target)>target*1e-10)throw std::runtime_error("missing, unsorted or unexpected field frequency");
        for(std::size_t i=0;i<4;++i)row.y[i]={number(values[yi[2*i]]), number(values[yi[2*i+1]])};
        data.push_back(row);
    }
    if (data.size()!=static_cast<std::size_t>(sweep.count)) throw std::runtime_error("incomplete field sweep");
    return data;
}

Features features(const Matrix& y) {
    const Z cross=(y[1]+y[2])*.5;
    return {y[0].real(),y[0].imag(),cross.real(),cross.imag(),y[3].real(),y[3].imag()};
}

Matrix evaluate(const Model& model,double f,double reference) {
    Matrix y{};
    for (const auto& t : model) {
        Z v=t.conductance*t.atom.response(f,reference);
        y[0]+=v*t.atom.a*t.atom.a; y[1]+=v*t.atom.a*t.atom.b; y[3]+=v*t.atom.b*t.atom.b;
    }
    y[2]=y[1];
    return y;
}

std::vector<Atom> dictionary(const Sweep& grid) {
    const double step=(grid.last-grid.first)/(grid.count-1);
    std::vector<Atom> result;
    auto add=[&](Kind k,double f,double h) {
        for(std::size_t i=0;i<direction_count;++i) {
            const double angle=pi*i/direction_count;
            const double a=i==direction_count/2 ? 0. : std::cos(angle);
            result.push_back({k,f,h,a,std::sin(angle)});
        }
    };
    add(Kind::conductance,0.,0.);
    add(Kind::capacitance,0.,0.);
    // Centers depend on the planned grid, never the held-out response.
    // Half-step spacing in-band; two softer poles outside each end.
    std::vector<double> centers;
    for (double outside : {grid.first/1.6,grid.first/1.2}) centers.push_back(outside);
    for (int i=0;i<2*grid.count-1;++i)centers.push_back(grid.first+i*step/2.);
    for (double outside : {grid.last*1.2,grid.last*1.6}) centers.push_back(outside);
    for(double f:centers)for(double multiplier:{0.5,1.25,3.,8.})add(Kind::mode,f,multiplier*step);
    return result;
}

using Rows=std::vector<std::size_t>;
struct Column { Atom atom; std::vector<double> values; double norm; };
struct Candidate { int budget; double score; Model model; };

double dot(const std::vector<double>& x,const std::vector<double>& y) {
    return std::inner_product(x.begin(),x.end(),y.begin(),0.);
}

Features scales(const std::vector<Sample>& data,const Rows& train) {
    Features result{};
    for(auto i:train) {
        const auto values=features(data[i].y);
        for(std::size_t j=0;j<6;++j)result[j]=std::max(result[j],std::abs(values[j]));
    }
    const double peak=*std::max_element(result.begin(),result.end());
    if (!(peak>0))throw std::runtime_error("all training admittances are zero");
    for(auto& s:result)s=std::max(s,peak*1e-8);
    return result;
}

std::vector<Column> columns(const std::vector<Atom>& atoms, const std::vector<Sample>& data,
                            const Rows& train,const Features& scale,double ref) {
    std::vector<Column> result;
    result.reserve(atoms.size());
    for(const auto& atom:atoms) {
        Column col{atom,{},0.};
        col.values.reserve(6*train.size());
        const std::array<double,3> orientation{atom.a*atom.a,atom.a*atom.b,atom.b*atom.b};
        for(auto i:train) {
            const Z z=atom.response(data[i].f,ref);
            for(std::size_t j=0;j<3;++j) {
                col.values.push_back(orientation[j]*z.real()/scale[2*j]);
                col.values.push_back(orientation[j]*z.imag()/scale[2*j+1]);
            }
        }
        col.norm=std::sqrt(dot(col.values,col.values));
        if (!(col.norm>0) || !std::isfinite(col.norm))throw std::runtime_error("modal dictionary scaling overflow");
        for(auto& value:col.values)value/=col.norm;
        result.push_back(std::move(col));
    }
    return result;
}

double validation_score(const Model& model,const std::vector<Sample>& data,const Rows& rows,
                        const Features& scale,double reference) {
    double sum=0.;
    for(auto i:rows) {
        auto y=evaluate(model,data[i].f,reference);
        for(std::size_t j=0;j<4;++j)y[j]-=data[i].y[j];
        const auto diff=features(y);
        for(std::size_t k=0;k<6;++k)sum+=std::pow(diff[k]/scale[k],2);
    }
    return std::sqrt(sum/(6*rows.size()));
}

// Nonnegative matching pursuit. Restriction to rank-one PSD residues enforces
// reciprocity and passivity for every frequency, including between sampled points.
std::vector<Candidate> fit(const std::vector<Atom>& atoms,const std::vector<Sample>& data,
              const Rows& train,const Rows& validation,double reference,int max_budget) {
    const auto scale=scales(data,train);
    auto basis=columns(atoms,data,train,scale,reference);
    std::vector<double> target;
    for(auto i:train) {
        const auto row=features(data[i].y);
        for(std::size_t j=0;j<6;++j)target.push_back(row[j]/scale[j]);
    }
    auto residual=target;
    std::vector<bool> used(basis.size());
    std::vector<std::size_t> active;
    std::vector<double> coefficients,rhs;
    std::vector<std::vector<double>> gram;
    std::vector<Candidate> snapshots;
    for(int step=1;step<=max_budget;++step) {
        double best=0.; std::size_t next=0;
        for(std::size_t i=0;i<basis.size();++i) {
            if(used[i])continue;
            const double corr=dot(basis[i].values,residual);
            if(corr>best){best=corr;next=i;}
        }
        const bool stalled=best<=1e-13*std::sqrt(dot(target,target));
        if(!stalled) {
            used[next]=true;
            std::vector<double> cov;
            for(std::size_t k=0;k<active.size();++k) {
                const double value=dot(basis[active[k]].values,basis[next].values);
                gram[k].push_back(value);
                cov.push_back(value);
            }
            cov.push_back(1.);
            gram.push_back(std::move(cov));
            active.push_back(next);
            rhs.push_back(dot(basis[next].values,target));
            coefficients.push_back(0.);
            // Coordinate minimization of ||Ax-b||^2 with the nonnegative cone.
            // All columns have unit norm. A tiny, fixed diagonal regularizer
            // makes duplicate or highly correlated shapes harmless.
            for(int cycle=0;cycle<1200;++cycle) {
                double change=0.;
                for(std::size_t k=0;k<active.size();++k) {
                    const double update=std::max(0.,(coefficients[k]+rhs[k]-dot(gram[k],coefficients))/(1.+1e-12));
                    change=std::max(change,std::abs(update-coefficients[k]));
                    coefficients[k]=update;
                }
                if(change<=1e-11*(1.+*std::max_element(coefficients.begin(),coefficients.end())))break;
            }
            residual=target;
            for(std::size_t k=0;k<active.size();++k)
                for(std::size_t j=0;j<residual.size();++j)
                    residual[j]-=coefficients[k]*basis[active[k]].values[j];
        }
        if(stalled || step==max_budget || std::find(budgets.begin(),budgets.end(),step)!=budgets.end()) {
            Model model;
            for(std::size_t k=0;k<active.size();++k) {
                const auto& b=basis[active[k]];
                if(coefficients[k]>0.)model.push_back({b.atom,coefficients[k]/b.norm});
            }
            if(model.empty())throw std::runtime_error("training data have no positive-real projection");
            const double score=validation_score(model,data,validation,scale,reference);
            snapshots.push_back({step,score,std::move(model)});
        }
        if(stalled)break;
    }
    return snapshots;
}

std::string kind_name(Kind k) {
    if(k==Kind::capacitance)return "capacitance";
    if(k==Kind::conductance)return "conductance";
    return "series_RLC";
}

void stamp(std::ostream& out,const Model& m,double reference,bool device) {
    const std::array<std::string,2> minus{device?"n1":"0",device?"n2":"0"};
    out<<"* Passive differential two-port, identified from openCFS field charge.\n"
       <<"* Modal force = weighted port voltage; velocity = normalized RLC branch current.\n"
       <<"* Returned electrical currents use identical ideal-transformer weights.\n";
    for(std::size_t i=0;i<m.size();++i) {
        const auto& term=m[i];
        const auto& a=term.atom;
        const std::string id=std::to_string(i+1);
        const double gain=std::sqrt(term.conductance);
        out<<"* "<<id<<" "<<kind_name(a.kind)<<" coefficient_S="<<term.conductance
           <<" direction="<<a.a<<","<<a.b<<" f0_Hz="<<a.f0<<" halfwidth_Hz="<<a.half_width<<'\n'
           <<"Etx"<<id<<" u"<<id<<" 0 p1 "<<minus[0]<<" "<<gain*a.a<<'\n'
           <<"Erx"<<id<<" v"<<id<<" u"<<id<<" p2 "<<minus[1]<<" "<<gain*a.b<<'\n'
           <<"Vs"<<id<<" v"<<id<<" w"<<id<<" 0\n";
        if(a.kind==Kind::capacitance) {
            out<<"Cbg"<<id<<" w"<<id<<" 0 "<<1./(2*pi*reference)<<'\n';
        } else if(a.kind==Kind::conductance) {
            out<<"Rbg"<<id<<" w"<<id<<" 0 1\n";
        } else {
            const double l=1./(4*pi*a.half_width);
            const double c=1./(std::pow(2*pi*a.f0,2)*l);
            out<<"Rm"<<id<<" w"<<id<<" l"<<id<<" 1\n"
               <<"Lm"<<id<<" l"<<id<<" c"<<id<<" "<<l<<'\n'
               <<"Cm"<<id<<" c"<<id<<" 0 "<<c<<'\n';
        }
        out<<"Ftx"<<id<<" p1 "<<minus[0]<<" Vs"<<id<<" "<<gain*a.a<<'\n'
           <<"Frx"<<id<<" p2 "<<minus[1]<<" Vs"<<id<<" "<<gain*a.b<<'\n';
    }
}

void export_decks(const fs::path& output,const Model& model,const Sweep& grid,double ref) {
    const std::array<const char*,4> names{"saw_model.sp","port1_y.sp","port2_y.sp","loaded_tx.sp"};
    for(std::size_t k=0;k<names.size();++k) {
        auto out=writer(output/names[k]);
        out<<"* Two-IDT SAW field-derived model, small-signal frequency range [Hz] "
           <<grid.first<<" to "<<grid.last<<"\n"
           <<"* Differential field basis: V=Vplus-Vminus; I=(Iplus-Iminus)/2; common modes fixed.\n"
           <<"* The four-pin realization models the two differential modes only.\n";
        if(k==0) {
            out<<"* Xdevice port1+ port1- port2+ port2- SAW\n.subckt SAW p1 n1 p2 n2\n";
        } else if(k==3) {
            out<<"Vsrc src 0 DC 0 AC 1\nRsource src p1 "<<grid.rs<<"\nRload p2 0 "<<grid.rl<<'\n';
        } else {
            out<<"* Y column from incident currents -I(Vp1), -I(Vp2), shorted other port.\nVp1 p1 0 DC 0 AC "<<(k==1)
               <<"\nVp2 p2 0 DC 0 AC "<<(k==2)<<'\n';
        }
        stamp(out,model,ref,k==0);
        if(k==0)out<<".ends SAW\n";
        else out<<".ac lin "<<grid.count<<" "<<grid.first<<" "<<grid.last<<'\n'
                <<(k==3?".print ac i(vsrc) v(src) v(p1) v(p2)\n":".print ac i(vp1) i(vp2) v(p1) v(p2)\n")
                <<".end\n";
        out.close();
    }
}

void export_model(const fs::path& output,const Model& model,double reference,
                  int order,const std::vector<Candidate>& candidates,const Sweep& sweep) {
    picojson::array terms,validation;
    Matrix dc{},c0{};
    for(const auto& t:model) {
        const auto& a=t.atom;
        terms.emplace_back(Obj{{"type",J(kind_name(a.kind))},{"peak_conductance_S",J(t.conductance)},
                   {"a1",J(a.a)},{"a2",J(a.b)},{"f0_hz",J(a.f0)},{"halfwidth_hz",J(a.half_width)}});
        auto& sums=a.kind==Kind::capacitance?c0:dc;
        const double weight=a.kind==Kind::capacitance?t.conductance/(2*pi*reference):t.conductance;
        if(a.kind!=Kind::mode) {
            sums[0]+=weight*a.a*a.a; sums[1]+=weight*a.a*a.b;
            sums[2]=sums[1]; sums[3]+=weight*a.b*a.b;
        }
    }
    auto matrix=[](const Matrix& m) {
        picojson::array p;
        for(auto y:m)p.emplace_back(y.real());
        return J(p);
    };
    for(const auto& v:candidates)validation.emplace_back(Obj{{"atom_budget",J(double(v.budget))},
                    {"inner_validation_scaled_rms",J(v.score)}});
    write_json(output/"model.json",Obj{{"model_type",J("reciprocal_passive_rank_one_Foster")},
         {"frequency_reference_hz",J(reference)},{"source_ohm",J(sweep.rs)},{"load_ohm",J(sweep.rl)},
         {"selected_atom_budget",J(double(order))},
         {"exported_terms",J(double(model.size()))},{"background_C_F_row_major",matrix(c0)},
         {"background_G_S_row_major",matrix(dc)},{"terms",J(terms)},{"inner_validation",J(validation)}});
}

void export_samples(const fs::path& output,const std::vector<Sample>& rows,const Model& model,double reference) {
    auto out=writer(output/"fit_samples.csv");
    out<<"frequency_hz,role,inner_role";
    for(const auto* type:{"field","model"})for(const auto* name:{"y11","y12","y21","y22"})
        out<<','<<type<<'_'<<name<<"_S_real,"<<type<<'_'<<name<<"_S_imag";
    out<<'\n';
    for(std::size_t i=0;i<rows.size();++i) {
        out<<rows[i].f<<','<<(i%4==2?"heldout":"train")<<','
           <<(i%4==2?"excluded":i%8==3?"inner_validation":"inner_training");
        for(const auto& m:{rows[i].y,evaluate(model,rows[i].f,reference)})
            for(Z y:m)out<<','<<y.real()<<','<<y.imag();
        out<<'\n';
    }
    out.close();
}

// Diagnostic only. Field flux integration can produce a nonsymmetric or slightly
// nonpassive Y. Report the original measurements even when the ROM is reciprocal.
void export_diagnostics(const fs::path& output,const std::vector<Sample>& rows,
                        const Model& model,double reference) {
    struct Errors {
        double minimum_field_eigenvalue=std::numeric_limits<double>::infinity();
        double minimum_model_eigenvalue=std::numeric_limits<double>::infinity();
        double reciprocity=0.;
        std::array<double,4> peak{}, absolute{}, frequency{};
    };
    std::array<Errors,2> errors;
    auto min_eigenvalue=[](const Matrix& y) {
        const Z off_diagonal=(y[1]+std::conj(y[2]))*0.5;
        return (y[0].real()+y[3].real()-std::hypot(y[0].real()-y[3].real(),2*std::abs(off_diagonal)))*0.5;
    };
    for(std::size_t i=0;i<rows.size();++i) {
        const auto& sample=rows[i];
        const auto predicted=evaluate(model,sample.f,reference);
        auto& e=errors[i%4==2?1:0];
        e.minimum_field_eigenvalue=std::min(e.minimum_field_eigenvalue,min_eigenvalue(sample.y));
        e.minimum_model_eigenvalue=std::min(e.minimum_model_eigenvalue,min_eigenvalue(predicted));
        e.reciprocity=std::max(e.reciprocity,std::abs(sample.y[1]-sample.y[2]));
        for(std::size_t j=0;j<4;++j) {
            e.peak[j]=std::max(e.peak[j],std::abs(sample.y[j]));
            const double diff=std::abs(predicted[j]-sample.y[j]);
            if(diff>e.absolute[j]) { e.absolute[j]=diff; e.frequency[j]=sample.f; }
        }
    }
    Obj all;
    const std::array<std::string,4> names{"y11","y12","y21","y22"};
    for(std::size_t i=0;i<errors.size();++i) {
        const auto& e=errors[i];
        Obj group{{"min_field_Hermitian_eigenvalue_S",J(e.minimum_field_eigenvalue)},
                  {"min_model_Hermitian_eigenvalue_S",J(e.minimum_model_eigenvalue)},
                  {"max_field_reciprocity_abs_S",J(e.reciprocity)}};
        for(std::size_t j=0;j<4;++j)
            group[names[j]]=J(Obj{{"max_abs_complex_error_S",J(e.absolute[j])},
                 {"field_peak_S",J(e.peak[j])},{"worst_hz",J(e.frequency[j])},
                 {"max_abs_complex_error_over_field_peak",e.peak[j]>0?J(e.absolute[j]/e.peak[j]):J()}});
        all[i==0?"training":"heldout"]=J(group);
    }
    write_json(output/"fit_diagnostics.json",all);
}
} // namespace

void identify_field_circuit(const fs::path& field_csv,const fs::path& simulation_json,const fs::path& output) {
    if(!fs::create_directories(output))throw std::runtime_error("identification requires a new output directory");
    Obj status{{"stage",J("freeze_inputs")},{"status",J("running")}};
    try {
        write_json(output/"execution.json",status);
        fs::create_directory(output/"input");
        fs::copy_file(field_csv,output/"input/field_y.csv");
        fs::copy_file(simulation_json,output/"input/simulation.json");
        const auto grid=read_sweep(output/"input/simulation.json");
        const auto data=read_field(output/"input/field_y.csv",grid);
        Rows train,inner,selector;
        for(std::size_t i=0;i<data.size();++i) {
            if(i%4==2)continue;
            train.push_back(i);
            (i%8==3?selector:inner).push_back(i);
        }
        status["stage"]=J("identify");
        write_json(output/"execution.json",status);
        const long double n=grid.count;
        const long double estimated_bytes=(16.L*(2.+4.*(2.*n+3.)))*(6.*train.size()*sizeof(double)+128.);
        if(estimated_bytes>32.L*1024*1024*1024)
            throw std::length_error("modal dictionary would exceed the 32 GiB resource budget");
        const double reference=(grid.first+grid.last)/2.;
        write_json(output/"fit_protocol.json",Obj{
            {"outer",J("Held out all 0-based i%4==2. All other points train.")},
            {"inner",J("Among outer train, validation i%8==3. Choose smallest budget within 1% of lowest training-only inner-validation RMS; refit with all outer training.")},
            {"objective",J("Three reciprocal admittance entries: real/imag scaled separately by training peak of that component, floor 1e-8 times overall peak. Cross term uses (Y12+Y21)/2. Raw asymmetry preserved.")},
            {"dictionary",J("G, normalized C and series-RLC conductance atoms in 16 real port-vector orientations [0,pi). Resonance centers every half sweep step plus fstart/{1.6,1.2} and fstop*{1.2,1.6}. Four spectral half widths {0.5,1.25,3,8} nominal grid steps.")},
            {"weights",J("Positive orthogonal matching pursuit with nonnegative cyclic least-squares correction, 1e-12 diagonal regularizer, max 1200 coordinate sweeps, normalized delta 1e-11.")},
            {"budgets",J("4, 8, 16, 24, 32, 48, 64 activated atoms; zero weights omitted. All poles stable. Passivity follows from nonnegative conductance and real rank-one residues.")},
            {"train_points",J(double(train.size()))},{"heldout_points",J(double(data.size()-train.size()))},
            {"inner_validation_points",J(double(selector.size()))}});
        const auto atoms=dictionary(grid);
        auto selection=fit(atoms,data,inner,selector,reference,budgets.back());
        const auto best=std::min_element(selection.begin(),selection.end(),
                [](const auto& a,const auto& b){return a.score<b.score;})->score;
        const int order=std::find_if(selection.begin(),selection.end(),
                 [best](const auto& a){return a.score<=best*1.01+1e-14;})->budget;
        auto model=fit(atoms,data,train,train,reference,order).back().model;
        status["stage"]=J("export");
        write_json(output/"execution.json",status);
        export_model(output,model,reference,order,selection,grid);
        export_samples(output,data,model,reference);
        export_diagnostics(output,data,model,reference);
        export_decks(output,model,grid,reference);
        status["status"]=J("completed");
        write_json(output/"execution.json",status);
    } catch(const std::exception& e) {
        status["status"]=J("failed"); status["error"]=J(e.what()); write_json(output/"execution.json",status);
        throw;
    }
}
} // namespace multipeec::saw
