#include "picojson.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace fs = std::filesystem;
using Json = picojson::value;
using Object = picojson::object;
using Complex = std::complex<double>;
const std::array<std::string,3> quantities{"z_ohm","tx_pressure_Pa_per_V","voc_V_per_Pa"};

void require(bool valid,const std::string& message) {
    if(!valid) throw std::runtime_error(message);
}
std::ofstream output(const fs::path& path) {
    std::ofstream out(path);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10);
    return out;
}
void save(const fs::path& path,const Object& data) {
    auto out=output(path);
    out<<Json(data).serialize(true)<<'\n';
    out.close();
}
std::string trim(const std::string& value) {
    const auto first=value.find_first_not_of(" \t\r\n");
    return first==std::string::npos?"":value.substr(first,value.find_last_not_of(" \t\r\n")-first+1);
}
std::vector<std::string> columns(const std::string& line) {
    std::istringstream stream(line);
    std::vector<std::string> values;
    std::string cell;
    while(std::getline(stream,cell,',')) values.push_back(trim(cell));
    if(!line.empty() && line.back()==',') values.emplace_back();
    return values;
}
double numeric(const std::string& value) {
    size_t end=0;
    const double v=std::stod(value,&end);
    require(end==value.size() && std::isfinite(v),"Invalid field CSV number: "+value);
    return v;
}
struct Point { double f; std::array<Complex,3> values; };
std::vector<Point> load(const fs::path& path) {
    std::ifstream input(path);
    require(bool(input),"Cannot open "+path.string());
    std::string line;
    require(bool(std::getline(input,line)),"Empty field CSV "+path.string());
    if(line.compare(0,3,"\xef\xbb\xbf")==0) line.erase(0,3);
    const auto header=columns(line);
    std::map<std::string,size_t> positions;
    for(size_t i=0;i<header.size();++i)
        require(!header[i].empty() && positions.emplace(header[i],i).second,"Empty or duplicate column: "+header[i]);
    auto column=[&](const std::string& name) {
        const auto found=positions.find(name);
        require(found!=positions.end(),"Missing column "+name+" in "+path.string());
        return found->second;
    };
    const auto freq=column("frequency_hz");
    std::array<size_t,3> real{},imag{};
    for(size_t j=0;j<quantities.size();++j) {
        real[j]=column(quantities[j]+"_real"); imag[j]=column(quantities[j]+"_imag");
    }
    std::vector<Point> table;
    while(std::getline(input,line)) {
        if(trim(line).empty()) continue;
        const auto row=columns(line);
        require(row.size()==header.size(),"Incomplete field CSV row in "+path.string());
        Point p{};
        p.f=numeric(row[freq]);
        require(p.f>0 && (table.empty() || table.back().f<p.f),"Field frequencies must be positive and strictly increasing");
        for(size_t j=0;j<quantities.size();++j) p.values[j]={numeric(row[real[j]]),numeric(row[imag[j]])};
        table.push_back(p);
    }
    require(input.eof() && !table.empty(),"Incomplete or empty field CSV "+path.string());
    return table;
}
double value(const Json& parent,const std::string& key) {
    require(parent.is<Object>() && parent.contains(key) && parent.get(key).is<double>(),"Missing numeric "+key);
    const double x=parent.get(key).get<double>();
    require(std::isfinite(x),"Invalid "+key);
    return x;
}
bool same_frequency(double a,double b) {
    return std::abs(a-b)<=16*std::numeric_limits<double>::epsilon()*std::max(std::abs(a),std::abs(b));
}
std::string frequency_label(double hz) {
    std::ostringstream out;
    out<<std::setprecision(17)<<hz;
    return out.str();
}
struct Score {
    double difference=0, fine_peak=0, largest_difference_hz=0, fine_peak_hz=0;
};
int compare(const fs::path& coarse_path,const fs::path& fine_path,const fs::path& settings,const fs::path& out) {
    const auto parent=out.parent_path();
    if(!parent.empty()) fs::create_directories(parent);
    require(fs::create_directory(out),"Output exists; use a new directory");
    Object report{{"schema",Json("multipeec-mems-mesh-check-v1")},
                  {"coarse_csv",Json(coarse_path.u8string())},{"fine_csv",Json(fine_path.u8string())},
                  {"simulation",Json(settings.u8string())},
                  {"metric",Json("For each observable: max_f |coarse(f)-fine(f)| divided by max_f |fine(f)| on the same grid.")}};
    try {
        std::ifstream input(settings);
        require(bool(input),"Cannot open "+settings.string());
        Json config;
        const auto error=picojson::parse(config,input);
        require(error.empty() && config.is<Object>() && config.contains("validation"),"Invalid simulation/validation JSON");
        const double limit=value(config.get("validation"),"mesh_convergence_relative_limit");
        require(limit>=0,"Mesh comparison limit must be nonnegative");
        report["relative_limit"]=Json(limit);
        const auto coarse=load(coarse_path), fine=load(fine_path);
        report["coarse_points"]=Json(double(coarse.size())); report["fine_points"]=Json(double(fine.size()));
        require(coarse.size()==fine.size(),"Frequency grid mismatch: different row counts");
        if(config.contains("sensor_sweep_hz")) {
            const Json& grid=config.get("sensor_sweep_hz");
            const double start=value(grid,"start"),stop=value(grid,"stop"),step=value(grid,"step");
            require(start>0 && stop>=start && step>0 && same_frequency(coarse.back().f,stop),"Field grid does not match configured range");
            for(size_t i=0;i<coarse.size();++i)
                require(same_frequency(coarse[i].f,start+double(i)*step),"Field frequency does not match configured grid at row "+std::to_string(i+1));
        }
        std::array<Score,3> scores;
        for(size_t i=0;i<coarse.size();++i) {
            require(same_frequency(coarse[i].f,fine[i].f),"Frequency grid mismatch at data row "+std::to_string(i+1)+
                    ": "+frequency_label(coarse[i].f)+" vs "+frequency_label(fine[i].f)+" Hz");
            for(size_t j=0;j<quantities.size();++j) {
                Score& score=scores[j];
                const double gap=std::abs(coarse[i].values[j]-fine[i].values[j]), peak=std::abs(fine[i].values[j]);
                require(std::isfinite(gap)&&std::isfinite(peak),"Non-finite comparison metric");
                if(i==0 || gap>score.difference) { score.difference=gap; score.largest_difference_hz=fine[i].f; }
                if(i==0 || peak>score.fine_peak) { score.fine_peak=peak; score.fine_peak_hz=fine[i].f; }
            }
        }
        auto csv=output(out/"comparison.csv");
        csv<<"frequency_hz";
        for(const auto& q:quantities)
            csv<<','<<q<<"_coarse_real,"<<q<<"_coarse_imag,"<<q<<"_fine_real,"<<q<<"_fine_imag,"
               <<q<<"_abs_complex_difference,"<<q<<"_abs_difference_over_fine_peak";
        csv<<'\n';
        for(size_t i=0;i<coarse.size();++i) {
            csv<<fine[i].f;
            for(size_t j=0;j<quantities.size();++j) {
                const Complex a=coarse[i].values[j], b=fine[i].values[j];
                const double diff=std::abs(a-b);
                csv<<','<<a.real()<<','<<a.imag()<<','<<b.real()<<','<<b.imag()<<','<<diff<<',';
                if(scores[j].fine_peak>0) csv<<diff/scores[j].fine_peak;
            }
            csv<<'\n';
        }
        csv.close();
        Object metrics;
        bool all=true;
        for(size_t j=0;j<quantities.size();++j) {
            const auto& q=scores[j];
            const bool defined=q.fine_peak>0;
            const double ratio=defined?q.difference/q.fine_peak:0;
            const bool pass=defined && std::isfinite(ratio) && ratio<=limit;
            metrics[quantities[j]]=Json(Object{{"max_abs_complex_difference",Json(q.difference)},
                {"frequency_of_max_difference_hz",Json(q.largest_difference_hz)},{"peak_fine_magnitude",Json(q.fine_peak)},
                {"frequency_of_fine_peak_hz",Json(q.fine_peak_hz)},{"max_difference_over_fine_peak",defined && std::isfinite(ratio)?Json(ratio):Json()},
                {"passed",Json(pass)},{"status",Json(!defined?"zero_reference_peak":pass?"passed":"exceeded_limit")}});
            all=all && pass;
        }
        report["observables"]=Json(metrics); report["passed"]=Json(all);
        report["status"]=Json(all?"passed":"mesh_gate_failed");
        save(out/"validation.json",report);
        if(!all) std::cerr<<"Mesh convergence gate failed; see validation.json and comparison.csv\n";
        return all?0:2;
    } catch(const std::exception& e) {
        report["status"]=Json("input_or_execution_error"); report["passed"]=Json(false); report["error"]=Json(e.what());
        save(out/"validation.json",report);
        throw;
    }
}
}
#ifdef _WIN32
int wmain(int argc,wchar_t* argv[]) {
#else
int main(int argc,char* argv[]) {
#endif
    if(argc!=5) {
        std::cerr<<"Usage: mems-mesh-check coarse_field.csv fine_field.csv simulation.json new_output_directory\n";
        return 1;
    }
    try { return compare(argv[1],argv[2],argv[3],argv[4]); }
    catch(const std::exception& e) { std::cerr<<"mems-mesh-check: "<<e.what()<<'\n'; return 1; }
}
