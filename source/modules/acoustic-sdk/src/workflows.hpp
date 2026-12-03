#pragma once
#include "native.hpp"
#include <cctype>
namespace acoustic {
// This SDK's geometry input is self-contained. Reject Gmsh commands that
// launch other programs or import/evaluate additional commands.
inline void check_geometry_input(const Path& path) {
    const std::set<std::string> external{"system","systemcall","nonblockingsystemcall","onelabrun",
        "include","merge","open","plugin","parsestring","getenv","setenv","setchanged","read"};
    std::ifstream file(path,std::ios::binary);
    std::string s((std::istreambuf_iterator<char>(file)),{});
    for(size_t i=0;i<s.size();) {
        if(s.compare(i,2,"//")==0){i=s.find('\n',i+2);if(i==std::string::npos) break;continue;}
        if(s.compare(i,2,"/*")==0){i=s.find("*/",i+2);require(i!=std::string::npos,"Unclosed Gmsh comment");i+=2;continue;}
        if(s[i]=='"' || s[i]=='\''){
            const char quote=s[i++];
            while(i<s.size() && s[i]!=quote){if(s[i]=='\\' && i+1<s.size()) ++i; ++i;}
            require(i<s.size(),"Unclosed Gmsh string");++i;continue;
        }
        if(!std::isalpha(static_cast<unsigned char>(s[i])) && s[i]!='_'){++i;continue;}
        std::string token;
        for(;i<s.size() && (std::isalnum(static_cast<unsigned char>(s[i])) || s[i]=='_');++i)
            token+=static_cast<char>(std::tolower(static_cast<unsigned char>(s[i])));
        require(!external.count(token),"External Gmsh operation outside self-contained geometry contract: "+token);
    }
}
enum class Family { saw, membrane };
inline Family family(const Json& simulation) {
    require(simulation.get("units")==Json("SI"),"Expected SI units");
    const auto& schema=simulation.get("schema");
    if(schema==Json("multipeec-pmut-simulation-v1")) return Family::membrane;
    if(schema==Json("multipeec-saw-piezo-field-v1")) return Family::saw;
    throw std::runtime_error("Unsupported device physics schema");
}
inline void prepare(Stage& stage,const Runtime& tools,const Path& source,const Path& mesh) {
    for(const char* name:{"geometry.geo","simulation.json","materials.json"})
        fs::copy_file(source/name,stage.dir/name);
    const auto sim=read_json(stage.dir/"simulation.json");
    const auto type=family(sim);
    require(read_json(stage.dir/"materials.json").get("units")==Json("SI"),"Expected SI materials");
    if(!mesh.empty()) {
        fs::copy_file(mesh,stage.dir/"layout.msh");
        stage.record["mesh_source"]=Json("host");
    } else {
        check_geometry_input(stage.dir/"geometry.geo");
        Paths args{"-2","geometry.geo","-nopopup","-noenv","-order","1","-format","msh2","-setnumber","Mesh.Binary","0","-nt","1","-o","layout.msh"};
        if(type==Family::membrane) {
            args.insert(args.end(),{"-setnumber","refinement",number(positive(sim.get("mesh"),"refinement"))});
        } else {
            args.insert(args.end(),{"-clscale",number(positive(sim.get("integration"),"mesh_scale"))});
        }
        stage.call(tools.gmsh(),args,stage.dir,"gmsh");
        stage.record["mesh_source"]=Json("geometry.geo");
    }
    std::ifstream gm(stage.dir/"layout.msh");
    std::string tag,version;int binary=1,word=0;
    require(bool(gm>>tag>>version>>binary>>word) && tag=="$MeshFormat" && version=="2.2" &&
            !binary && word==8,"Expected Gmsh 2.2 ASCII");
    stage.complete({"geometry.geo","simulation.json","materials.json","layout.msh"});
}
inline void validate_field(const Path& field,size_t count) {
    require(read_json(field/"execution.json").get("status")==Json("completed"),"SAW field incomplete");
    std::ifstream ledger(field/"frequency_ledger.csv");
    std::string line;
    std::getline(ledger,line);
    size_t rows=0;
    while(std::getline(ledger,line)) {
        require(line.find("solved_extracted")!=std::string::npos,"Unresolved frequency in "+field.u8string());
        ++rows;
    }
    require(rows==2*count,"Incomplete independent SAW drive ledger");
}
inline void run_field(Stage& stage,const Runtime& tools,const Path& inputs) {
    check_stage(inputs);
    stage.record["prepared_inputs"]=read_json(inputs/"status.json").get("sha256");
    const auto sim=read_json(inputs/"simulation.json");
    const auto type=family(sim);
    const auto mesh=inputs/"layout.msh", materials=inputs/"materials.json", settings=inputs/"simulation.json";
    const auto out=stage.dir;
    if(type==Family::membrane) {
        stage.call(tools.core("mems-field"),{mesh,settings,materials,tools.cfs(),tools.hdf(),out/"solver"},out,"field");
        require(read_json(out/"solver/execution.json").get("status")==Json("completed"),"MEMS frequency sweep incomplete");
        stage.complete({"solver/field.csv","solver/execution.json","solver/port_checks.csv","solver/frequency_ledger.csv"});
        return;
    }
    const auto& g=sim.get("integration"); const auto& sweep=sim.get("sweep");
    const double left=finite_number(g,"gap_left_m"),right=finite_number(g,"gap_right_m"), carrier=positive(g,"carrier_hz");
    const double n=positive(sweep,"points"), samples=positive(g,"surface_points");
    const double start=positive(sweep,"start_hz"), end=positive(sweep,"stop_hz"), df=(end-start)/(n-1);
    const double i=(carrier-start)/df, vmin=positive(g,"phase_velocity_min_m_s"),vmax=positive(g,"phase_velocity_max_m_s");
    require(n==std::floor(n) && n>=25 && n<=1000000 && df>0 && i>=2 && i<=n-3 &&
            std::abs(i-std::round(i))<1e-8,"Need a uniform sweep and a grid-aligned internal carrier");
    require(samples==std::floor(samples) && right>left && vmax>vmin &&
            std::floor(.85*(samples-1)+1e-10)-std::ceil(.15*(samples-1)-1e-10)+1>=10 &&
            2*end*(right-left)/(samples-1)<vmin,"Invalid or undersampled SAW probe interval");
    stage.call(tools.core("saw-field"),{mesh,settings,materials,tools.cfs(),tools.hdf(),out/"wide"},out,"field");
    validate_field(out/"wide",static_cast<size_t>(n));
    stage.call(tools.core("saw-field"),{"surface",out/"wide",tools.hdf(),number(left),number(right),
                                        number(samples),out/"surface.csv"},out,"probe");
    auto control=read_json(materials);
    auto& matrix=control.get<Object>().at("field").get<Object>().at("e_C_m2");
    require(matrix.is<Array>(),"Malformed piezoelectric matrix");
    for(auto& row:matrix.get<Array>()) {
        require(row.is<Array>(),"Malformed piezoelectric matrix row");
        for(auto& v:row.get<Array>()) v=Json(0.);
    }
    write_json(out/"control-materials.json",control);
    auto diagnostic=sim;
    auto& grid=diagnostic.get<Object>().at("sweep").get<Object>();
    grid["start_hz"]=Json(carrier-df);grid["stop_hz"]=Json(carrier+df);grid["points"]=Json(3.);
    write_json(out/"control-simulation.json",diagnostic);
    stage.call(tools.core("saw-field"),{mesh,out/"control-simulation.json",out/"control-materials.json",
                                        tools.cfs(),tools.hdf(),out/"clamped"},out,"clamped");
    validate_field(out/"clamped",3);
    write_json(out/"port-model.json",Json(Object{{"schema",Json("saw-differential-Y-v1")},{"file",Json("wide/field_y.csv")},
        {"unit",Json("S")},{"ordering",Json("Y11 Y12 Y21 Y22, real/imag; currents into device")},
        {"surface",Json("surface.csv")},{"control",Json("clamped/field_y.csv; piezoelectric tensor zeroed")}}));
    stage.complete({"wide/field_y.csv","clamped/field_y.csv","surface.csv","port-model.json"});
}
inline void fit(Stage& stage,const Runtime& tools,const Path& inputs,const Path& field) {
    check_stage(inputs);check_stage(field);
    require(read_json(field/"status.json").get("prepared_inputs")==read_json(inputs/"status.json").get("sha256"),
            "Field and fitting inputs are from different preparations");
    const auto settings=inputs/"simulation.json",out=stage.dir;
    const auto sim=read_json(settings);
    if(family(sim)==Family::membrane) {
        const auto table=field/"solver/field.csv", circuit=out/"circuit",raw=out/"raw";
        stage.call(tools.core("mems-circuit"),{"fit",table,settings,circuit},out,"identify");
        fs::create_directory(raw);
        Paths products{"circuit/device.sp","circuit/model.json","validation/comparison.csv","validation/validation.json"};
        for(const std::string bench:{"impedance","receive_short","receive_open","receive_loaded"}) {
            stage.call(tools.spice(),{"-n","-b","-r",raw/(bench+".raw"),"-o",raw/(bench+".log"),bench+".sp"},circuit,bench);
            products.emplace_back(Path("circuit")/(bench+".sp"));
        }
        stage.call(tools.core("mems-circuit"),{"verify",table,settings,circuit,raw,out/"validation"},out,"verify");
        stage.complete(products);
        return;
    }
    const auto& g=sim.get("integration");
    const auto R=number(positive(sim,"source_ohm")),L=number(positive(sim,"load_ohm")),Z=number(positive(sim,"reference_impedance_ohm"));
    const auto wide=field/"wide/field_y.csv",prop=out/"propagation",diag=out/"diagonal",circuit=out/"circuit",replay=circuit/"wide";
    stage.call(tools.core("saw-propagation"),{field/"surface.csv",prop,number(finite_number(g,"gap_left_m")),
        number(finite_number(g,"gap_right_m")),number(positive(g,"carrier_hz")),number(positive(g,"phase_velocity_min_m_s")),
        number(positive(g,"phase_velocity_max_m_s"))},out,"propagation");
    stage.call(tools.core("saw-identify"),{wide,settings,diag},out,"identify");
    stage.call(tools.core("saw-delay-model"),{wide,field/"clamped/field_y.csv",diag/"model.json",prop/"propagation.json",circuit},out,"delay-model");
    for(const std::string bench:{"port1_y","port2_y","loaded_tx"})
        stage.call(tools.spice(),{"-n","-b","-r",bench+".raw","-o",bench+".log",bench+".sp"},replay,bench);
    stage.call(tools.core("saw-verify"),{"--ng-only",replay/"port1_y.raw",replay/"port2_y.raw",replay/"loaded_tx.raw",
                                         replay/"response.csv",R,L,Z},out,"verify");
    stage.call(tools.core("saw-compare"),{wide,replay/"response.csv",Z,replay/"field-spice.csv"},out,"compare");
    stage.record["attenuation_identified"]=read_json(prop/"propagation.json").get("attenuation_identified");
    stage.complete({"circuit/saw_model.sp","circuit/port1_y.sp","circuit/port2_y.sp","circuit/loaded_tx.sp",
                    "circuit/wide/response.csv","circuit/wide/field-spice.csv"});
}
}
