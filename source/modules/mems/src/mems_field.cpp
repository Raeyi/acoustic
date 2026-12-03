#include "multipeec/mems_field.hpp"
#include "native_io.hpp"

namespace multipeec::mems {
namespace {
using namespace detail;
struct Settings {
    std::vector<double> frequencies;
    std::map<std::string,std::string> groups;
    double voltage, pressure, pressure_factor, charge, top_thickness, bottom_thickness;
    double probe_r, probe_z, closure_limit;
    std::uint64_t memory_budget;
    std::string material_xml, incidence;
};

double positive(const Obj& obj, const char* key) {
    const double v = number(obj, key);
    demand(v > 0, std::string(key) + " must be positive");
    return v;
}
double loss_factor(const Obj& obj, const char* key) {
    const double v = number(obj, key);
    demand(v >= 0, std::string(key) + " must be nonnegative");
    return v;
}
const Obj& selected(const Obj& group, const Obj& roles, const char* role) {
    return member<Obj>(group, member<std::string>(roles, role).c_str());
}
std::string mechanical(const std::string& name, double density, const std::string& elastic) {
    return "<material name=\""+name+"\"><mechanical><density><linear><real>"+fmt(density)+
        "</real></linear></density><elasticity><linear>"+elastic+"</linear></elasticity></mechanical>";
}
std::string isotropic_material(const std::string& role, const Obj& property) {
    const double young = positive(property,"young_pa");
    const double nu = number(property,"poisson_ratio");
    demand(nu > -1 && nu < 0.5, "Isotropic Poisson ratio must be in (-1, 0.5)");
    const double eta = property.count("mechanical_loss_factor") ? loss_factor(property,"mechanical_loss_factor") : 0;
    const std::string imaginary = eta ? "<imag>"+fmt(eta*young)+"</imag>" : "";
    auto elastic = "<isotropic><elasticityModulus><real>"+fmt(young)+"</real>"+imaginary+
        "</elasticityModulus><poissonNumber><real>"+fmt(nu)+"</real></poissonNumber></isotropic>";
    return mechanical(role,positive(property,"density_kg_m3"),elastic)+"</material>";
}
std::string piezo_material(const Obj& p) {
    const auto c = matrix(p,"c_E_pa",6,6), e = matrix(p,"e_C_m2",3,6);
    positive_definite(c,"c_E_pa");
    const auto& relative = member<Arr>(p,"epsilon_S_relative");
    demand(relative.size()==3,"Three diagonal clamped permittivities required");
    Matrix eps(3,std::vector<double>(3,0));
    constexpr double vacuum_permittivity = 8.8541878128e-12;
    for (size_t i=0; i<3; ++i) {
        demand(relative[i].is<double>() && std::isfinite(relative[i].get<double>()) &&
               relative[i].get<double>()>0,"Relative permittivity must be positive");
        eps[i][i]=vacuum_permittivity*relative[i].get<double>();
    }
    // A meridional mesh represents a z-polarized transversely isotropic film.
    // Verify the azimuthal symmetry in the supplied Cartesian Voigt convention.
    Matrix c0(6,std::vector<double>(6,0)),e0(3,std::vector<double>(6,0));
    c0[0][0]=c0[1][1]=c[0][0]; c0[0][1]=c0[1][0]=c[0][1];
    c0[0][2]=c0[1][2]=c0[2][0]=c0[2][1]=c[0][2];
    c0[2][2]=c[2][2]; c0[3][3]=c0[4][4]=c[3][3];
    c0[5][5]=(c[0][0]-c[0][1])/2;
    e0[0][4]=e0[1][3]=e[0][4]; e0[2][0]=e0[2][1]=e[2][0]; e0[2][2]=e[2][2];
    auto check_symmetry=[](const Matrix& a,const Matrix& expected) {
        double scale=0;
        for (const auto& row:a) for(double x:row) scale=std::max(scale,std::abs(x));
        for(size_t i=0;i<a.size();++i) for(size_t j=0;j<a[i].size();++j)
            demand(std::abs(a[i][j]-expected[i][j])<=1e-8*scale,"Film tensor violates supported axial symmetry");
    };
    check_symmetry(c,c0); check_symmetry(e,e0);
    demand(std::abs(eps[0][0]-eps[1][1])<=1e-8*eps[0][0],"Axial permittivities x and y must coincide");
    return mechanical("PiezoLayer",positive(p,"density_kg_m3"),tensor(c,loss_factor(p,"mechanical_loss_factor")))+
        "<electric><permittivity><linear>"+tensor(eps,-loss_factor(p,"dielectric_loss_tangent"))+
        "</linear></permittivity></electric><piezo><piezoCoupling><linear>"+tensor(e,0)+
        "</linear></piezoCoupling></piezo></material>";
}
Settings settings(const fs::path& sim_path,const fs::path& mat_path) {
    Settings s{};
    const Obj sim=object(sim_path), mat=object(mat_path);
    equals(sim,"units","SI"); equals(mat,"units","SI");
    equals(sim,"schema","multipeec-pmut-simulation-v1");
    equals(mat,"schema","multipeec-pmut-materials-v1");
    const auto& field=member<Obj>(sim,"mems_field");
    const double memory_gib=positive(member<Obj>(sim,"limits"),"memory_GiB");
    demand(memory_gib<=32,"Requested solver memory budget exceeds the project limit of 32 GiB");
    s.memory_budget=static_cast<std::uint64_t>(memory_gib*(1ull<<30));
    demand(s.memory_budget>0,"Solver memory budget is smaller than one byte");
    s.closure_limit=positive(field,"closure_relative_limit");
    equals(field,"geometry_type","axisymmetric_layered_diaphragm");
    equals(field,"solid_outer","clamped"); equals(field,"rear_load","free");
    equals(field,"outer_acoustic","first_order_absorbing");
    demand(number(field,"polynomial_order")==2,"Only coupled P2 is supported");
    s.incidence=member<std::string>(field,"incidence");
    if(s.incidence=="normal_rigid_baffle") s.pressure_factor=1+1; // incident plus rigid-wall reflection
    else if(s.incidence=="applied_front_pressure") s.pressure_factor=1;
    else throw std::runtime_error("Unsupported incidence: "+s.incidence);
    s.charge=positive(field,"calibration_charge_C");
    const auto& physical_roles=member<Obj>(field,"physical_groups");
    for(const auto& [k,v]:physical_roles) {
        demand(v.is<std::string>() && !v.get<std::string>().empty(),"Invalid physical group name");
        s.groups.emplace(k,v.get<std::string>());
    }
    const auto& excite=member<Obj>(sim,"excitation");
    s.voltage=positive(excite,"tx_voltage_rms_V");
    s.pressure=positive(excite,"rx_incident_pressure_rms_Pa");
    equals(excite,"phasor","exp(+j omega t)");
    if(s.incidence=="normal_rigid_baffle") equals(excite,"rx_incident_direction","-z, normal incidence");
    const auto& coordinate=member<Arr>(member<Obj>(sim,"observation"),"position_r_z_m");
    demand(coordinate.size()==2 && coordinate[0].is<double>() && coordinate[1].is<double>(),
           "Expected probe coordinates in (radius,z above membrane centre)");
    s.probe_r=coordinate[0].get<double>(); s.probe_z=coordinate[1].get<double>();
    demand(std::isfinite(s.probe_r)&&std::isfinite(s.probe_z)&&s.probe_r>=0&&s.probe_z>0,"Invalid probe coordinates");
    const auto& sweep=member<Obj>(sim,"sensor_sweep_hz");
    const double start=positive(sweep,"start"), end=positive(sweep,"stop"), step=positive(sweep,"step");
    const double intervals=(end-start)/step, rounded=std::round(intervals);
    demand(intervals>=0 && rounded<std::numeric_limits<int>::max() && std::abs(rounded-intervals)<1e-9,
           "Sweep must have positive frequencies with an integer number of steps");
    for(int i=0;i<=static_cast<int>(rounded);++i) s.frequencies.push_back(start+step*i);
    const auto& roles=member<Obj>(field,"material_keys");
    const auto& solids=member<Obj>(mat,"solids");
    const auto& metals=member<Obj>(mat,"electrodes");
    const auto& top=selected(metals,roles,"top_metal");
    const auto& bottom=selected(metals,roles,"bottom_metal");
    s.top_thickness=positive(top,"thickness_m"); s.bottom_thickness=positive(bottom,"thickness_m");
    const auto& air=member<Obj>(mat,"fluid");
    const double rho=positive(air,"density_kg_m3"), speed=positive(air,"sound_speed_m_s");
    // The XML identifiers below are private domain aliases after mesh role mapping.
    s.material_xml="<cfsMaterialDataBase xmlns=\"http://www.cfs++.org/material\">"+
        isotropic_material("InsulatorLayer",selected(solids,roles,"insulator"))+
        isotropic_material("SupportLayer",selected(solids,roles,"substrate"))+
        isotropic_material("TopMetal",top)+isotropic_material("BottomMetal",bottom)+
        piezo_material(selected(solids,roles,"piezo"))+
        "<material name=\"FrontFluid\"><acoustic><density><linear><real>"+fmt(rho)+
        "</real></linear></density><compressionModulus><linear><real>"+fmt(rho*speed*speed)+
        "</real></linear></compressionModulus></acoustic></material></cfsMaterialDataBase>";
    return s;
}

enum Mode { tx, calibration, rx_open, rx_short, count };
const std::array<std::string,count> names={"tx","charge","rx_open","rx_short"};
std::string driver(const Settings& s, Mode mode,double area) {
    std::string domain,solid,faces,frequency,traction,electric;
    for(const std::string name:{"InsulatorLayer","SupportLayer","PiezoLayer","BottomMetal","TopMetal","FrontFluid"}) {
        domain+="<region name=\""+name+"\" material=\""+name+"\"/>";
        if(name!="FrontFluid") solid+="<region name=\""+name+"\" complexMaterial=\"yes\"/>";
    }
    for(const std::string name:{"TopElectrode","BottomElectrode","WetMetal","MembraneBare","Clamp","AxisSolid",
                               "Outer","Underside","Baffle","AxisAir","WetMetalFace"}) faces+="<surfRegion name=\""+name+"\"/>";
    for(double f:s.frequencies) frequency+="<freq value=\""+fmt(f)+"\"/>";
    if(mode==rx_open || mode==rx_short)
        for(const std::string face:{"WetMetalFace","MembraneBare"})
            traction+="<traction name=\""+face+"\"><comp dof=\"z\" value=\""+fmt(-s.pressure_factor*s.pressure)+"\"/></traction>";
    if(mode==calibration || mode==rx_open) electric="<constraint name=\"TopElectrode\"/>";
    else electric="<potential name=\"TopElectrode\" value=\""+fmt(mode==tx?s.voltage:0)+"\"/>";
    if(mode==calibration) electric+="<chargeDensity name=\"TopElectrode\" value=\""+fmt(s.charge/area)+"\"/>";
    return "<cfsSimulation xmlns=\"http://www.cfs++.org/simulation\"><fileFormats><input><gmsh fileName=\"../mechanical.msh\"/></input>"
        "<output><hdf5/></output><materialData file=\"../materials.xml\"/></fileFormats><domain geometryType=\"axi\"><regionList>"+domain+
        "</regionList><surfRegionList>"+faces+"</surfRegionList><nodeList><nodes name=\"CenterProbe\"/><nodes name=\"CenterMetal\"/>"
        "<nodes name=\"PressureProbe\"/></nodeList></domain><fePolynomialList><Lagrange><isoOrder>2</isoOrder></Lagrange></fePolynomialList>"
        "<sequenceStep><analysis><harmonic><frequencyList>"+frequency+"</frequencyList></harmonic></analysis><pdeList>"
        "<acoustic formulation=\"acouPressure\"><regionList><region name=\"FrontFluid\"/></regionList><bcsAndLoads>"
        "<absorbingBCs name=\"Outer\" volumeRegion=\"FrontFluid\"/></bcsAndLoads><storeResults><nodeResult type=\"acouPressure\" complexFormat=\"realImag\">"
        "<allRegions/></nodeResult></storeResults></acoustic><mechanic subType=\"axi\"><regionList>"+solid+
        "</regionList><bcsAndLoads><fix name=\"Clamp\"><comp dof=\"r\"/><comp dof=\"z\"/></fix>"
        "<fix name=\"AxisSolid\"><comp dof=\"r\"/></fix>"+traction+"</bcsAndLoads><storeResults>"
        "<nodeResult type=\"mechDisplacement\" complexFormat=\"realImag\"><allRegions/></nodeResult>"
        "<surfRegionResult type=\"mechDisplacedSurfVolume\" complexFormat=\"realImag\"><surfRegionList>"
        "<surfRegion name=\"WetMetalFace\" neighborRegion=\"TopMetal\"/><surfRegion name=\"MembraneBare\" neighborRegion=\"PiezoLayer\"/>"
        "</surfRegionList></surfRegionResult></storeResults></mechanic><electrostatic><regionList>"
        "<region name=\"PiezoLayer\" complexMaterial=\"yes\"/></regionList><bcsAndLoads><ground name=\"BottomElectrode\"/>"+electric+
        "</bcsAndLoads><storeResults><nodeResult type=\"elecPotential\" complexFormat=\"realImag\"><allRegions/></nodeResult>"
        "</storeResults></electrostatic></pdeList><couplingList><direct><acouMechDirect><surfRegionList>"
        "<surfRegion name=\"WetMetalFace\"/><surfRegion name=\"WetMetal\"/><surfRegion name=\"MembraneBare\"/>"
        "</surfRegionList></acouMechDirect><piezoDirect><regionList><region name=\"PiezoLayer\"/></regionList><storeResults>"
        "<surfRegionResult type=\"elecCharge\" complexFormat=\"realImag\"><surfRegionList>"
        "<surfRegion name=\"TopElectrode\" neighborRegion=\"PiezoLayer\"/></surfRegionList></surfRegionResult>"
        "</storeResults></piezoDirect></direct></couplingList></sequenceStep></cfsSimulation>";
}
struct Point {
    Z voltage, pressure, centre, displaced_volume, flux_charge;
};
struct Probe {
    size_t local, count;
};
Probe probe(NativeResult& data, const std::string& region, const std::string& name) {
    const double id=data.get("Mesh/Groups/"+name+"/Nodes",1,1).values.front();
    const auto nodes=data.get("Mesh/Regions/"+region+"/Nodes",1);
    auto index=std::find(nodes.values.begin(),nodes.values.end(),id);
    demand(index!=nodes.values.end(),"Probe "+name+" is outside "+region);
    return {static_cast<size_t>(index-nodes.values.begin()),nodes.rows};
}
void check_position(NativeResult& data,const Settings& s) {
    const auto xyz=data.get("Mesh/Nodes/Coordinates",3);
    auto at=[&](const std::string& group) {
        const double id=data.get("Mesh/Groups/"+group+"/Nodes",1,1).values.front();
        demand(id>=1 && id<=static_cast<double>(xyz.rows) && std::floor(id)==id,"Invalid probe node ID");
        return static_cast<size_t>(id-1)*3;
    };
    const auto air=at("PressureProbe"), front=at("CenterMetal");
    const double tol=128*std::numeric_limits<double>::epsilon()*
        std::max({s.probe_z,std::abs(xyz.values[front+1]),std::abs(xyz.values[air+1]),std::abs(s.probe_r)});
    demand(std::abs(xyz.values[air]-s.probe_r)<=tol &&
           std::abs((xyz.values[air+1]-xyz.values[front+1])-s.probe_z)<=tol,
           "Actual PressureProbe coordinates relative to wet centre disagree with simulation.json");
}
bool has_step(NativeResult& data,size_t index,double f) {
    const std::string group="Results/Mesh/MultiStep_1/Step_"+std::to_string(index+1);
    if(data.api.exists(data.h,group.c_str(),0)<=0) return false;
    int rank=0, type=0;
    std::uint64_t dims=1;
    size_t bytes=0;
    if(data.api.attribute_rank(data.h,group.c_str(),"StepValue",&rank)<0 || rank<0 || rank>1 ||
       data.api.attribute_info(data.h,group.c_str(),"StepValue",&dims,&type,&bytes)<0 || dims!=1)
        return false;
    double native_f=0;
    return data.api.attribute(data.h,group.c_str(),"StepValue",&native_f)>=0 &&
        std::abs(native_f-f)<=1e-12*f;
}
std::vector<Point> extract(NativeResult& data,const Settings& s,std::vector<std::string>& state) {
    check_position(data,s);
    const Probe film=probe(data,"PiezoLayer","CenterProbe"), airway=probe(data,"FrontFluid","PressureProbe");
    const Probe metal=probe(data,"TopMetal","CenterMetal");
    const size_t n=s.frequencies.size();
    const std::string history="Results/History/MultiStep_1/";
    auto flux=data.complex(history+"elecCharge/ElementGroup/TopElectrode",1,n);
    auto top=data.complex(history+"mechDisplacedSurfVolume/ElementGroup/WetMetalFace",1,n);
    auto bare=data.complex(history+"mechDisplacedSurfVolume/ElementGroup/MembraneBare",1,n);
    std::vector<Point> result;
    result.reserve(n);
    for(size_t i=0;i<n;++i) {
        demand(has_step(data,i,s.frequencies[i]),"Incomplete/mismatched harmonic step "+std::to_string(i+1));
        state[i]="native_step_present_extraction_pending";
        const auto path="Results/Mesh/MultiStep_1/Step_"+std::to_string(i+1)+"/";
        auto at=[&](const std::string& group,const Probe& selected,size_t dim,size_t axis) {
            return data.complex(path+group+"/Nodes",dim,selected.count).at(dim*selected.local+axis);
        };
        Point p{at("elecPotential/PiezoLayer",film,1,0),at("acouPressure/FrontFluid",airway,1,0),
                at("mechDisplacement/TopMetal",metal,2,1),top[i]+bare[i],flux[i]};
        result.push_back(p);
        state[i]="solved_extracted";
    }
    return result;
}
struct Checks {
    double max_voc=0, voc_difference=0, flux_difference=0, max_isc=0;
};
void pair(std::ostream& out,Z value) {
    demand(std::isfinite(value.real())&&std::isfinite(value.imag()),"Non-finite port observable");
    out<<','<<value.real()<<','<<value.imag();
}
Obj responses(const fs::path& out,const Settings& s,const std::array<std::vector<Point>,count>& fields) {
    auto csv=file(out/"field.csv");
    csv<<"frequency_hz,y_S_real,y_S_imag,i_sc_A_per_Pa_real,i_sc_A_per_Pa_imag,voc_V_per_Pa_real,voc_V_per_Pa_imag"
        ",tx_pressure_Pa_per_V_real,tx_pressure_Pa_per_V_imag,tx_center_m_per_V_real,tx_center_m_per_V_imag"
        ",rx_open_center_m_per_Pa_real,rx_open_center_m_per_Pa_imag,rx_short_center_m_per_Pa_real,rx_short_center_m_per_Pa_imag"
        ",z_ohm_real,z_ohm_imag,q_sc_C_per_Pa_real,q_sc_C_per_Pa_imag,voc_norton_V_per_Pa_real,voc_norton_V_per_Pa_imag"
        ",q_sc_surface_C_per_Pa_real,q_sc_surface_C_per_Pa_imag,q_tx_surface_C_per_V_real,q_tx_surface_C_per_V_imag"
        ",q_open_surface_C_per_Pa_real,q_open_surface_C_per_Pa_imag,front_horizontal_volume_velocity_m3_s_per_V_real"
        ",front_horizontal_volume_velocity_m3_s_per_V_imag,calibration_voltage_V_real,calibration_voltage_V_imag\n";
    Checks ck;
    auto audit=file(out/"port_checks.csv");
    audit<<"frequency_hz,open_minus_norton_abs_V_per_Pa,short_surface_minus_virtual_work_abs_C_per_Pa,"
           "prescribed_tx_voltage_error_V,short_voltage_abs_V,charge_vs_tx_pressure_abs_Pa_per_V\n";
    for(size_t i=0;i<s.frequencies.size();++i) {
        const Point &t=fields[tx][i],&c=fields[calibration][i],&op=fields[rx_open][i],&sh=fields[rx_short][i];
        const Z jw(0,2*pi*s.frequencies[i]);
        demand(std::abs(c.voltage)>0,"Zero terminal potential in charge calibration");
        const Z y=jw*s.charge/c.voltage;
        const Z tx_pressure=t.pressure/s.voltage;
        // Pressure loading is uniform in -z on the two horizontal wet faces.
        // reciprocity gives charge by TX virtual work (bilinear, no conjugate).
        const Z volume=t.displaced_volume/s.voltage;
        const Z qsc=-s.pressure_factor*volume, isc=jw*qsc;
        const Z voc=op.voltage/s.pressure,norton=-isc/y;
        const Z qsurf=sh.flux_charge/s.pressure;
        csv<<s.frequencies[i];
        for(Z z:{y,isc,voc,tx_pressure,t.centre/s.voltage,op.centre/s.pressure,sh.centre/s.pressure,
                 1./y,qsc,norton,qsurf,t.flux_charge/s.voltage,op.flux_charge/s.pressure,jw*volume,c.voltage}) pair(csv,z);
        csv<<'\n';
        const double closure=std::abs(voc-norton),flux_error=std::abs(qsurf-qsc);
        audit<<s.frequencies[i]<<','<<closure<<','<<flux_error<<','<<std::abs(t.voltage-s.voltage)
             <<','<<std::abs(sh.voltage)<<','<<std::abs(c.pressure/c.voltage-tx_pressure)<<'\n';
        ck.voc_difference=std::max(ck.voc_difference,closure);
        ck.max_voc=std::max(ck.max_voc,std::abs(voc));
        ck.flux_difference=std::max(ck.flux_difference,flux_error);
        ck.max_isc=std::max(ck.max_isc,std::abs(qsc));
    }
    csv.close(); audit.close();
    Obj cert{{"max_open_discrepancy_V_per_Pa",J(ck.voc_difference)},
             {"max_open_magnitude_V_per_Pa",J(ck.max_voc)},
             {"rule",J("max complex absolute difference divided by maximum independent open-FEM magnitude across the sweep")},
             {"short_surface_charge_error_over_peak_virtual_work_charge",ck.max_isc>0?J(ck.flux_difference/ck.max_isc):J()}};
    if(ck.max_voc>0) cert["relative_open_discrepancy"]=J(ck.voc_difference/ck.max_voc);
    else cert["relative_open_discrepancy"]=J();
    return cert;
}
using States=std::array<std::vector<std::string>,count>;
void ledger(const fs::path& path,const Settings& s,const States& state) {
    auto out=file(path/"frequency_ledger.csv"); out<<"frequency_hz,tx,charge,rx_open,rx_short\n";
    for(size_t i=0;i<s.frequencies.size();++i) {
        out<<s.frequencies[i];
        for(const auto& mode:state) out<<','<<mode[i];
        out<<'\n';
    }
}
} // namespace

void run_field(const fs::path& mesh,const fs::path& simulation,const fs::path& materials,
               const fs::path& cfs,const fs::path& libs,const fs::path& destination) {
    const fs::path out=fs::absolute(destination);
    if(!out.parent_path().empty()) fs::create_directories(out.parent_path());
    demand(fs::create_directory(out),"Output directory already exists; use a fresh run directory");
    Obj manifest{{"schema",J("multipeec-mems-coupled-field-v1")},{"status",J("initializing")}};
    auto record=[&]{save(out/"execution.json",J(manifest).serialize(true)+"\n");};
    record();
    try {
        fs::create_directory(out/"input");
        fs::copy_file(mesh,out/"input/layout.msh");
        fs::copy_file(simulation,out/"input/simulation.json");
        fs::copy_file(materials,out/"input/materials.json");
        const auto s=settings(out/"input/simulation.json",out/"input/materials.json");
        States state;
        for(auto& mode:state) mode.assign(s.frequencies.size(),"not_started");
        ledger(out,s,state);
        const auto exe=fs::absolute(cfs);
        demand(fs::is_regular_file(exe),"Missing local openCFS executable");
        Hdf api(fs::absolute(libs));
        const double area=prepare_mesh(out/"input/layout.msh",out/"mechanical.msh",
                                      s.top_thickness,s.bottom_thickness,s.groups);
        demand(area>0 && std::isfinite(area),"Invalid revolved electrode area");
        save(out/"materials.xml",s.material_xml);
        manifest["status"]=J("solving");
        manifest["pressure_definition"]=J(s.incidence);
        manifest["front_pressure_per_reference_pressure"]=J(s.pressure_factor);
        manifest["calibration_electrode_area_m2"]=J(area);
        manifest["calibration_total_C"]=J(s.charge);
        manifest["calibration_density_C_per_m2"]=J(s.charge/area);
        manifest["current_convention"]=J("I = Y*V + Isc*p, current into top; Vtop minus bottom, exp(+j omega t)");
        manifest["charge_extraction"]=J("Y=jw*Qcal/Vcal; Qsc=-(front blocked pressure/reference pressure)*TX horizontal displaced volume/Vtx; short/open flux histories are diagnostics");
        manifest["frequency_count"]=J(double(s.frequencies.size()));
        Obj runs;
        std::array<std::vector<Point>,count> fields;
        for(int m=0;m<count;++m) {
            const auto& name=names[m];
            const fs::path dir=out/name;
            const auto h5=dir/"results_hdf5"/(name+".cfs");
            fs::create_directory(dir);
            save(dir/(name+".xml"),driver(s,static_cast<Mode>(m),area));
            std::fill(state[m].begin(),state[m].end(),"submitted");
            ledger(out,s,state);
            try {
                const Obj result=launch(exe,dir,name,s.memory_budget);
                runs[name]=J(result);
                demand(number(result,"exit_code")==0,"openCFS failed for "+name+" (see openCFS.log)");
                NativeResult data(api,h5);
                fields[m]=extract(data,s,state[m]);
            } catch(const std::exception& e) {
                Obj failure=runs.count(name)?runs[name].get<Obj>():Obj{};
                failure["error"]=J(e.what()); runs[name]=J(failure);
                for(auto& entry:state[m]) if(entry=="submitted") entry="no_extracted_step";
                if(fs::is_regular_file(h5)) {
                    try {
                        NativeResult h(api,h5);
                        for(size_t k=0;k<s.frequencies.size();++k)
                            if(state[m][k]=="no_extracted_step" && has_step(h,k,s.frequencies[k]))
                                state[m][k]="native_step_present_unextracted";
                    } catch(const std::exception&) {}
                }
            }
            manifest["native_runs"]=J(runs);
            record(); ledger(out,s,state);
        }
        for(size_t m=0;m<count;++m) demand(fields[m].size()==s.frequencies.size(),
            "Incomplete "+names[m]+" sweep, see execution.json and frequency_ledger.csv");
        Obj check=responses(out,s,fields);
        check["relative_limit"]=J(s.closure_limit);
        const J& relative=check.at("relative_open_discrepancy");
        const bool passed=relative.is<double>()?relative.get<double>()<=s.closure_limit:
                           number(check,"max_open_discrepancy_V_per_Pa")==0;
        check["passed"]=J(passed);
        manifest["open_circuit_consistency"]=J(check);
        demand(passed,"Independent floating-electrode and Norton consistency gate failed");
        manifest["status"]=J("completed"); record();
    } catch(const std::exception& error) {
        manifest["status"]=J("failed"); manifest["error"]=J(error.what()); record(); throw;
    }
}
} // namespace multipeec::mems

