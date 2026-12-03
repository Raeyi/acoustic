#include "multipeec/saw_field.hpp"
#include "multipeec/saw.hpp"
#include "picojson.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <locale>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <dlfcn.h>
#include <fcntl.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace multipeec::saw {
namespace fs=std::filesystem;
namespace {
using J=picojson::value;
using Obj=picojson::object;
using Arr=picojson::array;
using Z=std::complex<double>;
using Four=std::array<Z,4>;
const std::array<std::string,4> buses={"TxP","TxN","RxP","RxN"};
constexpr double pi=3.14159265358979323846;

void demand(bool ok,const std::string& why) {if(!ok) throw std::runtime_error(why);}
std::string fmt(double v) {
    std::ostringstream stream;stream.imbue(std::locale::classic());
    stream<<std::setprecision(17)<<v;return stream.str();
}
std::ofstream file(const fs::path& where) {
    std::ofstream out(where);out.exceptions(std::ios::badbit|std::ios::failbit);
    out.imbue(std::locale::classic());out<<std::setprecision(17);return out;
}
void save(const fs::path& name,const std::string& content) {auto f=file(name);f<<content;f.close();}
Obj object(const fs::path& p) {
    std::ifstream f(p);demand(bool(f),"Cannot read "+p.string());
    const std::string bytes((std::istreambuf_iterator<char>(f)),{}); J value;std::string error;
    auto end=picojson::parse(value,bytes.begin(),bytes.end(),&error);
    demand(error.empty() && std::all_of(end,bytes.end(),[](unsigned char c){return std::isspace(c)!=0;})
           && value.is<Obj>(),"Invalid JSON object in "+p.string());
    return value.get<Obj>();
}
template<class T> const T& member(const Obj& v,const char* key){
    const auto it=v.find(key);
    demand(it!=v.end()&&it->second.is<T>(),std::string("Missing or invalid ")+key);
    return it->second.get<T>();
}
double number(const Obj& obj,const char* key) {
    const double n=member<double>(obj,key);
    demand(std::isfinite(n),std::string("Invalid ")+key); return n;
}
void equals(const Obj& obj,const char* key,const char* val) {
    demand(member<std::string>(obj,key)==val,std::string("Unsupported ")+key);
}
using Matrix=std::vector<std::vector<double>>;
Matrix matrix(const Obj& obj,const char* name,size_t rows,size_t cols) {
    const auto& array=member<Arr>(obj,name); demand(array.size()==rows,std::string(name)+" row count");
    Matrix mat;
    for(const auto& row:array){
        demand(row.is<Arr>()&&row.get<Arr>().size()==cols,std::string(name)+" column count");
        std::vector<double> values;
        for(const auto& a:row.get<Arr>()){
            demand(a.is<double>()&&std::isfinite(a.get<double>()),"Invalid matrix entry");
            values.push_back(a.get<double>());
        }
        mat.push_back(values);
    }
    return mat;
}
void positive_definite(const Matrix& a,const char* name) {
    Matrix l=a;
    for(size_t i=0;i<a.size();++i) for(size_t j=0;j<=i;++j){
        demand(std::abs(a[i][j]-a[j][i])<=1e-12*std::max(std::abs(a[i][j]),std::abs(a[j][i])),
               std::string(name)+" must be symmetric");
        double v=a[i][j];for(size_t k=0;k<j;++k)v-=l[i][k]*l[j][k];
        if(i==j){demand(v>0&&std::isfinite(v),std::string(name)+" is not positive definite");l[i][j]=std::sqrt(v);}
        else l[i][j]=v/l[j][j];
    }
}
struct Setup{
    Matrix c,e,eps;double rho,eta,tan_delta,aperture;std::vector<double> frequencies;
};
Setup settings(const fs::path& simulation,const fs::path& materials){
    const auto sim=object(simulation),mat=object(materials);
    equals(sim,"schema","multipeec-saw-piezo-field-v1"); equals(sim,"units","SI");
    equals(mat,"schema","multipeec-saw-piezo-field-materials-v1"); equals(mat,"units","SI");
    const auto& sf=member<Obj>(sim,"field");const auto& mf=member<Obj>(mat,"field");
    equals(sf,"strain_model","planeStrain");equals(sf,"mechanical_boundary","normal_damping");
    equals(sf,"port_drive","balanced_differential");demand(number(sf,"order")==1,"Field terminal integration requires linear elements");
    Setup in{matrix(mf,"c_E_pa",6,6),matrix(mf,"e_C_m2",3,6),matrix(mf,"epsilon_S_F_m",3,3),
        number(mf,"density_kg_m3"),number(mf,"mechanical_loss_factor"),number(mf,"dielectric_loss_tangent"),
        number(sim,"aperture_m"),{}};
    demand(in.rho>0 && in.aperture>0 && in.eta>=0 && in.tan_delta>=0,"Invalid density, aperture or loss");
    positive_definite(in.c,"Elastic stiffness");positive_definite(in.eps,"Permittivity");
    const auto& sweep=member<Obj>(sim,"sweep");double n=number(sweep,"points"),a=number(sweep,"start_hz"),b=number(sweep,"stop_hz");
    demand(n>=1 && n==std::floor(n) && n<=std::numeric_limits<int>::max() && a>0 && ((n==1&&a==b)||(n>1&&b>a)),"Invalid field frequency grid");
    for(int i=0;i<static_cast<int>(n);++i)in.frequencies.push_back(n==1?a:a+(b-a)*(i/(n-1)));
    return in;
}
std::string tensor(const Matrix& a,double loss){
    std::string real,imag;
    for(const auto& row:a) for(double v:row){real+=fmt(v)+" ";imag+=fmt(v*loss)+" ";}
    return "<tensor dim1=\""+std::to_string(a.size())+"\" dim2=\""+std::to_string(a.front().size())+"\"><real>"+
        real+"</real>"+(loss!=0?"<imag>"+imag+"</imag>":"")+"</tensor>";
}
std::string material_xml(const Setup& m){
    return "<cfsMaterialDataBase xmlns=\"http://www.cfs++.org/material\"><material name=\"Piezo\"><mechanical><density><linear><real>"+
        fmt(m.rho)+"</real></linear></density><elasticity><linear>"+tensor(m.c,m.eta)+
        "</linear></elasticity></mechanical><electric><permittivity><linear>"+tensor(m.eps,-m.tan_delta)+
        "</linear></permittivity></electric><piezo><piezoCoupling><linear>"+tensor(m.e,0)+
        "</linear></piezoCoupling></piezo></material></cfsMaterialDataBase>";
}
std::string driver(const Setup& m,int driven){
    std::string freq,boundary,volts,damping,charge;
    for(double f:m.frequencies)freq+="<freq value=\""+fmt(f)+"\"/>";
    for(size_t i=0;i<buses.size();++i){
        const auto& bus=buses[i];const double potential=(int(i/2)==driven?(i%2==0?0.5:-0.5):0);
        boundary+="<surfRegion name=\""+bus+"\"/>";
        volts+="<potential name=\""+bus+"\" value=\""+fmt(potential)+"\"/>";
        charge+="<surfRegion name=\""+bus+"\" neighborRegion=\"Substrate\"/>";
    }
    for(const std::string side:{"Left","Right","Bottom"}){
        const int axis=(side=="Bottom"?1:0);boundary+="<surfRegion name=\""+side+"\"/>";
        damping+="<normalDamping name=\""+side+"\" volumeRegion=\"Substrate\" value=\""+
            fmt(std::sqrt(m.rho*m.c[axis][axis]))+"\"/>";
    }
    const std::string region="<regionList><region name=\"Substrate\" complexMaterial=\"yes\"/></regionList>";
    return "<cfsSimulation xmlns=\"http://www.cfs++.org/simulation\"><fileFormats><input><gmsh fileName=\"layout.msh\"/></input>"
        "<output><hdf5/></output><materialData file=\"materials.xml\"/></fileFormats><domain geometryType=\"plane\" depth2dPlane=\"1\">"
        "<regionList><region name=\"Substrate\" material=\"Piezo\"><matRotation alpha=\"0\" beta=\"0\" gamma=\"0\"/></region></regionList><surfRegionList>"+boundary+"<surfRegion name=\"FreeTop\"/>"
        "</surfRegionList></domain><fePolynomialList><Lagrange><isoOrder>1</isoOrder></Lagrange></fePolynomialList><sequenceStep>"
        "<analysis><harmonic><frequencyList>"+freq+"</frequencyList></harmonic></analysis><pdeList><mechanic subType=\"planeStrain\">"+
        region+"<bcsAndLoads>"+damping+"</bcsAndLoads><storeResults><nodeResult type=\"mechDisplacement\" complexFormat=\"realImag\">"
        "<allRegions/></nodeResult></storeResults></mechanic><electrostatic>"+region+"<bcsAndLoads>"+volts+"</bcsAndLoads><storeResults>"
        "<nodeResult type=\"elecPotential\" complexFormat=\"realImag\"><allRegions/></nodeResult></storeResults></electrostatic></pdeList>"
        "<couplingList><direct><piezoDirect><regionList><region name=\"Substrate\"/></regionList><storeResults>"
        "<elemResult type=\"elecFluxDensity\" complexFormat=\"realImag\"><regionList><region name=\"Substrate\"/></regionList></elemResult>"
        "<elemResult type=\"mechStress\" complexFormat=\"realImag\"><regionList><region name=\"Substrate\"/></regionList></elemResult>"
        "<surfRegionResult type=\"elecCharge\" complexFormat=\"realImag\"><surfRegionList>"+charge+"</surfRegionList></surfRegionResult>"
        "</storeResults></piezoDirect></direct></couplingList></sequenceStep></cfsSimulation>";
}

Obj launch(const fs::path& exe,const fs::path& dir,const std::string& id) {
    const auto start=std::chrono::steady_clock::now();
    int code=1;double cpu=0;std::uint64_t rss=0,commit=0;
    constexpr std::uint64_t budget=32ull<<30;
#ifdef _WIN32
    struct Handle {HANDLE x=nullptr;~Handle(){if(x && x!=INVALID_HANDLE_VALUE)CloseHandle(x);}};
    SECURITY_ATTRIBUTES inherited{sizeof(SECURITY_ATTRIBUTES),nullptr,TRUE};
    Handle log{CreateFileW((dir/"openCFS.log").c_str(),GENERIC_WRITE,FILE_SHARE_READ,&inherited,CREATE_NEW,FILE_ATTRIBUTE_NORMAL,nullptr)};
    demand(log.x!=INVALID_HANDLE_VALUE,"Cannot create openCFS log");
    Handle job{CreateJobObjectW(nullptr,nullptr)};demand(job.x!=nullptr,"Cannot create solver Job Object");
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits{};
    limits.BasicLimitInformation.LimitFlags=JOB_OBJECT_LIMIT_JOB_MEMORY|JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
    limits.JobMemoryLimit=static_cast<SIZE_T>(budget);
    demand(SetInformationJobObject(job.x,JobObjectExtendedLimitInformation,&limits,sizeof(limits))!=0,"Cannot set solver job budget");
    STARTUPINFOW si{};si.cb=sizeof(si);si.dwFlags=STARTF_USESTDHANDLES;
    si.hStdOutput=si.hStdError=log.x;si.hStdInput=nullptr;PROCESS_INFORMATION proc{};
    const std::wstring base(id.begin(),id.end());
    std::wstring command=L"\""+exe.wstring()+L"\" -t 1 -p "+base+L".xml "+base;
    demand(CreateProcessW(exe.c_str(),command.data(),nullptr,nullptr,TRUE,CREATE_NO_WINDOW|CREATE_SUSPENDED,
                          nullptr,dir.c_str(),&si,&proc)!=0,"Cannot start openCFS (Win32 "+std::to_string(GetLastError())+")");
    Handle process{proc.hProcess},thread{proc.hThread};
    if(!AssignProcessToJobObject(job.x,process.x) || ResumeThread(thread.x)==DWORD(-1)){
        TerminateProcess(process.x,1);throw std::runtime_error("Cannot initialize bounded solver process");
    }
    demand(WaitForSingleObject(process.x,INFINITE)==WAIT_OBJECT_0,"openCFS wait failed");
    DWORD exit_code=1; demand(GetExitCodeProcess(process.x,&exit_code)!=0,"Cannot read solver exit status");
    code=static_cast<int>(exit_code);
    FILETIME created,ended,kernel,user;
    if(GetProcessTimes(process.x,&created,&ended,&kernel,&user)){
        auto ticks=[](FILETIME t){return (static_cast<std::uint64_t>(t.dwHighDateTime)<<32)+t.dwLowDateTime;};
        cpu=double(ticks(kernel)+ticks(user))*1e-7;
    }
    PROCESS_MEMORY_COUNTERS counters{};counters.cb=sizeof(counters);
    if(GetProcessMemoryInfo(process.x,&counters,sizeof(counters))){rss=counters.PeakWorkingSetSize;commit=counters.PeakPagefileUsage;}
#else
    pid_t child=fork();demand(child>=0,"Cannot fork openCFS");
    if(child==0){
        if(chdir(dir.c_str()))_exit(125);
        const int log=open("openCFS.log",O_CREAT|O_EXCL|O_WRONLY,0666);if(log<0)_exit(125);
        if(dup2(log,STDOUT_FILENO)<0||dup2(log,STDERR_FILENO)<0)_exit(125);
        close(log);rlimit limit{budget,budget};if(setrlimit(RLIMIT_AS,&limit))_exit(125);
        const auto xml=id+".xml";
        execl(exe.c_str(),exe.c_str(),"-t","1","-p",xml.c_str(),id.c_str(),static_cast<char*>(nullptr));_exit(127);
    }
    int status=0;rusage usage{};demand(wait4(child,&status,0,&usage)==child,"openCFS wait failed");
    code=WIFEXITED(status)?WEXITSTATUS(status):128+WTERMSIG(status);
    cpu=usage.ru_utime.tv_sec+usage.ru_utime.tv_usec*1e-6+usage.ru_stime.tv_sec+usage.ru_stime.tv_usec*1e-6;
#ifdef __APPLE__
    rss=usage.ru_maxrss;
#else
    rss=static_cast<std::uint64_t>(usage.ru_maxrss)*1024;
#endif
#endif
    const double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return Obj{{"executable",J(exe.u8string())},{"arguments",J(Arr{J("-t"),J("1"),J("-p"),J(id+".xml"),J(id)})},
               {"exit_code",J(double(code))},{"wall_seconds",J(wall)},{"cpu_seconds",J(cpu)},
               {"peak_rss_bytes",J(double(rss))},{"peak_commit_bytes",commit?J(double(commit)):J()},
               {"requested_threads",J(1.)},{"budget_bytes",J(double(budget))},{"measurement_scope",J("direct native openCFS process; excludes C++ export, mesh and postprocessing")}};
}

// Native HDF5 C / HDF5 High-Level ABI. Each read checks rank and shape before
// allowing H5LT to write into caller-owned storage.
class SharedLib {
#ifdef _WIN32
    HMODULE lib;
#else
    void* lib;
#endif
public:
    SharedLib(const fs::path& dir,const std::string& name){
#ifdef _WIN32
        auto p=dir/(name+".dll");
        lib=LoadLibraryExW(p.c_str(),nullptr,LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR|LOAD_LIBRARY_SEARCH_DEFAULT_DIRS);
#else
        auto p=dir/("lib"+name+".so");
        lib=dlopen(p.c_str(),RTLD_NOW|RTLD_GLOBAL);
#endif
        demand(lib!=nullptr,"Unable to load native HDF5 library "+p.string());
    }
    SharedLib(const SharedLib&)=delete;
    ~SharedLib(){
#ifdef _WIN32
        FreeLibrary(lib);
#else
        dlclose(lib);
#endif
    }
    template<class T> T symbol(const char* name) const{
#ifdef _WIN32
        auto p=GetProcAddress(lib,name);
#else
        auto p=dlsym(lib,name);
#endif
        demand(p!=nullptr,std::string("Missing HDF5 function ")+name);return reinterpret_cast<T>(p);
    }
};
using Hid=std::int64_t;
struct Hdf {
    SharedLib core,hl;
    Hid (*open)(const char*,unsigned,Hid);
    int (*close)(Hid);
    int (*rank)(Hid,const char*,int*);
    int (*info)(Hid,const char*,std::uint64_t*,int*,size_t*);
    int (*read)(Hid,const char*,double*);
    int (*exists)(Hid,const char*,Hid);
    int (*attribute)(Hid,const char*,const char*,double*);
    Hdf(const fs::path& dir):core(dir,"hdf5"),hl(dir,"hdf5_hl"),
        open(core.symbol<decltype(open)>("H5Fopen")),close(core.symbol<decltype(close)>("H5Fclose")),
        rank(hl.symbol<decltype(rank)>("H5LTget_dataset_ndims")),info(hl.symbol<decltype(info)>("H5LTget_dataset_info")),
        read(hl.symbol<decltype(read)>("H5LTread_dataset_double")),
        exists(core.symbol<decltype(exists)>("H5Lexists")),
        attribute(hl.symbol<decltype(attribute)>("H5LTget_attribute_double")){}
};
struct Dataset {std::vector<double> values;size_t rows,cols;};
struct NativeResult {
    Hdf& api;Hid h;
    NativeResult(Hdf& a,const fs::path& p):api(a),h(a.open(p.u8string().c_str(),0,0)){demand(h>=0,"Cannot open native HDF5 results");}
    ~NativeResult(){api.close(h);}
    Dataset get(const std::string& name,size_t expect_cols=0,size_t expect_rows=0){
        int r; demand(api.rank(h,name.c_str(),&r)>=0 && (r==1||r==2),"Invalid native dataset rank: "+name);
        std::uint64_t dims[2]={0,1};int type=0;size_t size=0;
        demand(api.info(h,name.c_str(),dims,&type,&size)>=0 && dims[0] && dims[1],"Invalid dataset: "+name);
        demand((!expect_rows || dims[0]==expect_rows)&&(!expect_cols || dims[1]==expect_cols),"Native dataset shape mismatch: "+name);
        demand(dims[0]<=(32ull<<30)/sizeof(double)/dims[1],"Native dataset exceeds resource budget");
        Dataset d{{},size_t(dims[0]),size_t(dims[1])};d.values.resize(size_t(dims[0]*dims[1]));
        demand(api.read(h,name.c_str(),d.values.data())>=0,"HDF5 read failed: "+name);
        for(double v:d.values)demand(std::isfinite(v),"Non-finite native field: "+name);
        return d;
    }
    std::vector<Z> complex(const std::string& group,size_t cols,size_t rows){
        auto a=get(group+"/Real",cols,rows),b=get(group+"/Imag",cols,rows);
        std::vector<Z> values;values.reserve(a.values.size());
        for(size_t i=0;i<a.values.size();++i)values.emplace_back(a.values[i],b.values[i]);
        return values;
    }
    bool saved_step(size_t index,double expected){
        const auto base="Results/Mesh/MultiStep_1/Step_"+std::to_string(index+1);
        if(api.exists(h,base.c_str(),0)<=0)return false;
        double actual=0;
        return api.attribute(h,base.c_str(),"StepValue",&actual)>=0 && std::abs(actual-expected)<=1e-12*expected &&
            api.exists(h,(base+"/elecFluxDensity/Substrate/Elements/Real").c_str(),0)>0;
    }
};
size_t index1(double id,size_t n) {
    demand(id>=1 && id<=double(n) && id==std::floor(id),"Invalid one-based mesh id in HDF5");
    return size_t(id)-1;
}
struct Weight{size_t element;int bus;double wx,wy;};
struct Triangle{
    std::array<size_t,3> local_node;
    std::array<double,3> gx,gy;
};
struct FluxWeights{
    std::vector<Weight> local;std::array<std::vector<size_t>,4> boundary_nodes;
    std::vector<Triangle> triangles;
    size_t elements=0,nodes=0;
    explicit FluxWeights(NativeResult& h){
        auto xy=h.get("Mesh/Nodes/Coordinates",3),conn=h.get("Mesh/Elements/Connectivity",3);
        auto elem=h.get("Mesh/Regions/Substrate/Elements",1),node=h.get("Mesh/Regions/Substrate/Nodes",1);
        nodes=node.rows;elements=elem.rows;std::vector<int> owner(xy.rows,-1);
        std::vector<size_t> node_index(xy.rows,nodes);
        for(size_t i=0;i<nodes;++i)node_index.at(index1(node.values[i],xy.rows))=i;
        for(int b=0;b<4;++b){
            for(double val:h.get("Mesh/Regions/"+buses[b]+"/Nodes",1).values){
                const size_t id=index1(val,xy.rows);demand(owner[id]==-1 && node_index[id]<nodes,"Ambiguous electrode node");
                owner[id]=b;boundary_nodes[b].push_back(node_index[id]);
            }
        }
        // P1 test function equals one on one electrical bus, zero on other
        // Dirichlet nodes and all internal nodes. -int grad(w).D is its reaction.
        for(size_t e=0;e<elements;++e){
            size_t offset=3*index1(elem.values[e],conn.rows);
            size_t iv[3];double x[3],y[3];
            for(int k=0;k<3;++k){
                iv[k]=index1(conn.values[offset+k],xy.rows);x[k]=xy.values[3*iv[k]];y[k]=xy.values[3*iv[k]+1];
            }
            const double det=(x[1]-x[0])*(y[2]-y[0])-(x[2]-x[0])*(y[1]-y[0]);
            demand(det!=0,"Singular native element");
            Triangle triangle;
            for(int k=0;k<3;++k){
                triangle.local_node[k]=node_index[iv[k]];
                demand(triangle.local_node[k]<nodes,"Element vertex is not in its material region");
                triangle.gx[k]=(y[(k+1)%3]-y[(k+2)%3])/det;
                triangle.gy[k]=(x[(k+2)%3]-x[(k+1)%3])/det;
            }
            triangles.push_back(triangle);
            for(int k=0;k<3;++k)if(owner[iv[k]]>=0){
                const double sign=det>0?-.5:.5;
                local.push_back({e,owner[iv[k]],sign*(y[(k+1)%3]-y[(k+2)%3]),sign*(x[(k+2)%3]-x[(k+1)%3])});
            }
        }
    }
};
struct Point{
    Four weak{},surface{};double voltage_residual=0,flux_error=0,stress_error=0;
};
// openCFS has a default rotation for 2D materials when matRotation is omitted.
// Verify global-frame tensors from independent P1 gradients at every frequency.
void check_constitutive(const Setup& m,const FluxWeights& w,const std::vector<Z>& potential,
         const std::vector<Z>& displ,const std::vector<Z>& flux,const std::vector<Z>& stress,Point& p){
    constexpr int ab[3]={0,1,5};double d2=0,dr2=0,t2=0,tr2=0;
    for(size_t i=0;i<w.triangles.size();++i){
        const auto& t=w.triangles[i];std::array<Z,2> E{};std::array<Z,3> S{};
        for(int k=0;k<3;++k){
            auto j=t.local_node[k];E[0]-=t.gx[k]*potential[j];E[1]-=t.gy[k]*potential[j];
            S[0]+=t.gx[k]*displ[2*j];S[1]+=t.gy[k]*displ[2*j+1];
            S[2]+=t.gy[k]*displ[2*j]+t.gx[k]*displ[2*j+1];
        }
        for(int a=0;a<2;++a){
            Z d{};for(int b=0;b<2;++b)d+=m.eps[a][b]*Z(1,-m.tan_delta)*E[b];
            for(int b=0;b<3;++b)d+=m.e[a][ab[b]]*S[b];
            d2+=std::norm(d);dr2+=std::norm(d-flux[2*i+a]);
        }
        for(int a=0;a<3;++a){
            Z T{};for(int b=0;b<3;++b)T+=m.c[ab[a]][ab[b]]*Z(1,m.eta)*S[b];
            for(int b=0;b<2;++b)T-=m.e[b][ab[a]]*E[b];
            t2+=std::norm(T);tr2+=std::norm(T-stress[3*i+a]);
        }
    }
    p.flux_error=std::sqrt(dr2/std::max(d2,std::numeric_limits<double>::min()));
    p.stress_error=std::sqrt(tr2/std::max(t2,std::numeric_limits<double>::min()));
    demand(p.flux_error<1e-9 && p.stress_error<1e-9,
        "Native D or stress is inconsistent with the declared global tensors: "+fmt(p.flux_error)+", "+fmt(p.stress_error));
}
std::vector<Point> extract(Hdf& api,const fs::path& path,const Setup& m,int port,std::vector<std::string>& status){
    NativeResult h(api,path);FluxWeights weights(h);const size_t count=m.frequencies.size();
    auto frequency=h.get("Results/History/MultiStep_1/ResultDescription/elecCharge/StepValues",1,count);
    std::array<std::vector<Z>,4> surface;
    for(int b=0;b<4;++b)surface[b]=h.complex("Results/History/MultiStep_1/elecCharge/ElementGroup/"+buses[b],1,count);
    std::vector<Point> result;
    for(size_t i=0;i<count;++i){
        status[i]="native_step_present_extraction_failed";
        demand(h.saved_step(i,m.frequencies[i]) &&
            std::abs(frequency.values[i]-m.frequencies[i])<=1e-12*m.frequencies[i],"openCFS frequency mismatch");
        const auto step="Results/Mesh/MultiStep_1/Step_"+std::to_string(i+1)+"/";
        auto flux=h.complex(step+"elecFluxDensity/Substrate/Elements",2,weights.elements);
        auto potential=h.complex(step+"elecPotential/Substrate/Nodes",1,weights.nodes);
        Point p;
        check_constitutive(m,weights,potential,h.complex(step+"mechDisplacement/Substrate/Nodes",2,weights.nodes),
                          flux,h.complex(step+"mechStress/Substrate/Elements",3,weights.elements),p);
        for(const Weight& w:weights.local)p.weak[w.bus]+=w.wx*flux[2*w.element]+w.wy*flux[2*w.element+1];
        for(int b=0;b<4;++b){
            p.surface[b]=surface[b][i];const double expected=(b/2==port?(b%2==0?.5:-.5):0.);
            for(size_t j:weights.boundary_nodes[b])p.voltage_residual=std::max(p.voltage_residual,std::abs(potential[j]-expected));
        }
        demand(p.voltage_residual<1e-9,"Native electrode voltage differs from prescribed balanced drive");
        result.push_back(p);status[i]="solved_extracted";
    }
    return result;
}
using StateTable=std::array<std::vector<std::string>,2>;
void ledger(const fs::path& out,const Setup& s,const StateTable& states){
    auto f=file(out/"frequency_ledger.csv");f<<"frequency_hz,drive,status\n";
    for(size_t i=0;i<states.size();++i)for(size_t k=0;k<s.frequencies.size();++k)
        f<<s.frequencies[k]<<','<<i+1<<','<<states[i][k]<<'\n';
}
void responses(const fs::path& out,const Setup& s,const std::array<std::vector<Point>,2>& col){
    auto y=file(out/"field_y.csv"),b=file(out/"electrode_charges.csv");
    y<<"frequency_hz";
    for(const auto& name:{"y11","y12","y21","y22"})y<<','<<name<<"_S_real,"<<name<<"_S_imag";
    y<<'\n'; b<<"frequency_hz,drive,bus,weak_C_per_m_real,weak_C_per_m_imag,surface_C_per_m_real,surface_C_per_m_imag,voltage_residual_V,D_global_relative_l2,stress_global_relative_l2\n";
    for(size_t i=0;i<s.frequencies.size();++i){
        const double hz=s.frequencies[i]; y<<hz;
        for(size_t row=0;row<2;++row)for(size_t drive=0;drive<2;++drive){
            const auto& q=col[drive].at(i).weak;const Z Y=Z(0,2*pi*hz*s.aperture)*(q[2*row]-q[2*row+1])*0.5;
            y<<','<<Y.real()<<','<<Y.imag();
        }
        y<<'\n';
        for(size_t d=0;d<2;++d){
            const auto& point=col[d].at(i);
            for(int j=0;j<4;++j)b<<hz<<','<<d+1<<','<<buses[j]<<','<<point.weak[j].real()<<','<<point.weak[j].imag()<<','
                               <<point.surface[j].real()<<','<<point.surface[j].imag()<<','<<point.voltage_residual<<','<<point.flux_error<<','<<point.stress_error<<'\n';
        }
    }
    y.close();b.close();
}
} // namespace

void run_field(const fs::path& mesh,const fs::path& simulation,const fs::path& materials,const fs::path& cfs,
               const fs::path& hdf5_directory,const fs::path& output){
    const fs::path out=fs::absolute(output),exe=fs::absolute(cfs);
    demand(fs::create_directories(out),"Field output must be a fresh directory");
    Obj record{{"status",J("preparing")},{"schema",J("saw-openCFS-field-run-v1")}};
    auto manifest=[&](){save(out/"execution.json",J(record).serialize(true)+"\n");};
    manifest();
    try{
        fs::create_directory(out/"input");
        fs::copy_file(simulation,out/"input/simulation.json");fs::copy_file(materials,out/"input/materials.json");
        fs::copy_file(mesh,out/"input/layout.msh");
        auto cfg=settings(out/"input/simulation.json",out/"input/materials.json");
        auto layout=read_mesh(out/"input/layout.msh");
        record["finger_count"]=J(double(layout.fingers.size()));record["aperture_m"]=J(cfg.aperture);
        record["terminal_rule"]=J("Balanced differential, common modes clamped to zero. I = j*omega*aperture*(Qplus-Qminus)/2; weak Q is -integral grad(test)*D per metre. Native surface flux archived independently.");
        record["hdf5_native_library_directory"]=J(fs::absolute(hdf5_directory).u8string());
        StateTable states;for(auto& column:states)column.resize(cfg.frequencies.size(),"planned");
        ledger(out,cfg,states);
        Hdf hdf(fs::absolute(hdf5_directory));demand(fs::is_regular_file(exe),"Missing local openCFS executable");
        std::array<std::vector<Point>,2> columns;Obj columns_report;
        for(int d=0;d<2;++d){
            const auto name="port"+std::to_string(d+1);const auto dir=out/name;
            const auto native_file=dir/"results_hdf5"/(name+".cfs");
            auto& column=states[d];bool launched=false;
            try {
                fs::create_directory(dir);
                fs::copy_file(out/"input/layout.msh",dir/"layout.msh");
                save(dir/"materials.xml",material_xml(cfg));save(dir/(name+".xml"),driver(cfg,d));
                std::fill(column.begin(),column.end(),"native_running");ledger(out,cfg,states);
                record["status"]=J("native_running");manifest();launched=true;
                auto metric=launch(exe,dir,name);
                save(dir/"resources.json",J(metric).serialize(true)+"\n");
                demand(metric.at("exit_code").get<double>()==0,"Native solver failed: "+name+"/openCFS.log");
                std::fill(column.begin(),column.end(),"awaiting_extraction");ledger(out,cfg,states);
                columns[d]=extract(hdf,native_file,cfg,d,column);columns_report[name]=J("solved_extracted");
            }catch(const std::exception& e){
                columns_report[name]=J(e.what());
                try{
                    if(!fs::exists(native_file))throw std::runtime_error("No native file");
                    NativeResult h(hdf,native_file);
                    for(size_t i=0;i<column.size();++i)if(column[i]!="solved_extracted"){
                        if(!h.saved_step(i,cfg.frequencies[i]))column[i]="native_step_missing_or_incomplete";
                        else if(column[i]!="native_step_present_extraction_failed")column[i]="native_step_present_unextracted";
                    }
                }catch(const std::exception&){
                    for(auto& point:column)if(point!="solved_extracted")
                        point=launched?"no_readable_native_step":"not_started";
                }
            }
            record["columns"]=J(columns_report);manifest();ledger(out,cfg,states);
        }
        demand(columns[0].size()==cfg.frequencies.size() && columns[1].size()==cfg.frequencies.size(),
               "Field sweep incomplete; see execution.json and frequency_ledger.csv");
        responses(out,cfg,columns);record["status"]=J("completed");manifest();
    }catch(const std::exception& e){record["status"]=J("failed");record["error"]=J(e.what());manifest();throw;}
}
void export_surface_profile(const fs::path& field_directory, const fs::path& hdf5_directory,
                            double x_start_m, double x_end_m, size_t sample_count, const fs::path& output) {
    demand(std::isfinite(x_start_m) && std::isfinite(x_end_m) && x_start_m<x_end_m && sample_count>=2,
           "Invalid surface sampling interval");
    demand(!fs::exists(output),"Surface profile output already exists");
    const auto setup=settings(field_directory/"input/simulation.json",field_directory/"input/materials.json");
    Hdf api(fs::absolute(hdf5_directory));
    auto out=file(output);
    out<<"frequency_Hz,drive,x_m,ux_re_m,ux_im_m,uy_re_m,uy_im_m\n";
    for(int drive=1;drive<=2;++drive){
        const auto port="port"+std::to_string(drive);
        NativeResult h(api,field_directory/port/"results_hdf5"/(port+".cfs"));
        const auto xy=h.get("Mesh/Nodes/Coordinates",3), node=h.get("Mesh/Regions/Substrate/Nodes",1);
        const auto conn=h.get("Mesh/Elements/Connectivity",3), edges=h.get("Mesh/Regions/FreeTop/Elements",1);
        std::vector<size_t> local(xy.rows,node.rows);
        for(size_t i=0;i<node.rows;++i)local[index1(node.values[i],xy.rows)]=i;
        struct Edge {double xl,xr;size_t left,right;};
        std::vector<Edge> top;
        double ymax=-std::numeric_limits<double>::infinity();
        for(size_t i=0;i<xy.rows;++i)ymax=std::max(ymax,xy.values[3*i+1]);
        for(double n:edges.values){
            const size_t offset=3*index1(n,conn.rows);
            size_t a=index1(conn.values[offset],xy.rows),b=index1(conn.values[offset+1],xy.rows);
            if(xy.values[3*a]>xy.values[3*b])std::swap(a,b);
            demand(local[a]<node.rows && local[b]<node.rows && xy.values[3*a]<xy.values[3*b] &&
                   xy.values[3*a+1]==ymax && xy.values[3*b+1]==ymax,"Invalid horizontal FreeTop edge");
            top.push_back({xy.values[3*a],xy.values[3*b],local[a],local[b]});
        }
        std::sort(top.begin(),top.end(),[](const Edge& a,const Edge& b){return a.xl<b.xl;});
        const double tol=64*std::numeric_limits<double>::epsilon()*std::max({std::abs(x_start_m),std::abs(x_end_m),x_end_m-x_start_m});
        struct Probe {double x,weight;size_t left,right;};
        std::vector<Probe> probes;
        for(size_t j=0;j<sample_count;++j){
            const double x=x_start_m+(x_end_m-x_start_m)*static_cast<double>(j)/static_cast<double>(sample_count-1);
            auto it=std::lower_bound(top.begin(),top.end(),x-tol,[](const Edge& e,double target){return e.xr<target;});
            demand(it!=top.end() && x>=it->xl-tol && x<=it->xr+tol,"Probe outside an actual FreeTop edge");
            probes.push_back({x,std::clamp((x-it->xl)/(it->xr-it->xl),0.,1.),it->left,it->right});
        }
        for(size_t k=0;k<setup.frequencies.size();++k){
            const double f=setup.frequencies[k];demand(h.saved_step(k,f),"Missing displacement frequency");
            const auto disp=h.complex("Results/Mesh/MultiStep_1/Step_"+std::to_string(k+1)+"/mechDisplacement/Substrate/Nodes",2,node.rows);
            for(const auto& p:probes){
                const Z ux=(1-p.weight)*disp[2*p.left]+p.weight*disp[2*p.right];
                const Z uy=(1-p.weight)*disp[2*p.left+1]+p.weight*disp[2*p.right+1];
                out<<f<<','<<drive<<','<<p.x<<','<<ux.real()<<','<<ux.imag()<<','<<uy.real()<<','<<uy.imag()<<'\n';
            }
        }
    }
    out.close();
}
namespace {
// Exact area fraction to the left of a vertical cut. Between successive vertex
// abscissae the captured (or missing) area is a similar triangle.
double left_fraction(std::array<double,3> x,double cut){
    std::sort(x.begin(),x.end());
    if(cut<=x[0])return 0;
    if(cut>=x[2])return 1;
    if(cut<=x[1])return (cut-x[0])*(cut-x[0])/((x[1]-x[0])*(x[2]-x[0]));
    return 1-(x[2]-cut)*(x[2]-cut)/((x[2]-x[0])*(x[2]-x[1]));
}
struct EdgePart {size_t left,right,region,axis;double t0,t1,length,z;};
}
void export_power_partition(const fs::path& field_dir,const fs::path& hdf5_directory,
                            double left,double right,const fs::path& output){
    demand(std::isfinite(left)&&std::isfinite(right)&&left<right&&!fs::exists(output),"Invalid power region/output");
    const auto m=settings(field_dir/"input/simulation.json",field_dir/"input/materials.json");
    auto out=file(output);out<<"frequency_hz,drive,P_drive_W,P_left_elastic_W,P_left_dielectric_W,P_left_boundary_W,P_gap_elastic_W,P_gap_dielectric_W,P_gap_boundary_W,P_right_elastic_W,P_right_dielectric_W,P_right_boundary_W,closure_relative,Pin_net_W,Pout_net_W,alpha_net_Np_per_m\n";
    Hdf api(fs::absolute(hdf5_directory));
    for(size_t d=0;d<2;++d){
        std::string name="port"+std::to_string(d+1);NativeResult h(api,field_dir/name/"results_hdf5"/(name+".cfs"));
        const FluxWeights w(h);const auto xy=h.get("Mesh/Nodes/Coordinates",3),conn=h.get("Mesh/Elements/Connectivity",3);
        const auto nodes=h.get("Mesh/Regions/Substrate/Nodes",1),elems=h.get("Mesh/Regions/Substrate/Elements",1);
        std::vector<size_t> local(xy.rows,nodes.rows);
        for(size_t i=0;i<nodes.rows;++i)local[index1(nodes.values[i],xy.rows)]=i;
        std::vector<std::array<double,3>> areas;
        for(double id:elems.values){
            size_t k=3*index1(id,conn.rows);std::array<double,3>x{},y{};
            for(size_t j=0;j<3;++j){size_t a=index1(conn.values[k+j],xy.rows);x[j]=xy.values[3*a];y[j]=xy.values[3*a+1];}
            double A=std::abs((x[1]-x[0])*(y[2]-y[0])-(x[2]-x[0])*(y[1]-y[0]))/2;
            double l=left_fraction(x,left),r=left_fraction(x,right);areas.push_back({A*l,A*(r-l),A*(1-r)});
        }
        std::vector<EdgePart> boundary;
        for(const std::string side:{"Left","Bottom","Right"}){
            size_t axis=side=="Bottom"?1:0;const double z=std::sqrt(m.rho*m.c[axis][axis]);
            for(double id:h.get("Mesh/Regions/"+side+"/Elements",1).values){
                const size_t offset=3*index1(id,conn.rows);size_t a=index1(conn.values[offset],xy.rows),b=index1(conn.values[offset+1],xy.rows);
                if(xy.values[3*a]>xy.values[3*b])std::swap(a,b);
                double x0=xy.values[3*a],dx=xy.values[3*b]-x0,dy=xy.values[3*b+1]-xy.values[3*a+1];
                demand(local[a]<nodes.rows && local[b]<nodes.rows,"Unexpected boundary connectivity");
                if(dx==0){demand(x0<left||x0>right,"Outer vertical boundary inside cut");boundary.push_back({local[a],local[b],x0<left?size_t(0):size_t(2),axis,0,1,std::abs(dy),z});}
                else{
                    demand(axis==1 && dy==0,"Non-horizontal bottom boundary");
                    const std::array<double,4> t{0,std::clamp((left-x0)/dx,0.,1.),std::clamp((right-x0)/dx,0.,1.),1};
                    for(size_t r=0;r<3;++r)if(t[r+1]>t[r])boundary.push_back({local[a],local[b],r,axis,t[r],t[r+1],dx*(t[r+1]-t[r]),z});
                }
            }
        }
        for(size_t k=0;k<m.frequencies.size();++k){
            const double f=m.frequencies[k],om=2*pi*f;demand(h.saved_step(k,f),"Missing native frequency");
            const std::string step="Results/Mesh/MultiStep_1/Step_"+std::to_string(k+1)+"/";
            const auto u=h.complex(step+"mechDisplacement/Substrate/Nodes",2,w.nodes),phi=h.complex(step+"elecPotential/Substrate/Nodes",1,w.nodes),flux=h.complex(step+"elecFluxDensity/Substrate/Elements",2,w.elements);
            std::array<std::array<double,3>,3> powers{};
            for(size_t i=0;i<w.elements;++i){
                const auto& t=w.triangles[i];std::array<Z,2> E{};std::array<Z,3> S{};
                for(size_t j=0;j<3;++j){size_t a=t.local_node[j];E[0]-=t.gx[j]*phi[a];E[1]-=t.gy[j]*phi[a];S[0]+=t.gx[j]*u[2*a];S[1]+=t.gy[j]*u[2*a+1];S[2]+=t.gy[j]*u[2*a]+t.gx[j]*u[2*a+1];}
                constexpr int ab[3]={0,1,5};double elastic=0,diel=0;
                for(int a=0;a<3;++a)for(int b=0;b<3;++b)elastic+=m.c[ab[a]][ab[b]]*std::real(std::conj(S[a])*S[b]);
                for(int a=0;a<2;++a)for(int b=0;b<2;++b)diel+=m.eps[a][b]*std::real(std::conj(E[a])*E[b]);
                for(size_t r=0;r<3;++r){powers[r][0]+=om*m.aperture*areas[i][r]*m.eta*elastic;powers[r][1]+=om*m.aperture*areas[i][r]*m.tan_delta*diel;}
            }
            for(const auto& b:boundary){
                const Z base=u[2*b.left+b.axis],slope=u[2*b.right+b.axis]-base;
                const Z a=base+b.t0*slope,c=base+b.t1*slope;
                powers[b.region][2]+=m.aperture*om*om*b.z*b.length*(std::norm(a)+std::norm(c)+std::real(std::conj(a)*c))/3;
            }
            Four q{};for(const auto& e:w.local)q[e.bus]+=e.wx*flux[2*e.element]+e.wy*flux[2*e.element+1];
            const double drive=std::real(Z(0,om*m.aperture)*(q[2*d]-q[2*d+1])*0.5);
            const auto total=[&](size_t r){return powers[r][0]+powers[r][1]+powers[r][2];};
            const double closure=std::abs(total(0)+total(1)+total(2)-drive)/drive;
            const double pout=total(d==0?2:0),pin=pout+total(1);
            demand(drive>0&&closure<1e-8&&pout>0&&pin>=pout,"Partition power balance failed");
            out<<f<<','<<(d+1)<<','<<drive;for(const auto& r:powers)for(double p:r)out<<','<<p;
            out<<','<<closure<<','<<pin<<','<<pout<<','<<std::log(pin/pout)/(2*(right-left))<<'\n';
        }
    }
    out.close();
}
} // namespace multipeec::saw
