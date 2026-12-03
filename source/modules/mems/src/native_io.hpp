// Process metrics and native HDF5 ABI follow modules/saw/src/field.cpp.
#pragma once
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

#include <filesystem>
#include <cctype>
namespace multipeec::mems::detail {
namespace fs = std::filesystem;
using J=picojson::value;
using Obj=picojson::object;
using Arr=picojson::array;
using Z=std::complex<double>;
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
std::string tensor(const Matrix& a,double loss){
    std::string real,imag;
    for(const auto& row:a) for(double v:row){real+=fmt(v)+" ";imag+=fmt(v*loss)+" ";}
    return "<tensor dim1=\""+std::to_string(a.size())+"\" dim2=\""+std::to_string(a.front().size())+"\"><real>"+
        real+"</real>"+(loss!=0?"<imag>"+imag+"</imag>":"")+"</tensor>";
}
Obj launch(const fs::path& exe,const fs::path& dir,const std::string& id,std::uint64_t budget) {
    const auto start=std::chrono::steady_clock::now();
    int code=1;double cpu=0;std::uint64_t rss=0,commit=0;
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
    int (*attribute_rank)(Hid,const char*,const char*,int*);
    int (*attribute_info)(Hid,const char*,const char*,std::uint64_t*,int*,size_t*);
    Hdf(const fs::path& dir):core(dir,"hdf5"),hl(dir,"hdf5_hl"),
        open(core.symbol<decltype(open)>("H5Fopen")),close(core.symbol<decltype(close)>("H5Fclose")),
        rank(hl.symbol<decltype(rank)>("H5LTget_dataset_ndims")),info(hl.symbol<decltype(info)>("H5LTget_dataset_info")),
        read(hl.symbol<decltype(read)>("H5LTread_dataset_double")),
        exists(core.symbol<decltype(exists)>("H5Lexists")),
        attribute(hl.symbol<decltype(attribute)>("H5LTget_attribute_double")),
        attribute_rank(hl.symbol<decltype(attribute_rank)>("H5LTget_attribute_ndims")),
        attribute_info(hl.symbol<decltype(attribute_info)>("H5LTget_attribute_info")){}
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
};
} // namespace multipeec::mems::detail

