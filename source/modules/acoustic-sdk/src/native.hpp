#pragma once
#include <windows.h>
#include <bcrypt.h>
#include <psapi.h>
#include "picojson.h"
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace acoustic {
namespace fs = std::filesystem;
using Path=fs::path;
using Json=picojson::value;
using Object=picojson::object;
using Array=picojson::array;
using Paths=std::vector<Path>;
inline void require(bool ok,const std::string& reason) { if(!ok) throw std::runtime_error(reason); }
inline Json read_json(const Path& path) {
    std::ifstream file(path,std::ios::binary);
    require(bool(file),"Cannot open "+path.u8string());
    Json value;
    const auto error=picojson::parse(value,file);
    require(error.empty() && value.is<Object>(),"Invalid JSON object: "+path.u8string()+" "+error);
    return value;
}
inline void write_json(const Path& path,const Json& value) {
    std::ofstream file(path,std::ios::binary|std::ios::trunc);
    file.exceptions(std::ios::badbit|std::ios::failbit);
    file << value.serialize(true) << '\n';
    file.close();
}
inline double finite_number(const Json& parent,const char* key) {
    const auto& v=parent.get(key);
    require(v.is<double>() && std::isfinite(v.get<double>()),std::string("Expected finite number: ")+key);
    return v.get<double>();
}
inline double positive(const Json& parent,const char* key) {
    const double v=finite_number(parent,key);
    require(v>0,std::string("Expected positive number: ")+key);
    return v;
}
inline std::string number(double value) {
    std::ostringstream o;
    o<<std::setprecision(17)<<value;
    return o.str();
}
inline std::string sha256(const Path& path) {
    struct Context {
        BCRYPT_ALG_HANDLE algorithm{};
        BCRYPT_HASH_HANDLE hash{};
        ~Context(){ if(hash) BCryptDestroyHash(hash); if(algorithm) BCryptCloseAlgorithmProvider(algorithm,0); }
    } c;
    std::ifstream input(path,std::ios::binary);
    require(bool(input),"Missing file: "+path.u8string());
    require(BCryptOpenAlgorithmProvider(&c.algorithm,BCRYPT_SHA256_ALGORITHM,nullptr,0)==0 &&
            BCryptCreateHash(c.algorithm,&c.hash,nullptr,0,nullptr,0,0)==0,"Cannot initialise SHA-256");
    std::array<unsigned char,65536> bytes{};
    while(input) {
        input.read(reinterpret_cast<char*>(bytes.data()),bytes.size());
        const auto n=input.gcount();
        if(n) require(!BCryptHashData(c.hash,bytes.data(),static_cast<ULONG>(n),0),"SHA-256 update failed");
    }
    require(input.eof(),"Cannot read "+path.u8string());
    std::array<unsigned char,32> digest{};
    require(!BCryptFinishHash(c.hash,digest.data(),digest.size(),0),"SHA-256 failed");
    std::ostringstream o;
    for(auto b:digest) o<<std::hex<<std::setfill('0')<<std::setw(2)<<unsigned(b);
    return o.str();
}
struct Handle {
    HANDLE h=nullptr;
    ~Handle(){ if(h && h!=INVALID_HANDLE_VALUE) CloseHandle(h); }
};
inline std::wstring quote(const Path& arg) {
    const auto s=arg.wstring();
    require(s.find(L'"')==std::wstring::npos,"Unexpected quote in native argument");
    std::wstring result=L"\""+s;
    for(auto i=s.rbegin();i!=s.rend() && *i==L'\\';++i) result+=L'\\';
    return result+L'"';
}
struct Stage {
    Path dir;
    Object record;
    Stage(Path directory,std::string name):dir(std::move(directory)),
        record{{"stage",Json(name)},{"status",Json("running")},{"commands",Json(Array{})}} {
        require(fs::create_directory(dir),"Stage already exists: "+dir.u8string());
        save();
    }
    void save() const { write_json(dir/"status.json",Json(record)); }
    void complete(const Paths& products) {
        Object hashes;
        for(const auto& p:products) hashes[p.generic_u8string()]=Json(sha256(dir/p));
        record["sha256"]=Json(hashes);
        record["status"]=Json("completed");
        save();
    }
    void call(const Path& exe,const Paths& args,const Path& cwd,const std::string& label) {
        require(fs::is_regular_file(exe),"Missing native tool: "+exe.u8string());
        const auto start=std::chrono::steady_clock::now();
        SECURITY_ATTRIBUTES sa{sizeof(sa),nullptr,TRUE};
        Handle log{CreateFileW((dir/(label+".log")).c_str(),GENERIC_WRITE,FILE_SHARE_READ,&sa,
                               CREATE_ALWAYS,FILE_ATTRIBUTE_NORMAL,nullptr)};
        require(log.h!=INVALID_HANDLE_VALUE,"Cannot open process log");
        Handle input{CreateFileW(L"NUL",GENERIC_READ,FILE_SHARE_READ|FILE_SHARE_WRITE,&sa,OPEN_EXISTING,0,nullptr)};
        STARTUPINFOW si{};
        si.cb=sizeof(si);si.dwFlags=STARTF_USESTDHANDLES;
        si.hStdOutput=si.hStdError=log.h;si.hStdInput=input.h;
        PROCESS_INFORMATION pi{};
        std::wstring command=quote(exe);
        Array argv;
        for(const auto& a:args){command+=L" "+quote(a);argv.emplace_back(a.u8string());}
        require(!!CreateProcessW(exe.c_str(),command.data(),nullptr,nullptr,TRUE,CREATE_NO_WINDOW,nullptr,
                                 cwd.c_str(),&si,&pi),"Cannot start "+exe.u8string());
        Handle child{pi.hProcess}, thread{pi.hThread};
        require(WaitForSingleObject(child.h,INFINITE)==WAIT_OBJECT_0,"Cannot wait for native process");
        DWORD code=1;
        require(!!GetExitCodeProcess(child.h,&code),"Cannot read native process status");
        PROCESS_MEMORY_COUNTERS pm{};pm.cb=sizeof(pm);
        const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        Object stat{{"tool",Json(exe.filename().u8string())},{"arguments",Json(argv)},{"exit_code",Json(double(code))},
                    {"wall_s",Json(seconds)},{"log",Json(label+".log")}};
        if(GetProcessMemoryInfo(child.h,&pm,sizeof(pm)))
            stat["peak_rss_bytes_direct_process"]=Json(double(pm.PeakWorkingSetSize));
        record["commands"].get<Array>().emplace_back(stat);
        save();
        require(!code,label+" failed; see "+(dir/(label+".log")).u8string());
    }
};
inline void check_stage(const Path& dir) {
    const auto prior=read_json(dir/"status.json");
    require(prior.get("status")==Json("completed") && prior.get("sha256").is<Object>(),
            "Incomplete prerequisite: "+dir.u8string());
    for(const auto& item:prior.get("sha256").get<Object>())
        require(item.second==Json(sha256(dir/fs::u8path(item.first))),"Prerequisite changed: "+item.first);
}
struct Runtime {
    Path bin,root;
    Path core(const char* name)const {return bin/(std::string(name)+".exe");}
    Path gmsh() const{return root/"gmsh/gmsh-4.15.2-Windows64/gmsh.exe";}
    Path cfs() const{return root/"opencfs/CFS-2026W-Windows/bin/cfs.exe";}
    Path hdf() const{return root/"hdf5/h5py";}
    Path spice() const{return root/"ngspice/Spice64/bin/ngspice_con.exe";}
};
}
