#include "workflows.hpp"
using namespace acoustic;

int wmain(int argc,wchar_t** argv) try {
    if(argc<2 || Path(argv[1])=="--help") {
        std::cout<<"acoustic-run <all|prepare|field|fit> --run NEW_RUN [--case INPUT_DIR] "
                    "[--mesh HOST.msh] [--runtime NATIVE_RUNTIME_DIR] [--bin NATIVE_BIN_DIR]\n"
                    "acoustic-run verify-package SDK_DIRECTORY\n";
        return argc<2 ? 2 : 0;
    }
    const std::string requested=Path(argv[1]).string();
    if(requested=="verify-package") {
        require(argc==3,"Usage: acoustic-run verify-package SDK_DIRECTORY");
        const Path root=fs::absolute(argv[2]);
        const auto manifest=read_json(root/"release-manifest.json");
        const auto& files=manifest.get("files");
        require(files.is<Array>() && !files.get<Array>().empty(),"Missing package manifest entries");
        std::set<Path> seen;
        for(const auto& entry:files.get<Array>()) {
            require(entry.get("path").is<std::string>(),"Invalid package entry");
            const Path rel=fs::u8path(entry.get("path").get<std::string>());
            require(!rel.empty() && !rel.has_root_path() && rel.lexically_normal()==rel &&
                    *rel.begin()!=".." && seen.insert(rel).second,"Invalid relative path in package manifest");
            require(entry.get("sha256")==Json(sha256(root/rel)),"Package checksum mismatch: "+rel.u8string());
        }
        std::cout<<"Verified "<<seen.size()<<" package files.\n";
        return 0;
    }
    require(requested=="all" || requested=="prepare" || requested=="field" || requested=="fit","Unknown stage");
    std::map<std::string,Path> options;
    const std::set<std::string> accepted{"--run","--case","--mesh","--runtime","--bin"};
    for(int i=2;i<argc;i+=2) {
        const auto key=Path(argv[i]).string();
        require(accepted.count(key) && i+1<argc && !options.count(key),"Unknown, repeated or incomplete option: "+key);
        options.emplace(key,fs::absolute(argv[i+1]).lexically_normal());
    }
    require(options.count("--run"),"Missing --run");
    std::array<wchar_t,32768> executable{};
    DWORD chars=GetModuleFileNameW(nullptr,executable.data(),DWORD(executable.size()));
    require(chars>0 && chars<executable.size(),"Cannot locate running executable");
    auto bin=Path(executable.data()).parent_path();
    Runtime runtime{options.count("--bin")?options.at("--bin"):bin,
                    options.count("--runtime")?options.at("--runtime"):bin.parent_path()/"runtime"};
    const auto run=options.at("--run");
    if(requested=="all" || requested=="prepare") {
        require(options.count("--case"),"Missing --case");
        require(fs::create_directories(run),"Choose a new run directory");
    } else {
        require(!options.count("--case") && !options.count("--mesh"),"Inputs are frozen by prepare");
        require(fs::is_directory(run),"Missing run directory");
    }
    const auto inputs=run/"01-input",field=run/"02-field",fit_dir=run/"03-fit";
    for(const std::string name:{"prepare","field","fit"}) {
        if(requested!="all" && requested!=name) continue;
        Stage stage(name=="prepare"?inputs:name=="field"?field:fit_dir,name);
        try {
            if(name=="prepare") prepare(stage,runtime,options.at("--case"),options["--mesh"]);
            if(name=="field") run_field(stage,runtime,inputs);
            if(name=="fit") fit(stage,runtime,inputs,field);
            std::cout<<name<<" completed\n"<<std::flush;
        } catch(const std::exception& error) {
            stage.record["status"]=Json("failed");stage.record["error"]=Json(error.what());
            stage.save();throw;
        }
    }
    return 0;
} catch(const std::exception& e) {
    std::cerr<<"acoustic-run: "<<e.what()<<'\n';
    return 1;
}
