#include "multipeec/saw_field.hpp"
#include <iostream>
#include <string>

template<class Char>
int run(int argc, Char** argv) {
    if(argc==7 && std::filesystem::path(argv[1])=="power"){
        try{
            multipeec::saw::export_power_partition(argv[2],argv[3],std::stod(std::filesystem::path(argv[4]).string()),
                                                  std::stod(std::filesystem::path(argv[5]).string()),argv[6]);
            return 0;
        }catch(const std::exception& e){std::cerr<<"SAW power partition: "<<e.what()<<'\n';return 1;}
    }
    if (argc == 8 && std::filesystem::path(argv[1]) == "surface") {
        try {
            const auto number=[&](int index){return std::filesystem::path(argv[index]).string();};
            const auto samples=std::stoll(number(6));
            if(samples<2) throw std::invalid_argument("At least two samples are required");
            multipeec::saw::export_surface_profile(argv[2],argv[3],std::stod(number(4)),std::stod(number(5)),
                                                  static_cast<std::size_t>(samples),argv[7]);
            return 0;
        }catch(const std::exception& e){std::cerr<<"SAW surface profile: "<<e.what()<<'\n';return 1;}
    }
    if (argc != 7) {
        std::cerr << "surface profile: saw-field surface FIELD_DIRECTORY HDF5_LIB_DIRECTORY X_START_M X_END_M N NEW_CSV\n";
        std::cerr << "usage: saw-field layout.msh simulation.json materials.json cfs HDF5_LIB_DIRECTORY NEW_OUTPUT\n";
        return 2;
    }
    try {
        multipeec::saw::run_field(argv[1],argv[2],argv[3],argv[4],argv[5],argv[6]);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "SAW openCFS: " << e.what() << '\n';
        return 1;
    }
}
#if defined(_WIN32) && defined(_MSC_VER)
int wmain(int argc, wchar_t** argv) { return run(argc,argv); }
#else
int main(int argc, char** argv) { return run(argc,argv); }
#endif
