#include "multipeec/mems_field.hpp"
#include <exception>
#include <filesystem>
#include <iostream>
#ifdef _WIN32
int wmain(int argc, wchar_t* argv[]) {
#else
int main(int argc, char* argv[]) {
#endif
    if (argc != 7) {
        std::cerr << "Usage: mems-field mesh.msh simulation.json materials.json cfs hdf5-library-dir new-output-dir\n";
        return 2;
    }
    try {
        multipeec::mems::run_field(argv[1], argv[2], argv[3], argv[4], argv[5], argv[6]);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "mems-field: " << error.what() << '\n';
        return 1;
    }
}
