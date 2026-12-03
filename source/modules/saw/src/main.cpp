#include "multipeec/saw.hpp"

#include <iostream>
namespace {
template<typename Char>
int run(int argc, Char** argv) {
    if (argc != 6 || std::filesystem::path(argv[1]) != "export") {
        std::cerr << "Usage: multipeec-saw export INPUT.msh simulation.json materials.json NEW_OUTPUT_DIRECTORY\n";
        return 2;
    }
    try {
        multipeec::saw::export_case(argv[2], argv[3], argv[4], argv[5]);
        std::cout << "Exported SAW device and three independently runnable .sp decks.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "SAW export failed: " << error.what() << '\n';
        return 1;
    }
}
}

#if defined(_WIN32) && defined(_MSC_VER)
int wmain(int argc, wchar_t** argv) { return run(argc, argv); }
#else
int main(int argc, char** argv) { return run(argc, argv); }
#endif
