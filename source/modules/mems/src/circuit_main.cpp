#include "multipeec/mems_circuit.hpp"
#include <exception>
#include <iostream>
#include <string>

template<class Char> int run(int argc, Char** argv) {
    try {
        std::filesystem::path action=argc>1 ? std::filesystem::path(argv[1]) : std::filesystem::path{};
        if (argc == 5 && action == "fit") {
            multipeec::mems::fit_circuit(argv[2], argv[3], argv[4]);
        } else if (argc == 7 && action == "verify") {
            multipeec::mems::verify_circuit(argv[2], argv[3], argv[4], argv[5], argv[6]);
        } else {
            std::cerr << "Usage:\n  mems-circuit fit FIELD.csv simulation.json NEW_CIRCUIT_DIR\n"
                         "  mems-circuit verify FIELD.csv simulation.json CIRCUIT_DIR RAW_DIR NEW_VALIDATION_DIR\n";
            return 2;
        }
    } catch (const std::exception& e) {
        std::cerr << "mems-circuit: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
#ifdef _MSC_VER
int wmain(int argc, wchar_t** argv) { return run(argc, argv); }
#else
int main(int argc, char** argv) { return run(argc, argv); }
#endif
