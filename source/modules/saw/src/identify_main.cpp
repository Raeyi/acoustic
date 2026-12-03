#include "multipeec/saw_identify.hpp"
#include <iostream>

namespace {
template <class C> int run(int argc, C** argv) {
    if (argc != 4) {
        std::cerr << "usage: saw-identify field_y.csv simulation.json NEW_OUTPUT\n";
        return 2;
    }
    try {
        multipeec::saw::identify_field_circuit(argv[1], argv[2], argv[3]);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
}
#if defined(_MSC_VER)
int wmain(int argc, wchar_t** argv) { return run(argc, argv); }
#else
int main(int argc, char** argv) { return run(argc, argv); }
#endif
