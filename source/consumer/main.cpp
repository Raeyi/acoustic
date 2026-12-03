#include <multipeec/saw.hpp>
#include <iostream>
#include <exception>
int main(int argc, char** argv) {
    if (argc != 2) { std::cerr << "usage: saw-host layout.msh\n"; return 2; }
    try {
        const auto layout = multipeec::saw::read_mesh(argv[1]);
        std::cout << "fingers=" << layout.fingers.size() << " x_min_m="
                  << layout.x_min_m << " x_max_m=" << layout.x_max_m << '\n';
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
