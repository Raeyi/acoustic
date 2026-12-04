#pragma once

#include <iosfwd>

namespace gds2geo::cli {
int run_geoedit_cli(int argc, char* argv[], std::ostream& output, std::ostream& error);
}
