#pragma once

#include <iosfwd>

namespace gds2geo::cli {

int run_mph2geo_cli(int argc, char* argv[], std::ostream& output, std::ostream& error);

}  // namespace gds2geo::cli
