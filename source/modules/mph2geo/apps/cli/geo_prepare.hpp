#pragma once

#include <iosfwd>

namespace gds2geo::cli {

[[nodiscard]] int run_geo_prepare_cli(int argc, char* argv[], std::ostream& output, std::ostream& error);

} // namespace gds2geo::cli
