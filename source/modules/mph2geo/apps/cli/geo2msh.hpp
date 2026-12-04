#pragma once

#include "automatic_input.hpp"

#include <iosfwd>

namespace gds2geo::cli {

[[nodiscard]] int run_geo2msh_cli(int argc, char* argv[], std::ostream& output, std::ostream& error,
                               MeshTarget target = MeshTarget::dual);

}  // namespace gds2geo::cli
