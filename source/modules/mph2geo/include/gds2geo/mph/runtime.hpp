#pragma once

#include <filesystem>
#include <optional>

namespace gds2geo::io { class PendingBatch; }

namespace gds2geo::mph {

// Extract the executable's Windows runtime resource into private staging.
// Development builds without the resource return nullopt. A present but
// damaged resource fails rather than selecting a different interpreter.
[[nodiscard]] std::optional<std::filesystem::path> stage_embedded_runtime(io::PendingBatch& work);

}  // namespace gds2geo::mph
