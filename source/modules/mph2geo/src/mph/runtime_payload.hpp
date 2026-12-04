#pragma once

#include <filesystem>
#include <string_view>

namespace gds2geo::io { class PendingBatch; }

namespace gds2geo::mph::detail {

[[nodiscard]] std::filesystem::path stage_runtime_payload(io::PendingBatch& work, std::string_view payload);

}  // namespace gds2geo::mph::detail
