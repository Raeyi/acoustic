#pragma once

#include <filesystem>
#include <string>
#include <vector>

namespace gds2geo::io {

struct DistinctPathsResult {
    bool distinct{};
    std::string error;
};

[[nodiscard]] DistinctPathsResult require_distinct_paths(
    const std::vector<std::filesystem::path>& paths);
[[nodiscard]] bool paths_refer_to_same_file(
    const std::filesystem::path& left,
    const std::filesystem::path& right);

}  // namespace gds2geo::io
