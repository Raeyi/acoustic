#include "gds2geo/io/path_identity.hpp"

#include <algorithm>
#include <cwctype>
#include <optional>
#include <sstream>

namespace gds2geo::io {
namespace {

[[nodiscard]] std::optional<std::filesystem::path> normalized_identity(
    const std::filesystem::path& path,
    std::string& error) {
    if (path.empty() || path.filename().empty()) {
        error = "path must name a file";
        return std::nullopt;
    }
    std::error_code filesystem_error;
    auto normalized = std::filesystem::weakly_canonical(path, filesystem_error);
    if (filesystem_error) {
        filesystem_error.clear();
        normalized = std::filesystem::absolute(path, filesystem_error).lexically_normal();
    }
    if (filesystem_error) {
        error = "cannot normalize path: " + filesystem_error.message();
        return std::nullopt;
    }
#ifdef _WIN32
    auto native = normalized.native();
    std::transform(native.begin(), native.end(), native.begin(), [](wchar_t character) {
        return static_cast<wchar_t>(std::towlower(character));
    });
    normalized = std::filesystem::path{native};
#endif
    return normalized;
}

}  // namespace

bool paths_refer_to_same_file(
    const std::filesystem::path& left,
    const std::filesystem::path& right) {
    std::error_code equivalent_error;
    if (std::filesystem::equivalent(left, right, equivalent_error) && !equivalent_error) {
        return true;
    }
    std::string left_error;
    std::string right_error;
    const auto normalized_left = normalized_identity(left, left_error);
    const auto normalized_right = normalized_identity(right, right_error);
    return normalized_left && normalized_right && *normalized_left == *normalized_right;
}

DistinctPathsResult require_distinct_paths(
    const std::vector<std::filesystem::path>& paths) {
    std::vector<std::filesystem::path> normalized;
    normalized.reserve(paths.size());
    for (const auto& path : paths) {
        std::string error;
        const auto identity = normalized_identity(path, error);
        if (!identity) {
            return {false, std::move(error)};
        }
        normalized.push_back(*identity);
    }
    for (std::size_t first = 0; first < paths.size(); ++first) {
        for (std::size_t second = first + 1U; second < paths.size(); ++second) {
            std::error_code equivalent_error;
            const auto equivalent = std::filesystem::equivalent(
                paths[first],
                paths[second],
                equivalent_error);
            if ((!equivalent_error && equivalent) || normalized[first] == normalized[second]) {
                std::ostringstream message;
                message << "logical paths " << first << " and " << second
                        << " refer to the same filesystem identity";
                return {false, message.str()};
            }
        }
    }
    return {true, {}};
}

}  // namespace gds2geo::io
