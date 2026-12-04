#pragma once

#include <cstring>
#include <filesystem>
#include <string>
#include <string_view>

namespace gds2geo::io {

[[nodiscard]] inline std::filesystem::path path_from_utf8(std::string_view text) {
    if (text.empty()) {
        return {};
    }
    return std::filesystem::u8path(text.begin(), text.end());
}

[[nodiscard]] inline std::string path_to_utf8(const std::filesystem::path& path) {
    // C++17 returns std::string here; newer modes return std::u8string.
    // Preserve the UTF-8 bytes for callers using either language mode.
    const auto text = path.generic_u8string();
    if (text.empty()) {
        return {};
    }
    std::string utf8(text.size(), '\0');
    std::memcpy(utf8.data(), text.data(), text.size());
    return utf8;
}

}  // namespace gds2geo::io
