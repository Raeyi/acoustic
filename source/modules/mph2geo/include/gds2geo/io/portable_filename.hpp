#pragma once

#include "gds2geo/detail/json_schema.hpp"
#include "gds2geo/io/path_text.hpp"

#include <cstddef>

namespace gds2geo::io {

[[nodiscard]] inline std::string ascii_lower(std::string text) {
    for (auto& ch : text) if (ch >= 'A' && ch <= 'Z') ch = static_cast<char>(ch - 'A' + 'a');
    return text;
}

[[nodiscard]] inline bool is_portable_filename(const std::filesystem::path& name,
    std::string_view extension, std::size_t maximum_bytes) {
    const auto text = path_to_utf8(name);
    return name == name.filename() && name.extension() == extension && text.size() <= maximum_bytes &&
        text.find_first_of(R"(<>:"/\|?*)") == std::string::npos &&
        gds2geo::detail::is_nonempty_without_control_characters(text);
}

[[nodiscard]] inline bool is_windows_device_name(const std::filesystem::path& name) {
    const auto stem = ascii_lower(path_to_utf8(name.stem()));
    auto device = stem.substr(0, stem.find('.'));
    device.erase(device.find_last_not_of(' ') + 1U);
    const bool port = device.compare(0, 3, "com") == 0 || device.compare(0, 3, "lpt") == 0;
    return device == "con" || device == "prn" || device == "aux" || device == "nul" ||
        device == "conin$" || device == "conout$" ||
        (port && ((device.size() == 4U && device[3] >= '1' && device[3] <= '9') ||
                 device.substr(3) == "\xC2\xB9" || device.substr(3) == "\xC2\xB2" || device.substr(3) == "\xC2\xB3"));
}

}  // namespace gds2geo::io
