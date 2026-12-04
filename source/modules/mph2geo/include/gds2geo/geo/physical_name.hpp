#pragma once

#include <stdexcept>
#include <string>
#include <string_view>

namespace gds2geo::geo {

// Gmsh 4.11.1 accepts both quote delimiters but treats backslashes literally.
// C/JSON escaping therefore changes names or makes quoted names invalid GEO.
// With both delimiters present, concatenate double-quoted segments separated
// by a single-quoted double quote. Every byte of the input is preserved.
[[nodiscard]] inline std::string render_physical_name_expression(std::string_view name) {
    if (name.empty()) throw std::invalid_argument("Physical name must not be empty");
    for (const auto character : name) {
        const auto byte = static_cast<unsigned char>(character);
        if (byte < 32U || byte == 127U)
            throw std::invalid_argument("Physical name must not contain control characters");
    }
    if (name.find('"') == std::string_view::npos) return '"' + std::string{name} + '"';
    if (name.find('\'') == std::string_view::npos) return '\'' + std::string{name} + '\'';
    std::string result{"StrCat("};
    std::size_t start{};
    for (;;) {
        const auto end = name.find('"', start);
        result += '"';
        result.append(name.substr(start, end == std::string_view::npos ? end : end - start));
        result += '"';
        if (end == std::string_view::npos) break;
        result += ", '\"', ";
        start = end + 1U;
    }
    result += ')';
    return result;
}

}  // namespace gds2geo::geo
