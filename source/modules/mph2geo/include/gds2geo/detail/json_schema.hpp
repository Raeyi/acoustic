#pragma once

#include <algorithm>
#include <initializer_list>
#include <string>
#include <string_view>

namespace gds2geo::detail {

[[nodiscard]] inline std::string json_pointer_member(
    std::string_view parent,
    std::string_view member) {
    std::string pointer{parent};
    pointer.push_back('/');
    for (const auto character : member) {
        if (character == '~') {
            pointer += "~0";
        } else if (character == '/') {
            pointer += "~1";
        } else {
            pointer.push_back(character);
        }
    }
    return pointer;
}

template <typename Json, typename Issues>
void reject_unknown_keys(
    const Json& object,
    std::string_view path,
    std::initializer_list<std::string_view> allowed,
    Issues& issues) {
    for (auto iterator = object.begin(); iterator != object.end(); ++iterator) {
        if (std::find(allowed.begin(), allowed.end(), iterator.key()) == allowed.end()) {
            issues.push_back({
                json_pointer_member(path, iterator.key()),
                "is not a recognized field",
            });
        }
    }
}

[[nodiscard]] inline bool is_nonempty_without_control_characters(
    std::string_view text) noexcept {
    if (text.empty() || std::any_of(text.begin(), text.end(), [](char character) {
            const auto byte = static_cast<unsigned char>(character);
            return byte < 0x20U || byte == 0x7fU;
        })) {
        return false;
    }
    return std::adjacent_find(text.begin(), text.end(), [](char first, char second) {
               return static_cast<unsigned char>(first) == 0xc2U &&
                      static_cast<unsigned char>(second) >= 0x80U &&
                      static_cast<unsigned char>(second) <= 0x9fU;
           }) == text.end();
}

}  // namespace gds2geo::detail
