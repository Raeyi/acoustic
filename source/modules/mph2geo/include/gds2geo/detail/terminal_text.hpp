#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>

namespace gds2geo::detail {
namespace terminal_text_detail {

struct DecodedCodePoint {
    std::uint32_t value{};
    std::size_t length{1U};
    bool valid{};
};

[[nodiscard]] inline bool is_continuation(unsigned char byte) noexcept {
    return byte >= 0x80U && byte <= 0xBFU;
}

[[nodiscard]] inline DecodedCodePoint decode_utf8(
    std::string_view text,
    std::size_t offset) noexcept {
    const auto byte = [&](std::size_t index) {
        return static_cast<unsigned char>(text[index]);
    };
    const auto first = byte(offset);
    if (first <= 0x7FU) {
        return {first, 1U, true};
    }
    const auto remaining = text.size() - offset;
    if (first >= 0xC2U && first <= 0xDFU && remaining >= 2U) {
        const auto second = byte(offset + 1U);
        if (is_continuation(second)) {
            return {
                ((first & 0x1FU) << 6U) | (second & 0x3FU),
                2U,
                true,
            };
        }
    } else if (first >= 0xE0U && first <= 0xEFU && remaining >= 3U) {
        const auto second = byte(offset + 1U);
        const auto third = byte(offset + 2U);
        const auto second_valid = is_continuation(second) &&
                                  (first != 0xE0U || second >= 0xA0U) &&
                                  (first != 0xEDU || second <= 0x9FU);
        if (second_valid && is_continuation(third)) {
            return {
                ((first & 0x0FU) << 12U) |
                         ((second & 0x3FU) << 6U) |
                         (third & 0x3FU),
                3U,
                true,
            };
        }
    } else if (first >= 0xF0U && first <= 0xF4U && remaining >= 4U) {
        const auto second = byte(offset + 1U);
        const auto third = byte(offset + 2U);
        const auto fourth = byte(offset + 3U);
        const auto second_valid = is_continuation(second) &&
                                  (first != 0xF0U || second >= 0x90U) &&
                                  (first != 0xF4U || second <= 0x8FU);
        if (second_valid && is_continuation(third) && is_continuation(fourth)) {
            return {
                ((first & 0x07U) << 18U) |
                         ((second & 0x3FU) << 12U) |
                         ((third & 0x3FU) << 6U) |
                         (fourth & 0x3FU),
                4U,
                true,
            };
        }
    }
    return {first, 1U, false};
}

[[nodiscard]] inline bool is_unicode_display_control(std::uint32_t code_point) noexcept {
    return (code_point >= 0x7FU && code_point <= 0x9FU) ||
           code_point == 0x061CU ||
           code_point == 0x200BU ||
           code_point == 0x200EU ||
           code_point == 0x200FU ||
           (code_point >= 0x2028U && code_point <= 0x202EU) ||
           (code_point >= 0x2066U && code_point <= 0x206FU) ||
           code_point == 0xFEFFU;
}

inline void append_hex_byte(std::string& output, unsigned char byte) {
    constexpr char digits[] = "0123456789ABCDEF";
    output += "\\x";
    output.push_back(digits[(byte >> 4U) & 0x0FU]);
    output.push_back(digits[byte & 0x0FU]);
}

inline void append_unicode_escape(std::string& output, std::uint32_t code_point) {
    constexpr char digits[] = "0123456789ABCDEF";
    output += "\\u";
    for (int shift = 12; shift >= 0; shift -= 4) {
        output.push_back(digits[(code_point >> static_cast<unsigned int>(shift)) & 0x0FU]);
    }
}

inline void append_ascii_control(std::string& output, unsigned char byte) {
    switch (byte) {
        case '\b':
            output += "\\b";
            break;
        case '\t':
            output += "\\t";
            break;
        case '\n':
            output += "\\n";
            break;
        case '\f':
            output += "\\f";
            break;
        case '\r':
            output += "\\r";
            break;
        default:
            append_hex_byte(output, byte);
            break;
    }
}

inline void append_terminal_text(
    std::string& output,
    std::string_view text) {
    for (std::size_t offset = 0; offset < text.size();) {
        const auto decoded = decode_utf8(text, offset);
        if (!decoded.valid) {
            append_hex_byte(output, static_cast<unsigned char>(text[offset]));
            ++offset;
            continue;
        }
        if (decoded.value <= 0x1FU) {
            append_ascii_control(output, static_cast<unsigned char>(decoded.value));
        } else if (decoded.value == 0x7FU) {
            append_hex_byte(output, 0x7FU);
        } else if (is_unicode_display_control(decoded.value)) {
            append_unicode_escape(output, decoded.value);
        } else {
            output.append(text.substr(offset, decoded.length));
        }
        offset += decoded.length;
    }
}

}  // namespace terminal_text_detail

[[nodiscard]] inline std::string escape_terminal_text(std::string_view text) {
    std::string output;
    output.reserve(text.size());
    terminal_text_detail::append_terminal_text(output, text);
    return output;
}

}  // namespace gds2geo::detail
