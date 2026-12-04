#pragma once

#include <charconv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>

namespace gds2geo::mesh::detail {

inline std::size_t skip_geo_trivia(std::string_view source, std::size_t position = 0) {
    for (;;) {
        position = source.find_first_not_of(" \t\r\n\f", position);
        if (position == source.npos) return source.size();
        if (source.substr(position, 2) == "//") {
            position = source.find('\n', position + 2U);
            if (position == source.npos) return source.size();
        } else if (source.substr(position, 2) == "/*") {
            const auto end = source.find("*/", position + 2U);
            if (end == source.npos)
                throw std::runtime_error("geometry bundle: direct GEO must be self-contained: unterminated GEO comment");
            position = end + 2U;
        } else return position;
    }
}

// GEO2MSH snapshots exactly GEO/JSON/MATDB. Commands which open another file,
// execute a process or write outside that snapshot would defeat its binding.
// This is an I/O restriction, not a canonical geometry grammar or a Gmsh
// sandbox: geometry commands and local expressions remain Gmsh's responsibility.
inline std::optional<double> require_self_contained_geo(std::string_view source,
                                                       bool* has_dim_assignment = nullptr) {
    const auto reject = [](const std::string& reason) {
        throw std::runtime_error("geometry bundle: direct GEO must be self-contained: " + reason);
    };
    if (source.find('\0') != std::string_view::npos) reject("NUL byte in GEO");
    std::optional<double> meters_per_unit;
    std::optional<double> assigned_units;
    const auto trim_comment = [](std::string_view text) {
        const auto first = text.find_first_not_of(" \t\r");
        return first == std::string_view::npos ? std::string_view{} :
            text.substr(first, text.find_last_not_of(" \t\r") - first + 1U);
    };
    const auto read_units = [&](std::string_view text) {
        text = trim_comment(text);
        if (text.substr(0, 3) != "dim") return;
        text = trim_comment(text.substr(3));
        // Descriptive comments such as "dim is meters per unit" are not declarations.
        if (text.empty() || text.front() != '=') return;
        text = trim_comment(text.substr(1));
        if (!text.empty() && text.front() == '+') text.remove_prefix(1);
        if (text.empty()) reject("invalid dim declaration");
        double value{};
        const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value,
                                            std::chars_format::general);
        if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() ||
            !std::isfinite(value) || value <= 0) reject("invalid dim declaration");
        if (meters_per_unit) reject("duplicate dim declaration");
        meters_per_unit = value;
    };

    // Gmsh 4.11.1 Parser/Gmsh.y also accepts the System alias and constructs
    // command names through S2N/StringToName. Reject dynamic names rather than
    // attempting to evaluate strings or overlooking a computed Include/Save.
    constexpr std::string_view forbidden[]{
        "Include", "Merge", "MergeWithBoundingBox", "Open", "ShapeFromFile", "ListFromFile",
        "System", "SystemCall", "NonBlockingSystemCall", "OnelabRun", "CreateDir",
        "Print", "Save", "SendToServer", "Plugin", "S2N", "StringToName",
        "GetEnv", "FileExists", "GetValue", "GetStringValue", "GetNumber", "GetString", "OnelabAction",
        // These options can redirect logs, temporary output or automatic file
        // reads/writes even without an explicit Save/Include command.
        "FileName", "LogFileName", "ErrorFileName", "OptionsFileName", "SessionFileName",
        "TmpFileName", "WatchFilePattern", "BackgroundImageFileName", "SaveOptions", "SaveSession"
    };
    const auto letter = [](char c) {
        return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_';
    };
    const auto digit = [](char c) { return c >= '0' && c <= '9'; };
    enum class PrintState { none, opening, arguments, trailing };
    PrintState printing = PrintState::none;
    std::size_t parentheses{};
    for (std::size_t position = 0; position < source.size();) {
        const auto c = source[position];
        if (c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\f') {
            ++position;
            continue;
        }
        if (source.substr(position, 2) == "//") {
            const auto end = source.find('\n', position + 2U);
            read_units(source.substr(position + 2U,
                (end == std::string_view::npos ? source.size() : end) - position - 2U));
            position = end == std::string_view::npos ? source.size() : end + 1U;
            continue;
        }
        if (source.substr(position, 2) == "/*") {
            const auto end = source.find("*/", position + 2U);
            if (end == std::string_view::npos) reject("unterminated GEO comment");
            position = end + 2U;
            continue;
        }
        const auto start = position++;
        bool identifier = false;
        if (c == '"' || c == '\'') {
            // The actual 4.11.1 lexer terminates at the next matching quote;
            // it does not implement C-style backslash escapes. Matching that
            // behavior prevents a backslash from hiding subsequent commands.
            const auto end = source.find(c, position);
            if (end == std::string_view::npos) reject("unterminated GEO string");
            position = end + 1U;
        } else if (letter(c)) {
            identifier = true;
            while (position < source.size() && (letter(source[position]) || digit(source[position]))) ++position;
        }
        const auto token = source.substr(start, position - start);
        // Read the numeric assignment emitted by our writers. Expressions remain
        // Gmsh's responsibility; an unreadable unit must never fall back to a guess.
        if (identifier && token == "dim") {
            auto next = skip_geo_trivia(source, position);
            if (source.substr(next, 1) == "=" && source.substr(next, 2) != "==") {
                next = skip_geo_trivia(source, next + 1U);
                if (source.substr(next, 1) == "+") ++next;
                double value{};
                const auto parsed = std::from_chars(source.data() + next, source.data() + source.size(),
                                                     value, std::chars_format::general);
                if (parsed.ec != std::errc{} || !std::isfinite(value) || value <= 0)
                    reject("invalid dim assignment; expected a finite positive numeric value");
                next = skip_geo_trivia(source, static_cast<std::size_t>(parsed.ptr - source.data()));
                if (source.substr(next, 1) != ";")
                    reject("invalid dim assignment; expected a numeric value followed by ';'");
                assigned_units = value;
                position = next + 1U;
            }
        }
        if (identifier) {
            for (const auto word : forbidden)
                if (token == word) reject("external command or option " + std::string{token});
        }
        if (printing == PrintState::trailing) {
            if (token == ">") reject("Printf file redirection");
            if (token != ";") reject("incomplete Printf command");
            printing = PrintState::none;
        }
        if (printing == PrintState::opening) {
            if (token != "(") reject("incomplete Printf arguments");
            printing = PrintState::arguments;
            parentheses = 1U;
        } else if (printing == PrintState::arguments) {
            if (token == ";" || (identifier && token == "Printf")) reject("invalid nested Printf command");
            if (token == "(") ++parentheses;
            else if (token == ")" && --parentheses == 0U) printing = PrintState::trailing;
        }
        if (identifier && token == "Printf") printing = PrintState::opening;
    }
    if (printing != PrintState::none) reject("incomplete Printf command");
    if (has_dim_assignment) *has_dim_assignment = assigned_units.has_value();
    return assigned_units ? assigned_units : meters_per_unit;
}

// Compare the reader's units with the value Gmsh actually evaluated. This does
// not prohibit reassignment or compound operations, and never defines dim for
// historical comment-only scripts (which could change their geometry).
inline std::string native_geo_dim_check(std::string_view source) {
    bool assigned{};
    const auto dim = require_self_contained_geo(source, &assigned);
    if (!dim) return {};
    char number[64];
    const auto converted = std::to_chars(number, number + sizeof(number), *dim,
        std::chars_format::general, std::numeric_limits<double>::max_digits10);
    if (converted.ec != std::errc{}) throw std::runtime_error("cannot serialize GEO dim");
    auto script = std::string{"If (Exists(dim))\nIf (dim != "} +
        std::string{number, converted.ptr} + ")\nError(\"GEO dim disagrees with declared units\");\nEndIf\n";
    if (assigned) script += "Else\nError(\"GEO dim assignment did not define a value\");\n";
    return script + "EndIf\n";
}

} // namespace gds2geo::mesh::detail
