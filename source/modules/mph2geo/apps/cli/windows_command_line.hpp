#pragma once

#include <string>

namespace gds2geo::cli {

// Escape one argv entry for the Windows C runtime's command line decoder.
inline std::wstring quote_argument(const std::wstring& text) {
    std::wstring quoted{L"\""};
    std::size_t slashes = 0;
    for (const auto character : text) {
        if (character == L'\\') { ++slashes; continue; }
        quoted.append(slashes * (character == L'"' ? 2U : 1U), L'\\');
        slashes = 0;
        if (character == L'"') quoted += L'\\';
        quoted += character;
    }
    quoted.append(2U * slashes, L'\\');
    quoted += L'"';
    return quoted;
}

}  // namespace gds2geo::cli
