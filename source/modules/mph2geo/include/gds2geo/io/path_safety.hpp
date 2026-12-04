#pragma once

#include "gds2geo/io/path_text.hpp"

#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

namespace gds2geo::io {

// MinGW's symlink_status does not identify Windows directory junctions.
// Treat every reparse point as a redirection at publication/staging boundaries.
[[nodiscard]] inline bool is_link_or_reparse(
    const std::filesystem::path& path, std::error_code& error) {
    error.clear();
#ifdef _WIN32
    const auto attributes = GetFileAttributesW(path.c_str());
    if (attributes != INVALID_FILE_ATTRIBUTES)
        return (attributes & FILE_ATTRIBUTE_REPARSE_POINT) != 0U;
    const auto code = GetLastError();
    if (code != ERROR_FILE_NOT_FOUND && code != ERROR_PATH_NOT_FOUND)
        error = std::error_code(static_cast<int>(code), std::system_category());
#else
    const auto status = std::filesystem::symlink_status(path, error);
    if (status.type() == std::filesystem::file_type::not_found) error.clear();
    if (!error) return std::filesystem::is_symlink(status);
#endif
    return false;
}

inline void require_plain_path_chain(
    const std::filesystem::path& path, std::string_view context = "path") {
    std::error_code error;
    auto current = std::filesystem::absolute(path, error);
    if (error)
        throw std::filesystem::filesystem_error("cannot resolve " + std::string{context}, path, error);
    // Do not canonicalize: resolving a link would hide the component to reject.
    while (!current.empty()) {
        if (is_link_or_reparse(current, error))
            throw std::runtime_error(std::string{context} +
                " contains a symbolic link or reparse point: " + path_to_utf8(current));
        if (error)
            throw std::filesystem::filesystem_error("cannot inspect " + std::string{context}, current, error);
        const auto parent = current.parent_path();
        if (parent == current) break;
        current = parent;
    }
}

}  // namespace gds2geo::io
