#include "file_write_support.hpp"
#include "gds2geo/io/path_text.hpp"

#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <system_error>
#include <utility>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

namespace gds2geo::io::detail {
namespace {

enum class ExactPathType {
    missing,
    regular,
    other,
    error,
};

struct ExactPathStatus {
    ExactPathType type{ExactPathType::error};
    std::error_code error;
};

[[nodiscard]] ExactPathStatus inspect_exact_path(
    const std::filesystem::path& path) {
#ifdef _WIN32
    // MinGW's filesystem status can follow native reparse-point links. Inspect
    // the directory entry itself so no link can enter replacement or cleanup.
    const auto attributes = GetFileAttributesW(path.c_str());
    if (attributes == INVALID_FILE_ATTRIBUTES) {
        const auto native_error = GetLastError();
        if (native_error == ERROR_FILE_NOT_FOUND ||
            native_error == ERROR_PATH_NOT_FOUND) {
            return {ExactPathType::missing, {}};
        }
        return {
            ExactPathType::error,
            std::error_code{
                static_cast<int>(native_error),
                std::system_category()},
        };
    }
    if ((attributes & (FILE_ATTRIBUTE_DIRECTORY | FILE_ATTRIBUTE_REPARSE_POINT |
                       FILE_ATTRIBUTE_DEVICE)) != 0U) {
        return {ExactPathType::other, {}};
    }
    return {ExactPathType::regular, {}};
#else
    std::error_code error;
    const auto status = std::filesystem::symlink_status(path, error);
    if (status.type() == std::filesystem::file_type::not_found) {
        return {ExactPathType::missing, {}};
    }
    if (error) {
        return {ExactPathType::error, error};
    }
    return {
        std::filesystem::is_regular_file(status)
                    ? ExactPathType::regular
                    : ExactPathType::other,
        {},
    };
#endif
}

}  // namespace

std::string quoted_path(const std::filesystem::path& path) {
    std::error_code error;
    const auto absolute = std::filesystem::absolute(path, error);
    return "'" + path_to_utf8(error ? path : absolute) + "'";
}

std::string exception_message(const std::exception_ptr& exception) {
    try {
        std::rethrow_exception(exception);
    } catch (const std::exception& error) {
        return error.what();
    } catch (...) {
        return "non-standard exception";
    }
}

DestinationInspection inspect_destination(
    const std::filesystem::path& destination,
    std::string_view label) {
    const auto status = inspect_exact_path(destination);
    if (status.type == ExactPathType::missing) {
        return {};
    }
    if (status.type == ExactPathType::error) {
        return {
            false,
            "cannot inspect existing " + std::string{label} +
                     " destination: " + status.error.message(),
        };
    }
    if (status.type != ExactPathType::regular) {
        return {
            false,
            "existing " + std::string{label} +
                     " destination is not a regular file",
        };
    }
    return {true, {}};
}

std::mt19937_64 make_path_generator() {
    const auto seed = static_cast<std::uint64_t>(
        std::chrono::high_resolution_clock::now().time_since_epoch().count());
    return std::mt19937_64{seed ^ static_cast<std::uint64_t>(std::random_device{}())};
}

std::filesystem::path unique_sibling(
    const std::filesystem::path& destination,
    std::string_view marker,
    std::mt19937_64& generator) {
    for (int attempt = 0; attempt < 32; ++attempt) {
        std::ostringstream suffix;
        suffix << marker << std::hex << generator();
        auto candidate = destination;
        candidate += suffix.str();
        // A valid final basename may already occupy all 255 filesystem units.
        // Keep the random sibling in the same directory for atomic replacement.
        if (candidate.filename().native().size() > 255U)
            candidate = destination.parent_path() / ("gds2geo" + suffix.str());

        const auto status = inspect_exact_path(candidate);
        if (status.type == ExactPathType::missing) {
            return candidate;
        }
        if (status.type == ExactPathType::error) {
            return {};
        }
    }
    return {};
}

StreamWriteResult write_stream_file(
    const std::filesystem::path& path,
    const StreamWriter& writer) {
    std::ofstream output{path, std::ios::binary | std::ios::trunc};
    if (!output) {
        return {StreamWriteFailure::create, {}};
    }
    auto writer_error = writer(output);
    if (!writer_error.empty()) {
        output.close();
        return {
            StreamWriteFailure::producer,
            std::move(writer_error),
        };
    }
    output.flush();
    if (!output) {
        output.close();
        return {StreamWriteFailure::write, {}};
    }
    output.close();
    if (!output) {
        return {StreamWriteFailure::close, {}};
    }
    return {};
}

std::string replace_file(
    const std::filesystem::path& source,
    const std::filesystem::path& destination) {
#ifdef _WIN32
    if (MoveFileExW(
            source.c_str(),
            destination.c_str(),
            MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH) == 0) {
        return std::system_category().message(static_cast<int>(GetLastError()));
    }
    return {};
#else
    if (std::rename(source.c_str(), destination.c_str()) != 0) {
        return std::generic_category().message(errno);
    }
    return {};
#endif
}

void remove_exact(const std::filesystem::path& path) noexcept {
    if (path.empty()) {
        return;
    }
    std::error_code error;
    std::filesystem::remove(path, error);
}

}  // namespace gds2geo::io::detail
