#pragma once

#include <cstdint>
#include <filesystem>
#include <functional>
#include <optional>
#include <string_view>
#include <system_error>
#include <vector>

namespace gds2geo::io {

enum class WholeFileReadError {
    none,
    stat_failed,
    size_limit_exceeded,
    process_size_exceeded,
    open_failed,
    incomplete_or_changed,
    read_failed,
};

struct WholeFileReadResult {
    std::vector<std::uint8_t> bytes;
    WholeFileReadError error{WholeFileReadError::none};
    std::error_code system_error;
    std::uintmax_t observed_size{};

    [[nodiscard]] bool succeeded() const noexcept {
        return error == WholeFileReadError::none;
    }

    [[nodiscard]] std::string_view as_string_view() const noexcept {
        if (bytes.empty()) {
            return {};
        }
        return {
            reinterpret_cast<const char*>(bytes.data()),
            bytes.size(),
        };
    }
};

// Reads the complete bytes of a file whose observed length remains unchanged
// during the operation. When maximum_size is present, the known size is checked
// before allocation and detected growth cannot silently bypass the limit. This
// is not synchronization against concurrent same-length rewrites. No product
// limit is implied when maximum_size is absent.
[[nodiscard]] WholeFileReadResult read_whole_file(
    const std::filesystem::path& path,
    std::optional<std::uintmax_t> maximum_size = std::nullopt);

struct ChunkedFileReadResult {
    WholeFileReadError error{WholeFileReadError::none};
    std::error_code system_error;
    std::uintmax_t observed_size{};

    [[nodiscard]] bool succeeded() const noexcept {
        return error == WholeFileReadError::none;
    }
};

// Reads a file in chunks of at most 64 KiB without a total-size memory limit.
// The callback's view is valid only during that call; empty files make no calls,
// and callback exceptions propagate unchanged. Consumers must check the final
// result even after receiving chunks: short reads, growth, and a changed final
// length fail. As with read_whole_file(), concurrent same-length rewrites are
// outside the contract.
[[nodiscard]] ChunkedFileReadResult read_file_chunks(
    const std::filesystem::path& path,
    const std::function<void(std::string_view)>& callback);

}  // namespace gds2geo::io
