#include "gds2geo/io/file_read.hpp"

#include <algorithm>
#include <array>
#include <fstream>
#include <limits>
#include <utility>

namespace gds2geo::io {
namespace {

[[nodiscard]] WholeFileReadResult failure(
    WholeFileReadError error,
    std::uintmax_t observed_size = 0U,
    std::error_code system_error = {}) {
    return {
        {},
        error,
        system_error,
        observed_size,
    };
}

[[nodiscard]] ChunkedFileReadResult chunked_failure(
    WholeFileReadError error,
    std::uintmax_t observed_size = 0U,
    std::error_code system_error = {}) {
    return {
        error,
        system_error,
        observed_size,
    };
}

}  // namespace

WholeFileReadResult read_whole_file(
    const std::filesystem::path& path,
    std::optional<std::uintmax_t> maximum_size) {
    std::error_code size_error;
    const auto expected_size = std::filesystem::file_size(path, size_error);
    if (size_error) {
        return failure(WholeFileReadError::stat_failed, 0U, size_error);
    }
    if (maximum_size && expected_size > *maximum_size) {
        return failure(WholeFileReadError::size_limit_exceeded, expected_size);
    }

    std::vector<std::uint8_t> bytes;
    if (expected_size > static_cast<std::uintmax_t>(bytes.max_size()) ||
        expected_size >
            static_cast<std::uintmax_t>(std::numeric_limits<std::streamsize>::max())) {
        return failure(WholeFileReadError::process_size_exceeded, expected_size);
    }

    std::ifstream input{path, std::ios::binary};
    if (!input) {
        return failure(WholeFileReadError::open_failed, expected_size);
    }

    bytes.resize(static_cast<std::size_t>(expected_size));
    if (!bytes.empty()) {
        input.read(
            reinterpret_cast<char*>(bytes.data()),
            static_cast<std::streamsize>(bytes.size()));
        if (input.gcount() != static_cast<std::streamsize>(bytes.size())) {
            if (input.bad() || (!input.eof() && input.fail())) {
                return failure(WholeFileReadError::read_failed, expected_size);
            }
            return failure(WholeFileReadError::incomplete_or_changed, expected_size);
        }
        if (input.bad()) {
            return failure(WholeFileReadError::read_failed, expected_size);
        }
    }

    // Reading one byte beyond the size observed before allocation distinguishes
    // ordinary EOF from a file that grew between stat and read without ever
    // extending the allocated result beyond the configured limit.
    const auto trailing = input.peek();
    if (trailing != std::char_traits<char>::eof()) {
        return failure(WholeFileReadError::incomplete_or_changed, expected_size);
    }
    if (input.bad() || (!input.eof() && input.fail())) {
        return failure(WholeFileReadError::read_failed, expected_size);
    }

    std::error_code final_size_error;
    const auto final_size = std::filesystem::file_size(path, final_size_error);
    if (final_size_error) {
        return failure(
            WholeFileReadError::incomplete_or_changed,
            expected_size,
            final_size_error);
    }
    if (maximum_size && final_size > *maximum_size) {
        return failure(WholeFileReadError::size_limit_exceeded, final_size);
    }
    if (final_size != expected_size) {
        return failure(WholeFileReadError::incomplete_or_changed, final_size);
    }

    return {
        std::move(bytes),
        WholeFileReadError::none,
        {},
        expected_size,
    };
}

ChunkedFileReadResult read_file_chunks(
    const std::filesystem::path& path,
    const std::function<void(std::string_view)>& callback) {
    std::error_code size_error;
    const auto expected_size = std::filesystem::file_size(path, size_error);
    if (size_error) {
        return chunked_failure(WholeFileReadError::stat_failed, 0U, size_error);
    }

    std::ifstream input{path, std::ios::binary};
    if (!input) {
        return chunked_failure(WholeFileReadError::open_failed, expected_size);
    }

    std::array<char, 64U * 1024U> buffer{};
    std::uintmax_t consumed{};
    while (consumed < expected_size) {
        const auto chunk_size = static_cast<std::streamsize>(std::min(
            expected_size - consumed,
            static_cast<std::uintmax_t>(buffer.size())));
        input.read(buffer.data(), chunk_size);
        if (input.gcount() != chunk_size) {
            if (input.bad() || (!input.eof() && input.fail())) {
                return chunked_failure(WholeFileReadError::read_failed, expected_size);
            }
            return chunked_failure(WholeFileReadError::incomplete_or_changed, expected_size);
        }
        if (input.bad()) {
            return chunked_failure(WholeFileReadError::read_failed, expected_size);
        }
        consumed += static_cast<std::uintmax_t>(chunk_size);
        callback(std::string_view{buffer.data(), static_cast<std::size_t>(chunk_size)});
    }

    // Never consume unbounded growth after the initial stat. The final peek
    // and stat qualify the entire observed byte sequence after the callbacks.
    if (input.peek() != std::char_traits<char>::eof()) {
        return chunked_failure(WholeFileReadError::incomplete_or_changed, expected_size);
    }
    if (input.bad() || (!input.eof() && input.fail())) {
        return chunked_failure(WholeFileReadError::read_failed, expected_size);
    }

    std::error_code final_size_error;
    const auto final_size = std::filesystem::file_size(path, final_size_error);
    if (final_size_error) {
        return chunked_failure(
            WholeFileReadError::incomplete_or_changed, expected_size, final_size_error);
    }
    if (final_size != expected_size) {
        return chunked_failure(WholeFileReadError::incomplete_or_changed, final_size);
    }
    return {
        WholeFileReadError::none,
        {},
        consumed,
    };
}

}  // namespace gds2geo::io
