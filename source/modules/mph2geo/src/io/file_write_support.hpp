#pragma once

#include <exception>
#include <filesystem>
#include <functional>
#include <ostream>
#include <random>
#include <string>
#include <string_view>
#include <system_error>

namespace gds2geo::io::detail {

[[nodiscard]] std::string quoted_path(const std::filesystem::path& path);
[[nodiscard]] std::string exception_message(const std::exception_ptr& exception);

// Capture operation failures without formatting diagnostics until all files
// have had their recovery attempt, even when a fault callback throws.
struct RecoveryOperation {
    std::error_code error;
    std::string injected_error;
    std::exception_ptr exception;

    [[nodiscard]] bool failed() const noexcept {
        return static_cast<bool>(error) || !injected_error.empty() || exception != nullptr;
    }

    [[nodiscard]] std::string message() const {
        if (exception) {
            return "exception: " + exception_message(exception);
        }
        return injected_error.empty() ? error.message() : injected_error;
    }
};

template <typename Injector, typename... Args>
[[nodiscard]] std::string injected(const Injector& injector, Args... args) {
    if (!injector) {
        return {};
    }
    const auto message = injector(args...);
    return message ? *message : std::string{};
}

template <typename Injector, typename Operation, typename... Args>
[[nodiscard]] RecoveryOperation attempt_recovery(
    const Injector& injector, Operation&& operation, Args... args) noexcept {
    RecoveryOperation result;
    try {
        result.injected_error = injected(injector, args...);
        if (result.injected_error.empty()) {
            operation(result.error);
        }
    } catch (...) {
        result.exception = std::current_exception();
    }
    return result;
}

using StreamWriter = std::function<std::string(std::ostream& output)>;

struct DestinationInspection {
    bool exists{};
    std::string error;
};

enum class StreamWriteFailure {
    none,
    create,
    producer,
    write,
    close,
};

struct StreamWriteResult {
    StreamWriteFailure failure{StreamWriteFailure::none};
    std::string producer_error;

    [[nodiscard]] bool succeeded() const noexcept {
        return failure == StreamWriteFailure::none;
    }
};

[[nodiscard]] DestinationInspection inspect_destination(
    const std::filesystem::path& destination,
    std::string_view label);

[[nodiscard]] std::mt19937_64 make_path_generator();

[[nodiscard]] std::filesystem::path unique_sibling(
    const std::filesystem::path& destination,
    std::string_view marker,
    std::mt19937_64& generator);

[[nodiscard]] StreamWriteResult write_stream_file(
    const std::filesystem::path& path,
    const StreamWriter& writer);

[[nodiscard]] std::string replace_file(
    const std::filesystem::path& source,
    const std::filesystem::path& destination);

void remove_exact(const std::filesystem::path& path) noexcept;

}  // namespace gds2geo::io::detail
