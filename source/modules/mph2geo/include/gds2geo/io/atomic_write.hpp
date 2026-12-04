#pragma once

#include <filesystem>
#include <functional>
#include <ostream>
#include <string>
#include <string_view>

namespace gds2geo::io {

struct WriteResult {
    bool written{};
    std::string error;
};

using SingleStreamWriter = std::function<std::string(std::ostream&)>;
using SingleFileVerifier = std::function<std::string(const std::filesystem::path&)>;

// Close and validate the temporary stream before replacing the destination.
// A writer/verification failure preserves the previous output and removes only
// the temporary file reserved by this call.
// Unexpected exceptions propagate after that temporary file has been removed.
[[nodiscard]] WriteResult atomic_write_streamed(
    const std::filesystem::path& destination,
    const SingleStreamWriter& writer,
    const SingleFileVerifier& verifier = {});

[[nodiscard]] WriteResult atomic_write_text(
    const std::filesystem::path& destination,
    std::string_view content);

}  // namespace gds2geo::io
