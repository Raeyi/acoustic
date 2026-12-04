#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>

namespace gds2geo::crypto {

class Sha256 final {
public:
    void update(std::string_view input);

    // Finalizes this digest once and returns its lowercase hexadecimal value.
    // Do not call update() or finish() again after finalization.
    [[nodiscard]] std::string finish();

private:
    void transform(const std::uint8_t* block);

    std::array<std::uint32_t, 8> state_{
        0x6a09e667U,
        0xbb67ae85U,
        0x3c6ef372U,
        0xa54ff53aU,
        0x510e527fU,
        0x9b05688cU,
        0x1f83d9abU,
        0x5be0cd19U,
    };
    std::array<std::uint8_t, 64> buffer_{};
    std::size_t buffer_size_{};
    std::uint64_t total_bytes_{};
};

[[nodiscard]] std::string sha256_hex(std::string_view bytes);
[[nodiscard]] std::optional<std::string> sha256_file(
    const std::filesystem::path& path,
    std::string& error);

}  // namespace gds2geo::crypto
