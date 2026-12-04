#include "gds2geo/crypto/sha256.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <locale>
#include <sstream>
#include <string>

namespace gds2geo::crypto {
namespace {

// SHA-256 uses only rotation counts in the range 1..31.
[[nodiscard]] constexpr std::uint32_t rotate_right(std::uint32_t value, unsigned int count) noexcept {
    return (value >> count) | (value << (32U - count));
}

constexpr std::array<std::uint32_t, 64> round_constants{
    0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U, 0x3956c25bU, 0x59f111f1U,
    0x923f82a4U, 0xab1c5ed5U, 0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U,
    0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U, 0xe49b69c1U, 0xefbe4786U,
    0x0fc19dc6U, 0x240ca1ccU, 0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
    0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U, 0xc6e00bf3U, 0xd5a79147U,
    0x06ca6351U, 0x14292967U, 0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U,
    0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U, 0xa2bfe8a1U, 0xa81a664bU,
    0xc24b8b70U, 0xc76c51a3U, 0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
    0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U, 0x391c0cb3U, 0x4ed8aa4aU,
    0x5b9cca4fU, 0x682e6ff3U, 0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U,
    0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U,
};

}  // namespace

void Sha256::update(std::string_view input) {
    if (input.empty()) {
        return;
    }
    total_bytes_ += static_cast<std::uint64_t>(input.size());
    auto bytes = reinterpret_cast<const std::uint8_t*>(input.data());
    auto remaining = input.size();

    if (buffer_size_ != 0U) {
        const auto count = std::min(buffer_.size() - buffer_size_, remaining);
        std::copy_n(bytes, count, buffer_.data() + buffer_size_);
        buffer_size_ += count;
        bytes += count;
        remaining -= count;
        if (buffer_size_ == buffer_.size()) {
            transform(buffer_.data());
            buffer_size_ = 0U;
        }
    }

    while (remaining >= buffer_.size()) {
        transform(bytes);
        bytes += buffer_.size();
        remaining -= buffer_.size();
    }
    if (remaining != 0U) {
        std::copy_n(bytes, remaining, buffer_.begin());
        buffer_size_ = remaining;
    }
}

std::string Sha256::finish() {
    const auto bit_length = total_bytes_ * 8U;
    buffer_[buffer_size_++] = 0x80U;
    if (buffer_size_ > 56U) {
        std::fill(
            buffer_.data() + buffer_size_,
            buffer_.data() + buffer_.size(),
            std::uint8_t{0});
        transform(buffer_.data());
        buffer_size_ = 0U;
    }
    std::fill(
        buffer_.data() + buffer_size_,
        buffer_.data() + 56U,
        std::uint8_t{0});
    for (std::size_t index = 0; index < 8U; ++index) {
        const auto shift = 56U - index * 8U;
        buffer_[56U + index] =
            static_cast<std::uint8_t>((bit_length >> shift) & 0xffU);
    }
    transform(buffer_.data());

    std::ostringstream output;
    output.imbue(std::locale::classic());
    output << std::hex << std::setfill('0');
    for (const auto word : state_) {
        output << std::setw(8) << word;
    }
    return output.str();
}

void Sha256::transform(const std::uint8_t* block) {
    std::array<std::uint32_t, 64> words{};
    for (std::size_t index = 0; index < 16U; ++index) {
        const auto base = index * 4U;
        words[index] = (static_cast<std::uint32_t>(block[base]) << 24U) |
                       (static_cast<std::uint32_t>(block[base + 1U]) << 16U) |
                       (static_cast<std::uint32_t>(block[base + 2U]) << 8U) |
                       static_cast<std::uint32_t>(block[base + 3U]);
    }
    for (std::size_t index = 16U; index < 64U; ++index) {
        const auto s0 = rotate_right(words[index - 15U], 7) ^
                        rotate_right(words[index - 15U], 18) ^
                        (words[index - 15U] >> 3U);
        const auto s1 = rotate_right(words[index - 2U], 17) ^
                        rotate_right(words[index - 2U], 19) ^
                        (words[index - 2U] >> 10U);
        words[index] = words[index - 16U] + s0 + words[index - 7U] + s1;
    }

    auto a = state_[0];
    auto b = state_[1];
    auto c = state_[2];
    auto d = state_[3];
    auto e = state_[4];
    auto f = state_[5];
    auto g = state_[6];
    auto h = state_[7];
    for (std::size_t index = 0; index < 64U; ++index) {
        const auto sigma1 = rotate_right(e, 6) ^ rotate_right(e, 11) ^ rotate_right(e, 25);
        const auto choose = (e & f) ^ (~e & g);
        const auto temporary1 = h + sigma1 + choose + round_constants[index] + words[index];
        const auto sigma0 = rotate_right(a, 2) ^ rotate_right(a, 13) ^ rotate_right(a, 22);
        const auto majority = (a & b) ^ (a & c) ^ (b & c);
        const auto temporary2 = sigma0 + majority;
        h = g;
        g = f;
        f = e;
        e = d + temporary1;
        d = c;
        c = b;
        b = a;
        a = temporary1 + temporary2;
    }
    state_[0] += a;
    state_[1] += b;
    state_[2] += c;
    state_[3] += d;
    state_[4] += e;
    state_[5] += f;
    state_[6] += g;
    state_[7] += h;
}

std::string sha256_hex(std::string_view bytes) {
    Sha256 digest;
    digest.update(bytes);
    return digest.finish();
}

std::optional<std::string> sha256_file(
    const std::filesystem::path& path,
    std::string& error) {
    std::ifstream input{path, std::ios::binary};
    if (!input) {
        error = "cannot open file";
        return std::nullopt;
    }
    Sha256 digest;
    std::array<char, 64U * 1024U> buffer{};
    while (input) {
        input.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
        const auto count = input.gcount();
        if (count > 0) {
            digest.update(std::string_view(buffer.data(), static_cast<std::size_t>(count)));
        }
    }
    if (!input.eof() && input.fail()) {
        error = "failed while reading file";
        return std::nullopt;
    }
    return digest.finish();
}

}  // namespace gds2geo::crypto
