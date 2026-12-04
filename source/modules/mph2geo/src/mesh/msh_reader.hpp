#pragma once

#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <vector>

namespace gds2geo::mesh::detail {

// These modes preserve the existing entry-point contracts. In particular,
// ports must retain node/element text for writing it back without trimming.
enum class ReadMode { validation, ports };

inline std::string_view trim(std::string_view text) {
    const auto first = text.find_first_not_of(" \t\r");
    if (first == std::string_view::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t\r") - first + 1U);
}

template <ReadMode mode>
[[noreturn]] void reader_error(const char* validation, const char* ports) {
    throw std::runtime_error(mode == ReadMode::validation ? validation : ports);
}

template <ReadMode mode> class Tokens {
public:
    explicit Tokens(std::string_view text) : remaining_(text) {}
    std::string_view next() {
        remaining_ = trim(remaining_);
        if (remaining_.empty()) reader_error<mode>(
            "missing field in MSH entry", "missing MSH field while adding ports");
        const auto token = remaining_.substr(0, remaining_.find_first_of(" \t\r"));
        remaining_.remove_prefix(token.size());
        return token;
    }
    template <class Integer> Integer integer() {
        const auto token = next();
        Integer value{};
        const auto parsed = std::from_chars(token.data(), token.data() + token.size(), value);
        if (parsed.ec != std::errc{} || parsed.ptr != token.data() + token.size())
            reader_error<mode>("invalid integer in MSH entry", "invalid MSH integer while adding ports");
        return value;
    }
    double number() {
        auto token = next();
        if (!token.empty() && token.front() == '+') token.remove_prefix(1);
        double value{};
        const auto parsed = std::from_chars(token.data(), token.data() + token.size(), value,
                                            std::chars_format::general);
        if (parsed.ec != std::errc{} || parsed.ptr != token.data() + token.size() || !std::isfinite(value))
            reader_error<mode>("invalid or non-finite coordinate in MSH entry",
                               "invalid MSH coordinate while adding ports");
        return value;
    }
    std::string_view rest() const { return trim(remaining_); }
    void finish() const {
        if (!rest().empty()) reader_error<mode>("extra fields in MSH entry", "extra MSH fields while adding ports");
    }
private:
    std::string_view remaining_;
};

template <ReadMode mode> class Lines {
public:
    explicit Lines(const std::filesystem::path& path,
                   std::uintmax_t byte_limit = 1024ULL * 1024ULL * 1024ULL,
                   std::size_t line_limit = 65'536U)
        : path_(path), limit_(byte_limit),
          input_(mode == ReadMode::ports ? std::ifstream(path, std::ios::binary) : std::ifstream{}),
          buffer_(line_limit + 2U) {
        std::error_code error;
        if constexpr (mode == ReadMode::validation) {
            if (!std::filesystem::is_regular_file(path, error) || error)
                throw std::runtime_error("mesh path is not a readable regular file");
            size_ = std::filesystem::file_size(path, error);
            if (error) throw std::runtime_error("cannot determine mesh file size");
            if (size_ > limit_) throw std::runtime_error("mesh file exceeds validation byte limit");
            input_.open(path, std::ios::binary);
            if (!input_) throw std::runtime_error("cannot open mesh file");
        } else {
            if (!input_ || !std::filesystem::is_regular_file(path, error) || error ||
                std::filesystem::file_size(path, error) > limit_ || error)
                throw std::runtime_error("port mesh must be a readable regular file no larger than 1 GiB");
        }
    }
    std::string_view next() {
        if (!read()) reader_error<mode>(
            "truncated mesh file", "truncated or oversized MSH line while adding ports");
        if constexpr (mode == ReadMode::validation) return trim(line_);
        auto text = line_;
        if (!text.empty() && text.back() == '\r') text.remove_suffix(1);
        return text;
    }
    void require(std::string_view expected) {
        if (next() != expected) throw std::runtime_error(
            std::string{mode == ReadMode::validation ? "expected MSH section marker " :
                "unexpected MSH section while adding ports: expected "} + std::string{expected});
    }
    // Only the MSH4.1 reader opts in. Metadata is absent for legacy files;
    // a consuming API, not the parser, supplies any legacy unit convention.
    void enable_unit_metadata() { unit_metadata_enabled_ = true; }
    std::optional<double> meters_per_unit() const { return meters_per_unit_; }
    // Call only at the header or after Elements, never within mesh data.
    std::string_view next_section() {
        auto marker = next();
        while (unit_metadata_enabled_ && marker == "$GDS2GEOUnits") {
            read_unit_metadata();
            marker = next();
        }
        return marker;
    }
    std::size_t count(std::size_t maximum, const char* section = "") {
        Tokens<mode> entry(next());
        using Count = std::conditional_t<mode == ReadMode::validation, std::uint64_t, std::size_t>;
        const auto value = entry.template integer<Count>();
        entry.finish();
        if (value > maximum) {
            if constexpr (mode == ReadMode::validation)
                throw std::runtime_error(std::string{section} + " count exceeds validation limit");
            else throw std::runtime_error("MSH resource count exceeds port-processing limit");
        }
        return static_cast<std::size_t>(value);
    }
    void finish() {
        if (unit_metadata_enabled_) {
            while (read()) {
                const auto marker = trim(line_);
                if (marker.empty()) continue;
                if (marker != "$GDS2GEOUnits")
                    throw std::runtime_error("unexpected section or trailing data in mesh");
                read_unit_metadata();
            }
        }
        if constexpr (mode == ReadMode::validation) {
            while (read()) if (!trim(line_).empty())
                throw std::runtime_error("unexpected section or trailing data in mesh");
            std::error_code error;
            const auto final_size = std::filesystem::file_size(path_, error);
            if (error || consumed_ != size_ || final_size != size_)
                throw std::runtime_error("mesh file size changed during validation");
        } else {
            // The ports entry point historically consumes trailing whitespace
            // character by character, without the validation mode's limits.
            char value{};
            while (input_.get(value)) if (value != ' ' && value != '\t' && value != '\r' && value != '\n')
                throw std::runtime_error("unexpected trailing MSH section while adding ports");
            if (input_.bad()) throw std::runtime_error("cannot finish reading port mesh");
        }
    }
    std::size_t line_number() const { return line_number_; }
    std::uintmax_t remaining_bytes() const { return consumed_ < size_ ? size_ - consumed_ : 0U; }

private:
    void read_unit_metadata() {
        if (meters_per_unit_) throw std::runtime_error("duplicate GDS2GEOUnits section");
        const auto assignment = [](std::string_view line, std::string_view key) {
            const auto equal = line.find('=');
            if (equal == std::string_view::npos || trim(line.substr(0, equal)) != key)
                throw std::runtime_error("invalid GDS2GEOUnits field: expected " + std::string{key});
            return Tokens<mode>{line.substr(equal + 1U)};
        };
        auto line = trim(next());
        if (trim(line.substr(0, line.find('='))) == "version") {
            auto version = assignment(line, "version");
            if (version.template integer<unsigned int>() != 1U)
                throw std::runtime_error("unsupported GDS2GEOUnits version");
            version.finish();
            line = trim(next());
        }
        auto dim = assignment(line, "dim");
        const auto value = dim.number();
        dim.finish();
        if (!(value > 0.0)) throw std::runtime_error("GDS2GEOUnits dim must be positive and finite");
        require("$EndGDS2GEOUnits");
        meters_per_unit_ = value;
    }
    bool read() {
        input_.getline(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
        const auto count = input_.gcount();
        if (input_.bad()) reader_error<mode>(
            "mesh file read failed", "truncated or oversized MSH line while adding ports");
        if (input_.fail() && !input_.eof()) reader_error<mode>(
            "mesh line exceeds validation line limit", "truncated or oversized MSH line while adding ports");
        if (count == 0 && input_.eof()) return false;
        const auto bytes = static_cast<std::uintmax_t>(count);
        if (bytes > limit_ - consumed_) reader_error<mode>(
            "mesh file exceeds validation byte limit", "port mesh exceeds 1 GiB");
        consumed_ += bytes;
        const auto length = static_cast<std::size_t>(count) - (input_.eof() ? 0U : 1U);
        if (length > buffer_.size() - 2U) reader_error<mode>(
            "mesh line exceeds validation line limit", "port mesh line exceeds 64 KiB");
        line_ = {buffer_.data(), length};
        ++line_number_;
        if constexpr (mode == ReadMode::validation) {
            if (line_.find('\0') != std::string_view::npos) throw std::runtime_error("NUL byte in ASCII mesh");
        }
        return true;
    }
    std::filesystem::path path_;
    std::uintmax_t limit_{};
    std::uintmax_t size_{};
    std::uintmax_t consumed_{};
    std::ifstream input_;
    std::vector<char> buffer_;
    std::string_view line_;
    std::size_t line_number_{};
    bool unit_metadata_enabled_{};
    std::optional<double> meters_per_unit_;
};

}  // namespace gds2geo::mesh::detail
