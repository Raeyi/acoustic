#include "gds2geo/mph/runtime.hpp"

#include "runtime_payload.hpp"
#include "gds2geo/io/path_safety.hpp"
#include "gds2geo/io/pending.hpp"
#include "gds2geo/io/portable_filename.hpp"

#include <compressapi.h>

#include <algorithm>
#include <cstdint>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace gds2geo::mph {
namespace {

constexpr WORD runtime_resource = 601;
constexpr WORD raw_data_resource = 10;  // RT_RCDATA
constexpr std::string_view magic = "MPHRUN1\n";
constexpr std::size_t maximum_records = 50'000;
constexpr std::size_t maximum_path_size = 240;
constexpr std::size_t maximum_file_size = 256U * 1024U * 1024U;
constexpr std::size_t maximum_runtime_size = 512U * 1024U * 1024U;

[[noreturn]] void invalid(const char* reason) {
    throw std::runtime_error(std::string{"invalid embedded Python runtime: "} + reason);
}

std::string_view consume(std::string_view& remaining, std::size_t size) {
    if (size > remaining.size()) invalid("truncated archive");
    const auto value = remaining.substr(0, size);
    remaining.remove_prefix(size);
    return value;
}

std::uint32_t integer(std::string_view& remaining, std::size_t width) {
    std::uint32_t value = 0;
    unsigned shift = 0;
    for (const unsigned char byte : consume(remaining, width)) {
        value |= static_cast<std::uint32_t>(byte) << shift;
        shift += 8;
    }
    return value;
}

bool valid_path(std::string_view name) {
    const auto invalid_byte = [](const unsigned char byte) { return byte < 0x20 || byte >= 0x7f; };
    if (name.empty() || name.size() > maximum_path_size || name.back() == '/' ||
        name.find_first_of(R"(<>:"\|?*)") != std::string_view::npos ||
        std::any_of(name.begin(), name.end(), invalid_byte)) return false;

    while (!name.empty()) {
        const auto separator = name.find('/');
        const auto part = name.substr(0, separator);
        if (part.empty() || part.back() == '.' || part.back() == ' ' ||
            io::is_windows_device_name(io::path_from_utf8(part))) return false;
        if (separator == std::string_view::npos) break;
        name.remove_prefix(separator + 1U);
    }
    return true;
}

struct Record {
    std::string_view path;
    std::string_view stored;
    std::uint32_t expanded;
};

std::vector<Record> read_records(std::string_view remaining) {
    if (consume(remaining, magic.size()) != magic) invalid("unrecognized archive format");
    const auto count = integer(remaining, 4);
    if (count == 0U || count > maximum_records) invalid("invalid file count");
    std::vector<Record> records;
    records.reserve(count);
    std::set<std::string> names;
    std::size_t runtime_size = 0;
    bool has_python = false;
    for (std::size_t i = 0; i < count; ++i) {
        const auto path_length = integer(remaining, 2);
        const auto stored_length = integer(remaining, 4);
        const auto expanded_length = integer(remaining, 4);
        const auto name = consume(remaining, path_length);
        if (!valid_path(name)) invalid("unsafe file name");
        if (!names.insert(io::ascii_lower(std::string{name})).second) invalid("duplicate file name");
        if (expanded_length > maximum_file_size || expanded_length > maximum_runtime_size - runtime_size ||
            stored_length > expanded_length || (stored_length == 0U && expanded_length != 0U))
            invalid("invalid file size");
        runtime_size += expanded_length;
        has_python = has_python || (name == "python.exe" && expanded_length != 0U);
        records.push_back({name, consume(remaining, stored_length), expanded_length});
    }
    if (!remaining.empty()) invalid("extra bytes after the archive");
    if (!has_python) invalid("python.exe is missing");
    return records;
}

class RuntimeDecompressor {
public:
    RuntimeDecompressor() = default;
    RuntimeDecompressor(const RuntimeDecompressor&) = delete;
    RuntimeDecompressor& operator=(const RuntimeDecompressor&) = delete;
    ~RuntimeDecompressor() { if (handle_) CloseDecompressor(handle_); }

    std::string expand(const Record& record) {
        if (!handle_ && !CreateDecompressor(COMPRESS_ALGORITHM_XPRESS_HUFF, nullptr, &handle_))
            throw std::runtime_error("cannot initialize decompression for the embedded Python runtime");
        std::string result(record.expanded, '\0');
        SIZE_T size = 0;
        // The Windows API takes PVOID for its read-only compressed input.
        if (!Decompress(handle_, const_cast<char*>(record.stored.data()), record.stored.size(),
                        result.data(), result.size(), &size) || size != result.size())
            invalid("could not decompress a file to its declared size");
        return result;
    }

private:
    DECOMPRESSOR_HANDLE handle_{};
};

}  // namespace

std::filesystem::path detail::stage_runtime_payload(io::PendingBatch& work, std::string_view payload) {
    const auto records = read_records(payload);
    RuntimeDecompressor decoder;
    for (const auto& record : records) {
        const auto relative = std::filesystem::path{"runtime"} / io::path_from_utf8(record.path);
        // In particular, an 8.3 spelling must not be able to replace an
        // already extracted file. PendingBatch checks links and path chains.
        if (std::filesystem::exists(work.path_for(relative))) invalid("file path already exists");
        std::string expanded;
        auto data = record.stored;
        if (record.stored.size() != record.expanded) {
            expanded = decoder.expand(record);
            data = expanded;
        }
        const auto staged = work.stage_text(relative, data);
        if (!staged.succeeded) throw std::runtime_error("cannot stage embedded Python runtime: " + staged.error);
    }
    return work.path_for("runtime/python.exe");
}

std::optional<std::filesystem::path> stage_embedded_runtime(io::PendingBatch& work) {
    const auto module = GetModuleHandleW(nullptr);
    if (!module) throw std::runtime_error("cannot locate executable for the embedded Python runtime");
    const auto resource = FindResourceW(module, MAKEINTRESOURCEW(runtime_resource), MAKEINTRESOURCEW(raw_data_resource));
    if (!resource) {
        const auto error = GetLastError();
        if (error == ERROR_RESOURCE_DATA_NOT_FOUND || error == ERROR_RESOURCE_TYPE_NOT_FOUND ||
            error == ERROR_RESOURCE_NAME_NOT_FOUND) return std::nullopt;
        throw std::runtime_error("cannot locate embedded Python runtime resource (Windows error " +
                                 std::to_string(error) + ")");
    }
    const auto size = SizeofResource(module, resource);
    const auto loaded = LoadResource(module, resource);
    const auto* bytes = loaded ? static_cast<const char*>(LockResource(loaded)) : nullptr;
    if (!bytes || size == 0U) invalid("resource could not be read");
    return detail::stage_runtime_payload(work, {bytes, size});
}

}  // namespace gds2geo::mph
