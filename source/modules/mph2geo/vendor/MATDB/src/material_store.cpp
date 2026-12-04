#include "matdb/material_store.hpp"
#include "portable_json.hpp"

#include <algorithm>
#include <limits>
#include <set>
#include <string_view>
#include <tuple>
#include <utility>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

#include <memory>
#endif

namespace matdb {
namespace {

using Json = nlohmann::json;
using Archive = std::set<MaterialId>;

constexpr char archive_filename[] = "archive.json";
constexpr int archive_schema_version = 1;
constexpr int keyed_archive_schema_version = 2;

#ifdef _WIN32
[[noreturn]] void fail_windows(DWORD error, std::string_view message) {
    throw std::runtime_error(std::string(message) + " (Windows error " + std::to_string(error) + ")");
}
#endif

std::filesystem::path resolve_library_path(const std::filesystem::path& path) {
#ifdef _WIN32
    // The MinGW filesystem implementation can retain a file symlink in its
    // canonical path. Resolve using the opened target before naming siblings.
    const auto handle = CreateFileW(path.c_str(), FILE_READ_ATTRIBUTES,
        FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE, nullptr,
        OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (handle == INVALID_HANDLE_VALUE) {
        const auto error = GetLastError();
        fail_windows(error, "cannot open materials library: " + path.u8string());
    }
    const std::unique_ptr<void, decltype(&CloseHandle)> file(handle, CloseHandle);
    if (GetFileType(file.get()) != FILE_TYPE_DISK) {
        throw std::invalid_argument("materials library path must name a regular file");
    }
    constexpr DWORD flags = FILE_NAME_NORMALIZED | VOLUME_NAME_DOS;
    const auto size = GetFinalPathNameByHandleW(file.get(), nullptr, 0, flags);
    if (size == 0) fail_windows(GetLastError(), "cannot resolve materials library path");
    std::wstring filename(size, L'\0');
    const auto length = GetFinalPathNameByHandleW(file.get(), filename.data(), size, flags);
    if (length == 0) fail_windows(GetLastError(), "cannot resolve materials library path");
    if (length >= size) throw std::runtime_error("materials library path changed while resolving it");
    filename.resize(length);
    return std::filesystem::path(std::move(filename));
#else
    return std::filesystem::canonical(path);
#endif
}

bool archive_file_exists(const std::filesystem::path& path) {
#ifdef _WIN32
    const auto attributes = GetFileAttributesW(path.c_str());
    if (attributes == INVALID_FILE_ATTRIBUTES) {
        const auto error = GetLastError();
        if (error == ERROR_FILE_NOT_FOUND || error == ERROR_PATH_NOT_FOUND) return false;
        fail_windows(error, "cannot inspect material archive: " + path.u8string());
    }
    if ((attributes & (FILE_ATTRIBUTE_DIRECTORY | FILE_ATTRIBUTE_REPARSE_POINT)) != 0) {
        throw std::runtime_error("material archive must be a regular file");
    }
#else
    const auto status = std::filesystem::symlink_status(path);
    if (status.type() == std::filesystem::file_type::not_found) return false;
    if (!std::filesystem::is_regular_file(status)) {
        throw std::runtime_error("material archive must be a regular file");
    }
#endif
    return true;
}

const std::filesystem::path& checked_archive_path(const std::filesystem::path& path) {
    // Reject a symlink before the lock can resolve it to another directory.
    archive_file_exists(path);
    return path;
}

std::optional<Json> read_archive_document(const std::filesystem::path& path) {
    if (!archive_file_exists(path)) return std::nullopt;
    auto document = detail::read_json_document(path);
    if (!document.is_object() || document.size() != 2 ||
        !document.contains("schemaVersion") || !document.at("schemaVersion").is_number_integer()) {
        throw std::invalid_argument("invalid material archive format: " + path.u8string());
    }
    return document;
}

Archive parse_archived_ids(const Json& ids) {
    if (!ids.is_array()) throw std::invalid_argument("archived material IDs must be an array");
    if (ids.size() > detail::maximum_materials) {
        throw std::invalid_argument("too many entries in material archive");
    }

    Archive archive;
    for (const auto& value : ids) {
        if (!value.is_number_integer() ||
            (value.is_number_unsigned() ? value.get<MaterialId>() == 0 :
                                         value.get<std::int64_t>() <= 0)) {
            throw std::invalid_argument("archived material ID must be a positive integer");
        }
        if (!archive.insert(value.get<MaterialId>()).second) {
            throw std::invalid_argument("duplicate archived material ID");
        }
    }
    return archive;
}

struct ArchiveState {
    Archive ids;
    bool has_other_libraries = false;
};

bool is_flat_archive(const Json& document) {
    return document.at("schemaVersion") == archive_schema_version && document.contains("archivedIds");
}

ArchiveState read_directory_archive(const std::filesystem::path& library_path,
                                    const std::filesystem::path& archive_path) {
    const auto document = read_archive_document(archive_path);
    if (!document) return {};
    if (is_flat_archive(*document)) return {parse_archived_ids(document->at("archivedIds"))};
    if (document->at("schemaVersion") != keyed_archive_schema_version || !document->contains("libraries")) {
        throw std::invalid_argument("invalid material archive format: " + archive_path.u8string());
    }

    const auto& libraries = document->at("libraries");
    if (!libraries.is_object()) throw std::invalid_argument("material archive libraries must be an object");
    const auto ids = libraries.find(library_path.filename().u8string());
    if (ids == libraries.end()) return {{}, !libraries.empty()};
    return {parse_archived_ids(*ids), libraries.size() > 1};
}

ArchiveState read_archive(const std::filesystem::path& library_path, const std::filesystem::path& archive_path) {
    auto archive = read_directory_archive(library_path, archive_path);
    auto legacy_path = library_path;
    legacy_path += ".archive.json";
    if (const auto legacy = read_archive_document(legacy_path)) {
        if (!is_flat_archive(*legacy)) {
            throw std::invalid_argument("invalid material archive format: " + legacy_path.u8string());
        }
        archive.ids.merge(parse_archived_ids(legacy->at("archivedIds")));
    }
    return archive;
}

void validate_archive(const Archive& archive, const MaterialLibrary& library) {
    if (archive.empty()) return;
    const auto resolved = std::count_if(library.materials.begin(), library.materials.end(),
        [&](const auto& material) { return archive.count(material.id) != 0; });
    if (static_cast<std::size_t>(resolved) != archive.size()) {
        throw std::invalid_argument("material archive references an unknown material ID");
    }
}

unsigned char fold_ascii(unsigned char character) {
    if (character >= 'A' && character <= 'Z') {
        return static_cast<unsigned char>(character + ('a' - 'A'));
    }
    return character;
}

bool contains_name(std::string_view name, std::string_view keyword) {
    return std::search(name.begin(), name.end(), keyword.begin(), keyword.end(),
        [](unsigned char left, unsigned char right) {
            return fold_ascii(left) == fold_ascii(right);
        }) != name.end();
}

bool same_property(const MaterialProperty& left, const MaterialProperty& right) {
    if (std::tie(left.unit, left.model, left.valid_min_k, left.valid_max_k) !=
        std::tie(right.unit, right.model, right.valid_min_k, right.valid_max_k)) {
        return false;
    }
    if (left.model == PropertyModel::Constant) {
        return left.xyz_value == right.xyz_value && (left.xyz_value || left.value == right.value);
    }
    return std::tie(left.coefficients, left.fit_offset_k, left.fit_scale_k) ==
           std::tie(right.coefficients, right.fit_offset_k, right.fit_scale_k);
}

bool same_optical(const std::optional<OpticalModel>& left, const std::optional<OpticalModel>& right) {
    if (!left || !right) return left.has_value() == right.has_value();
    return std::tie(left->n, left->kappa, left->validity.kind, left->validity.vacuum_wavelength_min_m,
                    left->validity.vacuum_wavelength_max_m, left->lossless_approximation) ==
           std::tie(right->n, right->kappa, right->validity.kind, right->validity.vacuum_wavelength_min_m,
                    right->validity.vacuum_wavelength_max_m, right->lossless_approximation);
}

bool same_physics(const MaterialDefinition& left, const MaterialDefinition& right) {
    // The ordered maps compare exactly the attributes present on both sides.
    // Samples and optical provenance are retained metadata.
    return left.properties.size() == right.properties.size() &&
           same_optical(left.optical, right.optical) &&
           std::equal(left.properties.begin(), left.properties.end(), right.properties.begin(),
               [](const auto& a, const auto& b) {
                   return a.first == b.first && same_property(a.second, b.second);
               });
}

bool same_samples(const std::optional<std::vector<TemperatureSample>>& left,
                  const std::optional<std::vector<TemperatureSample>>& right) {
    if (!left || !right) return left.has_value() == right.has_value();
    return std::equal(left->begin(), left->end(), right->begin(), right->end(),
        [](const auto& a, const auto& b) {
            return a.temperature_k == b.temperature_k && a.value == b.value;
        });
}

// This comparison follows same_physics, which matched the property keys and
// established whether both definitions have an optical model.
bool same_metadata(const MaterialDefinition& left, const MaterialDefinition& right) {
    if (left.name != right.name) return false;
    if (left.optical && std::tie(left.optical->source, left.optical->source_sha256) !=
                        std::tie(right.optical->source, right.optical->source_sha256)) {
        return false;
    }
    return std::equal(left.properties.begin(), left.properties.end(), right.properties.begin(),
        [](const auto& a, const auto& b) {
            return same_samples(a.second.samples, b.second.samples);
        });
}

struct Snapshot {
    MaterialLibrary library;
    ArchiveState archive;
};

// All mutations use this snapshot after acquiring the library's writer lock.
Snapshot load_locked(const std::filesystem::path& path, const std::filesystem::path& archive_path) {
    Snapshot snapshot{load_materials(path), read_archive(path, archive_path)};
    validate_archive(snapshot.archive.ids, snapshot.library);
    return snapshot;
}

void validate_candidate(MaterialDefinition& material) {
    material.id = 1;
    material.validate();
}

MaterialId find_or_append(Snapshot& snapshot, MaterialDefinition material) {
    MaterialId highest_id = 0;
    MaterialId match = 0;
    for (const auto& stored : snapshot.library.materials) {
        highest_id = std::max(highest_id, stored.id);
        if ((match == 0 || stored.id < match) && snapshot.archive.ids.count(stored.id) == 0 &&
            same_physics(stored, material)) {
            match = stored.id;
        }
    }
    if (match != 0) return match;
    if (highest_id == std::numeric_limits<MaterialId>::max()) {
        throw std::overflow_error("material ID space is exhausted");
    }
    if (snapshot.library.materials.size() >= detail::maximum_materials) {
        throw std::invalid_argument("too many material definitions");
    }

    material.id = highest_id + 1;
    snapshot.library.materials.push_back(std::move(material));
    return highest_id + 1;
}

MaterialId find_or_append_and_save(Snapshot& snapshot, MaterialDefinition material,
                                   const std::filesystem::path& path) {
    const auto original_size = snapshot.library.materials.size();
    const auto id = find_or_append(snapshot, std::move(material));
    if (snapshot.library.materials.size() != original_size) save_materials(snapshot.library, path);
    return id;
}

} // namespace

MaterialStore::MaterialStore(const std::filesystem::path& path) {
    if (path.empty() || path.filename().empty() || path.filename() == "." || path.filename() == "..") {
        throw std::invalid_argument("materials library path must name an existing file");
    }
    path_ = resolve_library_path(path);
    if (!std::filesystem::is_regular_file(path_)) {
        throw std::invalid_argument("materials library path must name a regular file");
    }
    auto filename = path_.filename().u8string();
#ifdef _WIN32
    std::transform(filename.begin(), filename.end(), filename.begin(), fold_ascii);
#endif
    if (filename == archive_filename || filename == "archive.json.lock") {
        throw std::invalid_argument("materials library filename is reserved for the material archive");
    }
    archive_path_ = path_.parent_path() / archive_filename;
}

MaterialStore::PendingBatch::PendingBatch(const std::filesystem::path& path,
                                          const std::filesystem::path& archive_path,
                                          std::vector<MaterialDefinition> materials)
    : library_lock_(path), archive_lock_(checked_archive_path(archive_path)) {
    auto snapshot = load_locked(path, archive_path);
    const auto original_size = snapshot.library.materials.size();
    ids_.reserve(materials.size());
    for (auto& material : materials) ids_.push_back(find_or_append(snapshot, std::move(material)));
    changed_ = snapshot.library.materials.size() != original_size;
    library_ = std::move(snapshot.library);
}

MaterialStore::PendingBatch MaterialStore::stage_find_or_add(std::vector<MaterialDefinition> materials) const {
    for (auto& material : materials) validate_candidate(material);
    return PendingBatch(path_, archive_path_, std::move(materials));
}

MaterialLibrary MaterialStore::query(std::optional<MaterialId> id,
                                     const std::optional<std::string>& name) const {
    if (id && name) throw std::invalid_argument("choose one material filter");
    if (id && *id == 0) throw std::invalid_argument("material ID must be positive");

    // An archive update changes only the sidecar and grows this set. Read it
    // on both sides of the library read to obtain a consistent pair without
    // taking a writer lock or requiring a writable library directory.
    auto archive_before = read_archive(path_, archive_path_).ids;
    constexpr int maximum_attempts = 4;
    for (int attempt = 0; attempt < maximum_attempts; ++attempt) {
        auto library = load_materials(path_);
        auto archive_after = read_archive(path_, archive_path_).ids;
        if (archive_before == archive_after) {
            validate_archive(archive_after, library);
            auto& materials = library.materials;
            materials.erase(std::remove_if(materials.begin(), materials.end(), [&](const auto& material) {
                if (id) return material.id != *id;
                return archive_after.count(material.id) != 0 || (name && !contains_name(material.name, *name));
            }), materials.end());
            return library;
        }
        archive_before = std::move(archive_after);
    }
    throw std::runtime_error("material archive changed during query; retry the command");
}

MaterialId MaterialStore::find_or_add(MaterialDefinition material) const {
    validate_candidate(material);
    const DatabaseWriteLock lock(path_);
    auto snapshot = load_locked(path_, archive_path_);
    return find_or_append_and_save(snapshot, std::move(material), path_);
}

MaterialId MaterialStore::update(MaterialId id, MaterialDefinition material) const {
    material.id = id;
    material.validate();
    const DatabaseWriteLock lock(path_);
    auto snapshot = load_locked(path_, archive_path_);
    auto& materials = snapshot.library.materials;
    const auto current = std::find_if(materials.begin(), materials.end(),
        [id](const auto& definition) { return definition.id == id; });
    if (current == materials.end()) throw std::invalid_argument("unknown material ID");
    if (snapshot.archive.ids.count(id) != 0) throw std::invalid_argument("archived material cannot be updated");

    if (same_physics(*current, material)) {
        if (!same_metadata(*current, material)) {
            *current = std::move(material);
            save_materials(snapshot.library, path_);
        }
        return id;
    }
    return find_or_append_and_save(snapshot, std::move(material), path_);
}

void MaterialStore::archive(MaterialId id) const {
    const DatabaseWriteLock lock(path_);
    const DatabaseWriteLock archive_lock(checked_archive_path(archive_path_));
    auto snapshot = load_locked(path_, archive_path_);
    if (!snapshot.library.find(id)) throw std::invalid_argument("unknown material ID");
    if (snapshot.archive.ids.insert(id).second) {
        if (snapshot.archive.has_other_libraries) {
            throw std::invalid_argument(
                "cannot write a flat material archive while archive.json has entries for other libraries; "
                "move each library with its archive data to a separate directory");
        }
        detail::write_json_document({{"schemaVersion", archive_schema_version},
                                     {"archivedIds", snapshot.archive.ids}}, archive_path_);
    }
}

} // namespace matdb
