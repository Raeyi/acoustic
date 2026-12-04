#pragma once

#include "gds2geo/io/path_identity.hpp"
#include "gds2geo/io/path_safety.hpp"
#include "gds2geo/io/process_mutex.hpp"

#include <algorithm>
#include <filesystem>
#include <stdexcept>
#include <vector>

namespace gds2geo::cli {

inline void require_shared_library_request(const std::filesystem::path& requested) {
    if (!requested.has_filename() || requested.filename() == "." || requested.filename() == ".." ||
        (requested.has_root_path() && !requested.is_absolute())) {
        throw std::invalid_argument("--materials-library must name an existing material library file");
    }
#ifdef _WIN32
    if (requested.relative_path().native().find(L':') != std::wstring::npos)
        throw std::invalid_argument("--materials-library must name a regular file, without a Windows stream name");
#endif
    io::require_plain_path_chain(requested, "shared material library path");
    if (!std::filesystem::is_regular_file(requested))
        throw std::invalid_argument("--materials-library must name an existing regular material library file");
}

// Use the actual MATDB-resolved spelling for historical archive names and
// publication. GDS2GEO filesystem helpers take the ordinary Windows path form.
[[nodiscard]] inline std::vector<std::filesystem::path> shared_material_library_paths(
    const std::filesystem::path& requested, const std::filesystem::path& actual_store_path) {
    require_shared_library_request(requested);
    auto library = actual_store_path;
#ifdef _WIN32
    auto native = library.native();
    if (native.compare(0, 8, L"\\\\?\\UNC\\") == 0) native = L"\\\\" + native.substr(8);
    else if (native.compare(0, 4, L"\\\\?\\") == 0) native.erase(0, 4);
    library = std::filesystem::path{native};
#endif
    if (!io::paths_refer_to_same_file(requested, library))
        throw std::runtime_error("shared material library moved during conversion");
    // A hard-link alias can acquire a different sibling lock for the same
    // library. Replacement would also leave that alias on an old revision.
    if (std::filesystem::hard_link_count(library) != 1U)
        throw std::runtime_error("shared material library must have only one hard link");

    const auto parent = library.parent_path();
    auto legacy_archive = library;
    legacy_archive += ".archive.json";
    auto library_lock = library;
    library_lock += ".lock";
    std::vector<std::filesystem::path> paths{
        library, parent / "archive.json", legacy_archive, library_lock, parent / "archive.json.lock"};
    for (const auto& path : paths) {
        io::require_plain_path_chain(path, "shared material library or sidecar");
        const auto status = std::filesystem::status(path);
        if (std::filesystem::exists(status) && !std::filesystem::is_regular_file(status))
            throw std::runtime_error("shared material library and sidecars must be regular files: " +
                                     io::path_to_utf8(path));
    }
    return paths;
}

inline void require_shared_library_outside_package(
    const std::vector<std::filesystem::path>& library_paths,
    const std::filesystem::path& directory) {
    const auto package = io::process_mutex_resource_path(directory);
    const auto library_directory = io::process_mutex_resource_path(library_paths.front().parent_path());
    if (std::mismatch(package.begin(), package.end(), library_directory.begin(), library_directory.end()).first == package.end())
        throw std::runtime_error("shared material library and sidecars must be outside each target output directory");

    // A library or reserved sidecar cannot also be an ancestor directory of a
    // target, including a prospective (still absent) lock or archive path.
    for (auto ancestor = package; ancestor != ancestor.root_path(); ancestor = ancestor.parent_path())
        for (const auto& file : library_paths)
            if (io::paths_refer_to_same_file(ancestor, library_directory / file.filename()))
                throw std::runtime_error("target output directory conflicts with the shared material library or sidecar");
}

}  // namespace gds2geo::cli
