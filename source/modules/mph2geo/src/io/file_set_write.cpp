#include "gds2geo/io/file_set_write.hpp"
#include "gds2geo/io/path_identity.hpp"
#include "gds2geo/io/path_safety.hpp"
#include "gds2geo/io/file_read.hpp"
#include "gds2geo/crypto/sha256.hpp"
#include "gds2geo/detail/json_duplicate_keys.hpp"
#include "file_write_support.hpp"

#include <nlohmann/json.hpp>

#include <array>
#include <cerrno>
#include <exception>
#include <fstream>
#include <algorithm>
#include <set>
#include <stdexcept>
#include <utility>

#ifndef _WIN32
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#endif

namespace gds2geo::io {
namespace {

using detail::RecoveryOperation;
using detail::attempt_recovery;
using detail::exception_message;
using detail::injected;
using detail::quoted_path;

struct DirectoryIdentity {
#ifdef _WIN32
    DWORD volume{};
    DWORD index_high{};
    DWORD index_low{};
#else
    dev_t device{};
    ino_t inode{};
#endif

    [[nodiscard]] bool operator==(const DirectoryIdentity& other) const noexcept {
#ifdef _WIN32
        return volume == other.volume && index_high == other.index_high &&
               index_low == other.index_low;
#else
        return device == other.device && inode == other.inode;
#endif
    }
};

[[nodiscard]] DirectoryIdentity directory_identity(const std::filesystem::path& path) {
#ifdef _WIN32
    const auto handle = CreateFileW(path.c_str(), 0,
        FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE, nullptr, OPEN_EXISTING,
        FILE_FLAG_BACKUP_SEMANTICS | FILE_FLAG_OPEN_REPARSE_POINT, nullptr);
    if (handle == INVALID_HANDLE_VALUE)
        throw std::filesystem::filesystem_error("cannot inspect output directory", path,
            std::error_code{static_cast<int>(GetLastError()), std::system_category()});
    BY_HANDLE_FILE_INFORMATION information{};
    const auto success = GetFileInformationByHandle(handle, &information);
    const auto error = GetLastError();
    CloseHandle(handle);
    if (!success)
        throw std::filesystem::filesystem_error("cannot identify output directory", path,
            std::error_code{static_cast<int>(error), std::system_category()});
    if ((information.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) == 0U ||
        (information.dwFileAttributes & FILE_ATTRIBUTE_REPARSE_POINT) != 0U)
        throw std::runtime_error{"output path is not a plain directory: " + quoted_path(path)};
    return {information.dwVolumeSerialNumber, information.nFileIndexHigh, information.nFileIndexLow};
#else
    struct stat information{};
    if (::lstat(path.c_str(), &information) != 0)
        throw std::filesystem::filesystem_error("cannot identify output directory", path,
            std::error_code{errno, std::generic_category()});
    if (!S_ISDIR(information.st_mode))
        throw std::runtime_error{"output path is not a plain directory: " + quoted_path(path)};
    return {information.st_dev, information.st_ino};
#endif
}

struct TransactionFile {
    TransactionFile(const FileSetEntry& entry, const std::filesystem::path& parent)
        : source{entry.source}, destination{entry.destination}, directory{directory_identity(parent)} {}

    void require_file_path(const std::filesystem::path& path, bool must_be_missing = false) const {
        require_plain_path_chain(path, "file set path");
        if (!(directory_identity(std::filesystem::absolute(path).parent_path()) == directory))
            throw std::runtime_error{"file set output directory identity changed for " +
                quoted_path(path) + "; recovery files remain in the original directory"};
        const auto status = detail::inspect_destination(path, "file set");
        if (!status.error.empty())
            throw std::runtime_error{quoted_path(path) + ": " + status.error};
        if (must_be_missing && status.exists)
            throw std::runtime_error{"file set transaction path already exists: " + quoted_path(path)};
    }

    std::filesystem::path source;
    std::filesystem::path destination;
    DirectoryIdentity directory;
    std::filesystem::path temporary;
    std::filesystem::path backup;
    bool temporary_pending{};
    bool backed_up{};
    bool published{};
    bool restored{};
    RecoveryOperation remove_published;
    RecoveryOperation remove_temporary;
    RecoveryOperation restore_backup;
};

[[nodiscard]] std::string inspect_set(const std::vector<FileSetEntry>& entries) {
    std::vector<std::filesystem::path> paths;
    paths.reserve(entries.size() * 2U);
    for (const auto& entry : entries) {
        paths.push_back(entry.source);
        paths.push_back(entry.destination);
    }
    const auto identities = require_distinct_paths(paths);
    if (!identities.distinct) {
        return "file set requires distinct filesystem identities: " + identities.error;
    }
    for (const auto& entry : entries) {
        const auto source = detail::inspect_destination(entry.source, "source");
        if (!source.error.empty()) {
            return "invalid staged source " + quoted_path(entry.source) + ": " + source.error;
        }
        if (!source.exists) {
            return "staged source does not exist: " + quoted_path(entry.source);
        }
        const auto destination = detail::inspect_destination(entry.destination, "file set");
        if (!destination.error.empty()) {
            return quoted_path(entry.destination) + ": " + destination.error;
        }
        try {
            require_plain_path_chain(entry.source, "staged source");
            require_plain_path_chain(entry.destination, "file set destination");
        } catch (const std::exception& error) {
            return error.what();
        }
    }
    return {};
}

[[nodiscard]] std::string copy_source(
    const std::filesystem::path& source, std::ostream& output) {
    std::ifstream input{source, std::ios::binary};
    if (!input) {
        return "cannot open staged source " + quoted_path(source);
    }
    std::array<char, 65536> buffer{};
    while (input) {
        input.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
        const auto count = input.gcount();
        if (count > 0) {
            output.write(buffer.data(), count);
            if (!output) {
                return "failed while copying staged source " + quoted_path(source);
            }
        }
    }
    if (input.bad() || !input.eof()) {
        return "failed while reading staged source " + quoted_path(source);
    }
    return {};
}

[[nodiscard]] std::string copy_error(const detail::StreamWriteResult& result) {
    switch (result.failure) {
        case detail::StreamWriteFailure::none:
            return {};
        case detail::StreamWriteFailure::create:
            return "cannot create temporary file";
        case detail::StreamWriteFailure::producer:
            return result.producer_error;
        case detail::StreamWriteFailure::write:
            return "failed while writing temporary file";
        case detail::StreamWriteFailure::close:
            return "failed while closing temporary file";
    }
    return "failed while copying temporary file";
}

void roll_back(
    std::vector<TransactionFile>& files,
    const FileSetFaultInjector& injector) noexcept {
    for (std::size_t reverse = files.size(); reverse > 0; --reverse) {
        const auto index = reverse - 1U;
        auto& file = files[index];
        if (!file.published) {
            continue;
        }
        file.remove_published = attempt_recovery(injector, [&](auto& error) {
            file.require_file_path(file.destination);
            std::filesystem::remove(file.destination, error);
        }, FileSetWriteStep::rollback_remove_published, index);
        if (!file.remove_published.failed()) {
            file.published = false;
        }
    }
    for (std::size_t index = 0; index < files.size(); ++index) {
        auto& file = files[index];
        if (file.temporary_pending) {
            file.remove_temporary = attempt_recovery(injector, [&](auto& error) {
                file.require_file_path(file.temporary);
                std::filesystem::remove(file.temporary, error);
            }, FileSetWriteStep::rollback_remove_temporary, index);
            if (!file.remove_temporary.failed()) {
                file.temporary_pending = false;
            }
        }
        // A failed removal must not overwrite or discard either recoverable file.
        if (file.backed_up && !file.published) {
            file.restore_backup = attempt_recovery(injector, [&](auto& error) {
                file.require_file_path(file.backup);
                file.require_file_path(file.destination, true);
                std::filesystem::rename(file.backup, file.destination, error);
            }, FileSetWriteStep::rollback_restore, index);
            if (!file.restore_backup.failed()) {
                file.backed_up = false;
                file.restored = true;
            }
        }
    }
}

[[nodiscard]] std::string recovery_details(const std::vector<TransactionFile>& files) {
    std::string errors;
    const auto append = [&](const RecoveryOperation& operation, const std::string& message) {
        if (operation.failed()) {
            if (!errors.empty()) {
                errors += "; ";
            }
            errors += message + ": " + operation.message();
        }
    };
    for (const auto& file : files) {
        append(file.remove_published, "cannot remove published " + quoted_path(file.destination));
        append(file.remove_temporary, "cannot remove temporary " + quoted_path(file.temporary));
        append(file.restore_backup, "cannot restore " + quoted_path(file.backup) + " to " +
                                        quoted_path(file.destination));
    }
    if (errors.empty()) {
        return {};
    }
    std::string status;
    for (const auto& file : files) {
        if (!status.empty()) {
            status += "; ";
        }
        status += quoted_path(file.destination) + ": ";
        if (file.published) {
            status += "not restored (published file removal failed)";
        } else if (file.backed_up) {
            status += "not restored";
        } else if (file.restored) {
            status += "restored";
        } else {
            status += "original state preserved";
        }
        if (file.backed_up) {
            status += ", backup retained at " + quoted_path(file.backup);
        }
        if (file.temporary_pending) {
            status += ", temporary retained at " + quoted_path(file.temporary);
        }
    }
    return "; rollback incomplete: " + errors + "; rollback status: " + status;
}

[[nodiscard]] std::string clean_up_backups(
    std::vector<TransactionFile>& files,
    const FileSetFaultInjector& injector) {
    std::vector<RecoveryOperation> results(files.size());
    for (std::size_t index = 0; index < files.size(); ++index) {
        auto& file = files[index];
        if (!file.backed_up) {
            continue;
        }
        results[index] = attempt_recovery(injector, [&](auto& error) {
            file.require_file_path(file.backup);
            std::filesystem::remove(file.backup, error);
        }, FileSetWriteStep::cleanup_backup, index);
        if (!results[index].failed()) {
            file.backed_up = false;
        }
    }
    std::string warning;
    for (std::size_t index = 0; index < files.size(); ++index) {
        if (results[index].failed()) {
            if (!warning.empty()) {
                warning += "; ";
            }
            warning += "cannot remove backup " + quoted_path(files[index].backup) + ": " +
                       results[index].message();
        }
    }
    return warning;
}

constexpr const char* journal_name = ".geoedit-transaction.json";
constexpr const char* journal_next_name = ".geoedit-transaction.next";
using Json = nlohmann::json;

std::string digest_file(const std::filesystem::path& path) {
    std::string error;
    const auto digest = crypto::sha256_file(path, error);
    if (!digest) throw std::runtime_error("cannot verify recovery file " + quoted_path(path) + ": " + error);
    return *digest;
}

bool regular_exists(const std::filesystem::path& path) {
    require_plain_path_chain(path, "recovery path");
    const auto status = detail::inspect_destination(path, "recovery");
    if (!status.error.empty()) throw std::runtime_error(status.error + ": " + quoted_path(path));
    return status.exists;
}

Json identity_json(const DirectoryIdentity& identity) {
#ifdef _WIN32
    return Json::array({identity.volume, identity.index_high, identity.index_low});
#else
    return Json::array({identity.device, identity.inode});
#endif
}

void flush_recovery_file(const std::filesystem::path& path) {
#ifdef _WIN32
    const auto handle = CreateFileW(path.c_str(), GENERIC_WRITE, FILE_SHARE_READ, nullptr,
        OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL | FILE_FLAG_OPEN_REPARSE_POINT, nullptr);
    if (handle == INVALID_HANDLE_VALUE)
        throw std::runtime_error("cannot open recovery file for flushing: " + quoted_path(path));
    const auto flushed = FlushFileBuffers(handle);
    const auto code = GetLastError();
    CloseHandle(handle);
    if (!flushed) throw std::filesystem::filesystem_error("cannot flush recovery file", path,
        std::error_code{static_cast<int>(code), std::system_category()});
#else
    const auto descriptor = ::open(path.c_str(), O_RDONLY);
    if (descriptor < 0) throw std::runtime_error("cannot open recovery file for flushing: " + quoted_path(path));
    const auto flushed = ::fsync(descriptor);
    const auto code = errno;
    ::close(descriptor);
    if (flushed != 0) throw std::filesystem::filesystem_error("cannot flush recovery file", path,
        std::error_code{code, std::generic_category()});
#endif
}

bool hex_digest(const Json& value, std::size_t length = 64U) {
    if (!value.is_string()) return false;
    const auto& text = value.get_ref<const std::string&>();
    return text.size() == length && std::all_of(text.begin(), text.end(), [](char ch) {
        return (ch >= '0' && ch <= '9') || (ch >= 'a' && ch <= 'f');
    });
}

void require_keys(const Json& object, std::initializer_list<const char*> keys) {
    if (!object.is_object() || object.size() != keys.size())
        throw std::runtime_error("invalid recovery journal fields");
    for (const auto* key : keys) if (!object.contains(key))
        throw std::runtime_error("missing recovery journal field: " + std::string{key});
}

std::string recovery_basename(const Json& value) {
    if (!value.is_string()) throw std::runtime_error("recovery filename must be a string");
    const auto text = value.get<std::string>();
    if (text.empty() || text == "." || text == ".." || text.back() == '.' || text.back() == ' ' ||
        text.find_first_of("/\\:<>\"|?*") != std::string::npos ||
        std::any_of(text.begin(), text.end(), [](char ch) {
            return static_cast<unsigned char>(ch) < 32U || static_cast<unsigned char>(ch) == 127U;
        }))
        throw std::runtime_error("recovery filename must be one plain basename");
    const auto path = path_from_utf8(text);
    if (path.has_parent_path() || path.filename() != path || path.native().size() > 255U)
        throw std::runtime_error("recovery filename escapes its directory");
    auto device = text.substr(0, text.find('.'));
    std::transform(device.begin(), device.end(), device.begin(), [](unsigned char ch) {
        return ch >= 'a' && ch <= 'z' ? static_cast<char>(ch - 'a' + 'A') : static_cast<char>(ch);
    });
    while (!device.empty() && device.back() == ' ') device.pop_back();
    if (device == "CON" || device == "PRN" || device == "AUX" || device == "NUL" ||
        device == "CONIN$" || device == "CONOUT$" ||
        (device.size() == 4U && (device.substr(0, 3) == "COM" || device.substr(0, 3) == "LPT") &&
         device.back() >= '1' && device.back() <= '9') ||
        (device.size() == 5U && (device.substr(0, 3) == "COM" || device.substr(0, 3) == "LPT") &&
         (device.substr(3) == "\xc2\xb9" || device.substr(3) == "\xc2\xb2" || device.substr(3) == "\xc2\xb3")))
        throw std::runtime_error("recovery filename is a reserved device name");
    return text;
}

void require_geometry_file_set(const std::vector<std::filesystem::path>& destinations) {
    if (destinations.size() != 3U) throw std::runtime_error("GEOEDIT recovery requires exactly three model files");
    std::set<std::filesystem::path> names;
    std::filesystem::path geo;
    for (const auto& destination : destinations) {
        const auto name = destination.filename();
        static_cast<void>(recovery_basename(path_to_utf8(name)));
        names.insert(name);
        if (name.extension() == ".geo") {
            if (!geo.empty()) throw std::runtime_error("GEOEDIT recovery requires one GEO/JSON pair");
            geo = name;
        }
    }
    auto metadata = geo;
    metadata.replace_extension(".json");
    const bool legacy = names.count("matdb.json") == 1U && names.count(metadata) == 1U && metadata != "matdb.json";
    const bool trio = names.count("mapping.json") == 1U && names.count("materials.json") == 1U;
    if (geo.empty() || geo.stem().empty() || names.size() != 3U || (!legacy && !trio))
        throw std::runtime_error("GEOEDIT recovery requires GEO/mapping/materials or a matching GEO/JSON pair and matdb.json");
}

struct RecoveryJournal {
    std::filesystem::path directory;
    DirectoryIdentity identity;
    Json document;
    bool owns_next{};

    void check_directory() const {
        require_plain_path_chain(directory, "recovery directory");
        if (!(directory_identity(directory) == identity))
            throw std::runtime_error("recovery directory identity changed; preserve all transaction files");
    }

    std::filesystem::path file(const Json& entry, const char* key) const {
        check_directory();
        return directory / path_from_utf8(entry.at(key).get<std::string>());
    }

    void save(const char* state) {
        check_directory();
        document["state"] = state;
        document.erase("journalSha256");
        document["journalSha256"] = crypto::sha256_hex(document.dump());
        const auto next = directory / journal_next_name;
        if (regular_exists(next)) throw std::runtime_error("recovery journal replacement already exists");
        const auto text = document.dump(2) + "\n";
        owns_next = true;
        const auto result = detail::write_stream_file(next, [&](std::ostream& output) {
            output.write(text.data(), static_cast<std::streamsize>(text.size()));
            return std::string{};
        });
        if (!result.succeeded()) throw std::runtime_error("cannot write recovery journal");
        flush_recovery_file(next);
        check_directory();
        static_cast<void>(regular_exists(directory / journal_name));
        const auto error = detail::replace_file(next, directory / journal_name);
        if (!error.empty()) throw std::runtime_error("cannot replace recovery journal: " + error);
        owns_next = false;
    }

    void verify_generation(bool old) const {
        for (const auto& entry : document.at("files")) {
            const auto path = file(entry, "destination");
            const auto& expected = entry.at(old ? "oldSha256" : "newSha256");
            const auto exists = regular_exists(path);
            if (expected.is_null() ? exists : !exists || digest_file(path) != expected.get<std::string>())
                throw std::runtime_error("recovery generation does not match: " + quoted_path(path));
        }
    }
};

RecoveryJournal make_journal(const std::vector<TransactionFile>& files, const std::string& token) {
    std::vector<std::filesystem::path> destinations;
    for (const auto& file : files) destinations.push_back(file.destination);
    require_geometry_file_set(destinations);
    RecoveryJournal journal{std::filesystem::absolute(files.front().destination).parent_path(),
        files.front().directory, Json{{"kind", "gds2geo_file_set_transaction"}, {"schemaVersion", 1},
        {"transaction", token}, {"state", "pending"}, {"directory", identity_json(files.front().directory)},
        {"files", Json::array()}}};
    for (const auto& file : files) {
        const auto name = path_to_utf8(file.destination.filename());
        static_cast<void>(recovery_basename(name));
        std::string lowered = name;
        std::transform(lowered.begin(), lowered.end(), lowered.begin(), [](unsigned char ch) {
            return ch >= 'A' && ch <= 'Z' ? static_cast<char>(ch - 'A' + 'a') : static_cast<char>(ch);
        });
        if (lowered.substr(0, 9) == ".geoedit-")
            throw std::runtime_error("destination conflicts with recovery control files");
        journal.document["files"].push_back({{"destination", name},
            {"temporary", path_to_utf8(file.temporary.filename())},
            {"backup", path_to_utf8(file.backup.filename())},
            {"oldSha256", regular_exists(file.destination) ? Json(digest_file(file.destination)) : Json(nullptr)},
            {"newSha256", digest_file(file.source)}});
    }
    return journal;
}

RecoveryJournal read_journal(const std::filesystem::path& directory, const char* journal_basename = journal_name) {
    require_plain_path_chain(directory, "recovery directory");
    const auto identity = directory_identity(directory);
    const auto path = directory / journal_basename;
    if (!regular_exists(path)) throw std::runtime_error("recovery journal is missing");
    const auto input = read_whole_file(path, 128U * 1024U);
    if (!input.succeeded()) throw std::runtime_error("cannot read bounded recovery journal");
    gds2geo::detail::JsonDuplicateKeyDetector<Json> duplicate;
    const auto text = input.as_string_view();
    if (text.find('\0') != std::string_view::npos)
        throw std::runtime_error("raw NUL is not valid recovery journal JSON");
    auto document = Json::parse(text.begin(), text.end(), [&](int depth, Json::parse_event_t event, Json& value) {
        if (depth > 8) throw std::runtime_error("recovery journal exceeds depth limit");
        return duplicate(depth, event, value);
    });
    if (duplicate.duplicate_path()) throw std::runtime_error("duplicate recovery journal key");
    require_keys(document, {"kind", "schemaVersion", "transaction", "state", "directory", "files", "journalSha256"});
    if (document.at("kind") != "gds2geo_file_set_transaction" ||
        !document.at("schemaVersion").is_number_integer() || document.at("schemaVersion") != 1 ||
        !hex_digest(document.at("transaction"), 32U) || !hex_digest(document.at("journalSha256")) ||
        (document.at("state") != "pending" && document.at("state") != "committed") ||
        document.at("directory") != identity_json(identity))
        throw std::runtime_error("invalid recovery journal identity, state or version");
    const auto expected = document.at("journalSha256").get<std::string>();
    auto unsigned_document = document;
    unsigned_document.erase("journalSha256");
    if (crypto::sha256_hex(unsigned_document.dump()) != expected)
        throw std::runtime_error("recovery journal digest mismatch");
    const auto& entries = document.at("files");
    if (!entries.is_array() || entries.size() != 3U)
        throw std::runtime_error("invalid recovery file count");
    std::vector<std::filesystem::path> paths{directory / journal_name, directory / journal_next_name};
    std::vector<std::filesystem::path> destinations;
    const auto token = document.at("transaction").get<std::string>();
    for (std::size_t index = 0; index < entries.size(); ++index) {
        const auto& entry = entries[index];
        require_keys(entry, {"destination", "temporary", "backup", "oldSha256", "newSha256"});
        const auto name = recovery_basename(entry.at("destination"));
        destinations.push_back(directory / path_from_utf8(name));
        std::string lowered = name;
        std::transform(lowered.begin(), lowered.end(), lowered.begin(), [](unsigned char ch) {
            return ch >= 'A' && ch <= 'Z' ? static_cast<char>(ch - 'A' + 'a') : static_cast<char>(ch);
        });
        if (lowered.substr(0, 9) == ".geoedit-" ||
            (!entry.at("oldSha256").is_null() && !hex_digest(entry.at("oldSha256"))) || !hex_digest(entry.at("newSha256")))
            throw std::runtime_error("invalid recovery destination or digest");
        const auto prefix = ".geoedit-" + token + "." + std::to_string(index);
        if (recovery_basename(entry.at("temporary")) != prefix + ".tmp" ||
            recovery_basename(entry.at("backup")) != prefix + ".backup")
            throw std::runtime_error("recovery paths do not belong to this transaction");
        for (const auto* key : {"destination", "temporary", "backup"})
            paths.push_back(directory / path_from_utf8(entry.at(key).get<std::string>()));
    }
    require_geometry_file_set(destinations);
    const auto distinct = require_distinct_paths(paths);
    if (!distinct.distinct) throw std::runtime_error(distinct.error);
    return {directory, identity, std::move(document)};
}

void require_injected_success(const FileSetFaultInjector& injector, FileSetWriteStep step, std::size_t index) {
    const auto error = injected(injector, step, index);
    if (!error.empty()) throw std::runtime_error(error);
}

void recover_journal(RecoveryJournal& journal, const FileSetFaultInjector& injector) {
    const bool committed = journal.document.at("state") == "committed";
    const auto& entries = journal.document.at("files");
    // Validate every original and backup before changing any one of them.
    const auto validate_entry = [&](const Json& entry) {
        const auto destination = journal.file(entry, "destination");
        const auto backup = journal.file(entry, "backup");
        const auto temporary = journal.file(entry, "temporary");
        const auto exists = regular_exists(destination);
        const auto backup_exists = regular_exists(backup);
        static_cast<void>(regular_exists(temporary)); // A killed copy can leave partial temporary bytes.
        const auto& old_hash = entry.at("oldSha256");
        const auto& new_hash = entry.at("newSha256");
        if (backup_exists && (old_hash.is_null() || digest_file(backup) != old_hash.get<std::string>()))
            throw std::runtime_error("unknown backup bytes; recovery preserved " + quoted_path(backup));
        if (exists) {
            const auto hash = digest_file(destination);
            if (hash != new_hash.get<std::string>() && (old_hash.is_null() || hash != old_hash.get<std::string>()))
                throw std::runtime_error("unknown destination bytes; recovery preserved " + quoted_path(destination));
        }
        if (committed) {
            if (!exists || digest_file(destination) != new_hash.get<std::string>())
                throw std::runtime_error("committed generation is incomplete; preserve recovery files");
        } else if (!old_hash.is_null() && !backup_exists &&
                   (!exists || digest_file(destination) != old_hash.get<std::string>())) {
            throw std::runtime_error("old generation backup is missing; preserve recovery files");
        }
    };
    for (const auto& entry : entries) validate_entry(entry);
    for (std::size_t index = 0; index < entries.size(); ++index) {
        const auto& entry = entries[index];
        const auto destination = journal.file(entry, "destination");
        const auto backup = journal.file(entry, "backup");
        const auto temporary = journal.file(entry, "temporary");
        if (!committed) {
            if (regular_exists(backup)) {
                require_injected_success(injector, FileSetWriteStep::rollback_restore, index);
                validate_entry(entry);
                const auto error = detail::replace_file(backup, destination);
                if (!error.empty()) throw std::runtime_error("cannot restore recovery backup: " + error);
            } else if (entry.at("oldSha256").is_null() && regular_exists(destination)) {
                require_injected_success(injector, FileSetWriteStep::rollback_remove_published, index);
                validate_entry(entry);
                std::filesystem::remove(destination);
            }
        } else if (regular_exists(backup)) {
            require_injected_success(injector, FileSetWriteStep::cleanup_backup, index);
            validate_entry(entry);
            std::filesystem::remove(backup);
        }
        if (regular_exists(temporary)) {
            require_injected_success(injector, FileSetWriteStep::rollback_remove_temporary, index);
            validate_entry(entry);
            std::filesystem::remove(temporary);
        }
    }
    journal.verify_generation(!committed);
    require_injected_success(injector, FileSetWriteStep::cleanup_journal, 0);
    journal.verify_generation(!committed);
    for (const auto& entry : entries) validate_entry(entry);
    if (read_journal(journal.directory).document != journal.document)
        throw std::runtime_error("recovery journal changed during cleanup; preserve transaction files");
    // The reserved replacement can be partial after a crash while updating state.
    const auto next = journal.directory / journal_next_name;
    if (regular_exists(next)) std::filesystem::remove(next);
    std::filesystem::remove(journal.directory / journal_name);
}

FileSetWriteResult publish_file_set(
    const std::vector<FileSetEntry>& entries,
    const FileSetVerifier& verifier,
    const FileSetFaultInjector& fault_injector,
    bool require_single_directory,
    bool recoverable = false) {
    if (entries.empty() || !verifier) {
        return {false, "file set and verifier must not be empty", {}};
    }
    if (const auto error = inspect_set(entries); !error.empty()) {
        return {false, error, {}};
    }
    auto generator = detail::make_path_generator();
    const auto token = recoverable ?
        crypto::sha256_hex(std::to_string(generator()) + ":" + std::to_string(generator())).substr(0, 32) : std::string{};
    if (recoverable && entries.size() != 3U) return {false, "GEOEDIT recovery requires exactly three model files", {}};
    std::vector<TransactionFile> files;
    std::vector<std::filesystem::path> temporary_paths;
    std::vector<std::filesystem::path> destination_paths;
    files.reserve(entries.size());
    temporary_paths.reserve(entries.size());
    destination_paths.reserve(entries.size());
    for (const auto& entry : entries) {
        std::error_code directory_error;
        const auto parent = std::filesystem::absolute(entry.destination, directory_error).parent_path();
        if (directory_error || !std::filesystem::is_directory(parent, directory_error))
            return {false, "file set destination requires an accessible directory: " + quoted_path(parent), {}};
        TransactionFile file{entry, parent};
        if (require_single_directory && !files.empty() && !(file.directory == files.front().directory))
            return {false, "file set destinations must share an accessible directory", {}};
        if (recoverable) {
            const auto prefix = ".geoedit-" + token + "." + std::to_string(files.size());
            file.temporary = parent / (prefix + ".tmp");
            file.backup = parent / (prefix + ".backup");
            file.require_file_path(file.temporary, true);
            file.require_file_path(file.backup, true);
        } else {
            file.temporary = detail::unique_sibling(entry.destination, ".tmp.", generator);
            file.backup = detail::unique_sibling(entry.destination, ".backup.", generator);
        }
        if (file.temporary.empty() || file.backup.empty()) {
            return {false, "cannot reserve unique file set transaction paths", {}};
        }
        temporary_paths.push_back(file.temporary);
        destination_paths.push_back(file.destination);
        files.push_back(std::move(file));
    }
    std::optional<RecoveryJournal> journal;
    if (recoverable) {
        const auto directory = std::filesystem::absolute(entries.front().destination).parent_path();
        require_no_pending_file_set_transaction(directory);
        journal.emplace(make_journal(files, token));
    }

    const auto publish = [&]() -> std::string {
        if (journal) {
            require_injected_success(fault_injector, FileSetWriteStep::prepare_journal, 0);
            journal->save("pending");
        }
        for (std::size_t index = 0; index < files.size(); ++index) {
            auto& file = files[index];
            if (const auto forced = injected(fault_injector, FileSetWriteStep::copy_source, index);
                !forced.empty()) {
                return forced;
            }
            file.require_file_path(file.temporary, true);
            require_plain_path_chain(file.source, "staged source");
            const auto source = detail::inspect_destination(file.source, "source");
            if (!source.error.empty() || !source.exists)
                return "staged source is no longer a regular file: " + quoted_path(file.source);
            file.temporary_pending = true;
            const auto result = detail::write_stream_file(file.temporary, [&](std::ostream& output) {
                return copy_source(file.source, output);
            });
            if (!result.succeeded()) {
                return quoted_path(file.temporary) + ": " + copy_error(result);
            }
            if (journal) flush_recovery_file(file.temporary);
        }
        if (const auto forced = injected(fault_injector, FileSetWriteStep::verify_temporary, 0);
            !forced.empty()) {
            return forced;
        }
        for (const auto& file : files) file.require_file_path(file.temporary);
        if (const auto error = verifier(temporary_paths); !error.empty()) {
            return "temporary file set verification failed: " + error;
        }
        if (journal) {
            journal->verify_generation(true);
            for (std::size_t index = 0; index < temporary_paths.size(); ++index)
                if (digest_file(temporary_paths[index]) != journal->document.at("files")[index].at("newSha256"))
                    return "temporary recovery generation changed";
        }
        for (const auto& file : files) file.require_file_path(file.temporary);
        // Recheck after callbacks and copying, before moving any original file.
        if (const auto error = inspect_set(entries); !error.empty()) {
            return error;
        }
        for (std::size_t index = 0; index < files.size(); ++index) {
            auto& file = files[index];
            const auto current = detail::inspect_destination(file.destination, "file set");
            if (!current.error.empty()) {
                return current.error;
            }
            if (current.exists) {
                if (const auto forced = injected(fault_injector, FileSetWriteStep::backup, index);
                    !forced.empty()) {
                    return forced;
                }
                file.require_file_path(file.destination);
                file.require_file_path(file.backup, true);
                std::error_code error;
                std::filesystem::rename(file.destination, file.backup, error);
                if (error) {
                    return "cannot back up " + quoted_path(file.destination) + ": " + error.message();
                }
                file.backed_up = true;
            }
        }
        for (std::size_t index = 0; index < files.size(); ++index) {
            auto& file = files[index];
            if (const auto forced = injected(fault_injector, FileSetWriteStep::publish, index);
                !forced.empty()) {
                return forced;
            }
            file.require_file_path(file.temporary);
            file.require_file_path(file.destination, true);
            if (const auto error = detail::replace_file(file.temporary, file.destination);
                !error.empty()) {
                return "cannot publish " + quoted_path(file.destination) + ": " + error;
            }
            file.published = true;
            file.temporary_pending = false;
        }
        if (const auto forced = injected(fault_injector, FileSetWriteStep::verify_published, 0);
            !forced.empty()) {
            return forced;
        }
        for (const auto& file : files) file.require_file_path(file.destination);
        if (const auto error = verifier(destination_paths); !error.empty()) {
            return "published file set verification failed: " + error;
        }
        for (const auto& file : files) file.require_file_path(file.destination);
        if (journal) {
            journal->verify_generation(false);
            require_injected_success(fault_injector, FileSetWriteStep::commit_journal, 0);
            journal->save("committed");
        }
        return {};
    };

    const auto recover_current = [&]() -> std::string {
        if (!journal) return {};
        try {
            const auto main = journal->directory / journal_name;
            if (regular_exists(main)) {
                auto recorded = read_journal(journal->directory);
                recover_journal(recorded, fault_injector);
            } else {
                // Preparing the first journal failed before moving any old file.
                journal->verify_generation(true);
                const auto next = journal->directory / journal_next_name;
                if (journal->owns_next && regular_exists(next)) std::filesystem::remove(next);
            }
            return {};
        } catch (const std::exception& error) {
            return "; recovery remains pending at " + quoted_path(journal->directory / journal_name) + ": " + error.what();
        } catch (...) {
            return "; recovery remains pending after a nonstandard exception";
        }
    };

    std::string transaction_error;
    try {
        transaction_error = publish();
    } catch (...) {
        const auto original = std::current_exception();
        if (journal) {
            const auto details = recover_current();
            if (details.empty()) std::rethrow_exception(original);
            std::throw_with_nested(std::runtime_error{exception_message(original) + details});
        }
        roll_back(files, fault_injector);
        const auto details = recovery_details(files);
        if (details.empty()) {
            throw;
        }
        std::throw_with_nested(std::runtime_error{exception_message(original) + details});
    }
    if (!transaction_error.empty()) {
        if (journal) return {false, transaction_error + recover_current(), {}};
        roll_back(files, fault_injector);
        return {false, transaction_error + recovery_details(files), {}};
    }
    if (journal) {
        const auto error = recover_current();
        if (!error.empty()) return {false, "new file set is committed" + error, {}};
        return {true, {}, {}};
    }
    return {true, {}, clean_up_backups(files, fault_injector)};
}

}  // namespace

FileSetWriteResult atomic_publish_file_set(
    const std::vector<FileSetEntry>& entries,
    const FileSetVerifier& verifier,
    const FileSetFaultInjector& fault_injector) {
    return publish_file_set(entries, verifier, fault_injector, true);
}

FileSetWriteResult atomic_publish_file_set_across_directories(
    const std::vector<FileSetEntry>& entries,
    const FileSetVerifier& verifier,
    const FileSetFaultInjector& fault_injector) {
    return publish_file_set(entries, verifier, fault_injector, false);
}

void require_no_pending_file_set_transaction(const std::filesystem::path& directory) {
    for (const auto* name : {journal_name, journal_next_name}) {
        const auto path = directory / name;
        if (regular_exists(path))
            throw std::runtime_error("geometry package has an unfinished GEOEDIT transaction: " + quoted_path(path));
    }
}

FileSetRecoveryResult recover_file_set_transaction(
    const std::filesystem::path& directory,
    const FileSetFaultInjector& fault_injector) {
    try {
        if (!regular_exists(directory / journal_name)) {
            const auto next = directory / journal_next_name;
            if (regular_exists(next)) {
                auto initial = read_journal(directory, journal_next_name);
                if (initial.document.at("state") != "pending")
                    throw std::runtime_error("missing main journal for a commit decision; preserve recovery files");
                initial.verify_generation(true);
                for (const auto& entry : initial.document.at("files"))
                    if (regular_exists(initial.file(entry, "temporary")) || regular_exists(initial.file(entry, "backup")))
                        throw std::runtime_error("transaction files exist without an active journal; preserve recovery files");
                require_injected_success(fault_injector, FileSetWriteStep::cleanup_journal, 0);
                initial.verify_generation(true);
                if (read_journal(directory, journal_next_name).document != initial.document)
                    throw std::runtime_error("initial journal changed during recovery");
                std::filesystem::remove(next);
                return {true, true, {}};
            }
            return {true, false, {}};
        }
        auto journal = read_journal(directory);
        recover_journal(journal, fault_injector);
        return {true, true, {}};
    } catch (const std::exception& error) {
        return {false, false, error.what()};
    }
}

FileSetWriteResult atomic_publish_recoverable_file_set(
    const std::vector<FileSetEntry>& entries,
    const FileSetVerifier& verifier,
    const FileSetFaultInjector& fault_injector) {
    return publish_file_set(entries, verifier, fault_injector, true, true);
}

}  // namespace gds2geo::io
