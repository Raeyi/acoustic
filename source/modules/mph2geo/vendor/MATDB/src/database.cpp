#include "matdb/database.hpp"
#include "json_read.hpp"

#include <algorithm>
#include <chrono>
#include <fstream>
#include <limits>
#include <sstream>
#include <unordered_set>

#ifdef _WIN32
#    ifndef NOMINMAX
#        define NOMINMAX
#    endif
#    include <windows.h>
#else
#    include <system_error>
#endif

namespace matdb {

namespace {

std::filesystem::path temporary_path_for(const std::filesystem::path& target) {
    const auto ticks = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    auto result = target;
    result += ".tmp." + std::to_string(ticks);
    return result;
}

void replace_atomically(const std::filesystem::path& temporary, const std::filesystem::path& target) {
#ifdef _WIN32
    if (!MoveFileExW(
            temporary.wstring().c_str(),
            target.wstring().c_str(),
            MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH)) {
        const auto error = GetLastError();
        std::filesystem::remove(temporary);
        throw std::runtime_error(
            "failed to atomically replace " + target.string()
            + " (Windows error " + std::to_string(error) + ")"
        );
    }
#else
    std::error_code error;
    std::filesystem::rename(temporary, target, error);
    if (error) {
        std::filesystem::remove(temporary);
        throw std::runtime_error(
            "failed to atomically replace " + target.string() + ": " + error.message()
        );
    }
#endif
}

}  // namespace

MaterialDatabase MaterialDatabase::create_empty(const std::filesystem::path& path) {
    if (path.empty()) {
        throw std::invalid_argument("database path must not be empty");
    }
    if (std::filesystem::exists(path)) {
        throw std::runtime_error("database file already exists: " + path.string());
    }
    MaterialDatabase database;
    database.path_ = path;
    database.next_id_ = 1;
    database.save_atomic();
    return database;
}

MaterialDatabase MaterialDatabase::load(const std::filesystem::path& path) {
    if (path.empty()) {
        throw std::invalid_argument("database path must not be empty");
    }
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        throw std::runtime_error("failed to open material database: " + path.string());
    }

    nlohmann::json document;
    try {
        document = detail::read_unique_json(input);
    } catch (const std::exception& error) {
        throw std::runtime_error("failed to parse material database: " + std::string(error.what()));
    }
    if (!document.is_object()) {
        throw std::invalid_argument("material database root must be an object");
    }
    const auto version = document.find("schemaVersion");
    if (version == document.end() || !version->is_number_integer() ||
        (*version != 1 && *version != 2 && *version != kSchemaVersion)) {
        throw std::invalid_argument("unsupported material database schemaVersion");
    }

    MaterialDatabase database;
    database.path_ = path;
    database.loaded_schema_version_ = version->get<int>();
    if (document.contains("ports")) {
        throw std::invalid_argument("ports is not supported in material databases; regenerate the mesh with PortResistanceOhm ElementData");
    }
    database.next_id_ = document.value("nextId", MaterialId{0});
    if (!document.contains("materials") || !document.at("materials").is_array()) {
        throw std::invalid_argument("material database must contain a materials array");
    }
    try {
        for (const auto& item : document.at("materials")) {
            if (*version < 3 && item.contains("type")) {
                throw std::invalid_argument("material type requires schema 3");
            }
            if (*version < 3 && item.contains("dimension") && item.at("dimension") == "curve") {
                throw std::invalid_argument("curve material dimension requires schema 3");
            }
            if (*version < 3 && (item.contains("width") || item.contains("widthUnit"))) {
                throw std::invalid_argument("curve cross-section width requires schema 3");
            }
            if (*version == 1 && item.contains("optical")) {
                throw std::invalid_argument("schema 1 does not support optical; use schema 2");
            }
            if (item.contains("opticalModel") || item.contains("opticalProperties")) {
                throw std::invalid_argument("legacy optical aliases are not supported; use optical");
            }
            // Legacy schema-1 files may contain soft-deleted records. Discard
            // them on load; subsequent saves publish only current records.
            if (item.contains("active")) {
                if (!item.at("active").is_boolean()) {
                    throw std::invalid_argument("active must be a boolean");
                }
                if (!item.at("active").get<bool>()) continue;
            }
            database.materials_.push_back(item.get<MaterialRecord>());
        }
    } catch (const std::exception& error) {
        throw std::invalid_argument("invalid material record: " + std::string(error.what()));
    }
    database.validate();
    return database;
}

void MaterialDatabase::save_atomic_to(const std::filesystem::path& destination) const {
    if (destination.empty()) {
        throw std::invalid_argument("material database destination must not be empty");
    }
    validate();
    const auto parent = destination.parent_path();
    if (!parent.empty()) {
        std::filesystem::create_directories(parent);
    }

    const auto temporary = temporary_path_for(destination);
    try {
        std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
        if (!output) {
            throw std::runtime_error("failed to open temporary material database: " + temporary.string());
        }
        output << to_json().dump(2) << '\n';
        output.flush();
        if (!output) {
            throw std::runtime_error("failed to write temporary material database: " + temporary.string());
        }
        output.close();
        replace_atomically(temporary, destination);
    } catch (...) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
        throw;
    }
}

void MaterialDatabase::save_atomic() const {
    if (path_.empty()) {
        throw std::runtime_error("material database has no path");
    }
    save_atomic_to(path_);
}

MaterialId MaterialDatabase::append(MaterialRecord material) {
    return append_at(next_id_, std::move(material));
}

MaterialId MaterialDatabase::append_at(MaterialId id, MaterialRecord material) {
    if (material.id != 0) {
        throw std::invalid_argument("appended material must not provide an id");
    }
    if (id == 0 || id == std::numeric_limits<MaterialId>::max()) {
        throw std::overflow_error("material id space is exhausted");
    }
    if (id < next_id_) {
        throw std::invalid_argument("explicit material id must not precede nextId");
    }
    material.id = id;
    material.validate();
    materials_.push_back(std::move(material));
    next_id_ = id + 1;
    return materials_.back().id;
}

bool MaterialDatabase::erase(MaterialId id) {
    const auto iterator = std::find_if(
        materials_.begin(), materials_.end(),
        [id](const MaterialRecord& material) { return material.id == id; });
    if (iterator == materials_.end()) return false;
    materials_.erase(iterator);
    return true;
}

const MaterialRecord* MaterialDatabase::find(
    MaterialId id,
    std::optional<MaterialDimension> dimension
) const {
    for (const auto& material : materials_) {
        if (material.id != id) {
            continue;
        }
        if (dimension && material.dimension != *dimension) {
            return nullptr;
        }
        return &material;
    }
    return nullptr;
}

std::vector<MaterialRecord> MaterialDatabase::list() const {
    return materials_;
}

void MaterialDatabase::validate() const {
    if (next_id_ == 0) {
        throw std::invalid_argument("nextId must be greater than zero");
    }
    std::unordered_set<MaterialId> ids;
    ids.reserve(materials_.size());
    MaterialId maximum_id = 0;
    for (const auto& material : materials_) {
        material.validate();
        if (!ids.insert(material.id).second) {
            throw std::invalid_argument("material ids must be unique");
        }
        maximum_id = std::max(maximum_id, material.id);
    }
    if (maximum_id >= next_id_) {
        throw std::invalid_argument("nextId must be greater than every material id");
    }
}

nlohmann::json MaterialDatabase::to_json() const {
    return nlohmann::json{
        {"schemaVersion", kSchemaVersion},
        {"nextId", next_id_},
        {"materials", materials_},
    };
}

}  // namespace matdb
