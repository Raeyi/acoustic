#include "gds2geo/matdb/database.hpp"

#include "gds2geo/crypto/sha256.hpp"
#include "gds2geo/detail/json_duplicate_keys.hpp"
#include "gds2geo/io/file_read.hpp"
#include "gds2geo/io/path_text.hpp"
#include "gds2geo/io/path_identity.hpp"

#include <nlohmann/json.hpp>

#include <functional>
#include <charconv>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace gds2geo::matdb_bridge {
namespace {

std::string read_error(const io::WholeFileReadResult& result) {
    switch (result.error) {
        case io::WholeFileReadError::stat_failed:
            return "cannot read database file size: " + result.system_error.message();
        case io::WholeFileReadError::size_limit_exceeded:
            return "database exceeds the 16 MiB safety limit";
        case io::WholeFileReadError::process_size_exceeded:
            return "database is too large for this process";
        case io::WholeFileReadError::open_failed:
            return "cannot open database";
        case io::WholeFileReadError::incomplete_or_changed:
            return "database changed or could not be read completely";
        case io::WholeFileReadError::read_failed:
            return "failed while reading database";
        case io::WholeFileReadError::none:
            return {};
    }
    return "failed while reading database";
}

::matdb::MaterialRecord excitation_record() {
    ::matdb::MaterialRecord material;
    material.id = static_cast<::matdb::MaterialId>(excitation_material_id);
    material.name = "EXCITATION";
    material.dimension = ::matdb::MaterialDimension::Curve;
    return material;
}

void append_excitation(::matdb::MaterialDatabase& database) {
    auto material = excitation_record();
    material.id = 0;
    if (database.append_at(static_cast<::matdb::MaterialId>(excitation_material_id), std::move(material)) !=
        static_cast<::matdb::MaterialId>(excitation_material_id))
        throw std::logic_error("MATDB assigned an unexpected excitation reservation id");
}

}  // namespace

void require_unique_material_names(const ::matdb::MaterialDatabase& database) {
    std::map<std::string, ::matdb::MaterialId> names;
    for (const auto& material : database.list()) {
        const auto inserted = names.emplace(material.name, material.id);
        if (!inserted.second)
            throw std::invalid_argument("duplicate material name '" + material.name +
                "' for ids " + std::to_string(inserted.first->second) + " and " +
                std::to_string(material.id) + "; material names must be unique");
    }
}

bool is_excitation_reservation(const ::matdb::MaterialRecord& material) noexcept {
    return material.id == static_cast<::matdb::MaterialId>(excitation_material_id) &&
           material.dimension == ::matdb::MaterialDimension::Curve &&
           material.name == "EXCITATION" && material.properties.empty() && !material.type &&
           !material.thickness && material.thickness_unit.empty() &&
           !material.width && material.width_unit.empty() && !material.optical;
}

void ensure_excitation_reservation(::matdb::MaterialDatabase& database) {
    if (database.size() != 0U || database.next_id() != 1U) return;
    append_excitation(database);
}

::matdb::MaterialId planned_material_id(::matdb::MaterialId first_id, std::size_t offset,
                                       bool reserve_excitation) {
    const auto maximum_id = static_cast<::matdb::MaterialId>(std::numeric_limits<std::int32_t>::max());
    if (first_id == 0U || first_id > maximum_id || offset > maximum_id - first_id)
        throw std::overflow_error("MATDB material id exceeds the positive Gmsh int32 Physical tag range");
    auto id = first_id + static_cast<::matdb::MaterialId>(offset);
    if (reserve_excitation && first_id <= static_cast<::matdb::MaterialId>(excitation_material_id) &&
        id >= static_cast<::matdb::MaterialId>(excitation_material_id)) {
        if (id == maximum_id)
            throw std::overflow_error("MATDB material id exceeds the positive Gmsh int32 Physical tag range");
        ++id;
    }
    return id;
}

void append_generated_materials(::matdb::MaterialDatabase& database,
                                std::vector<::matdb::MaterialRecord>& generated,
                                bool reserve_excitation) {
    reserve_excitation = reserve_excitation && database.size() == 0U && database.next_id() == 1U;
    for (std::size_t index = 0; index < generated.size(); ++index) {
        if (generated[index].id != planned_material_id(database.next_id(), index, reserve_excitation))
            throw std::invalid_argument("generated material ids do not follow the planned allocation sequence");
    }
    auto existing = database.list();
    if (reserve_excitation) existing.push_back(excitation_record());
    // Reserve its name before actual insertion and qualify ordinary names.
    name_generated_materials(generated, existing);
    if (reserve_excitation) append_excitation(database);
    for (auto material : generated) {
        const auto planned_id = material.id;
        material.id = 0;
        if (database.append(std::move(material)) != planned_id)
            throw std::logic_error("MATDB assigned an unexpected generated material id");
    }
}

::matdb::MaterialDatabase load_database(const std::filesystem::path& path) {
    const auto label = "MATDB " + io::path_to_utf8(path) + ": ";
    std::string qualified_sha256;
    {
        const auto input = io::read_whole_file(path, maximum_database_file_size);
        if (!input.succeeded()) throw DatabaseReadError(input.error, label + read_error(input));
        const auto text = input.as_string_view();
        detail::JsonDuplicateKeyDetector<nlohmann::json> duplicate_keys;
        try {
            // This scan checks syntax and all object keys only. Record/schema
            // interpretation belongs solely to the native MATDB loader below.
            static_cast<void>(nlohmann::json::parse(text.begin(), text.end(), std::ref(duplicate_keys)));
        } catch (const nlohmann::json::exception& error) {
            throw std::invalid_argument(label + "invalid JSON: " + error.what());
        }
        if (duplicate_keys.duplicate_path())
            throw std::invalid_argument(label + *duplicate_keys.duplicate_path() + ": duplicates an earlier object key");
        qualified_sha256 = crypto::sha256_hex(text);
    }

    auto database = ::matdb::MaterialDatabase::load(path);
    const auto after = io::read_whole_file(path, maximum_database_file_size);
    if (!after.succeeded()) throw DatabaseReadError(after.error, label + read_error(after));
    if (crypto::sha256_hex(after.as_string_view()) != qualified_sha256)
        throw std::runtime_error(label + "database changed while loading; retry with stable inputs");
    try { require_unique_material_names(database); }
    catch (const std::invalid_argument& error) { throw std::invalid_argument(label + error.what()); }
    return database;
}

void name_generated_materials(std::vector<::matdb::MaterialRecord>& generated,
                              const std::vector<::matdb::MaterialRecord>& existing) {
    std::map<std::string, std::size_t> originals;
    std::set<::matdb::MaterialId> ids;
    for (const auto& material : existing) {
        if (++originals[material.name] != 1U)
            throw std::invalid_argument("existing MATDB material names must be unique");
        ids.insert(material.id);
    }
    for (const auto& material : generated) {
        material.validate();
        if (material.id == 0 || !ids.insert(material.id).second)
            throw std::invalid_argument("generated materials require distinct planned positive ids");
        ++originals[material.name];
    }
    std::map<std::string, std::size_t> candidates;
    std::vector<std::string> preferred;
    std::set<std::string> reserved;
    for (const auto& entry : originals) reserved.insert(entry.first);
    for (const auto& material : generated) {
        auto name = material.name;
        if (originals.at(name) > 1U) {
            if (material.dimension == ::matdb::MaterialDimension::Surface) {
                char buffer[128];
                const auto converted = std::to_chars(buffer, buffer + sizeof(buffer),
                    *material.thickness, std::chars_format::general);
                if (converted.ec != std::errc{})
                    throw std::runtime_error("cannot format material thickness for unique name");
                name += "__Surface_" + std::string(buffer, converted.ptr) + material.thickness_unit;
            } else if (material.dimension == ::matdb::MaterialDimension::Curve) {
                name += "__Curve";
            } else {
                name += "__Volume";
            }
            ++candidates[name];
            reserved.insert(name);
        }
        preferred.push_back(std::move(name));
    }
    for (std::size_t index = 0; index < generated.size(); ++index) {
        auto& material = generated[index];
        if (originals.at(material.name) == 1U) continue;
        auto name = preferred[index];
        if (originals.count(name) || candidates.at(name) > 1U) {
            const auto base = name + "__id" + std::to_string(material.id);
            name = base;
            std::size_t suffix = 2;
            while (reserved.count(name)) name = base + "_" + std::to_string(suffix++);
        }
        reserved.insert(name);
        material.name = std::move(name);
    }
}

void write_material_subset(const std::filesystem::path& source,
                           const std::set<std::int32_t>& material_codes,
                           const std::filesystem::path& destination) {
    const auto distinct = io::require_distinct_paths({source, destination});
    if (!distinct.distinct) throw std::invalid_argument("material snapshot must not overwrite its source: " + distinct.error);
    auto database = load_database(source);
    for (const auto code : material_codes) {
        if (code <= 0 || database.find(static_cast<::matdb::MaterialId>(code)) == nullptr)
            throw std::invalid_argument("material snapshot references unknown MATDB id " + std::to_string(code));
    }
    const auto records = database.list();
    for (const auto& record : records) {
        if (is_excitation_reservation(record)) continue;
        if (record.id > static_cast<::matdb::MaterialId>(std::numeric_limits<std::int32_t>::max()) ||
            material_codes.find(static_cast<std::int32_t>(record.id)) == material_codes.end())
            database.erase(record.id);
    }
    database.save_atomic_to(destination);
    const auto saved = load_database(destination);
    if (saved.next_id() != database.next_id() ||
        nlohmann::json(saved.list()) != nlohmann::json(database.list()))
        throw std::runtime_error("material snapshot changed during serialization");
}

}  // namespace gds2geo::matdb_bridge
