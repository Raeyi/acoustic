#pragma once

#include "matdb/model.hpp"

#include <cstddef>
#include <filesystem>

namespace matdb::detail {

inline constexpr std::size_t maximum_materials = 100000U;

nlohmann::json read_json_document(const std::filesystem::path& path);
void write_json_document(const nlohmann::json& document, const std::filesystem::path& path);
nlohmann::json encode_portable_property(const MaterialProperty& property);

} // namespace matdb::detail
