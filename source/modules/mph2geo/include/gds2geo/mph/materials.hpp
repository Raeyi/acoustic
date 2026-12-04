#pragma once

#include "gds2geo/io/file_set_write.hpp"
#include "gds2geo/io/pending.hpp"

#include <matdb/material_store.hpp>

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace gds2geo::mph {

struct EntityBinding {
    int dimension{};
    std::int32_t source_tag{};
    std::int32_t geo_tag{};
    std::optional<std::size_t> material_index;
};

struct MaterialInput {
    double dim{};
    std::vector<::matdb::MaterialDefinition> materials;
    std::vector<EntityBinding> entities;
};

// COMSOL property names accepted by the MATDB mapping, including aliases.
[[nodiscard]] std::vector<std::string_view> supported_material_properties();

// Validates the supported properties of assigned source materials and the
// correspondence supplied by the bridge before acquiring a material library write lock.
[[nodiscard]] MaterialInput read_material_input(const nlohmann::json& manifest);

// The caller holds the output directory locks and has verified the staged GEO
// against the actual native topology. The verifier can recheck source identities
// and the temporary/published GEO. The MATDB locks span validation and rollback.
[[nodiscard]] io::FileSetWriteResult publish(
    const MaterialInput& input,
    const ::matdb::MaterialStore& store,
    const std::filesystem::path& library_destination,
    const io::PendingBatch& work,
    const std::filesystem::path& staged_geo,
    const std::filesystem::path& output_geo,
    const std::filesystem::path& output_mapping,
    const std::function<std::string(const std::filesystem::path&)>& verify_geo);

}  // namespace gds2geo::mph
