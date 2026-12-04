#pragma once
#include "gds2geo/mesh/dual.hpp"
#include "gds2geo/geoedit/topology.hpp"
#include <optional>

namespace matdb { struct MaterialMapping; }
namespace gds2geo::material_bundle { struct Data; }

namespace gds2geo::mesh {
struct EmViaSizingReference;

struct MeshSizeBounds {
    double maximum;
    double minimum;
};

struct MaterialTrioMeshSize {
    double maximum{};
    double minimum{};
    std::optional<double> conductor_width;
    std::optional<double> via_width;
};

[[nodiscard]] DualMeshPlan material_trio_plan(const std::filesystem::path& geo, double dim);
MaterialTrioMeshSize write_material_trio_meshing_geo(const std::filesystem::path& geo,
    const geoedit::Topology& topology, const material_bundle::Data& materials,
    const std::filesystem::path& wrapper,
    std::optional<MeshSizeBounds> bounds = {},
    GeometryTarget target = GeometryTarget::thermal, const EmViaSizingReference* reference = nullptr);
MaterialTrioMeshSize write_material_trio_meshing_geo(const std::filesystem::path& geo,
    const geoedit::Topology& topology, const ::matdb::MaterialMapping& mapping,
    const std::filesystem::path& wrapper,
    std::optional<MeshSizeBounds> bounds = {},
    GeometryTarget target = GeometryTarget::thermal, const EmViaSizingReference* reference = nullptr);
} // namespace gds2geo::mesh
