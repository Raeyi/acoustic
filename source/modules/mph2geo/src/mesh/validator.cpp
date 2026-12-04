#include "gds2geo/mesh/validator.hpp"
#include "msh_reader.hpp"
#include "msh_ascii.hpp"
#include "port_data.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace gds2geo::mesh {
namespace {

using Tokens = detail::Tokens<detail::ReadMode::validation>;
using Lines = detail::Lines<detail::ReadMode::validation>;
using Tag = std::uint64_t;
using Coordinate = std::array<double, 3>;
using Simplex = std::array<Tag, 4>;
using Face = std::array<Tag, 3>;
using PhysicalKey = std::pair<int, std::int32_t>;

[[noreturn]] void fail(const std::string& message) {
    throw std::runtime_error(message);
}

Coordinate subtract(const Coordinate& a, const Coordinate& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

Coordinate cross(const Coordinate& a, const Coordinate& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]};
}

double dot(const Coordinate& a, const Coordinate& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

struct ScaledEdges {
    std::array<Coordinate, 3> edges{};
    double scale{};
};

ScaledEdges scaled_edges(const std::array<Coordinate, 4>& points, std::size_t count) {
    ScaledEdges result;
    for (std::size_t index = 1; index < count; ++index) {
        result.edges[index - 1U] = subtract(points[index], points[0]);
        for (const auto component : result.edges[index - 1U]) {
            if (!std::isfinite(component)) fail("mesh edge length exceeds numeric range");
            result.scale = std::max(result.scale, std::abs(component));
        }
    }
    if (!(result.scale > 0.0)) fail("degenerate mesh element");
    for (auto& edge : result.edges) for (auto& component : edge) component /= result.scale;
    return result;
}

double triangle_area(const ScaledEdges& edges) {
    const auto normal = cross(edges.edges[0], edges.edges[1]);
    const auto area = (std::sqrt(dot(normal, normal)) * 0.5 * edges.scale) * edges.scale;
    if (!std::isfinite(area) || !(area > 0.0)) fail("non-finite or degenerate triangle area");
    return area;
}

double line_length(const ScaledEdges& edges) {
    const auto length = std::sqrt(dot(edges.edges[0], edges.edges[0])) * edges.scale;
    if (!std::isfinite(length) || !(length > 0.0)) fail("non-finite or degenerate line length");
    return length;
}

std::pair<double, double> tetrahedron_volume_quality(const ScaledEdges& edges) {
    const auto determinant = dot(edges.edges[0], cross(edges.edges[1], edges.edges[2]));
    if (!std::isfinite(determinant) || !(determinant > 0.0))
        fail("nonpositive oriented tetrahedron (inverted or degenerate)");
    const auto volume = ((determinant / 6.0 * edges.scale) * edges.scale) * edges.scale;
    if (!std::isfinite(volume) || !(volume > 0.0)) fail("tetrahedron volume exceeds numeric range");
    double squared_lengths{};
    for (const auto& edge : edges.edges) squared_lengths += dot(edge, edge);
    for (std::size_t a = 0; a < 3; ++a) for (std::size_t b = a + 1; b < 3; ++b) {
        const auto edge = subtract(edges.edges[a], edges.edges[b]);
        squared_lengths += dot(edge, edge);
    }
    const auto quality = 12.0 * std::pow(determinant * 0.5, 2.0 / 3.0) / squared_lengths;
    if (!std::isfinite(quality) || !(quality > 0.0)) fail("invalid tetrahedron quality");
    return {volume, std::min(1.0, quality)};
}

struct FaceHash {
    std::size_t operator()(const Face& face) const noexcept {
        std::size_t value{};
        for (const auto tag : face) {
            const auto next = std::hash<Tag>{}(tag);
            value ^= next + static_cast<std::size_t>(0x9e3779b9U) + (value << 6U) + (value >> 2U);
        }
        return value;
    }
};

struct RequiredFace {
    std::size_t group{};
    unsigned int incident_cells{};
    bool first_negative{};
};

void validate_options(const ValidationOptions& options) {
    const ValidationOptions maximum;
    if (options.maximum_file_bytes == 0 || options.maximum_file_bytes > maximum.maximum_file_bytes ||
        options.maximum_nodes == 0 || options.maximum_nodes > maximum.maximum_nodes ||
        options.maximum_elements == 0 || options.maximum_elements > maximum.maximum_elements ||
        options.maximum_physical_groups == 0 ||
        options.maximum_physical_groups > maximum.maximum_physical_groups ||
        options.maximum_line_bytes == 0 || options.maximum_line_bytes > maximum.maximum_line_bytes)
        fail("mesh validation limits must be positive and no greater than their default ceilings");
    if (options.expected_meters_per_unit &&
        (!std::isfinite(*options.expected_meters_per_unit) || !(*options.expected_meters_per_unit > 0.0)))
        fail("expected mesh meters per unit must be positive and finite");
}

MeshValidationResult validate(
    Lines& lines, const std::vector<PhysicalExpectation>& expected,
    const ValidationOptions& options) {
    MeshValidationResult result;
    std::map<PhysicalKey, std::size_t> group_index;
    if ((!options.physical_groups_are_selections && expected.empty()) || expected.size() > options.maximum_physical_groups)
        fail("expected mesh Physical group set is empty or exceeds its limit");
    for (const auto& group : expected) {
        if ((group.dimension < (options.physical_groups_are_selections ? 0 : 1) || group.dimension > 3) || group.tag <= 0 ||
            (!options.physical_groups_are_selections && group.name.empty()) ||
            group.exact_element_count > options.maximum_elements)
            fail("invalid expected mesh Physical group");
        for (const auto character : group.name) {
            const auto value = static_cast<unsigned char>(character);
            if (value < 32U || value == 127U) fail("control character in expected Physical name");
        }
        if (!group_index.emplace(PhysicalKey{group.dimension, group.tag}, result.groups.size()).second)
            fail("duplicate expected mesh Physical dimension/tag");
        result.groups.push_back({group.dimension, group.tag, group.name, 0U, 0.0, {}, {}, 0U});
    }
    for (const auto tag : options.require_volume_boundary_surface_tags) {
        if (group_index.count({2, tag}) == 0U) fail("required boundary Surface tag is not expected");
    }
    detail::AsciiMeshReader reader(lines, options.maximum_nodes, options.maximum_elements, options.maximum_physical_groups,
                                  options.physical_groups_are_selections);
    if (reader.names().size() != expected.size()) fail("mesh Physical group set differs from validated GEO/MATDB");
    for (const auto& name : reader.names()) {
        const auto found = group_index.find(name.first);
        if (found == group_index.end() || result.groups[found->second].name != name.second)
            fail("mesh Physical dimension/tag/name differs from validated GEO/MATDB");
    }
    for (const auto tag : options.surface_only_volume_entities) {
        if (!options.physical_groups_are_selections || !reader.is41() || !reader.entities().count({3,tag}))
            fail("surface-only policy requires an existing material-trio Volume entity");
    }
    std::map<PhysicalKey,bool> surface_volume_groups;
    for (const auto& entity : reader.entities()) {
        if (entity.first.first != 3) continue;
        const bool surface_volume = options.surface_only_volume_entities.count(entity.first.second) != 0U;
        for (const auto physical : entity.second.physical) {
            const auto inserted = surface_volume_groups.emplace(PhysicalKey{3,physical},surface_volume);
            if (!inserted.second) inserted.first->second = inserted.first->second && surface_volume;
        }
    }
    reader.begin_nodes();
    result.node_count = reader.node_count();
    if (result.node_count == 0U) fail("mesh has no nodes");
    // Earlier exports omitted CAD points/curves and classified shared nodes
    // on retained faces. Keep that historical interpretation when no lower
    // dimensional CAD topology is present.
    const auto complete_classification = reader.is41() &&
        std::any_of(reader.entities().begin(), reader.entities().end(), [](const auto& entry) {
            return entry.first.first == 0 || (entry.first.first == 1 && entry.second.physical.empty());
        });
    std::unordered_map<Tag, detail::AsciiNode> nodes;
    nodes.reserve(result.node_count);
    for (std::size_t index = 0; index < result.node_count; ++index) {
        const auto node = reader.next_node();
        if (node.id == 0 || !nodes.emplace(node.id, node).second) fail("zero or duplicate mesh node tag");
    }
    reader.begin_elements();
    const auto element_count = reader.element_count();
    if (element_count == 0U) fail("mesh has no elements");
    std::vector<Simplex> simplices;
    simplices.reserve(element_count);
    std::vector<Tag> element_tags;
    element_tags.reserve(element_count);
    std::vector<double> measure_corrections(result.groups.size());
    std::unordered_map<Face, RequiredFace, FaceHash> required_faces;
    std::unordered_set<Tag> line_nodes;
    std::set<std::int32_t> line_entities;
    std::unordered_set<Tag> line_elements;
    for (std::size_t index = 0; index < element_count; ++index) {
        const auto element = reader.next_element();
        const auto tag = element.id;
        if (tag == 0) fail("zero mesh element tag");
        element_tags.push_back(tag);
        const auto type = element.type;
        if (type != 1 && type != 2 && type != 4 && !(reader.is41() && type == 15))
            fail("unsupported mesh element: expected first-order point, line, triangle or tetrahedron");
        const auto physical_tag = element.physical;
        const auto elementary_tag = element.entity;
        const auto cad_lower = reader.is41() && (physical_tag == 0 || options.physical_groups_are_selections) && (type == 1 || type == 15);
        if (elementary_tag <= 0 || physical_tag < 0 ||
            (physical_tag == 0 && type != 2 && !cad_lower && !options.physical_groups_are_selections))
            fail("mesh element has no valid Physical/elementary tag");
        const auto dimension = element.dimension;
        if (dimension == 3 && options.surface_only_volume_entities.count(elementary_tag))
            fail("surface-only Volume has tetrahedra");
        const auto group = group_index.find({dimension, physical_tag});
        if (physical_tag != 0 && group == group_index.end())
            fail("mesh element references an unexpected Physical group or dimension");
        const auto node_count = element.node_count;
        Simplex simplex{};
        std::array<Coordinate, 4> points{};
        for (std::size_t node = 0; node < node_count; ++node) {
            simplex[node] = element.nodes[node];
            const auto found = nodes.find(simplex[node]);
            if (found == nodes.end()) fail("mesh element references an unknown node");
            if (complete_classification && (found->second.dimension > dimension ||
                (found->second.dimension == dimension && found->second.entity != elementary_tag)))
                fail("mesh node classification disagrees with element entity");
            points[node] = found->second.xyz;
        }
        std::sort(simplex.begin(), simplex.begin() + static_cast<std::ptrdiff_t>(node_count));
        if (std::adjacent_find(simplex.begin(), simplex.begin() + static_cast<std::ptrdiff_t>(node_count)) !=
            simplex.begin() + static_cast<std::ptrdiff_t>(node_count)) fail("mesh element repeats a node");
        double measure{};
        if (type == 15) {
            ++result.point_count;
        } else if (type == 1) {
            measure = line_length(scaled_edges(points, node_count));
            ++result.line_count;
            if (!cad_lower) {
                line_elements.insert(tag);
                if (!line_entities.insert(elementary_tag).second)
                    fail("each excitation entity must contain exactly one two-node line");
                if (!line_nodes.insert(simplex[0]).second || !line_nodes.insert(simplex[1]).second)
                    fail("excitation lines must use independent node IDs");
            }
        } else if (type == 2) {
            measure = triangle_area(scaled_edges(points, node_count));
            ++result.triangle_count;
            if (options.require_volume_boundary_surface_tags.count(physical_tag) != 0U) {
                const Face face{simplex[0], simplex[1], simplex[2]};
                if (!required_faces.emplace(face, RequiredFace{group->second, 0U, false}).second)
                    fail("duplicate boundary triangle in mesh");
            }
        } else {
            const auto geometry = tetrahedron_volume_quality(scaled_edges(points, node_count));
            measure = geometry.first;
            if (result.tetrahedron_count == 0U || geometry.second < result.min_tetrahedron_quality)
                result.min_tetrahedron_quality = geometry.second;
            ++result.tetrahedron_count;
        }
        const auto accumulate_group = [&](std::int32_t physical) {
            const auto group_offset = group_index.at({dimension,physical});
            auto& summary = result.groups[group_offset];
            for (std::size_t node = 0; node < node_count; ++node) for (std::size_t axis = 0; axis < 3; ++axis) {
                if (summary.element_count == 0U && node == 0U) {
                    summary.minimum[axis] = points[node][axis];
                    summary.maximum[axis] = points[node][axis];
                } else {
                    summary.minimum[axis] = std::min(summary.minimum[axis], points[node][axis]);
                    summary.maximum[axis] = std::max(summary.maximum[axis], points[node][axis]);
                }
            }
            ++summary.element_count;
            const auto corrected = measure - measure_corrections[group_offset];
            const auto total = summary.measure + corrected;
            measure_corrections[group_offset] = (total - summary.measure) - corrected;
            summary.measure = total;
            if (!std::isfinite(total)) fail("integrated mesh measure exceeds numeric range");
        };
        if (reader.is41() && options.physical_groups_are_selections) {
            for (const auto physical : reader.entities().at({dimension,elementary_tag}).physical)
                accumulate_group(physical);
        } else if (physical_tag > 0) accumulate_group(physical_tag);
        simplices.push_back(simplex);
    }
    reader.end_elements();
    const auto resistances = detail::read_port_resistance(lines, line_elements.size());
    result.meters_per_unit = reader.meters_per_unit();
    if (options.expected_meters_per_unit) {
        if (!result.meters_per_unit) fail("mesh GDS2GEOUnits declaration is required");
        if (*result.meters_per_unit != *options.expected_meters_per_unit)
            fail("mesh dim disagrees with expected meters per unit");
    }
    for (const auto& resistance : resistances) {
        if (line_elements.count(resistance.first) == 0U)
            fail("PortResistanceOhm references an unknown or non-line element");
    }
    std::sort(element_tags.begin(), element_tags.end());
    if (std::adjacent_find(element_tags.begin(), element_tags.end()) != element_tags.end())
        fail("duplicate mesh element tag");
    std::vector<Tag>{}.swap(element_tags);
    std::sort(simplices.begin(), simplices.end());
    if (std::adjacent_find(simplices.begin(), simplices.end()) != simplices.end())
        fail("duplicate mesh simplex with identical node tags");
    if (!line_nodes.empty()) {
        for (const auto& simplex : simplices) {
            if (simplex[2] == 0U) continue;
            for (const auto node : simplex) {
                if (line_nodes.count(node) != 0U)
                    fail("port line nodes must be independent of triangle and tetrahedron nodes");
            }
        }
    }
    for (std::size_t index = 0; index < result.groups.size(); ++index) {
        const auto& group = result.groups[index];
        const auto surface_group = surface_volume_groups.find({group.dimension,group.tag});
        if (group.element_count == 0U && (surface_group == surface_volume_groups.end() || !surface_group->second))
            fail("Physical group has no elements of its required dimension: " + group.name);
        if (expected[index].exact_element_count != 0U &&
            group.element_count != expected[index].exact_element_count)
            fail("Physical group element count differs from its exact expectation: " + group.name);
    }
    if (!required_faces.empty()) {
        for (const auto& simplex : simplices) {
            if (simplex[3] == 0) continue;
            for (std::size_t opposite = 0; opposite < 4; ++opposite) {
                Face face{};
                std::size_t next{};
                for (std::size_t node = 0; node < 4; ++node) if (node != opposite) face[next++] = simplex[node];
                const auto match = required_faces.find(face);
                if (match == required_faces.end()) continue;
                auto& incidence = match->second;
                if (++incidence.incident_cells > 2U) fail("boundary mesh triangle has more than two incident tetrahedra");
                const std::array<Coordinate, 4> points{
                    nodes.at(face[0]).xyz, nodes.at(face[1]).xyz, nodes.at(face[2]).xyz, nodes.at(simplex[opposite]).xyz};
                const auto edges = scaled_edges(points, 4U);
                const auto determinant = dot(edges.edges[0], cross(edges.edges[1], edges.edges[2]));
                if (determinant == 0.0 || !std::isfinite(determinant)) fail("degenerate boundary tetrahedron face");
                const auto negative = std::signbit(determinant);
                if (incidence.incident_cells == 1U) incidence.first_negative = negative;
                else if (negative == incidence.first_negative)
                    fail("tetrahedra incident on a Surface triangle are not on opposite sides");
            }
        }
        for (const auto& face : required_faces) {
            if (face.second.incident_cells == 0U)
                fail("Surface triangle does not share exact node tags with any tetrahedron face");
            ++result.groups[face.second.group].shared_face_count;
        }
    }
    result.valid = true;
    result.message = std::string{"MSH "}+(reader.is41() ? "4.1" : "2.2")+
        " ASCII triangles/tetrahedra and Physical material groups validated";
    return result;
}

}  // namespace

MeshValidationResult verify_msh2(
    const std::filesystem::path& mesh_path,
    const std::vector<PhysicalExpectation>& expected_groups,
    const ValidationOptions& options) {
    try {
        validate_options(options);
        Lines lines(mesh_path, options.maximum_file_bytes, options.maximum_line_bytes);
        try {
            return validate(lines, expected_groups, options);
        } catch (const std::exception& error) {
            MeshValidationResult result;
            result.message = "mesh validation failed near line " + std::to_string(lines.line_number()) +
                             ": " + error.what();
            return result;
        }
    } catch (const std::exception& error) {
        MeshValidationResult result;
        result.message = "mesh validation failed: " + std::string{error.what()};
        return result;
    }
}

}  // namespace gds2geo::mesh
