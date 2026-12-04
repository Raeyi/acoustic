#include "gds2geo/crypto/sha256.hpp"
#include "gds2geo/geo/physical_name.hpp"
#include "gds2geo/geoedit/topology.hpp"
#include "gds2geo/geoedit/line_topology.hpp"
#include "gds2geo/geoedit/surface_topology.hpp"
#include "gds2geo/geoedit/native.hpp"
#include "../mesh/msh_reader.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <limits>
#include <iterator>
#include <iomanip>
#include <locale>
#include <optional>
#include <sstream>
#include <set>
#include <stdexcept>

namespace gds2geo::geoedit {
namespace {
using Input = mesh::detail::Lines<mesh::detail::ReadMode::validation>;
using Entry = mesh::detail::Tokens<mesh::detail::ReadMode::validation>;
using XYZ = std::array<double, 3>;
using XY = std::array<double, 2>;
constexpr std::size_t maximum_entities = 1'000'000U;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(std::string{"geoedit topology: "} + message);
}

std::int32_t absolute(std::int32_t tag) { return tag < 0 ? -tag : tag; }

std::size_t count(Entry& entry, std::size_t maximum) {
    const auto value = entry.integer<std::uint64_t>();
    require(value <= maximum, "entity/adjacency resource limit exceeded");
    return static_cast<std::size_t>(value);
}

XYZ position(const Topology& topology, std::int32_t tag) {
    const auto found = topology.entities.find({0, absolute(tag)});
    require(found != topology.entities.end(), "missing point endpoint");
    const auto& b = found->second.bounds;
    return {{b[0], b[1], b[2]}};
}

long double ulp(double value) {
    auto next = std::nextafter(value, std::numeric_limits<double>::infinity());
    if (!std::isfinite(next)) next = std::nextafter(value, 0.);
    return std::fabs(static_cast<long double>(next) - value);
}

bool uncertain_equal(double a, double b) {
    return a != b && std::fabs(static_cast<long double>(a) - b) <= 4 * (ulp(a) + ulp(b));
}

// This is an arithmetic error bound, never a model-unit length tolerance.
int determinant(long double ax, long double ay, long double bx, long double by) {
    const auto left = ax * by, right = ay * bx;
    const auto value = (left - right) + (std::fma(ax, by, -left) - std::fma(ay, bx, -right));
    require(std::isfinite(left) && std::isfinite(right) && std::isfinite(value),
            "coordinate range exceeds reliable geometric arithmetic");
    if (value == 0) return 0;
    const auto error = 16 * std::numeric_limits<double>::epsilon() *
                       (std::fabs(left) + std::fabs(right));
    require(std::fabs(value) > error, "point is numerically indistinguishable from a boundary; no snapping was applied");
    return value < 0 ? -1 : 1;
}

int orient(const XY& a, const XY& b, const XY& p) {
    return determinant(static_cast<long double>(b[0]) - a[0],
                       static_cast<long double>(b[1]) - a[1],
                       static_cast<long double>(p[0]) - a[0],
                       static_cast<long double>(p[1]) - a[1]);
}

bool on_segment(const XYZ& a, const XYZ& b, const XYZ& point) {
    require(a != b, "degenerate or closed curve is unsupported");
    for (std::size_t axis = 0; axis < 3U; ++axis)
        if (point[axis] < std::min(a[axis], b[axis]) || point[axis] > std::max(a[axis], b[axis])) return false;
    for (std::size_t axis = 0; axis < 3U; ++axis) {
        const auto other = (axis + 1U) % 3U;
        if (determinant(static_cast<long double>(b[axis]) - a[axis],
                        static_cast<long double>(b[other]) - a[other],
                        static_cast<long double>(point[axis]) - a[axis],
                        static_cast<long double>(point[other]) - a[other]) != 0) return false;
    }
    return true;
}

struct Face {
    std::vector<std::vector<XYZ>> rings;
    bool horizontal{};
    XYZ origin{}, direction{};
    std::size_t horizontal_axis{}; // vertical faces project to this XY axis and Z
    bool general{};
    bool native{};
    std::array<XYZ, 3> basis{};
    NativeSurface affine{};
    std::array<long double, 3> normal{};
    std::array<std::size_t, 2> projection{{0, 1}};
};

bool coplanar_lines(const XYZ&, const XYZ&, const XYZ&, const XYZ&);
int exact_plane_sign(const Face&, const XYZ&);
Face support_plane(const PlaneSupport&);
bool inside_general_volume(const Topology&, std::int32_t, const XYZ&,
                           const std::map<std::int32_t, Face>&);
bool supported_point(const CurveSupport&, const XYZ&);

bool within_plane_rounding(const Face& face, const XYZ& point) {
    long double distance{}, magnitude{}, coordinate_rounding{};
    for (std::size_t k = 0; k < 3; ++k) {
        const auto term = face.normal[k]*(static_cast<long double>(point[k])-face.origin[k]);
        distance += term; magnitude += std::fabs(term);
        // Propagate the coordinate ULPs through the dot product. A residual-
        // only bound can reject even one ULP on an axis-aligned native face.
        coordinate_rounding += std::fabs(face.normal[k])*(ulp(point[k])+ulp(face.origin[k]));
    }
    return std::isfinite(distance) && std::isfinite(magnitude) && std::isfinite(coordinate_rounding) &&
        std::fabs(distance) <= 64*std::numeric_limits<double>::epsilon()*magnitude+coordinate_rounding;
}

void general_plane(Face& face, bool strict, bool verify = true) {
    face.general = true;
    face.origin = face.rings.front().front();
    long double maximum{};
    for (const auto& ring : face.rings) for (std::size_t i = 0; i < ring.size(); ++i) {
        const auto& a = ring[i]; const auto& b = ring[(i+1U)%ring.size()];
        std::array<long double, 3> u{}, v{}, normal{};
        for (std::size_t k = 0; k < 3; ++k) {
            u[k] = static_cast<long double>(a[k])-face.origin[k];
            v[k] = static_cast<long double>(b[k])-face.origin[k];
        }
        long double magnitude{};
        for (std::size_t k = 0; k < 3; ++k) {
            const auto j = (k+1U)%3U, l = (k+2U)%3U;
            normal[k] = std::fma(u[j], v[l], -u[l]*v[j]);
            magnitude = std::max(magnitude,std::fabs(normal[k]));
        }
        require(std::isfinite(magnitude), "surface plane arithmetic overflows");
        if (magnitude > maximum) {
            maximum = magnitude; face.normal = normal;
            face.basis = {{face.origin,a,b}};
        }
    }
    require(maximum > 0, "surface vertices are collinear");
    std::size_t dominant{};
    for (std::size_t k = 1; k < 3; ++k)
        if (std::fabs(face.normal[k]) > std::fabs(face.normal[dominant])) dominant = k;
    face.projection = {{(dominant+1U)%3U,(dominant+2U)%3U}};
    if (!verify) return;
    for (const auto& ring : face.rings) for (const auto& point : ring) {
        if (coplanar_lines(face.basis[0],face.basis[1],face.basis[2],point)) continue;
        require(!strict, "surface vertices are not coplanar; no fitting was applied");
        require(within_plane_rounding(face,point), "native surface is not planar within arithmetic rounding");
    }
}

Face make_face(const Topology& topology, std::int32_t surface_tag, const TopologyEntity& entity,
               const std::map<XYZ,XYZ>* coordinates = nullptr, bool validate_plane = true) {
    require(entity.boundary.size() >= 3U, "surface has no polygonal boundary");
    std::map<std::int32_t, std::vector<std::pair<std::size_t, std::int32_t>>> adjacency;
    std::vector<std::pair<std::int32_t, std::int32_t>> edges;
    for (const auto tag : entity.boundary) {
        const auto found = topology.entities.find({1, absolute(tag)});
        require(found != topology.entities.end() && found->second.boundary.size() == 2U,
                "surface boundary is not a straight two-endpoint curve");
        const auto& endpoints = found->second.boundary;
        const auto a = absolute(endpoints[0]), b = absolute(endpoints[1]);
        require(a != b, "closed curve cannot be inferred from its endpoints");
        const auto edge = edges.size();
        edges.emplace_back(a, b);
        adjacency[a].emplace_back(edge, b); adjacency[b].emplace_back(edge, a);
    }
    for (const auto& vertex : adjacency)
        require(vertex.second.size() == 2U, "surface boundary is open, branched or non-manifold");
    Face face;
    std::vector<bool> used(edges.size());
    for (std::size_t start_edge = 0; start_edge < edges.size(); ++start_edge) {
        if (used[start_edge]) continue;
        std::vector<XYZ> ring;
        const auto start = edges[start_edge].first;
        auto current = start;
        auto edge = start_edge;
        do {
            require(!used[edge], "surface ring repeats an edge");
            used[edge] = true;
            const auto point = position(topology,current);
            const auto mapped = coordinates ? coordinates->find(point) : std::map<XYZ,XYZ>::const_iterator{};
            ring.push_back(coordinates && mapped != coordinates->end() ? mapped->second : point);
            current = edges[edge].first == current ? edges[edge].second : edges[edge].first;
            if (current == start) break;
            const auto& next = adjacency.at(current);
            edge = used[next[0].first] ? next[1].first : next[0].first;
        } while (ring.size() <= edges.size());
        require(current == start && ring.size() >= 3U, "invalid surface ring");
        face.rings.push_back(std::move(ring));
    }
    face.origin = face.rings.front().front();
    if (topology.general_planar) {
        const auto certified = topology.surface_planes.find(surface_tag);
        if (certified != topology.surface_planes.end()) {
            auto source = support_plane(certified->second);
            source.native = !topology.native_surfaces.empty();
            source.rings = std::move(face.rings);
            return source;
        }
        general_plane(face,false,validate_plane); return face;
    }
    face.horizontal = true;
    for (const auto& ring : face.rings) for (const auto& p : ring)
        face.horizontal = face.horizontal && p[2] == face.origin[2];
    if (face.horizontal) return face;
    bool direction_found{};
    for (const auto& ring : face.rings) for (const auto& p : ring) {
        if (!direction_found && (p[0] != face.origin[0] || p[1] != face.origin[1])) {
            face.direction = p; direction_found = true;
        }
    }
    require(direction_found, "degenerate vertical surface");
    const auto dx = static_cast<long double>(face.direction[0]) - face.origin[0];
    const auto dy = static_cast<long double>(face.direction[1]) - face.origin[1];
    face.horizontal_axis = std::fabs(dx) >= std::fabs(dy) ? 0U : 1U;
    for (const auto& ring : face.rings) for (const auto& p : ring) {
        const auto left = dx * (static_cast<long double>(p[1]) - face.origin[1]);
        const auto right = dy * (static_cast<long double>(p[0]) - face.origin[0]);
        require(std::isfinite(left) && std::isfinite(right) &&
                std::fabs(left - right) <= 32 * std::numeric_limits<double>::epsilon() *
                                          (std::fabs(left) + std::fabs(right)),
                "surface is neither horizontal nor a planar vertical prism face");
    }
    return face;
}

XY project(const Face& face, const XYZ& p) {
    if (face.general) return {{p[face.projection[0]],p[face.projection[1]]}};
    return face.horizontal ? XY{{p[0], p[1]}} : XY{{p[face.horizontal_axis], p[2]}};
}

// -1 outside, 0 on a ring, 1 inside the outer ring minus all holes.
int projected_position(const Face& face, const XYZ& point) {
    const auto p = project(face, point);
    bool inside{};
    for (const auto& ring : face.rings) for (std::size_t i = 0; i < ring.size(); ++i) {
        const auto a = project(face, ring[i]);
        const auto b = project(face, ring[(i + 1U) % ring.size()]);
        if (p[0] >= std::min(a[0], b[0]) && p[0] <= std::max(a[0], b[0]) &&
            p[1] >= std::min(a[1], b[1]) && p[1] <= std::max(a[1], b[1]) && orient(a, b, p) == 0) return 0;
        if ((a[1] > p[1]) != (b[1] > p[1])) {
            const auto side = orient(a, b, p);
            if ((side > 0) == (b[1] > a[1])) inside = !inside;
        }
    }
    return inside ? 1 : -1;
}

bool on_plane(const Face& face, const XYZ& point) {
    if (exact_plane_sign(face,point) == 0) return true;
    const auto& frame = face.affine;
    if (frame.normal == XYZ{}) return false;
    const auto i = face.projection[0], j = face.projection[1];
    const auto& u = frame.tangents[0];
    const auto& v = frame.tangents[1];
    const auto x = point[i]-frame.origin[i], y = point[j]-frame.origin[j];
    const auto determinant = u[i]*v[j]-u[j]*v[i];
    if (determinant == 0) return false;
    const auto s = (x*v[j]-y*v[i])/determinant;
    const auto t = (u[i]*y-u[j]*x)/determinant;
    for (std::size_t k = 0; k < 3U; ++k) {
        const auto coordinate = frame.origin[k] + (s*u[k]+t*v[k]);
        if (coordinate != point[k]) return false;
    }
    return true;
}

bool on_face(const Face& face, const XYZ& point) {
    const auto projected = project(face, point);
    XY minimum = project(face, face.origin), maximum = minimum;
    for (const auto& ring : face.rings) for (const auto& vertex : ring) {
        const auto xy = project(face, vertex);
        for (std::size_t axis = 0; axis < 2U; ++axis) {
            minimum[axis] = std::min(minimum[axis], xy[axis]);
            maximum[axis] = std::max(maximum[axis], xy[axis]);
        }
    }
    for (std::size_t axis = 0; axis < 2U; ++axis)
        if (projected[axis] < minimum[axis] || projected[axis] > maximum[axis]) return false;
    if (face.general) {
        if (!on_plane(face,point)) return false;
    } else if (face.horizontal) {
        if (face.origin[2] != point[2]) {
            require(!uncertain_equal(face.origin[2], point[2]),
                    "point height is numerically indistinguishable from a surface; no snapping was applied");
            return false;
        }
    } else if (orient({{face.origin[0], face.origin[1]}},
                      {{face.direction[0], face.direction[1]}}, {{point[0], point[1]}}) != 0) return false;
    return projected_position(face, point) >= 0;
}

PointHost unique_host(const std::vector<std::int32_t>& candidates, int dimension) {
    require(candidates.size() <= 1U, "point matches multiple independent entities; host selection is ambiguous");
    return candidates.empty() ? PointHost{} : PointHost{dimension, candidates.front()};
}

using Ring = std::vector<XYZ>;
using SurfaceSignature = std::vector<Ring>;
using CoordinateMap = std::map<XYZ, XYZ>;

bool same_number(double a, double b) { return a == b || uncertain_equal(a, b); }

std::vector<std::int32_t> native_endpoint_tags(const Topology& topology, const XYZ& point) {
    std::set<std::int32_t> tags;
    for (const auto& curve : topology.native_curves) {
        const auto& boundary = topology.entities.at({1,curve.first}).boundary;
        const auto saved = topology.curve_supports.find(curve.first);
        for (std::size_t i = 0; i < curve.second.endpoints.size(); ++i)
            if (curve.second.endpoints[i] == point ||
                (saved != topology.curve_supports.end() && saved->second.endpoints[i] == point))
                tags.insert(absolute(boundary[i]));
    }
    return {tags.begin(), tags.end()};
}

bool collinear(const XYZ& a, const XYZ& b, const XYZ& p) {
    return a != b && on_segment(a, b, p);
}

Ring canonical_ring(Ring ring) {
    bool removed = true;
    while (removed && ring.size() > 3U) {
        removed = false;
        for (std::size_t i = 0; i < ring.size(); ++i)
            if (collinear(ring[(i + ring.size() - 1U) % ring.size()], ring[(i + 1U) % ring.size()], ring[i])) {
                ring.erase(ring.begin() + static_cast<std::ptrdiff_t>(i)); removed = true; break;
            }
    }
    require(ring.size() >= 3U, "editing created a degenerate surface ring");
    const auto minimum = std::min_element(ring.begin(), ring.end());
    std::rotate(ring.begin(), minimum, ring.end());
    auto reverse = ring;
    std::reverse(reverse.begin() + 1, reverse.end());
    return reverse < ring ? reverse : ring;
}

std::map<std::int32_t, SurfaceSignature> surface_signatures(const Topology& topology,
                                                          const CoordinateMap& remap) {
    std::map<std::int32_t, SurfaceSignature> result;
    for (const auto& item : topology.entities) if (item.first.first == 2) {
        auto face = make_face(topology, item.first.second, item.second);
        SurfaceSignature signature;
        for (auto& ring : face.rings) {
            for (auto& vertex : ring) {
                const auto found = remap.find(vertex);
                if (found != remap.end()) vertex = found->second;
            }
            signature.push_back(canonical_ring(std::move(ring)));
        }
        std::sort(signature.begin(), signature.end());
        result.emplace(item.first.second, std::move(signature));
    }
    return result;
}

using SurfaceOwnership = std::multiset<std::pair<SurfaceSignature, std::vector<std::int32_t>>>;
SurfaceOwnership surface_ownership(const Topology& topology,
                                   const std::map<std::int32_t, SurfaceSignature>& signatures) {
    SurfaceOwnership result;
    for (const auto& item : signatures)
        result.emplace(item.second, topology.entities.at({2, item.first}).physical);
    return result;
}

using VolumeSignature = std::vector<SurfaceSignature>;
using VolumeOwnership = std::multiset<std::pair<VolumeSignature, std::vector<std::int32_t>>>;
VolumeSignature volume_signature(const Topology& topology, std::int32_t tag,
                                 const std::map<std::int32_t, SurfaceSignature>& surfaces) {
    VolumeSignature signature;
    for (const auto boundary : topology.entities.at({3, tag}).boundary) {
        const auto face = surfaces.find(absolute(boundary));
        require(face != surfaces.end(), "missing face while checking volume ownership");
        signature.push_back(face->second);
    }
    std::sort(signature.begin(), signature.end());
    return signature;
}

VolumeOwnership volume_ownership(const Topology& topology,
                                 const std::map<std::int32_t, SurfaceSignature>& surfaces) {
    VolumeOwnership result;
    for (const auto& item : topology.entities) if (item.first.first == 3) {
        result.emplace(volume_signature(topology, item.first.second, surfaces), item.second.physical);
    }
    return result;
}

std::int32_t positive_tag(std::string_view value) {
    Entry entry(value);
    const auto tag = entry.integer<std::int32_t>(); entry.finish();
    require(tag > 0, "nonpositive native constraint tag");
    return tag;
}

std::vector<std::int32_t> tag_list(std::string_view value) {
    std::vector<std::int32_t> result;
    while (true) {
        const auto comma = value.find(',');
        result.push_back(positive_tag(value.substr(0, comma)));
        require(result.size() <= maximum_entities, "native constraint list exceeds resource limit");
        if (comma == std::string_view::npos) break;
        value.remove_prefix(comma + 1U);
    }
    return result;
}

std::optional<std::int32_t> native_declaration(std::string_view line, std::string_view prefix);

std::optional<std::int32_t> circle_center_allocator(std::string_view line) {
    if (line.empty() || line.front() != 'p') return std::nullopt;
    const auto equal = line.find('=');
    if (equal == std::string_view::npos || mesh::detail::trim(line.substr(equal + 1U)) != "newp;")
        return std::nullopt;
    const auto digits = mesh::detail::trim(line.substr(1U, equal - 1U));
    if (digits.empty()) return std::nullopt;
    std::int32_t tag{};
    const auto parsed = std::from_chars(digits.data(), digits.data() + digits.size(), tag);
    if (parsed.ec != std::errc{} || parsed.ptr != digits.data() + digits.size() || tag <= 0)
        return std::nullopt;
    return tag;
}

std::array<std::string_view, 3> arc_fields(std::string_view suffix) {
    suffix = mesh::detail::trim(suffix);
    require(!suffix.empty() && suffix.front() == '=', "missing native arc assignment");
    suffix = mesh::detail::trim(suffix.substr(1U));
    require(suffix.size() >= 3U && suffix.front() == '{' && suffix.substr(suffix.size() - 2U) == "};",
            "malformed native arc assignment");
    suffix = suffix.substr(1U, suffix.size() - 3U);
    const auto first = suffix.find(',');
    require(first != std::string_view::npos, "native arc requires three fields");
    const auto second = suffix.find(',', first + 1U);
    require(second != std::string_view::npos && suffix.find(',', second + 1U) == std::string_view::npos,
            "native arc requires three fields");
    return {mesh::detail::trim(suffix.substr(0, first)),
            mesh::detail::trim(suffix.substr(first + 1U, second - first - 1U)),
            mesh::detail::trim(suffix.substr(second + 1U))};
}

void add_circular_curve(Topology& topology, std::set<std::int32_t>& declared_curves,
    std::int32_t tag, const std::array<std::string_view, 3>& fields, const XYZ& center) {
    const auto start = positive_tag(fields[0]);
    const auto end = positive_tag(fields[2]);
    const auto curve = topology.entities.find({1,tag});
    require(curve != topology.entities.end() && declared_curves.insert(tag).second,
            "unknown or repeated native Circle declaration");
    const auto& boundary = curve->second.boundary;
    require(start != end && boundary.size() == 2U &&
            ((absolute(boundary[0]) == start && absolute(boundary[1]) == end) ||
             (absolute(boundary[0]) == end && absolute(boundary[1]) == start)),
            "native Circle endpoints disagree with the CAD snapshot");
    topology.circular_curve_centers.emplace(tag, center);
}

void read_constraints(Topology& topology, const std::filesystem::path& path) {
    Input input(path, 1024ULL * 1024ULL * 1024ULL, 8U * 1024U * 1024U);
    constexpr std::string_view end_marker = "// GEOEDIT_CONSTRAINTS_V1_END";
    std::set<std::int32_t> declared_points;
    std::set<std::int32_t> declared_curves;
    std::set<std::int32_t> declared_surfaces;
    std::optional<std::int32_t> preceding_allocator;
    std::size_t constraints{};
    bool complete{};
    while (input.remaining_bytes()) {
        const auto line = input.next();
        if (line.empty()) continue;
        require(!complete, "trailing data after native constraint completion marker");
        if (line == end_marker) { complete = true; continue; }
        require(line.front() != '$', "native constraints were exported in mesh format instead of GEO");
        const auto allocator = preceding_allocator;
        preceding_allocator = circle_center_allocator(line);
        if (const auto circle = native_declaration(line, "Circle")) {
            const auto fields = arc_fields(line.substr(line.find(')') + 1U));
            add_circular_curve(topology, declared_curves, *circle, fields, position(topology, positive_tag(fields[1])));
            continue;
        }
        if (const auto tag = native_declaration(mesh::detail::trim(line), "Line"))
            require(topology.entities.count({1,*tag}) && topology.straight_curves.insert(*tag).second,
                    "unknown or repeated native straight edge certificate");
        if (const auto tag = native_declaration(mesh::detail::trim(line), "Plane Surface"))
            require(topology.entities.count({2,*tag}) && topology.planar_surfaces.insert(*tag).second,
                    "unknown or repeated native planar face certificate");
        const bool point_statement = line.substr(0, 5U) == "Point";
        const bool line_statement = line.substr(0, 4U) == "Line";
        const bool curve_statement = line.substr(0, 5U) == "Curve";
        const bool surface_statement = line.substr(0, 7U) == "Surface";
        if (!point_statement && !line_statement && !curve_statement && !surface_statement) continue;
        auto rest = mesh::detail::trim(line.substr(surface_statement ? 7U : line_statement ? 4U : 5U));
        // Curve Loop (and the historical Line Loop spelling) is a boundary
        // construction, not an embedded CAD entity.
        if (!point_statement && rest.substr(0, 4U) == "Loop") continue;
        const int child_dimension = point_statement ? 0 : surface_statement ? 2 : 1;
        require(!rest.empty(), "incomplete native Point/Curve statement");
        if (rest.front() == '(') {
            const auto closing = rest.find(')');
            require(closing != std::string_view::npos, "incomplete native Point/Curve declaration");
            const auto expression = mesh::detail::trim(rest.substr(1U, closing - 1U));
            const auto suffix = mesh::detail::trim(rest.substr(closing + 1U));
            if (point_statement && allocator) {
                const auto center_expression = "p" + std::to_string(*allocator) + " + 1";
                if (expression == center_expression) {
                    // Gmsh 4.11.1 writes this construction point for an OCC arc.
                    // Match its defining Circle before excluding it from the point audit.
                    auto center = XYZ{};
                    const auto coordinates = arc_fields(suffix);
                    for (std::size_t axis = 0; axis < center.size(); ++axis) {
                        Entry coordinate(coordinates[axis]);
                        center[axis] = coordinate.number();
                        coordinate.finish();
                    }
                    require(input.remaining_bytes() > 0, "native auxiliary arc center has no matching Circle");
                    const auto circle_line = input.next();
                    require(native_declaration(circle_line, "Circle") == allocator,
                            "native auxiliary arc center has no matching Circle");
                    const auto fields = arc_fields(circle_line.substr(circle_line.find(')') + 1U));
                    require(fields[1] == center_expression, "native Circle does not use its auxiliary arc center");
                    add_circular_curve(topology, declared_curves, *allocator, fields, center);
                    continue;
                }
            }
            const auto tag = positive_tag(expression);
            require(!suffix.empty() && suffix.front() == '=' && suffix.back() == ';' &&
                    topology.entities.count({child_dimension, tag}) &&
                    (point_statement ? declared_points.insert(tag).second : surface_statement ?
                        declared_surfaces.insert(tag).second : declared_curves.insert(tag).second),
                    "unknown, repeated or malformed native Point/Curve declaration");
            continue;
        }
        require(rest.front() == '{', "unknown native Point/Curve constraint syntax");
        const auto closing = rest.find('}');
        require(closing != std::string_view::npos, "incomplete native embedded Point/Curve list");
        const auto children = tag_list(rest.substr(1U, closing - 1U));
        rest = mesh::detail::trim(rest.substr(closing + 1U));
        int dimension{};
        if (rest.substr(0, 10U) == "In Surface") { dimension = 2; rest.remove_prefix(10U); }
        else if (rest.substr(0, 9U) == "In Volume") { dimension = 3; rest.remove_prefix(9U); }
        else require(false, "unsupported native Point/Curve embedding host");
        rest = mesh::detail::trim(rest);
        require(!rest.empty() && rest.front() == '{', "missing native embedding host tag");
        const auto end = rest.find('}');
        require(end != std::string_view::npos && mesh::detail::trim(rest.substr(end + 1U)) == ";",
                "incomplete or extra fields in native embedding");
        const EntityKey host{dimension, positive_tag(rest.substr(1U, end - 1U))};
        require(dimension > child_dimension, "native embedding host must have a higher dimension");
        require(topology.entities.count(host), "native embedding references absent host");
        require(children.size() <= maximum_entities - constraints, "native embedding count exceeds resource limit");
        constraints += children.size();
        auto& embeddings = point_statement ? topology.point_embeddings : surface_statement ?
            topology.surface_embeddings : topology.curve_embeddings;
        for (const auto tag : children) {
            require(topology.entities.count({child_dimension, tag}), "native embedding references absent Point/Curve");
            auto& hosts = embeddings[tag];
            // Gmsh 4.11.1 repeats a shared endpoint's Point In Volume for
            // each embedded Curve. Embeddings are incidence sets: repeated
            // identical child/host pairs add no geometry or host ambiguity.
            if (std::find(hosts.begin(), hosts.end(), host) == hosts.end()) hosts.push_back(host);
        }
    }
    input.finish();
    const auto actual = static_cast<std::size_t>(std::count_if(topology.entities.begin(), topology.entities.end(),
        [](const auto& item) { return item.first.first == 0; }));
    require(complete && declared_points.size() == actual,
            "native constraint audit is incomplete or omits CAD points");
    topology.constraints_complete = true;
}

void verify_associations(const Topology& base, const Topology& edited,
                         const std::vector<XYZ>& points, const CoordinateMap& remap,
                         const std::map<std::int32_t, SurfaceSignature>& base_surfaces,
                         const std::map<std::int32_t, SurfaceSignature>& edited_surfaces) {
    require(edited.constraints_complete, "native embedding constraints were not completely audited");
    std::map<XYZ, std::vector<std::int32_t>> point_tags;
    std::map<std::int32_t, std::vector<std::int32_t>> point_curves;
    const auto canonical = [&](const XYZ& p) {
        const auto found = remap.find(p); return found == remap.end() ? p : found->second;
    };
    for (const auto& item : edited.entities) {
        if (item.first.first == 0) point_tags[canonical(position(edited, item.first.second))].push_back(item.first.second);
        if (item.first.first == 1) for (const auto endpoint : item.second.boundary)
            point_curves[absolute(endpoint)].push_back(item.first.second);
    }
    for (const auto& p : points) {
        const auto found = point_tags.find(p);
        require(found != point_tags.end() && found->second.size() == 1U,
                "edited point does not have a unique actual CAD identity");
        const auto tag = found->second.front();
        const auto expected = locate_point(base, p);
        const auto curves = point_curves.find(tag);
        const bool on_curve = curves != point_curves.end() && !curves->second.empty();
        const auto embedding = edited.point_embeddings.find(tag);
        const bool embedded = embedding != edited.point_embeddings.end() && !embedding->second.empty();
        if (expected.dimension == -1) {
            require(!on_curve && !embedded, "Gmsh attached a free point to geometry; no automatic proximity connection is allowed");
        } else if (expected.dimension == 1) {
            require(on_curve && curves->second.size() == 2U && !embedded,
                    "curve point did not create exactly two shared boundary segments");
            const auto& original = base.entities.at({1, expected.tag}).boundary;
            require(original.size() == 2U, "unsupported original curve boundary");
            const auto a = position(base, original[0]), b = position(base, original[1]);
            bool below{}, above{};
            std::size_t axis{};
            for (std::size_t i = 1; i < 3U; ++i)
                if (std::fabs(b[i] - a[i]) > std::fabs(b[axis] - a[axis])) axis = i;
            for (const auto curve : curves->second) {
                const auto& endpoints = edited.entities.at({1, curve}).boundary;
                require(endpoints.size() == 2U, "unsupported edited boundary curve");
                for (const auto endpoint : endpoints) {
                    const auto q = canonical(position(edited, endpoint));
                    require(on_segment(a, b, q), "Gmsh connected the point to a different boundary curve");
                    if (absolute(endpoint) != tag) { below = below || q[axis] < p[axis]; above = above || q[axis] > p[axis]; }
                }
            }
            require(below && above, "new curve point is not between its two boundary segments");
        } else {
            require((expected.dimension == 2 || expected.dimension == 3) && !on_curve && embedded &&
                    embedding->second.size() == 1U && embedding->second.front().first == expected.dimension,
                    "native point embedding differs from its unique geometric host");
            const auto actual = embedding->second.front();
            if (expected.dimension == 2)
                require(base_surfaces.at(expected.tag) == edited_surfaces.at(actual.second),
                        "Gmsh embedded the point in a different surface");
            else require(volume_signature(base, expected.tag, base_surfaces) ==
                         volume_signature(edited, actual.second, edited_surfaces),
                         "Gmsh embedded the point in a different volume");
        }
    }
}
} // namespace

std::int32_t Topology::maximum_point_tag() const {
    const auto end = entities.lower_bound({1, 0});
    return end == entities.begin() ? 0 : std::prev(end)->first.second;
}

Topology read_topology(const std::filesystem::path& path, bool physical_selections) {
    Input input(path);
    input.require("$MeshFormat"); input.require("4.1 0 8"); input.require("$EndMeshFormat");
    Topology result;
    auto marker = input.next();
    if (marker == "$PhysicalNames") {
        const auto groups = input.count(10'000U, "PhysicalNames");
        for (std::size_t i = 0; i < groups; ++i) {
            Entry entry(input.next());
            const auto dim = entry.integer<int>(), tag = entry.integer<std::int32_t>();
            const auto name = entry.rest();
            require(dim >= 0 && dim <= 3 && tag > 0 && name.size() >= (physical_selections ? 2U : 3U) &&
                    name.front() == '"' && name.back() == '"', "invalid Physical name");
            require(result.physical_names.emplace(EntityKey{dim, tag}, std::string{name.substr(1U, name.size() - 2U)}).second,
                    "duplicate Physical name identity");
        }
        input.require("$EndPhysicalNames"); marker = input.next();
    }
    require(marker == "$Entities", "CAD snapshot requires Entities");
    Entry header(input.next());
    std::array<std::size_t, 4> counts{};
    std::size_t total{}, boundary_total{}, physical_total{};
    for (auto& value : counts) { value = count(header, maximum_entities - total); total += value; }
    header.finish();
    require(total > 0 && total <= input.remaining_bytes() / 10U, "invalid CAD entity count");
    for (int dim = 0; dim <= 3; ++dim) for (std::size_t i = 0; i < counts[static_cast<std::size_t>(dim)]; ++i) {
        Entry entry(input.next());
        const auto tag = entry.integer<std::int32_t>();
        require(tag > 0, "invalid CAD entity tag");
        TopologyEntity entity;
        for (std::size_t axis = 0; axis < (dim ? 6U : 3U); ++axis) entity.bounds[axis] = entry.number();
        if (!dim) std::copy_n(entity.bounds.begin(), 3U, entity.bounds.begin() + 3);
        for (std::size_t axis = 0; axis < 3U; ++axis)
            require(entity.bounds[axis] <= entity.bounds[axis + 3U], "reversed CAD bounds");
        const auto groups = count(entry, physical_selections ?
            std::min<std::size_t>(10'000U,maximum_entities-physical_total) : 1U);
        physical_total+=groups;
        std::set<std::int32_t> memberships;
        for (std::size_t p = 0; p < groups; ++p) {
            const auto group = entry.integer<std::int32_t>();
            require(group > 0 && memberships.insert(group).second,"invalid or repeated Physical membership");
            if (physical_selections) {
                result.physical_names.emplace(EntityKey{dim,group},std::string{});
                require(result.physical_names.size() <= 10'000U,"Physical selection group limit exceeded");
            } else require(result.physical_names.count({dim, group}), "unknown entity material");
            entity.physical.push_back(group);
        }
        if (physical_selections) std::sort(entity.physical.begin(),entity.physical.end());
        if (dim) {
            const auto size = count(entry, maximum_entities - boundary_total); boundary_total += size;
            std::set<std::int32_t> seen;
            for (std::size_t j = 0; j < size; ++j) {
                const auto child = entry.integer<std::int32_t>();
                require(child != 0 && child != std::numeric_limits<std::int32_t>::min() && seen.insert(child).second,
                        "invalid or repeated boundary reference");
                entity.boundary.push_back(child);
            }
        }
        entry.finish();
        require(result.entities.emplace(EntityKey{dim, tag}, std::move(entity)).second, "duplicate CAD entity");
    }
    input.require("$EndEntities");
    // Gmsh -0 normally omits both sections. Also accept explicit empty blocks.
    if (input.remaining_bytes()) {
        auto next = input.next();
        while (next.empty() && input.remaining_bytes()) next = input.next();
        if (!next.empty()) {
            require(next == "$Nodes", "unexpected section in CAD snapshot");
            input.require("0 0 0 0"); input.require("$EndNodes");
            input.require("$Elements"); input.require("0 0 0 0"); input.require("$EndElements");
        }
    }
    input.finish();
    for (const auto& item : result.entities) for (const auto child : item.second.boundary)
        require(result.entities.count({item.first.first - 1, absolute(child)}), "entity references absent boundary");
    return result;
}

Topology read_topology(const std::filesystem::path& path,
                       const std::filesystem::path& coordinates_path,
                       const std::filesystem::path& constraints_path, bool physical_selections) {
    auto result = read_topology(path,physical_selections);
    Input input(coordinates_path, 128ULL * 1024ULL * 1024ULL, 512U);
    Entry header(input.next());
    require(header.next() == "GEOEDIT_POINTS_V1", "unknown precise-coordinate sidecar format");
    const auto points = count(header, maximum_entities); header.finish();
    const auto actual = static_cast<std::size_t>(std::count_if(result.entities.begin(), result.entities.end(),
        [](const auto& item) { return item.first.first == 0; }));
    require(points == actual, "precise-coordinate point count differs from CAD snapshot");
    std::set<std::int32_t> seen;
    for (std::size_t i = 0; i < points; ++i) {
        Entry entry(input.next());
        const auto tag = entry.integer<std::int32_t>();
        const auto found = result.entities.find({0, tag});
        require(tag > 0 && found != result.entities.end() && seen.insert(tag).second,
                "unknown or duplicate precise-coordinate point tag");
        for (std::size_t axis = 0; axis < 3U; ++axis) {
            const auto value = entry.number();
            require(same_number(found->second.bounds[axis], value),
                    "precise point coordinate contradicts the CAD snapshot");
            found->second.bounds[axis] = found->second.bounds[axis + 3U] = value;
        }
        entry.finish();
    }
    input.finish();
    if (!constraints_path.empty()) read_constraints(result, constraints_path);
    return result;
}

PointHost locate_point(const Topology& topology, const XYZ& point) {
    for (const auto coordinate : point) require(std::isfinite(coordinate), "nonfinite query coordinate");
    std::vector<std::int32_t> candidates;
    bool uncertain_vertex{};
    for (const auto& item : topology.entities) if (item.first.first == 0) {
        const auto p = position(topology, item.first.second);
        if (p == point) candidates.push_back(item.first.second);
        else {
            bool close = true;
            for (std::size_t axis = 0; axis < 3U; ++axis)
                close = close && (p[axis] == point[axis] || uncertain_equal(p[axis], point[axis]));
            uncertain_vertex = uncertain_vertex || close;
        }
    }
    if (!topology.native_curves.empty()) {
        const auto endpoints = native_endpoint_tags(topology, point);
        candidates.insert(candidates.end(), endpoints.begin(), endpoints.end());
        std::sort(candidates.begin(), candidates.end());
        candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
    }
    if (!candidates.empty()) return unique_host(candidates, 0);
    require(!uncertain_vertex, "point is numerically indistinguishable from an existing vertex; no snapping was applied");
    for (const auto& item : topology.entities) if (item.first.first == 1) {
        require(item.second.boundary.size() == 2U, "curve has no two-endpoint straight representation");
        const auto support = topology.curve_supports.find(item.first.second);
        if (support != topology.curve_supports.end() ? supported_point(support->second,point) :
            on_segment(position(topology, item.second.boundary[0]), position(topology, item.second.boundary[1]), point))
            candidates.push_back(item.first.second);
    }
    if (!candidates.empty()) return unique_host(candidates, 1);
    std::map<std::int32_t, Face> faces;
    for (const auto& item : topology.entities) if (item.first.first == 2) {
        auto face = make_face(topology, item.first.second, item.second);
        if (on_face(face, point)) candidates.push_back(item.first.second);
        faces.emplace(item.first.second, std::move(face));
    }
    if (!candidates.empty()) return unique_host(candidates, 2);
    for (const auto& item : topology.entities) if (item.first.first == 3) {
        require(!item.second.boundary.empty(), "volume has no boundary faces");
        if (topology.general_planar) {
            if (inside_general_volume(topology,item.first.second,point,faces)) candidates.push_back(item.first.second);
            continue;
        }
        std::set<double> intersections;
        bool horizontal_face{};
        for (const auto surface : item.second.boundary) {
            const auto found = faces.find(absolute(surface));
            require(found != faces.end(), "missing volume boundary surface");
            const auto& face = found->second;
            if (!face.horizontal) continue;
            horizontal_face = true;
            if (face.origin[2] > point[2] && projected_position(face, point) >= 0)
                intersections.insert(face.origin[2]);
        }
        require(horizontal_face, "volume is not a supported vertical prismatic solid");
        if (intersections.size() % 2U) candidates.push_back(item.first.second);
    }
    return unique_host(candidates, 3);
}

XYZ native_vertex_position(const Topology& topology, const XYZ& point) {
    const auto host = locate_point(topology, point);
    return host.dimension == 0 ? position(topology,host.tag) : point;
}

void verify_point_addition(const Topology& before, const Topology& after,
                          const XYZ& point, std::int32_t tag) {
    require(before.entities.count({0, tag}) == 0U, "new point tag already belongs to the input geometry");
    const auto added = after.entities.find({0, tag});
    require(added != after.entities.end() && added->second.physical.empty(),
            "new point tag was lost or assigned material");
    for (std::size_t axis = 0; axis < 3U; ++axis)
        require(added->second.bounds[axis] == point[axis],
                "Gmsh moved the new point; no automatic snapping is allowed");
    verify_point_additions(before, after, {point});
}

void verify_point_additions(const Topology& base, const Topology& edited,
                           const std::vector<XYZ>& points) {
    require(base.physical_names == edited.physical_names, "editing changed material Physical names");
    require(points.size() <= maximum_entities, "too many declared point additions");
    std::vector<XYZ> expected, actual;
    std::set<XYZ> occupied;
    std::set<XYZ> additions;
    for (const auto& item : base.entities) if (item.first.first == 0) {
        const auto p = position(base, item.first.second);
        expected.push_back(p); occupied.insert(p);
    }
    for (const auto& point : points) {
        for (const auto coordinate : point) require(std::isfinite(coordinate), "nonfinite declared point coordinate");
        require(occupied.insert(point).second, "declared point duplicates a base point or another edit");
        additions.insert(point);
        expected.push_back(point);
    }
    for (const auto& item : edited.entities) {
        if (item.first.first <= 1) require(item.second.physical.empty(), "point/curve material is unsupported");
        if (item.first.first == 0) actual.push_back(position(edited, item.first.second));
    }
    require(expected.size() == actual.size(), "editing merged, lost or unexpectedly created geometric points");
    std::sort(expected.begin(), expected.end()); std::sort(actual.begin(), actual.end());
    CoordinateMap remap;
    for (std::size_t i = 0; i < expected.size(); ++i) {
        if (additions.count(expected[i]))
            require(expected[i] == actual[i], "Gmsh moved a declared point; no automatic snapping is allowed");
        for (std::size_t axis = 0; axis < 3U; ++axis)
            require(same_number(expected[i][axis], actual[i][axis]), "editing moved or replaced an expected geometric point");
        remap.emplace(actual[i], expected[i]);
    }
    const auto old_surfaces = surface_signatures(base, {});
    const auto new_surfaces = surface_signatures(edited, remap);
    require(surface_ownership(base, old_surfaces) == surface_ownership(edited, new_surfaces),
            "editing changed a surface's shape or material ownership");
    require(volume_ownership(base, old_surfaces) == volume_ownership(edited, new_surfaces),
            "editing changed a volume's boundary or material ownership");
    verify_associations(base, edited, points, remap, old_surfaces, new_surfaces);
}

namespace {
using SegmentKey = std::pair<XYZ, XYZ>;

SegmentKey segment_key(XYZ a, XYZ b) {
    return a < b ? SegmentKey{a, b} : SegmentKey{b, a};
}

std::size_t dominant_axis(const XYZ& a, const XYZ& b) {
    std::size_t result{};
    for (std::size_t axis = 1; axis < 3; ++axis)
        if (std::fabs(static_cast<long double>(b[axis])-a[axis]) >
            std::fabs(static_cast<long double>(b[result])-a[result])) result = axis;
    return result;
}

long double segment_parameter(const XYZ& a, const XYZ& b, const XYZ& p) {
    const auto axis = dominant_axis(a, b);
    require(a[axis] != b[axis], "line endpoints are identical");
    return (static_cast<long double>(p[axis])-a[axis]) /
           (static_cast<long double>(b[axis])-a[axis]);
}

XYZ interpolate(const XYZ& a, const XYZ& b, long double t) {
    XYZ result{};
    for (std::size_t axis = 0; axis < 3; ++axis) {
        result[axis] = static_cast<double>(std::fma(t, static_cast<long double>(b[axis])-a[axis],
                                                  static_cast<long double>(a[axis])));
        require(std::isfinite(result[axis]), "line intersection exceeds finite coordinate range");
    }
    return result;
}

struct LineEvents {
    XYZ start{}, end{};
    std::map<long double, XYZ> events;
    const CurveSupport* affine{};
};

void add_event(LineEvents& line, const XYZ& point) {
    const auto t = segment_parameter(line.start, line.end, point);
    require(t >= 0 && t <= 1, "computed intersection is outside its line segment");
    const auto found = line.events.emplace(t, point);
    require(found.second || found.first->second == point,
            "distinct intersections cannot be reliably ordered; no snapping was applied");
    require(line.events.size() <= maximum_entities, "line intersection resource limit exceeded");
}

// Error-free expansions decide exact incidence of binary64 input coordinates.
// In particular, MSVC's binary64 long double must not round a small nonzero
// scalar triple product to zero and connect two genuinely skew lines.
using Expansion = std::vector<double>;

void expansion_add(Expansion& expansion, double scalar) {
    Expansion result;
    result.reserve(expansion.size()+1U);
    for (const auto component : expansion) {
        const auto sum = scalar+component;
        require(std::isfinite(sum), "exact line predicate exceeds finite arithmetic range");
        const auto virtual_component = sum-scalar;
        const auto error = (scalar-(sum-virtual_component))+(component-virtual_component);
        if (error != 0) result.push_back(error);
        scalar = sum;
    }
    if (scalar != 0) result.push_back(scalar);
    expansion = std::move(result);
}

Expansion exact_difference(double a, double b) {
    Expansion result;
    expansion_add(result,a); expansion_add(result,-b); return result;
}

Expansion exact_product(const Expansion& a, const Expansion& b) {
    Expansion result;
    for (const auto first : a) for (const auto second : b) {
        if (first == 0 || second == 0) continue;
        int first_exponent{}, second_exponent{};
        static_cast<void>(std::frexp(first,&first_exponent));
        static_cast<void>(std::frexp(second,&second_exponent));
        // A product of two 53-bit significands can need 106 exact bits. Refuse
        // a range where its low bit would underflow binary64's subnormal floor.
        require(first_exponent+second_exponent >= -968,
                "line coordinates exceed the exact predicate's reliable exponent range");
        const auto product = first*second;
        require(std::isfinite(product), "exact line predicate product overflows");
        expansion_add(result,std::fma(first,second,-product));
        expansion_add(result,product);
    }
    return result;
}

void expansion_sum(Expansion& destination, const Expansion& source, double sign = 1) {
    for (const auto component : source) expansion_add(destination,sign*component);
}

std::array<Expansion,3> exact_direction(const XYZ& a, const XYZ& b) {
    std::array<Expansion,3> result;
    for (std::size_t axis = 0; axis < 3; ++axis) result[axis] = exact_difference(b[axis],a[axis]);
    return result;
}

bool exact_parallel(const XYZ& a, const XYZ& b, const XYZ& c, const XYZ& d) {
    const auto u = exact_direction(a,b), v = exact_direction(c,d);
    for (std::size_t axis = 0; axis < 3; ++axis) {
        const auto other = (axis+1U)%3U;
        auto cross = exact_product(u[axis],v[other]);
        expansion_sum(cross,exact_product(u[other],v[axis]),-1);
        if (!cross.empty()) return false;
    }
    return true;
}

bool exact_on_segment(const XYZ& a, const XYZ& b, const XYZ& point) {
    require(a != b,"line endpoints are identical");
    for (std::size_t axis = 0; axis < 3; ++axis)
        if (point[axis] < std::min(a[axis],b[axis]) || point[axis] > std::max(a[axis],b[axis])) return false;
    return exact_parallel(a,b,a,point);
}

bool coplanar_directions(const std::array<Expansion,3>& u, const std::array<Expansion,3>& v,
                         const std::array<Expansion,3>& w) {
    Expansion result;
    for (std::size_t axis = 0; axis < 3; ++axis) {
        const auto next = (axis+1U)%3U, last = (axis+2U)%3U;
        auto cross = exact_product(v[next],w[last]);
        expansion_sum(cross,exact_product(v[last],w[next]),-1);
        expansion_sum(result,exact_product(u[axis],cross));
    }
    return result.empty();
}

bool coplanar_lines(const XYZ& a, const XYZ& b, const XYZ& c, const XYZ& d) {
    return coplanar_directions(exact_direction(a,b),exact_direction(c,d),exact_direction(a,c));
}

int expansion_sign(const Expansion& value) {
    return value.empty() ? 0 : value.back() < 0 ? -1 : 1;
}

// Classify the exact rational midpoint without rounding it to a CAD point.
// In each projected coordinate, start+end-2*vertex is twice its displacement;
// its expansion preserves incidence even when no binary64 midpoint exists.
int projected_midpoint_position(const Face& face, const XYZ& start, const XYZ& end) {
    const auto first = project(face,start), second = project(face,end);
    bool inside{};
    for (const auto& ring : face.rings) for (std::size_t i = 0; i < ring.size(); ++i) {
        const auto a = project(face,ring[i]), b = project(face,ring[(i+1U)%ring.size()]);
        std::array<Expansion,2> from_a, from_b;
        std::array<int,2> side_a{}, side_b{};
        for (std::size_t axis = 0; axis < 2; ++axis) {
            from_a[axis] = exact_difference(first[axis],a[axis]);
            expansion_sum(from_a[axis],exact_difference(second[axis],a[axis]));
            from_b[axis] = exact_difference(first[axis],b[axis]);
            expansion_sum(from_b[axis],exact_difference(second[axis],b[axis]));
            side_a[axis] = expansion_sign(from_a[axis]);
            side_b[axis] = expansion_sign(from_b[axis]);
        }
        auto cross = exact_product(exact_difference(b[0],a[0]),from_a[1]);
        expansion_sum(cross,exact_product(exact_difference(b[1],a[1]),from_a[0]),-1);
        const auto side = expansion_sign(cross);
        if (!side && side_a[0]*side_b[0] <= 0 && side_a[1]*side_b[1] <= 0) return 0;
        if ((side_a[1] < 0) != (side_b[1] < 0))
            if ((side > 0) == (b[1] > a[1])) inside = !inside;
    }
    return inside ? 1 : -1;
}

Expansion normal_expression(const Face& face, const std::array<Expansion,3>& w) {
    if (face.affine.normal != XYZ{}) {
        Expansion result;
        for (std::size_t k = 0; k < 3U; ++k)
            expansion_sum(result,exact_product(Expansion{face.affine.normal[k]},w[k]));
        return result;
    }
    const auto u = exact_direction(face.basis[0],face.basis[1]);
    const auto v = exact_direction(face.basis[0],face.basis[2]);
    Expansion result;
    for (std::size_t k = 0; k < 3; ++k) {
        const auto j = (k+1U)%3U, l = (k+2U)%3U;
        auto cross = exact_product(u[j],v[l]);
        expansion_sum(cross,exact_product(u[l],v[j]),-1);
        expansion_sum(result,exact_product(cross,w[k]));
    }
    return result;
}

Expansion plane_expression(const Face& face, const XYZ& point) {
    return normal_expression(face,exact_direction(face.origin,point));
}

int exact_plane_sign(const Face& face, const XYZ& point) {
    return expansion_sign(plane_expression(face,point));
}

std::array<Expansion,3> exact_normal(const Face& face) {
    if (face.affine.normal != XYZ{}) return exact_direction({},face.affine.normal);
    const auto u = exact_direction(face.basis[0],face.basis[1]);
    const auto v = exact_direction(face.basis[0],face.basis[2]);
    std::array<Expansion,3> normal;
    for (std::size_t k = 0; k < 3; ++k) {
        const auto j = (k+1U)%3U, l = (k+2U)%3U;
        normal[k] = exact_product(u[j],v[l]);
        expansion_sum(normal[k],exact_product(u[l],v[j]),-1);
    }
    return normal;
}

bool proper_fraction(const Expansion& numerator, const Expansion& denominator) {
    const auto sign = expansion_sign(denominator);
    require(sign != 0,"intersection has a zero exact denominator");
    auto remaining = denominator; expansion_sum(remaining,numerator,-1);
    return expansion_sign(numerator) == sign && expansion_sign(remaining) == sign;
}

double rounded_ratio(Expansion numerator, Expansion denominator) {
    require(!denominator.empty(),"intersection has a zero exact denominator");
    if (numerator.empty()) return 0;
    if (expansion_sign(denominator) < 0) {
        for (auto& component : denominator) component = -component;
        for (auto& component : numerator) component = -component;
    }
    const auto estimate = [](const Expansion& value) {
        long double sum{}; for (const auto component : value) sum += component; return sum;
    };
    auto value = static_cast<double>(estimate(numerator)/estimate(denominator));
    require(std::isfinite(value),"intersection coordinate exceeds the finite range");
    const auto compare_midpoint = [&](double neighbor) {
        require(std::isfinite(neighbor),"intersection is too close to the finite arithmetic limit");
        Expansion midpoint;
        expansion_add(midpoint,value); expansion_add(midpoint,neighbor);
        for (auto& component : midpoint) {
            const auto half = component*.5;
            require(half != 0 || component == 0,"intersection midpoint underflows reliable arithmetic");
            component = half;
        }
        auto difference = numerator;
        expansion_sum(difference,exact_product(denominator,midpoint),-1);
        return expansion_sign(difference);
    };
    for (int correction = 0; correction < 8; ++correction) {
        const auto low = std::nextafter(value,-std::numeric_limits<double>::infinity());
        const auto high = std::nextafter(value,std::numeric_limits<double>::infinity());
        const auto lower = compare_midpoint(low), upper = compare_midpoint(high);
        if (lower < 0) { value = low; continue; }
        if (upper > 0) { value = high; continue; }
        std::uint64_t bits{};
        static_assert(sizeof(bits) == sizeof(value),"line intersections require binary64 coordinates");
        std::memcpy(&bits,&value,sizeof(bits));
        if ((bits&1U) && lower == 0) return low;
        if ((bits&1U) && upper == 0) return high;
        return value;
    }
    require(false,"exact intersection cannot be reliably represented as binary64");
    return 0;
}

XYZ rational_position(const XYZ& start, const std::array<Expansion,3>& direction,
                      const Expansion& parameter, const Expansion& denominator) {
    XYZ result{};
    for (std::size_t axis = 0; axis < 3; ++axis) {
        auto numerator = exact_product(Expansion{start[axis]},denominator);
        expansion_sum(numerator,exact_product(direction[axis],parameter));
        result[axis] = rounded_ratio(std::move(numerator),denominator);
    }
    return result;
}

bool triple_intersection(const Face& a, const Face& b, const Face& c, XYZ& point) {
    const std::array<std::array<Expansion,3>,3> normals{{exact_normal(a),exact_normal(b),exact_normal(c)}};
    std::array<std::array<Expansion,3>,3> crosses;
    for (std::size_t i = 0; i < 3; ++i) for (std::size_t k = 0; k < 3; ++k) {
        const auto& one = normals[(i+1U)%3U]; const auto& two = normals[(i+2U)%3U];
        crosses[i][k] = exact_product(one[(k+1U)%3U],two[(k+2U)%3U]);
        expansion_sum(crosses[i][k],exact_product(one[(k+2U)%3U],two[(k+1U)%3U]),-1);
    }
    Expansion denominator;
    for (std::size_t k = 0; k < 3; ++k) expansion_sum(denominator,exact_product(normals[0][k],crosses[0][k]));
    if (denominator.empty()) return false;
    std::array<Expansion,3> constants;
    const std::array<const Face*,3> faces{{&a,&b,&c}};
    for (std::size_t i = 0; i < 3; ++i) for (std::size_t k = 0; k < 3; ++k)
        expansion_sum(constants[i],exact_product(normals[i][k],Expansion{faces[i]->origin[k]}));
    for (std::size_t k = 0; k < 3; ++k) {
        Expansion numerator;
        for (std::size_t i = 0; i < 3; ++i)
            expansion_sum(numerator,exact_product(constants[i],crosses[i][k]));
        point[k] = rounded_ratio(std::move(numerator),denominator);
    }
    return true;
}

Face support_plane(const PlaneSupport& support) {
    Face face;
    face.rings = {std::vector<XYZ>(support.basis.begin(),support.basis.end())};
    general_plane(face,true);
    face.affine = support.affine;
    if (face.affine.normal != XYZ{}) {
        face.origin = face.affine.origin;
        std::copy(face.affine.normal.begin(),face.affine.normal.end(),face.normal.begin());
        const auto axis = dominant_axis({},face.affine.normal);
        face.projection = {{(axis+1U)%3U,(axis+2U)%3U}};
    }
    return face;
}

PlaneSupport plane_support(const Face& face) { return {face.basis,face.affine}; }

bool supported_line(const CurveSupport& support, const XYZ& a, const XYZ& b) {
    if (support.affine_direction != XYZ{}) {
        const auto direction = exact_direction(a,b);
        const auto offset = exact_direction(support.line[0],a);
        for (std::size_t k = 0; k < 3U; ++k) {
            const auto j = (k+1U)%3U;
            const Expansion first{support.affine_direction[k]}, second{support.affine_direction[j]};
            for (const auto* vector : {&direction,&offset}) {
                auto product = exact_product((*vector)[k],second);
                expansion_sum(product,exact_product((*vector)[j],first),-1);
                if (!product.empty()) return false;
            }
        }
        return true;
    }
    if (!support.intersection)
        return exact_parallel(support.line[0],support.line[1],a,b) &&
               exact_parallel(support.line[0],support.line[1],support.line[0],a);
    for (const auto& plane : support.planes) {
        const auto face = support_plane(plane);
        if (exact_plane_sign(face,a) || exact_plane_sign(face,b)) return false;
    }
    return true;
}

XYZ affine_curve_sample(const CurveSupport& support, const XYZ& point) {
    const auto& direction = support.affine_direction;
    const auto axis = dominant_axis({},direction);
    const auto& origin = support.line[0];
    const double parameter = (point[axis]-origin[axis])/direction[axis];
    XYZ result{};
    for (std::size_t k = 0; k < 3U; ++k) {
        const double offset = parameter*direction[k];
        result[k] = origin[k]+offset;
    }
    return result;
}

bool supported_point(const CurveSupport& support, const XYZ& point) {
    if (!supported_line(support,point,point) &&
        (support.affine_direction == XYZ{} || affine_curve_sample(support,point) != point)) return false;
    const auto t = segment_parameter(support.endpoints[0],support.endpoints[1],point);
    return t >= 0 && t <= 1;
}

// The OCC vertex and a bounded incident curve can have different last bits.
// Preserve boundary incidence by entity ID even at those vertices.
bool native_plane_incidence(const Topology& topology, std::int32_t tag,
                            const Face& face, const XYZ& point) {
    if (topology.native_surfaces.empty()) return false;
    for (const auto& ring : face.rings)
        if (std::find(ring.begin(),ring.end(),point) != ring.end()) return true;
    const auto& boundary = topology.entities.at({2,tag}).boundary;
    return std::any_of(boundary.begin(),boundary.end(),[&](auto edge) {
        const auto support = topology.curve_supports.find(absolute(edge));
        return support != topology.curve_supports.end() && supported_point(support->second,point);
    });
}

std::array<Expansion,3> affine_direction(const CurveSupport& support) {
    return exact_direction({},support.affine_direction);
}

std::optional<XYZ> affine_crossing(const XYZ& origin, const std::array<Expansion,3>& first,
                                  const XYZ& other, const std::array<Expansion,3>& second) {
    const auto offset = exact_direction(origin,other);
    if (!coplanar_directions(first,second,offset)) return std::nullopt;
    for (std::size_t k = 0; k < 3U; ++k) {
        const auto j = (k+1U)%3U;
        auto denominator = exact_product(first[k],second[j]);
        expansion_sum(denominator,exact_product(first[j],second[k]),-1);
        if (denominator.empty()) continue;
        auto numerator = exact_product(offset[k],second[j]);
        expansion_sum(numerator,exact_product(offset[j],second[k]),-1);
        return rational_position(origin,first,numerator,denominator);
    }
    return std::nullopt;
}

bool within_edge(const XYZ& a, const XYZ& b, const XYZ& point) {
    const auto axis = dominant_axis(a,b);
    return point[axis] >= std::min(a[axis],b[axis]) && point[axis] <= std::max(a[axis],b[axis]);
}

bool inside_general_volume(const Topology& topology, std::int32_t tag, const XYZ& point,
                           const std::map<std::int32_t, Face>& faces) {
    // A ray meeting an edge or a vertex is retried with another deterministic
    // direction; such an event must never be guessed to be one crossing.
    const std::array<XYZ,7> directions{{{{1,0,0}},{{0,1,0}},{{0,0,1}},
        {{1,2,3}},{{2,3,5}},{{3,5,7}},{{5,7,11}}}};
    for (const auto& direction : directions) {
        std::size_t crossings{};
        bool degenerate{};
        for (const auto boundary : topology.entities.at({3,tag}).boundary) {
            const auto& face = faces.at(absolute(boundary));
            auto numerator = plane_expression(face,point);
            // Evaluate the normal against the direction without adding the
            // direction to a large point (which could round back to it).
            std::array<Expansion,3> vector;
            for (std::size_t k = 0; k < 3; ++k) vector[k] = Expansion{direction[k]};
            auto denominator = normal_expression(face,vector);
            if (denominator.empty()) continue;
            for (auto& value : numerator) value = -value;
            if (expansion_sign(numerator)*expansion_sign(denominator) <= 0) continue;
            const auto intersection = rational_position(point,vector,numerator,denominator);
            const auto location = projected_position(face,intersection);
            if (location == 0) { degenerate = true; break; }
            if (location > 0) ++crossings;
        }
        if (!degenerate) return crossings%2U != 0;
    }
    require(false,"volume inclusion rays meet unresolved edges; no host was guessed");
    return false;
}

void intersect_segments(LineEvents& first, LineEvents& second,
                        const std::set<XYZ>& fixed,
                        std::map<XYZ, std::vector<PointHost>>& hints, PointHost host = {}) {
    if (!coplanar_lines(first.start,first.end,second.start,second.end)) return;
    bool endpoint{};
    const auto record = [&](const XYZ& point) {
        add_event(first, point); add_event(second, point);
        if (host.dimension >= 1) hints[point].push_back(host);
        endpoint = true;
    };
    for (const auto& point : {first.start, first.end}) if (exact_on_segment(second.start, second.end, point)) {
        record(point);
    }
    for (const auto& point : {second.start, second.end}) if (exact_on_segment(first.start, first.end, point)) {
        record(point);
    }
    // A previously found exact native vertex must win over a rounded analytic
    // intersection, including several boundaries meeting at that vertex.
    for (const auto& event : first.events)
        if (fixed.count(event.second) && exact_on_segment(second.start, second.end, event.second)) record(event.second);
    // A shared endpoint or overlap already supplies every intersection.
    if (endpoint) return;
    const auto eu = exact_direction(first.start,first.end), ev = exact_direction(second.start,second.end);
    const auto ew = exact_direction(first.start,second.start);
    std::size_t x{}, y{};
    Expansion exact_denominator;
    for (std::size_t axis = 0; axis < 3; ++axis) {
        const auto other = (axis+1U)%3U;
        auto value = exact_product(eu[axis],ev[other]);
        expansion_sum(value,exact_product(eu[other],ev[axis]),-1);
        if (!value.empty() && (exact_denominator.empty() || std::fabs(value.back()) > std::fabs(exact_denominator.back()))) {
            exact_denominator = std::move(value); x = axis; y = other;
        }
    }
    if (exact_denominator.empty()) return;
    auto t = exact_product(ew[x],ev[y]); expansion_sum(t,exact_product(ew[y],ev[x]),-1);
    auto s = exact_product(ew[x],eu[y]); expansion_sum(s,exact_product(ew[y],eu[x]),-1);
    if (!proper_fraction(t,exact_denominator) || !proper_fraction(s,exact_denominator)) return;
    // Correct rounding of the exact rational coordinate gives the same point
    // for reversed/extended overlapping inputs, independent of parameterization.
    const auto point = rational_position(first.start,eu,t,exact_denominator);
    require(point != first.start && point != first.end && point != second.start && point != second.end,
            "intersection rounds onto an endpoint; no snapping was applied");
    add_event(first, point); add_event(second, point);
    if (host.dimension >= 1) hints[point].push_back(host);
}

void intersect_supported_curve(LineEvents& line, const LineEvents& native,
                               const CurveSupport& support, const std::set<XYZ>& fixed,
                               std::map<XYZ,std::vector<PointHost>>& hints, PointHost host) {
    const auto record = [&](XYZ point) {
        const auto t = segment_parameter(support.endpoints[0],support.endpoints[1],point);
        if (t < 0 || t > 1) return;
        // An analytically certified endpoint remains its existing native CAD
        // vertex, including native roundoff. This does not make a user-supplied
        // nearby coordinate an exact reuse; locate_point has checked it first.
        if (point == support.endpoints[0]) point = native.start;
        else if (point == support.endpoints[1]) point = native.end;
        add_event(line,point); hints[point].push_back(host);
    };
    if (supported_line(support,line.start,line.end)) {
        for (const auto& point : support.endpoints) {
            const auto t = segment_parameter(line.start,line.end,point);
            if (t >= 0 && t <= 1) record(point);
        }
        for (const auto& point : {line.start,line.end}) if (supported_point(support,point)) record(point);
        return;
    }
    if (support.affine_direction != XYZ{}) {
        bool endpoint{};
        for (const auto& point : {line.start,line.end}) if (supported_point(support,point)) {
            record(point);
            endpoint = true;
        }
        if (endpoint) return;
        const auto point = affine_crossing(line.start,exact_direction(line.start,line.end),
                                           support.line[0],affine_direction(support));
        if (point && within_edge(line.start,line.end,*point)) record(*point);
        return;
    }
    if (!support.intersection) {
        LineEvents candidate{line.start,line.end,line.events}, source{support.line[0],support.line[1],{}};
        std::map<XYZ,std::vector<PointHost>> temporary;
        intersect_segments(candidate,source,fixed,temporary);
        for (const auto& event : source.events) record(event.second);
        return;
    }
    const auto one = support_plane(support.planes[0]), two = support_plane(support.planes[1]);
    auto a = plane_expression(one,line.start), b = plane_expression(one,line.end);
    auto c = plane_expression(two,line.start), d = plane_expression(two,line.end);
    auto denominator = a; expansion_sum(denominator,b,-1);
    if (denominator.empty()) { std::swap(a,c); std::swap(b,d); denominator = a; expansion_sum(denominator,b,-1); }
    if (denominator.empty()) return;
    if (!a.empty() && !b.empty() && expansion_sign(a) == expansion_sign(b)) return;
    auto incidence = exact_product(c,denominator);
    expansion_sum(d,c,-1);
    expansion_sum(incidence,exact_product(d,a));
    if (!incidence.empty()) return;
    record(rational_position(line.start,exact_direction(line.start,line.end),a,denominator));
}

void intersect_face(LineEvents& line, const Face& face, std::int32_t tag,
                    std::map<XYZ, std::vector<PointHost>>& hints) {
    if (face.general) {
        if (face.affine.normal != XYZ{} && (on_plane(face,line.start) || on_plane(face,line.end))) return;
        if (line.affine) {
            const auto& support = *line.affine;
            const auto& origin = support.line[0];
            const auto direction = affine_direction(support);
            const auto denominator = normal_expression(face,direction);
            if (denominator.empty()) return;
            auto numerator = plane_expression(face,origin);
            for (auto& term : numerator) term = -term;
            const auto point = rational_position(origin,direction,numerator,denominator);
            if (within_edge(line.start,line.end,point) && projected_position(face,point) == 1) {
                add_event(line,point); hints[point].push_back({2,tag});
            }
            return;
        }
        const auto a = plane_expression(face,line.start), b = plane_expression(face,line.end);
        if (a.empty() || b.empty() || expansion_sign(a) == expansion_sign(b)) return;
        auto denominator = a; expansion_sum(denominator,b,-1);
        const auto point = rational_position(line.start,exact_direction(line.start,line.end),a,denominator);
        if (projected_position(face,point) == 1) {
            add_event(line,point); hints[point].push_back({2,tag});
        }
        return;
    }
    long double start{}, end{};
    if (face.horizontal) {
        start = static_cast<long double>(line.start[2])-face.origin[2];
        end = static_cast<long double>(line.end[2])-face.origin[2];
    } else {
        const auto dx = static_cast<long double>(face.direction[0])-face.origin[0];
        const auto dy = static_cast<long double>(face.direction[1])-face.origin[1];
        const auto distance = [&](const XYZ& point) {
            const auto px = static_cast<long double>(point[0])-face.origin[0];
            const auto py = static_cast<long double>(point[1])-face.origin[1];
            const auto sign = determinant(dx,dy,px,py);
            if (!sign) return 0.L;
            const auto left = dx*py, right = dy*px;
            return (left-right)+(std::fma(dx,py,-left)-std::fma(dy,px,-right));
        };
        start = distance(line.start); end = distance(line.end);
    }
    if (start == 0 || end == 0 || (start < 0) == (end < 0)) return;
    const auto t = start/(start-end);
    auto point = interpolate(line.start, line.end, t);
    if (face.horizontal) point[2] = face.origin[2];
    // Boundary events are supplied by the exact boundary-curve intersections.
    if (projected_position(face, point) == 1) {
        add_event(line, point); hints[point].push_back({2, tag});
    }
}

bool same_support_line(const XYZ& a, const XYZ& b, const XYZ& c, const XYZ& d) {
    return exact_parallel(a,b,c,d) && exact_parallel(a,b,a,c);
}

// A derived point is represented by binary64 coordinates, but its incidence
// follows the original supporting line and a proven intersection event. This
// avoids demanding that a rounded intersection satisfy two exact equations.
PointHost locate_on_line(const Topology& base, const LineEvents& line, const XYZ& point) {
    std::vector<std::int32_t> candidates;
    for (const auto& item : base.entities) if (item.first.first == 0 && position(base, item.first.second) == point)
        candidates.push_back(item.first.second);
    if (!candidates.empty()) return unique_host(candidates, 0);
    for (const auto& item : base.entities) if (item.first.first == 1) {
        const auto a = position(base, item.second.boundary[0]), b = position(base, item.second.boundary[1]);
        const auto support = base.curve_supports.find(item.first.second);
        const bool certified = support != base.curve_supports.end() && supported_line(support->second,line.start,line.end);
        if (!certified && !same_support_line(line.start, line.end, a, b)) continue;
        const auto t = certified ? segment_parameter(support->second.endpoints[0],support->second.endpoints[1],point) :
                                   segment_parameter(a,b,point);
        if (t >= 0 && t <= 1) candidates.push_back(item.first.second);
    }
    if (!candidates.empty()) return unique_host(candidates, 1);
    std::map<std::int32_t, Face> faces;
    for (const auto& item : base.entities) if (item.first.first == 2) {
        auto face = make_face(base, item.first.second, item.second);
        const auto in_plane = [&](const XYZ& p) {
            if (face.general) return on_plane(face,p);
            return face.horizontal ? p[2] == face.origin[2] :
                orient({{face.origin[0], face.origin[1]}}, {{face.direction[0], face.direction[1]}}, {{p[0], p[1]}}) == 0;
        };
        if (in_plane(line.start) && in_plane(line.end) && projected_position(face, point) >= 0)
            candidates.push_back(item.first.second);
        faces.emplace(item.first.second, std::move(face));
    }
    if (!candidates.empty()) return unique_host(candidates, 2);
    for (const auto& item : base.entities) if (item.first.first == 3) {
        if (base.general_planar) {
            if (inside_general_volume(base,item.first.second,point,faces)) candidates.push_back(item.first.second);
            continue;
        }
        std::set<double> intersections;
        for (const auto surface : item.second.boundary) {
            const auto& face = faces.at(absolute(surface));
            if (face.horizontal && face.origin[2] > point[2] && projected_position(face, point) >= 0)
                intersections.insert(face.origin[2]);
        }
        if (intersections.size()%2U) candidates.push_back(item.first.second);
    }
    return unique_host(candidates, 3);
}
} // namespace

LineAnalysis analyze_lines(const Topology& base, const std::vector<Coordinates>& points,
                           const std::vector<LineRequest>& lines) {
    require(points.size() <= maximum_entities && lines.size() <= maximum_entities,
            "geometry editing resource limit exceeded");
    std::size_t work_budget{};
    const auto spend = [&](std::size_t amount = 1U) {
        require(amount <= 25'000'000U-work_budget, "line intersection analysis exceeds its safe work limit");
        work_budget += amount;
    };
    std::vector<LineEvents> work;
    work.reserve(lines.size());
    for (const auto& point : points) for (const auto coordinate : point)
        require(std::isfinite(coordinate), "nonfinite explicit point coordinate");
    std::set<XYZ> nodes(points.begin(), points.end());
    for (const auto& line : lines) {
        for (const auto& p : {line.start, line.end}) {
            for (const auto coordinate : p) require(std::isfinite(coordinate), "nonfinite line endpoint");
            // Reuse/ambiguity and uncertain existing-point checks use the same
            // strict predicates as the independently supported add-point API.
            spend(base.entities.size()); static_cast<void>(locate_point(base, p));
            nodes.insert(p);
        }
        require(line.start != line.end, "line endpoints must be different");
        work.push_back({line.start, line.end, {{0, line.start}, {1, line.end}}});
    }
    std::vector<std::pair<std::int32_t, LineEvents>> boundaries;
    std::vector<std::pair<std::int32_t, Face>> faces;
    std::vector<XYZ> existing_points;
    for (const auto& item : base.entities) {
        if (item.first.first == 0) existing_points.push_back(position(base, item.first.second));
        if (item.first.first == 1) {
            require(item.second.boundary.size() == 2U, "base curve has no straight two-endpoint representation");
            boundaries.push_back({item.first.second, {position(base, item.second.boundary[0]), position(base, item.second.boundary[1]), {}}});
        }
        if (item.first.first == 2) faces.push_back({item.first.second, make_face(base, item.first.second, item.second)});
    }
    auto fixed = nodes;
    fixed.insert(existing_points.begin(), existing_points.end());
    std::map<XYZ, std::vector<PointHost>> hints;
    for (auto& line : work) {
        for (const auto& point : existing_points) { spend(); if (exact_on_segment(line.start, line.end, point)) add_event(line, point); }
        for (const auto& point : points) { spend(); if (exact_on_segment(line.start, line.end, point)) add_event(line, point); }
        for (auto boundary : boundaries) {
            spend(1U+line.events.size());
            const auto support = base.curve_supports.find(boundary.first);
            if (support == base.curve_supports.end() ||
                (support->second.affine_direction == XYZ{} && !support->second.intersection &&
                 support->second.endpoints == std::array<XYZ,2>{{boundary.second.start,boundary.second.end}} &&
                 supported_line(support->second,boundary.second.start,boundary.second.end)))
                intersect_segments(line,boundary.second,fixed,hints,{1,boundary.first});
            else intersect_supported_curve(line,boundary.second,support->second,fixed,hints,{1,boundary.first});
        }
        for (const auto& face : faces) { spend(); intersect_face(line, face.second, face.first, hints); }
    }
    for (std::size_t i = 0; i < work.size(); ++i) for (std::size_t j = i+1U; j < work.size(); ++j) {
        spend(1U+work[i].events.size()); intersect_segments(work[i], work[j], fixed, hints);
    }
    // A crossing discovered on one overlapping request must also split every
    // other request covering that point, including a point-only operation.
    std::map<XYZ, std::size_t> origins;
    for (std::size_t i = 0; i < work.size(); ++i) for (const auto& event : work[i].events) {
        nodes.insert(event.second); origins.emplace(event.second, i);
    }
    require(nodes.size() <= maximum_entities, "too many noded line coordinates");
    for (auto& line : work) for (const auto& point : nodes) {
        spend();
        if (fixed.count(point)) {
            if (exact_on_segment(line.start, line.end, point)) add_event(line, point);
        } else {
            const auto& source = work.at(origins.at(point));
            if (same_support_line(line.start, line.end, source.start, source.end)) {
                const auto t = segment_parameter(line.start, line.end, point);
                if (t >= 0 && t <= 1) add_event(line, point);
            }
        }
    }
    LineAnalysis result;
    result.nodes.reserve(nodes.size());
    for (const auto& point : nodes) {
        spend(base.entities.size());
        PointHost host;
        if (fixed.count(point)) host = locate_point(base, point);
        else {
            const auto found = hints.find(point);
            if (found != hints.end()) {
                auto dimension = 4;
                for (const auto& hint : found->second) dimension = std::min(dimension, hint.dimension);
                std::set<std::int32_t> tags;
                for (const auto& hint : found->second) if (hint.dimension == dimension) tags.insert(hint.tag);
                require(tags.size() == 1U, "line intersection belongs to multiple independent entities");
                host = {dimension, *tags.begin()};
            } else host = locate_on_line(base, work.at(origins.at(point)), point);
        }
        result.nodes.push_back({point, host});
    }
    std::map<SegmentKey, PointHost> segments;
    std::map<SegmentKey,LineRequest> supports;
    for (const auto& line : work) {
        auto previous = line.events.begin();
        for (auto next = std::next(previous); next != line.events.end(); ++next) {
            require(previous->second != next->second, "line event ordering collapsed a nonzero interval");
            const auto midpoint = interpolate(line.start, line.end, (previous->first+next->first)/2);
            require(midpoint != previous->second && midpoint != next->second,
                    "line interval has no reliably representable interior point");
            spend(base.entities.size()); const auto host = locate_on_line(base, line, midpoint);
            require(host.dimension != 0, "a line interval crosses an unrecorded existing point");
            const auto inserted = segments.emplace(segment_key(previous->second, next->second), host);
            supports.emplace(inserted.first->first,LineRequest{line.start,line.end});
            require(inserted.second || (inserted.first->second.dimension == host.dimension &&
                                        inserted.first->second.tag == host.tag), "overlapping line intervals have ambiguous hosts");
            previous = next;
        }
    }
    for (const auto& item : segments)
        result.segments.push_back({item.first.first,item.first.second,item.second,supports.at(item.first)});
    return result;
}

namespace {
using BoundaryChain = std::map<SegmentKey, std::int64_t>;
using Subdivisions = std::map<SegmentKey, std::vector<XYZ>>;
using ParentMap = std::map<EntityKey, std::vector<EntityKey>>;

void coverage_work(std::size_t& budget, std::size_t amount) {
    require(amount <= 25'000'000U-budget, "geometry coverage audit exceeds its safe work limit");
    budget += amount;
}

std::size_t face_vertices(const Face& face) {
    std::size_t result{};
    for (const auto& ring : face.rings) result += ring.size();
    return result;
}

void add_chain(BoundaryChain& destination, const BoundaryChain& source) {
    for (const auto& item : source) {
        auto& value = destination[item.first];
        value += item.second;
        if (!value) destination.erase(item.first);
    }
}

Face mapped_face(const Topology& topology, std::int32_t tag, const TopologyEntity& entity, const CoordinateMap& remap) {
    // Validate the already independently matched coordinates. Validating the
    // raw OCC vertices first would reject a rounded intersection polyline
    // before its proven common plane can be restored for the audit.
    return make_face(topology,tag,entity,&remap,!topology.general_planar);
}

int ring_orientation(const Face& face, const Ring& ring) {
    const auto origin = project(face, ring.front());
    long double area{}, magnitude{};
    for (std::size_t i = 1; i+1U < ring.size(); ++i) {
        const auto a = project(face, ring[i]), b = project(face, ring[i+1U]);
        const auto left = (static_cast<long double>(a[0])-origin[0])*(static_cast<long double>(b[1])-origin[1]);
        const auto right = (static_cast<long double>(a[1])-origin[1])*(static_cast<long double>(b[0])-origin[0]);
        area += left-right; magnitude += std::fabs(left)+std::fabs(right);
    }
    require(std::isfinite(area) && std::isfinite(magnitude) &&
            std::fabs(area) > 32*std::numeric_limits<double>::epsilon()*magnitude,
            "surface ring orientation is degenerate or numerically unresolved");
    return area < 0 ? -1 : 1;
}

BoundaryChain face_chain(const Face& face, const Subdivisions& subdivisions, std::size_t& budget) {
    BoundaryChain result;
    for (std::size_t r = 0; r < face.rings.size(); ++r) {
        const auto& ring = face.rings[r];
        coverage_work(budget,ring.size());
        std::size_t depth{};
        for (std::size_t other = 0; other < face.rings.size(); ++other) if (r != other) {
            coverage_work(budget,face.rings[other].size());
            Face container = face;
            container.rings = {face.rings[other]};
            const auto location = projected_position(container, ring.front());
            require(location != 0, "surface rings touch ambiguously");
            if (location > 0) ++depth;
        }
        const auto direction = (depth%2U ? -1 : 1)*ring_orientation(face, ring);
        for (std::size_t i = 0; i < ring.size(); ++i) {
            const auto& a = ring[i]; const auto& b = ring[(i+1U)%ring.size()];
            const auto key = segment_key(a, b);
            const auto sign = (a < b ? 1 : -1)*direction;
            const auto split = subdivisions.find(key);
            if (split == subdivisions.end()) result[key] += sign;
            else for (std::size_t part = 1; part < split->second.size(); ++part) {
                const auto& first = split->second[part-1U]; const auto& second = split->second[part];
                result[segment_key(first,second)] += sign*(first < second ? 1 : -1);
            }
        }
    }
    for (auto it = result.begin(); it != result.end();) {
        if (!it->second) it = result.erase(it); else ++it;
    }
    return result;
}

XYZ face_interior(const Face& face, std::size_t& budget) {
    const auto vertices = face_vertices(face);
    std::set<double> levels;
    for (const auto& ring : face.rings) for (const auto& point : ring) levels.insert(project(face, point)[1]);
    for (auto low = levels.begin(); low != levels.end();) {
        auto high = std::next(low);
        if (high == levels.end()) break;
        const auto y = static_cast<double>((static_cast<long double>(*low)+*high)/2);
        ++low;
        if (y == *std::prev(low) || y == *low) continue;
        coverage_work(budget,vertices);
        std::vector<long double> crossings;
        for (const auto& ring : face.rings) for (std::size_t i = 0; i < ring.size(); ++i) {
            const auto a = project(face, ring[i]), b = project(face, ring[(i+1U)%ring.size()]);
            if ((a[1] > y) == (b[1] > y)) continue;
            const auto t = (static_cast<long double>(y)-a[1])/(static_cast<long double>(b[1])-a[1]);
            crossings.push_back(std::fma(t, static_cast<long double>(b[0])-a[0], static_cast<long double>(a[0])));
        }
        std::sort(crossings.begin(), crossings.end());
        require(crossings.size()%2U == 0, "surface scanline has an invalid boundary parity");
        for (std::size_t i = 0; i+1U < crossings.size(); i += 2U) {
            const auto x = static_cast<double>((crossings[i]+crossings[i+1U])/2);
            if (!(x > crossings[i] && x < crossings[i+1U])) continue;
            XYZ point = face.origin;
            if (face.general) {
                const auto a = face.projection[0], b = face.projection[1], c = 3U-a-b;
                point[a] = x; point[b] = y;
                point[c] = static_cast<double>(static_cast<long double>(face.origin[c])-
                    (face.normal[a]*(static_cast<long double>(x)-face.origin[a])+
                     face.normal[b]*(static_cast<long double>(y)-face.origin[b]))/face.normal[c]);
            } else if (face.horizontal) { point[0] = x; point[1] = y; }
            else {
                const auto axis = face.horizontal_axis, other = 1U-axis;
                point[axis] = x; point[2] = y;
                const auto t = (static_cast<long double>(x)-face.origin[axis]) /
                               (static_cast<long double>(face.direction[axis])-face.origin[axis]);
                point[other] = interpolate(face.origin, face.direction, t)[other];
            }
            coverage_work(budget,vertices);
            if (projected_position(face, point) == 1) return point;
        }
    }
    require(false, "surface has no reliably representable interior sample");
    return {};
}

bool same_plane(const Face& a, const Face& b, std::int32_t original,
                const std::map<XYZ,std::set<EntityKey>>& provenance) {
    if (a.general || b.general) {
        require(a.general && b.general,"mixed planar audit representations");
        if (a.native && b.native &&
            std::all_of(b.basis.begin(),b.basis.end(),[&](const auto& p) { return on_plane(a,p); }))
            return true;
        for (const auto& ring : b.rings) for (const auto& point : ring) {
            const auto certified = provenance.find(point);
            if (certified != provenance.end() && certified->second.count({2,original})) continue;
            if (!on_plane(a,point)) return false;
        }
        return true;
    }
    if (a.horizontal != b.horizontal) return false;
    if (a.horizontal) return a.origin[2] == b.origin[2];
    for (const auto& ring : b.rings) for (const auto& p : ring) {
        const auto certified = provenance.find(p);
        if (certified != provenance.end() && certified->second.count({2,original})) continue;
        if (orient({{a.origin[0],a.origin[1]}}, {{a.direction[0],a.direction[1]}}, {{p[0],p[1]}}) != 0) return false;
    }
    return true;
}

ParentMap native_parents(const Topology& topology) {
    ParentMap result;
    for (const auto& item : topology.entities) for (const auto child : item.second.boundary)
        result[{item.first.first-1, absolute(child)}].push_back(item.first);
    for (const auto& item : topology.point_embeddings) for (const auto& host : item.second)
        result[{0,item.first}].push_back(host);
    for (const auto& item : topology.curve_embeddings) for (const auto& host : item.second)
        result[{1,item.first}].push_back(host);
    for (const auto& item : topology.surface_embeddings) for (const auto& host : item.second)
        result[{2,item.first}].push_back(host);
    return result;
}

std::set<EntityKey> geometric_hosts(const ParentMap& parents, EntityKey entity) {
    std::set<EntityKey> result, visited;
    std::vector<EntityKey> pending{entity};
    while (!pending.empty()) {
        const auto current = pending.back(); pending.pop_back();
        if (!visited.insert(current).second) continue;
        if (current.first >= 2) result.insert(current);
        const auto found = parents.find(current);
        if (found != parents.end()) for (const auto& parent : found->second) pending.push_back(parent);
    }
    return result;
}

struct ExpectedVertex {
    XYZ point{};
    PointHost host;
    std::multiset<SegmentKey> edges;
};

void verify_surface_partitions(const Topology& topology) {
    std::map<std::int32_t,std::vector<std::int32_t>> embedded;
    for (const auto& curve : topology.curve_embeddings) for (const auto& host : curve.second)
        if (host.first == 2) embedded[host.second].push_back(curve.first);
    for (const auto& item : embedded) {
        std::map<std::int32_t,std::int32_t> parents;
        const auto root = [&](std::int32_t tag) {
            parents.emplace(tag,tag);
            auto result = tag;
            while (parents.at(result) != result) result = parents.at(result);
            while (tag != result) { const auto next = parents.at(tag); parents[tag] = result; tag = next; }
            return result;
        };
        // Each existing boundary ring is a single vertex in the embedded graph.
        // A bridge between different rings does not split a face; a cycle does.
        for (const auto boundary : topology.entities.at({2,item.first}).boundary) {
            const auto& endpoints = topology.entities.at({1,absolute(boundary)}).boundary;
            require(endpoints.size() == 2U,"surface partition audit requires straight boundary curves");
            parents[root(absolute(endpoints[0]))] = root(absolute(endpoints[1]));
        }
        for (const auto curve : item.second) {
            const auto& endpoints = topology.entities.at({1,curve}).boundary;
            require(endpoints.size() == 2U,"embedded curve has no two endpoints");
            const auto first = root(absolute(endpoints[0])), second = root(absolute(endpoints[1]));
            require(first != second,
                    "embedded line network partitions a surface but distinct Surface entities were not created");
            parents[first] = second;
        }
    }
}
} // namespace

SurfacePlanes verify_geometry_edits(const Topology& base, const Topology& edited,
                           const std::vector<Coordinates>& points, const std::vector<LineRequest>& lines,
                           CurveSupports* curves, CurveLineage* lineage) {
    require(base.physical_names == edited.physical_names, "editing changed material Physical names");
    require(edited.constraints_complete, "native editing constraints were not completely audited");
    verify_surface_partitions(edited);
    const auto analysis = analyze_lines(base, points, lines);
    std::size_t budget{};
    const auto spend = [&](std::size_t amount = 1U) {
        coverage_work(budget,amount);
    };
    std::vector<ExpectedVertex> expected_vertices;
    std::map<std::int32_t,std::size_t> base_vertex_indices;
    std::map<XYZ,std::vector<std::size_t>> coordinate_indices;
    std::set<XYZ> strict(points.begin(),points.end());
    for (const auto& line : lines) { strict.insert(line.start); strict.insert(line.end); }
    for (const auto& item : base.entities) if (item.first.first == 0) {
        const auto p = position(base,item.first.second);
        base_vertex_indices[item.first.second] = expected_vertices.size();
        coordinate_indices[p].push_back(expected_vertices.size());
        expected_vertices.push_back({p,{0,item.first.second},{}});
    }
    std::set<XYZ> declared_points;
    for (const auto& point : points)
        require((base.general_planar || !coordinate_indices.count(point)) && declared_points.insert(point).second,
                "declared point duplicates a base point or another edit");
    for (const auto& node : analysis.nodes) if (!coordinate_indices.count(node.point)) {
        coordinate_indices[node.point].push_back(expected_vertices.size());
        expected_vertices.push_back({node.point,node.host,{}});
    }
    std::vector<XYZ> expected_points, actual_points;
    for (const auto& point : expected_vertices) expected_points.push_back(point.point);
    for (const auto& item : edited.entities) {
        if (item.first.first <= 1) require(item.second.physical.empty(), "point/curve acquired an unsupported material");
        if (item.first.first == 0) actual_points.push_back(position(edited,item.first.second));
    }
    require(expected_points.size() == actual_points.size(), "editing merged, lost or unexpectedly created geometric points");
    std::sort(expected_points.begin(),expected_points.end()); std::sort(actual_points.begin(),actual_points.end());
    CoordinateMap remap;
    if (base.general_planar) {
        std::set<XYZ> unmatched(expected_points.begin(),expected_points.end());
        require(unmatched.size() == expected_points.size(),"surface-stage base contains independent coincident vertices");
        for (const auto& point : actual_points) if (unmatched.erase(point)) remap.emplace(point,point);
        for (const auto& actual : actual_points) if (!remap.count(actual)) {
            std::vector<XYZ> candidates;
            for (const auto& point : unmatched) {
                spend();
                if (strict.count(point)) continue;
                bool equal = true;
                for (std::size_t k = 0; k < 3; ++k) equal = equal && same_number(point[k],actual[k]);
                if (equal) candidates.push_back(point);
            }
            require(candidates.size() == 1U,"Gmsh changed or ambiguously rounded a point/line intersection vertex");
            remap.emplace(actual,candidates.front()); unmatched.erase(candidates.front());
        }
        require(remap.size() == actual_points.size() && unmatched.empty(),"Gmsh collapsed distinct edited point coordinates");
    } else {
        for (std::size_t i = 0; i < expected_points.size(); ++i) {
            if (strict.count(expected_points[i])) require(expected_points[i] == actual_points[i], "Gmsh moved a requested point or line endpoint");
            for (std::size_t axis = 0; axis < 3; ++axis)
                require(same_number(expected_points[i][axis],actual_points[i][axis]), "Gmsh changed a geometric or computed intersection point");
            const auto inserted = remap.emplace(actual_points[i],expected_points[i]);
            require(inserted.second || inserted.first->second == expected_points[i], "Gmsh collapsed distinct point coordinates");
        }
    }
    const auto canonical = [&](const XYZ& p) { return remap.at(p); };
    const auto before_parents = native_parents(base), after_parents = native_parents(edited);
    const auto expected_hosts = [&](PointHost host) {
        return host.dimension < 0 ? std::set<EntityKey>{} : geometric_hosts(before_parents,{host.dimension,host.tag});
    };
    std::map<XYZ,std::set<EntityKey>> provenance;
    for (const auto& vertex : expected_vertices) {
        const auto hosts = expected_hosts(vertex.host);
        provenance[vertex.point].insert(hosts.begin(),hosts.end());
    }
    const auto unique_index = [&](const XYZ& p) {
        const auto& indices = coordinate_indices.at(p);
        require(indices.size() == 1U, "line operation touches coincident independent points");
        return indices.front();
    };
    Subdivisions subdivisions;
    std::map<SegmentKey,std::int64_t> expected_edges, actual_edges;
    std::map<std::int32_t,SegmentKey> actual_curve_edges;
    std::map<SegmentKey,std::vector<PointHost>> expected_edge_hosts;
    std::map<SegmentKey,CurveSupport> expected_edge_supports;
    for (const auto& item : base.entities) if (item.first.first == 1) {
        require(item.second.boundary.size() == 2U, "base curve is not a straight segment");
        const auto first = absolute(item.second.boundary[0]), second = absolute(item.second.boundary[1]);
        const auto a = position(base,first), b = position(base,second);
        CurveSupport support;
        const auto certified = base.curve_supports.find(item.first.second);
        if (certified != base.curve_supports.end()) support = certified->second;
        else { support.line = {{a,b}}; support.endpoints = {{a,b}}; }
        std::vector<XYZ> split{a,b};
        for (const auto& node : analysis.nodes) {
            spend(); if (node.host.dimension == 1 && node.host.tag == item.first.second) split.push_back(node.point);
        }
        const auto key = segment_key(a,b);
        if (base.general_planar) {
            const auto origin = key.first == a ? support.endpoints[0] : support.endpoints[1];
            const auto end = key.first == a ? support.endpoints[1] : support.endpoints[0];
            std::sort(split.begin(),split.end(),[&](const auto& first, const auto& second) {
                return segment_parameter(origin,end,first) < segment_parameter(origin,end,second);
            });
        } else std::sort(split.begin(),split.end());
        split.erase(std::unique(split.begin(),split.end()),split.end());
        const auto inserted = subdivisions.emplace(key,split);
        require(inserted.second || inserted.first->second == split, "coincident base curves have inconsistent subdivision");
        for (std::size_t i = 1; i < split.size(); ++i) {
            const auto edge = segment_key(split[i-1U],split[i]); ++expected_edges[edge];
            expected_edge_hosts[edge].push_back({1,item.first.second});
            auto piece = support;
            const auto canonical_endpoint = [&](const XYZ& p) {
                return p == a ? support.endpoints[0] : p == b ? support.endpoints[1] : p;
            };
            piece.endpoints = {{canonical_endpoint(edge.first),canonical_endpoint(edge.second)}};
            expected_edge_supports.emplace(edge,std::move(piece));
            for (const auto& p : {edge.first,edge.second}) {
                const auto index = p == a ? base_vertex_indices.at(first) : p == b ? base_vertex_indices.at(second) : unique_index(p);
                expected_vertices[index].edges.insert(edge);
            }
        }
    }
    for (const auto& segment : analysis.segments) if (segment.host.dimension != 1) {
        const auto edge = segment_key(segment.start,segment.end); ++expected_edges[edge];
        expected_edge_hosts[edge].push_back(segment.host);
        CurveSupport support; support.line = {{segment.support.start,segment.support.end}};
        support.endpoints = {{edge.first,edge.second}};
        expected_edge_supports.emplace(edge,support);
        expected_vertices[unique_index(edge.first)].edges.insert(edge);
        expected_vertices[unique_index(edge.second)].edges.insert(edge);
    }
    std::map<std::int32_t,std::multiset<SegmentKey>> actual_point_edges;
    for (const auto& item : edited.entities) if (item.first.first == 1) {
        require(item.second.boundary.size() == 2U, "edited curve is not a straight two-endpoint segment");
        const auto first = absolute(item.second.boundary[0]), second = absolute(item.second.boundary[1]);
        const auto edge = segment_key(canonical(position(edited,first)),canonical(position(edited,second)));
        require(edge.first != edge.second, "editing created a degenerate curve");
        ++actual_edges[edge]; actual_curve_edges[item.first.second] = edge;
        actual_point_edges[first].insert(edge); actual_point_edges[second].insert(edge);
    }
    if (expected_edges != actual_edges) {
        std::set<SegmentKey> differences;
        for (const auto& item : expected_edges) differences.insert(item.first);
        for (const auto& item : actual_edges) differences.insert(item.first);
        for (const auto& edge : differences) {
            const auto expected = expected_edges.find(edge), actual = actual_edges.find(edge);
            const auto expected_count = expected == expected_edges.end() ? 0 : expected->second;
            const auto actual_count = actual == actual_edges.end() ? 0 : actual->second;
            if (expected_count == actual_count) continue;
            std::ostringstream message;
            message << std::setprecision(17)
                    << "geoedit topology: edited curves do not exactly cover the base geometry and complete requested lines; segment ("
                    << edge.first[0] << ',' << edge.first[1] << ',' << edge.first[2] << ")->("
                    << edge.second[0] << ',' << edge.second[1] << ',' << edge.second[2]
                    << ") expected " << expected_count << " actual " << actual_count;
            throw std::runtime_error(message.str());
        }
    }

    // Orient outer and hole rings consistently. Internal boundaries cancel in
    // this chain, while omitted regions, overlaps and material changes cannot.
    // No integer grid or model-unit geometric tolerance is introduced.
    std::map<std::int32_t,Face> base_faces, after_faces;
    std::map<std::int32_t,BoundaryChain> base_chains, after_chains, covered;
    std::map<std::int32_t,std::int32_t> surface_base;
    for (const auto& item : base.entities) if (item.first.first == 2) {
        auto face = make_face(base,item.first.second,item.second);
        base_chains[item.first.second] = face_chain(face,subdivisions,budget);
        base_faces.emplace(item.first.second,std::move(face));
    }
    for (const auto& item : edited.entities) if (item.first.first == 2) {
        auto face = mapped_face(edited,item.first.second,item.second,remap);
        const auto sample = face_interior(face,budget);
        std::vector<std::int32_t> candidates;
        for (const auto& original : base_faces) {
            spend(face_vertices(original.second)+face_vertices(face));
            if (base.entities.at({2,original.first}).physical == item.second.physical &&
                same_plane(original.second,face,original.first,provenance) && projected_position(original.second,sample) == 1)
                candidates.push_back(original.first);
        }
        require(candidates.size() == 1U, "edited surface has no unique original geometry/material domain");
        const auto owner = candidates.front();
        surface_base[item.first.second] = owner;
        // All pieces use their original plane's projection orientation. A
        // rounded 45-degree edge must not switch X/Z to Y/Z on only one piece.
        auto source = base_faces.at(owner);
        source.rings = std::move(face.rings);
        face = std::move(source);
        auto chain = face_chain(face,{},budget); add_chain(covered[owner],chain);
        after_chains.emplace(item.first.second,std::move(chain));
        after_faces.emplace(item.first.second,std::move(face));
    }
    require(base_chains == covered, "editing changed surface coverage, holes or material ownership");
    using VolumeCoverage = std::map<std::int32_t,BoundaryChain>;
    using VolumeIdentity = std::pair<std::vector<std::int32_t>,VolumeCoverage>;
    std::map<VolumeIdentity,std::vector<std::int32_t>> original_volumes;
    for (const auto& item : base.entities) if (item.first.first == 3) {
        VolumeCoverage coverage;
        for (const auto surface : item.second.boundary) add_chain(coverage[absolute(surface)],base_chains.at(absolute(surface)));
        original_volumes[{item.second.physical,coverage}].push_back(item.first.second);
    }
    std::map<std::int32_t,std::int32_t> volume_base;
    std::set<std::int32_t> mapped_volumes;
    for (const auto& item : edited.entities) if (item.first.first == 3) {
        VolumeCoverage coverage;
        for (const auto surface : item.second.boundary) {
            const auto tag = absolute(surface);
            add_chain(coverage[surface_base.at(tag)],after_chains.at(tag));
        }
        const auto found = original_volumes.find({item.second.physical,coverage});
        require(found != original_volumes.end() && found->second.size() == 1U,
                "editing changed or ambiguously replaced a volume boundary/material");
        const auto original = found->second.front();
        require(mapped_volumes.insert(original).second, "editing duplicated a volume");
        volume_base[item.first.second] = original;
    }
    require(mapped_volumes.size() == static_cast<std::size_t>(std::count_if(base.entities.begin(),base.entities.end(),
            [](const auto& item) { return item.first.first == 3; })), "editing lost an original volume");
    const auto mapped_hosts = [&](EntityKey entity) {
        std::set<EntityKey> result;
        for (const auto& host : geometric_hosts(after_parents,entity))
            result.insert({host.first,host.first == 2 ? surface_base.at(host.second) : volume_base.at(host.second)});
        return result;
    };
    // Distinct child faces can map to the same original material domain. Check
    // the actual native embedding as well: collapsing those IDs alone would
    // incorrectly accept a point/line attached to the opposite side of a cut.
    for (const auto& embedding : edited.point_embeddings) for (const auto& host : embedding.second)
        if (host.first == 2) {
            spend(face_vertices(after_faces.at(host.second)));
            require(projected_position(after_faces.at(host.second),canonical(position(edited,embedding.first))) >= 0,
                    "native Point embedding is outside its actual child Surface");
        }
    for (const auto& embedding : edited.curve_embeddings) for (const auto& host : embedding.second)
        if (host.first == 2) {
            const auto& edge = actual_curve_edges.at(embedding.first);
            spend(face_vertices(after_faces.at(host.second)));
            // Exact edge-set equality above proves that every base and added
            // boundary crossing is already a CAD endpoint. Thus this atomic
            // open interval cannot leave/reenter the child face between samples.
            int location{};
            if (base.general_planar)
                location = projected_midpoint_position(after_faces.at(host.second),edge.first,edge.second);
            else {
                const auto midpoint = interpolate(edge.first,edge.second,.5L);
                require(midpoint != edge.first && midpoint != edge.second,
                        "embedded curve has no reliably representable interior point");
                location = projected_position(after_faces.at(host.second),midpoint);
            }
            require(location == 1,
                    "native Curve embedding is outside its actual child Surface interior");
        }
    using HostSet = std::set<EntityKey>;
    std::map<SegmentKey,std::multiset<HostSet>> expected_curve_hosts, actual_curve_hosts;
    for (const auto& item : expected_edge_hosts) for (const auto& host : item.second)
        expected_curve_hosts[item.first].insert(expected_hosts(host));
    for (const auto& item : actual_curve_edges) actual_curve_hosts[item.second].insert(mapped_hosts({1,item.first}));
    require(expected_curve_hosts == actual_curve_hosts, "a line segment has missing or unrelated native surface/volume connections");
    using VertexIdentity = std::pair<std::multiset<SegmentKey>,HostSet>;
    std::map<XYZ,std::multiset<VertexIdentity>> expected_points_identity, actual_points_identity;
    for (const auto& point : expected_vertices)
        expected_points_identity[point.point].insert({point.edges,expected_hosts(point.host)});
    for (const auto& item : edited.entities) if (item.first.first == 0)
        actual_points_identity[canonical(position(edited,item.first.second))].insert(
            {actual_point_edges[item.first.second],mapped_hosts(item.first)});
    require(expected_points_identity == actual_points_identity,
            "an edited point has missing, merged or unrelated curve/surface/volume connections");
    SurfacePlanes planes;
    if (base.general_planar) for (const auto& item : after_faces) planes.emplace(item.first,plane_support(item.second));
    if (curves) {
        CurveSupports certified;
        if (base.general_planar) for (const auto& item : actual_curve_edges) {
            auto support = expected_edge_supports.at(item.second);
            const auto& boundary = edited.entities.at({1,item.first}).boundary;
            if (canonical(position(edited,boundary[0])) != item.second.first)
                std::swap(support.endpoints[0],support.endpoints[1]);
            certified.emplace(item.first,std::move(support));
        }
        *curves = std::move(certified);
    }
    if (lineage) {
        CurveLineage certified;
        for (const auto& item : actual_curve_edges) {
            const auto& sources = expected_edge_hosts.at(item.second);
            require(sources.size() == 1U, "edited curve has ambiguous original ownership");
            if (sources.front().dimension == 1) certified.emplace(item.first, sources.front().tag);
        }
        *lineage = std::move(certified);
    }
    return planes;
}

namespace {

Face request_face(const SurfaceRequest& request) {
    Face face; face.rings = {request.vertices};
    general_plane(face,true);
    return face;
}

bool volume_boundary_point(const Topology& topology, std::int32_t tag, const XYZ& point,
                           const std::map<std::int32_t,Face>& faces) {
    for (const auto boundary : topology.entities.at({3,tag}).boundary) {
        const auto surface = absolute(boundary);
        const auto& face = faces.at(surface);
        if (on_face(face,point) || native_plane_incidence(topology,surface,face,point)) return true;
    }
    return false;
}

XYZ volume_interior(const Topology& topology, std::int32_t tag,
                    const std::map<std::int32_t,Face>& faces, std::size_t& budget) {
    XYZ minimum{}, maximum{}; bool first = true;
    for (const auto boundary : topology.entities.at({3,tag}).boundary)
        for (const auto& ring : faces.at(absolute(boundary)).rings) for (const auto& p : ring) {
            if (first) { minimum = maximum = p; first = false; }
            for (std::size_t k = 0; k < 3; ++k) {
                minimum[k] = std::min(minimum[k],p[k]); maximum[k] = std::max(maximum[k],p[k]);
            }
        }
    require(!first,"volume has no polygonal boundary");
    const auto accepts = [&](const XYZ& point) {
        coverage_work(budget,topology.entities.at({3,tag}).boundary.size());
        return !volume_boundary_point(topology,tag,point,faces) && inside_general_volume(topology,tag,point,faces);
    };
    XYZ center{};
    for (std::size_t k = 0; k < 3; ++k)
        center[k] = static_cast<double>((static_cast<long double>(minimum[k])+maximum[k])/2);
    if (accepts(center)) return center;
    for (const auto boundary : topology.entities.at({3,tag}).boundary) {
        const auto& face = faces.at(absolute(boundary));
        const auto point = face_interior(face,budget);
        const auto axis = 3U-face.projection[0]-face.projection[1];
        auto delta = (static_cast<long double>(maximum[axis])-minimum[axis])/4;
        for (std::size_t step = 0; step < 50 && delta > 0; ++step,delta /= 2) {
            for (const auto sign : {-1,1}) {
                auto trial = point; trial[axis] = static_cast<double>(point[axis]+sign*delta);
                if (trial != point && accepts(trial)) return trial;
            }
        }
    }
    require(false,"volume has no reliably representable interior sample");
    return {};
}

int volume_face_side(const Topology& topology, std::int32_t volume,
                     const Face& face, const std::map<std::int32_t,Face>& faces,
                     std::size_t& budget) {
    const auto sample = face_interior(face,budget);
    const auto axis = 3U-face.projection[0]-face.projection[1];
    auto nearest = std::numeric_limits<long double>::infinity();
    for (const auto boundary : topology.entities.at({3,volume}).boundary) {
        const auto& other = faces.at(absolute(boundary));
        if (&other == &face) continue;
        auto numerator = plane_expression(other,sample);
        const auto denominator = exact_normal(other)[axis];
        if (numerator.empty() || denominator.empty()) continue;
        for (auto& value : numerator) value = -value;
        std::array<Expansion,3> direction; direction[axis] = Expansion{1};
        const auto hit = rational_position(sample,direction,numerator,denominator);
        coverage_work(budget,face_vertices(other));
        if (projected_position(other,hit) < 0) continue;
        const auto distance = std::fabs(static_cast<long double>(rounded_ratio(numerator,denominator)));
        require(distance > 0,"local surface side is not reliably representable");
        nearest = std::min(nearest,distance);
    }
    require(std::isfinite(nearest),"closed volume has no next shell intersection along a surface normal axis");
    // Stay strictly before the first other shell intersection; a distant arm
    // of a concave solid must not determine this face's local occupied side.
    auto positive = sample, negative = sample;
    positive[axis] = static_cast<double>(sample[axis]+nearest/2);
    negative[axis] = static_cast<double>(sample[axis]-nearest/2);
    require(positive != sample && negative != sample,"local surface sides round onto the surface");
    const bool plus = inside_general_volume(topology,volume,positive,faces);
    const bool minus = inside_general_volume(topology,volume,negative,faces);
    require(plus != minus,"volume does not occupy exactly one local side of its boundary Surface");
    return plus ? 1 : -1;
}

void verify_volume_partitions(const Topology& topology, std::size_t& budget) {
    // Over GF(2), a new dependent face boundary closes a 2-cycle together
    // with the existing shell/embedded faces. Alexander separation then
    // requires a separate solid. A nonseparating cut through a handled solid
    // stays independent, unlike a naive "all edges touch the shell" test.
    for (const auto& volume : topology.entities) if (volume.first.first == 3) {
        std::map<std::int32_t,std::set<std::int32_t>> pivots;
        const auto insert = [&](std::int32_t tag) {
            std::set<std::int32_t> row;
            for (const auto curve : topology.entities.at({2,tag}).boundary) {
                const auto edge = absolute(curve);
                if (!row.insert(edge).second) row.erase(edge);
            }
            while (!row.empty()) {
                const auto pivot = pivots.find(*row.begin());
                if (pivot == pivots.end()) { pivots.emplace(*row.begin(),std::move(row)); return true; }
                coverage_work(budget,row.size()+pivot->second.size());
                std::set<std::int32_t> difference;
                std::set_symmetric_difference(row.begin(),row.end(),pivot->second.begin(),pivot->second.end(),
                                             std::inserter(difference,difference.end()));
                row = std::move(difference);
            }
            return false;
        };
        for (const auto surface : volume.second.boundary) static_cast<void>(insert(absolute(surface)));
        for (const auto& embedded : topology.surface_embeddings)
            if (std::find(embedded.second.begin(),embedded.second.end(),volume.first) != embedded.second.end())
                require(insert(embedded.first),"embedded surfaces separate a solid but distinct Volume entities were not created");
    }
}

struct SurfaceDomain {
    Face face;
    std::int32_t original{};
    std::vector<std::int32_t> physical;
};

LineEvents analytic_edge(const LineEvents& vertices, const CurveSupport& support) {
    if (support.affine_direction == XYZ{} &&
        (support.intersection || !supported_line(support,support.endpoints[0],support.endpoints[1])))
        return {vertices.start,vertices.end,{}};
    const bool ordered = segment_parameter(vertices.start,vertices.end,support.endpoints[0]) <
                         segment_parameter(vertices.start,vertices.end,support.endpoints[1]);
    return {support.endpoints[ordered ? 0 : 1],support.endpoints[ordered ? 1 : 0],{},
            support.affine_direction == XYZ{} ? nullptr : &support};
}

bool on_analytic_edge(const LineEvents& edge, const XYZ& point) {
    return edge.affine ? supported_point(*edge.affine,point) : exact_on_segment(edge.start,edge.end,point);
}

void intersect_analytic_edges(LineEvents& a, LineEvents& b, const std::set<XYZ>& fixed,
                              std::map<XYZ,std::vector<PointHost>>& hints) {
    if (!a.affine && !b.affine) {
        intersect_segments(a,b,fixed,hints);
        return;
    }
    for (const auto& p : {a.start,a.end}) if (on_analytic_edge(b,p)) add_event(a,p);
    for (const auto& p : {b.start,b.end}) if (on_analytic_edge(a,p)) add_event(a,p);
    if (!a.events.empty()) return;
    const auto first = a.affine ? affine_direction(*a.affine) : exact_direction(a.start,a.end);
    const auto second = b.affine ? affine_direction(*b.affine) : exact_direction(b.start,b.end);
    const auto& origin = a.affine ? a.affine->line[0] : a.start;
    const auto& other = b.affine ? b.affine->line[0] : b.start;
    const auto point = affine_crossing(origin,first,other,second);
    if (point && within_edge(a.start,a.end,*point) && within_edge(b.start,b.end,*point)) add_event(a,*point);
}

XYZ topological_event(const LineEvents& vertices, const LineEvents& support, const XYZ& point) {
    if (point == support.start) return vertices.start;
    if (point == support.end) return vertices.end;
    return point;
}

} // namespace

void validate_surface_request(const SurfaceRequest& request) {
    require(request.vertices.size() >= 3U && request.vertices.size() <= 100'000U,
            "surface requires between three and 100000 ordered vertices");
    std::set<XYZ> unique;
    for (const auto& point : request.vertices) {
        for (const auto value : point) require(std::isfinite(value),"nonfinite surface vertex");
        require(unique.insert(point).second,"surface repeats a vertex; closure is implicit");
    }
    const auto face = request_face(request);
    static_cast<void>(ring_orientation(face,request.vertices));
    std::size_t budget{};
    for (std::size_t i = 0; i < request.vertices.size(); ++i)
        for (std::size_t j = i+1U; j < request.vertices.size(); ++j) {
            coverage_work(budget,1);
            const auto next_i = (i+1U)%request.vertices.size(), next_j = (j+1U)%request.vertices.size();
            LineEvents a{request.vertices[i],request.vertices[next_i],{}},
                       b{request.vertices[j],request.vertices[next_j],{}};
            std::map<XYZ,std::vector<PointHost>> hints;
            intersect_segments(a,b,unique,hints);
            if (a.events.empty()) continue;
            const bool adjacent = next_i == j || next_j == i;
            require(adjacent && a.events.size() == 1U &&
                a.events.begin()->second == (next_i == j ? request.vertices[j] : request.vertices[i]),
                "surface boundary self-intersects or overlaps; no repair was applied");
        }
}

SurfacePlanes verify_surface_edits(const Topology& base, const Topology& edited,
                          const std::vector<SurfaceRequest>& requests, CurveSupports* curves, CurveLineage* lineage) {
    require(!requests.empty(),"surface audit requires at least one request");
    require(base.physical_names == edited.physical_names,"surface editing changed material Physical names");
    require(edited.constraints_complete,"native surface constraints were not completely audited");
    std::size_t budget{};
    std::vector<SurfaceDomain> sources;
    std::map<std::int32_t,Face> base_faces, after_faces;
    for (const auto& item : base.entities) if (item.first.first == 2) {
        // Preserve the old strict prism precondition before enabling general
        // planes for new surfaces and their descendants.
        auto face = make_face(base,item.first.second,item.second);
        if (!face.general) general_plane(face,false);
        sources.push_back({face,item.first.second,item.second.physical});
        base_faces.emplace(item.first.second,std::move(face));
    }
    for (const auto& request : requests) {
        validate_surface_request(request);
        sources.push_back({request_face(request),0,{}});
    }
    require(sources.size() <= maximum_entities,"surface domain resource limit exceeded");
    std::map<SegmentKey,LineEvents> edge_map;
    std::map<SegmentKey,std::set<std::size_t>> edge_sources;
    std::map<SegmentKey,CurveSupport> base_supports;
    std::set<XYZ> fixed, strict;
    for (const auto& item : base.entities) if (item.first.first == 0)
        require(fixed.insert(position(base,item.first.second)).second,
                "surface edit encounters independent coincident points");
    for (const auto& request : requests) for (const auto& p : request.vertices) { fixed.insert(p); strict.insert(p); }
    const auto add_edge = [&](const XYZ& a, const XYZ& b) {
        const auto key = segment_key(a,b);
        edge_map.emplace(key,LineEvents{key.first,key.second,{{0,key.first},{1,key.second}}});
        return key;
    };
    for (std::size_t i = 0; i < sources.size(); ++i)
        for (const auto& ring : sources[i].face.rings) for (std::size_t j = 0; j < ring.size(); ++j)
            edge_sources[add_edge(ring[j],ring[(j+1U)%ring.size()])].insert(i);
    for (const auto& item : base.entities) if (item.first.first == 1) {
        require(item.second.boundary.size() == 2U,"base curve is not a straight segment");
        const auto key = add_edge(position(base,item.second.boundary[0]),position(base,item.second.boundary[1]));
        const auto certified = base.curve_supports.find(item.first.second);
        if (certified != base.curve_supports.end()) base_supports.emplace(key,certified->second);
    }
    std::map<XYZ,std::vector<PointHost>> hints;
    const bool native = !base.native_curves.empty();
    const auto support_for = [&](const SegmentKey& key, const LineEvents& edge) {
        const auto support = base_supports.find(key);
        if (native && support != base_supports.end()) return analytic_edge(edge,support->second);
        return LineEvents{edge.start,edge.end,{}};
    };
    for (auto first = edge_map.begin(); first != edge_map.end(); ++first) {
        const auto first_support = support_for(first->first,first->second);
        for (const auto& p : fixed) {
            coverage_work(budget,1);
            if (on_analytic_edge(first_support,p))
                add_event(first->second,topological_event(first->second,first_support,p));
        }
        for (auto second = std::next(first); second != edge_map.end(); ++second) {
            coverage_work(budget,1U+first->second.events.size());
            if (!native) {
                intersect_segments(first->second,second->second,fixed,hints);
                continue;
            }
            // Two straight native edges issuing from the same actual vertex
            // already intersect there. Their limiting coordinates need not
            // reproduce that vertex independently.
            const auto& a = first->first;
            const auto& b = second->first;
            if (base_supports.count(a) && base_supports.count(b) &&
                (a.first == b.first || a.first == b.second || a.second == b.first || a.second == b.second) &&
                !exact_parallel(a.first,a.second,b.first,b.second)) continue;
            auto first_probe = first_support;
            auto second_probe = support_for(second->first,second->second);
            intersect_analytic_edges(first_probe,second_probe,fixed,hints);
            for (const auto& event : first_probe.events) {
                const auto& p = event.second;
                const auto first_vertex = topological_event(first->second,first_probe,p);
                const auto second_vertex = topological_event(second->second,second_probe,p);
                require(first_vertex == p || second_vertex == p || first_vertex == second_vertex,
                        "curve intersection has conflicting native vertex identities");
                const auto& vertex = first_vertex != p ? first_vertex : second_vertex;
                add_event(first->second,vertex);
                add_event(second->second,vertex);
            }
        }
        for (std::size_t i = 0; i < sources.size(); ++i) {
            coverage_work(budget,face_vertices(sources[i].face));
            const auto source = static_cast<std::int32_t>(i+1U);
            if (!native) {
                intersect_face(first->second,sources[i].face,source,hints);
                continue;
            }
            if (edge_sources[first->first].count(i)) continue;
            auto probe = first_support;
            std::map<XYZ,std::vector<PointHost>> hits;
            intersect_face(probe,sources[i].face,source,hits);
            for (const auto& event : probe.events) {
                const auto vertex = topological_event(first->second,probe,event.second);
                add_event(first->second,vertex);
                hints[vertex].push_back({2,source});
            }
        }
    }
    std::set<XYZ> expected = fixed;
    std::map<XYZ,std::set<EntityKey>> provenance;
    std::map<XYZ,std::set<std::size_t>> boundary_sources;
    for (const auto& item : edge_map) for (const auto& event : item.second.events) {
        expected.insert(event.second);
        for (const auto source : edge_sources[item.first]) {
            provenance[event.second].insert({2,static_cast<std::int32_t>(source+1U)});
            if (native) boundary_sources[event.second].insert(source);
        }
    }
    for (const auto& item : hints) for (const auto& host : item.second)
        if (host.dimension == 2) provenance[item.first].insert({2,host.tag});
    for (const auto& point : expected) for (std::size_t i = 0; i < sources.size(); ++i) {
        coverage_work(budget,1);
        if (on_plane(sources[i].face,point))
            provenance[point].insert({2,static_cast<std::int32_t>(i+1U)});
    }
    // Face/face intersections have endpoints on their original boundaries.
    // Construct the complete common intervals, then intersect their exact
    // supporting planes with every third plane. This includes interior triple
    // points that no original polygon edge passes through.
    std::map<SegmentKey,std::pair<std::size_t,std::size_t>> intersection_edges;
    const auto source_interval = [&](std::size_t source, const XYZ& first, const XYZ& second) {
        for (const auto& edge : edge_sources) if (edge.second.count(source)) {
            const auto& events = edge_map.at(edge.first).events;
            coverage_work(budget,events.size());
            bool has_first{}, has_second{};
            for (const auto& event : events) {
                has_first = has_first || event.second == first;
                has_second = has_second || event.second == second;
            }
            if (has_first && has_second) return true;
        }
        return false;
    };
    for (std::size_t i = 0; i < sources.size(); ++i) for (std::size_t j = i+1U; j < sources.size(); ++j) {
        coverage_work(budget,1);
        const auto& a = sources[i].face; const auto& b = sources[j].face;
        if (same_plane(a,b,static_cast<std::int32_t>(i+1U),{})) continue;
        const auto normal_a = exact_normal(a), normal_b = exact_normal(b);
        std::size_t axis = 3;
        double largest{};
        for (std::size_t k = 0; k < 3; ++k) {
            auto direction = exact_product(normal_a[(k+1U)%3U],normal_b[(k+2U)%3U]);
            expansion_sum(direction,exact_product(normal_a[(k+2U)%3U],normal_b[(k+1U)%3U]),-1);
            if (!direction.empty() && std::fabs(direction.back()) > largest) {
                largest = std::fabs(direction.back()); axis = k;
            }
        }
        if (axis == 3) continue;
        std::vector<XYZ> crossings;
        for (const auto& point : provenance) {
            coverage_work(budget,1);
            if (point.second.count({2,static_cast<std::int32_t>(i+1U)}) &&
                point.second.count({2,static_cast<std::int32_t>(j+1U)}) &&
                ((native && boundary_sources[point.first].count(i)) || projected_position(a,point.first) >= 0) &&
                ((native && boundary_sources[point.first].count(j)) || projected_position(b,point.first) >= 0))
                crossings.push_back(point.first);
        }
        std::sort(crossings.begin(),crossings.end(),[&](const auto& first, const auto& second) {
            return first[axis] < second[axis];
        });
        for (std::size_t k = 1; k < crossings.size(); ++k) {
            require(crossings[k-1U][axis] < crossings[k][axis],"surface intersection events cannot be reliably ordered");
            // Recorded events on one source edge certify its complete interval,
            // including derived endpoints whose coordinates were rounded.
            if ((!source_interval(i,crossings[k-1U],crossings[k]) &&
                 projected_midpoint_position(a,crossings[k-1U],crossings[k]) < 0) ||
                (!source_interval(j,crossings[k-1U],crossings[k]) &&
                 projected_midpoint_position(b,crossings[k-1U],crossings[k]) < 0)) continue;
            const auto key = add_edge(crossings[k-1U],crossings[k]);
            edge_sources[key].insert(i); edge_sources[key].insert(j);
            intersection_edges.emplace(key,std::make_pair(i,j));
        }
    }
    for (const auto& edge : intersection_edges) {
        const auto i = edge.second.first, j = edge.second.second;
        auto& events = edge_map.at(edge.first);
        for (std::size_t k = 0; k < sources.size(); ++k) if (k != i && k != j) {
            coverage_work(budget,1);
            XYZ point;
            if (!triple_intersection(sources[i].face,sources[j].face,sources[k].face,point)) continue;
            const auto t = segment_parameter(events.start,events.end,point);
            if (t < 0 || t > 1 || projected_position(sources[i].face,point) < 0 ||
                projected_position(sources[j].face,point) < 0 || projected_position(sources[k].face,point) < 0) continue;
            add_event(events,point); expected.insert(point);
            for (const auto source : {i,j,k}) provenance[point].insert({2,static_cast<std::int32_t>(source+1U)});
        }
    }
    // A node on an overlap belongs to every interval covering it, regardless
    // of which request first discovered it. Certified common source planes
    // retain incidence even when a derived rational coordinate is rounded.
    std::vector<std::pair<XYZ,SegmentKey>> discovered;
    for (const auto& edge : edge_map) for (const auto& event : edge.second.events)
        discovered.emplace_back(event.second,edge.first);
    for (auto& edge : edge_map) for (const auto& node : discovered) {
        coverage_work(budget,1);
        const auto t = segment_parameter(edge.first.first,edge.first.second,node.first);
        if (t < 0 || t > 1) continue;
        const auto support = support_for(edge.first,edge.second);
        bool on = on_analytic_edge(support,node.first);
        if (!on && !support.affine && same_support_line(edge.first.first,edge.first.second,node.second.first,node.second.second))
            on = true;
        if (!on && intersection_edges.count(edge.first)) {
            const auto pair = intersection_edges.at(edge.first);
            const auto& certified = provenance[node.first];
            on = certified.count({2,static_cast<std::int32_t>(pair.first+1U)}) &&
                 certified.count({2,static_cast<std::int32_t>(pair.second+1U)});
        }
        if (on) add_event(edge.second,node.first);
    }
    Subdivisions subdivisions;
    std::set<SegmentKey> boundary_intervals;
    std::map<SegmentKey,std::set<std::size_t>> interval_sources;
    std::map<XYZ,std::set<std::size_t>> endpoint_sources;
    std::map<SegmentKey,CurveSupport> interval_supports;
    for (const auto& item : edge_map) {
        CurveSupport support;
        support.line = {{item.first.first,item.first.second}};
        const auto previous = base_supports.find(item.first);
        if (previous != base_supports.end()) support = previous->second;
        const auto intersection = intersection_edges.find(item.first);
        if (intersection != intersection_edges.end()) {
            support.intersection = true;
            support.planes = {{plane_support(sources[intersection->second.first].face),
                               plane_support(sources[intersection->second.second].face)}};
        }
        auto& split = subdivisions[item.first];
        for (const auto& event : item.second.events) {
            expected.insert(event.second); split.push_back(event.second);
            for (const auto source : edge_sources[item.first]) {
                provenance[event.second].insert({2,static_cast<std::int32_t>(source+1U)});
                endpoint_sources[event.second].insert(source);
            }
        }
        std::sort(split.begin(),split.end(),[&](const auto& first, const auto& second) {
            return segment_parameter(item.first.first,item.first.second,first) <
                   segment_parameter(item.first.first,item.first.second,second);
        });
        split.erase(std::unique(split.begin(),split.end()),split.end());
        for (std::size_t i = 1; i < split.size(); ++i) {
            const auto key = segment_key(split[i-1U],split[i]);
            boundary_intervals.insert(key);
            const auto& owners = edge_sources[item.first];
            interval_sources[key].insert(owners.begin(),owners.end());
            auto interval = support;
            interval.endpoints = {{key.first,key.second}};
            if (native && previous != base_supports.end()) {
                const auto curve = support_for(item.first,item.second);
                for (auto& p : interval.endpoints) {
                    if (p == item.first.first) p = curve.start;
                    else if (p == item.first.second) p = curve.end;
                }
            }
            const auto added = interval_supports.emplace(key,interval);
            if (!added.second && interval.intersection) added.first->second = std::move(interval);
        }
    }
    for (const auto& item : hints) for (const auto& host : item.second)
        if (host.dimension == 2) provenance[item.first].insert({2,host.tag});
    for (const auto& p : expected) for (std::size_t i = 0; i < sources.size(); ++i) {
        coverage_work(budget,1);
        if (on_plane(sources[i].face,p))
            provenance[p].insert({2,static_cast<std::int32_t>(i+1U)});
    }
    std::vector<XYZ> actual;
    for (const auto& item : edited.entities) {
        if (item.first.first < 2) require(item.second.physical.empty(),"surface edit assigned material to a point or curve");
        if (item.first.first == 0) actual.push_back(position(edited,item.first.second));
    }
    require(actual.size() == expected.size(),"surface editing merged, lost or unexpectedly created vertices");
    CoordinateMap remap;
    std::set<XYZ> unmatched = expected;
    // Match exact coordinates first. Lexicographic pairing is unsafe: a single
    // representational rounding in X can swap two vertices whose Y differs.
    for (const auto& p : actual) {
        if (!unmatched.erase(p)) continue;
        require(remap.emplace(p,p).second,"surface editing created independent coincident vertices");
    }
    for (const auto& p : actual) if (!remap.count(p)) {
        std::vector<XYZ> candidates;
        for (const auto& point : unmatched) {
            coverage_work(budget,1);
            if (strict.count(point)) continue;
            bool equal = true;
            for (std::size_t k = 0; k < 3; ++k) equal = equal && same_number(p[k],point[k]);
            if (equal) candidates.push_back(point);
        }
        if (candidates.size() != 1U) {
            std::ostringstream message;
            message << std::setprecision(17) << "geoedit topology: Gmsh surface vertex ("
                << p[0] << ',' << p[1] << ',' << p[2] << ") has " << candidates.size()
                << " unambiguous roundoff matches; unmatched expected:";
            std::size_t count{};
            for (const auto& point : unmatched) {
                if (count++ == 8) break;
                message << " (" << point[0] << ',' << point[1] << ',' << point[2] << ')';
            }
            throw std::runtime_error(message.str());
        }
        remap.emplace(p,candidates.front()); unmatched.erase(candidates.front());
    }
    require(remap.size() == actual.size() && unmatched.empty(),"surface editing created duplicate or lost vertices");
    std::vector<BoundaryChain> covered(sources.size());
    std::map<std::int32_t,std::int32_t> original_face;
    std::map<std::int32_t,std::vector<std::size_t>> surface_sources;
    for (const auto& item : edited.entities) if (item.first.first == 2) {
        auto face = mapped_face(edited,item.first.second,item.second,remap);
        if (!face.general) general_plane(face,false);
        const auto sample = face_interior(face,budget);
        std::vector<std::size_t> owners;
        std::int32_t original{};
        for (std::size_t i = 0; i < sources.size(); ++i) {
            coverage_work(budget,face_vertices(face)+face_vertices(sources[i].face));
            if (!same_plane(sources[i].face,face,static_cast<std::int32_t>(i+1U),provenance) ||
                projected_position(sources[i].face,sample) != 1) continue;
            owners.push_back(i);
            if (sources[i].original) {
                require(original == 0,"result surface has ambiguous independent original owners");
                original = sources[i].original;
                require(item.second.physical == sources[i].physical,"surface subdivision changed its original material group");
            }
        }
        require(!owners.empty(),"result surface lies outside all original and requested domains");
        require(original != 0 || item.second.physical.empty(),"new ordinary surface acquired a material group");
        for (const auto owner : owners) {
            auto projected = face; projected.projection = sources[owner].face.projection;
            add_chain(covered[owner],face_chain(projected,{},budget));
        }
        original_face[item.first.second] = original;
        surface_sources[item.first.second] = owners;
        auto support = sources[owners.front()].face;
        support.rings = std::move(face.rings);
        face = std::move(support);
        after_faces.emplace(item.first.second,std::move(face));
    }
    for (std::size_t i = 0; i < sources.size(); ++i)
        require(face_chain(sources[i].face,subdivisions,budget) == covered[i],
                "surface edit changed original coverage or failed to preserve a complete requested polygon");
    std::set<SegmentKey> actual_edges;
    CurveSupports curve_certificates;
    std::map<SegmentKey, std::int32_t> original_intervals;
    CurveLineage curve_lineage;
    if (lineage) for (const auto& source : base.entities) if (source.first.first == 1) {
        const auto& boundary = source.second.boundary;
        const auto& split = subdivisions.at(segment_key(position(base,boundary[0]),position(base,boundary[1])));
        for (std::size_t i = 1; i < split.size(); ++i)
            require(original_intervals.emplace(segment_key(split[i-1U],split[i]), source.first.second).second,
                    "edited curve has ambiguous original ownership");
    }
    for (const auto& item : edited.entities) if (item.first.first == 1) {
        require(item.second.boundary.size() == 2U,"edited curve is not a straight segment");
        const auto first_point = remap.at(position(edited,item.second.boundary[0])),
                   second_point = remap.at(position(edited,item.second.boundary[1]));
        const auto key = segment_key(first_point,second_point);
        require(actual_edges.insert(key).second,"surface edit created independent coincident curves");
        const auto source = original_intervals.find(key);
        if (source != original_intervals.end()) curve_lineage.emplace(item.first.second, source->second);
        if (boundary_intervals.count(key)) {
            auto support = interval_supports.at(key);
            if (first_point != key.first) std::swap(support.endpoints[0],support.endpoints[1]);
            curve_certificates.emplace(item.first.second,std::move(support));
            continue;
        }
        const auto& first = provenance.at(key.first); const auto& second = provenance.at(key.second);
        bool intersection{};
        for (const auto& one : first) for (const auto& two : first) {
            if (one >= two || !second.count(one) || !second.count(two)) continue;
            const auto& a = sources[static_cast<std::size_t>(one.second-1)].face;
            const auto& b = sources[static_cast<std::size_t>(two.second-1)].face;
            if (same_plane(a,b,one.second,{})) continue;
            if (projected_midpoint_position(a,key.first,key.second) >= 0 &&
                projected_midpoint_position(b,key.first,key.second) >= 0) {
                intersection = true;
                CurveSupport support; support.intersection = true;
                support.planes = {{plane_support(a),plane_support(b)}};
                support.endpoints = {{remap.at(position(edited,item.second.boundary[0])),remap.at(position(edited,item.second.boundary[1]))}};
                curve_certificates.emplace(item.first.second,std::move(support));
            }
        }
        require(intersection,"surface edit created a curve unrelated to source boundaries or surface intersections");
    }
    for (const auto& edge : boundary_intervals)
        require(actual_edges.count(edge),"surface edit lost a requested or original boundary interval");

    const auto old_parents = native_parents(base), new_parents = native_parents(edited);
    for (const auto& item : edited.entities) if (item.first.first < 2) {
        const auto first = remap.at(position(edited,item.first.first == 0 ? item.first.second : item.second.boundary[0]));
        const auto second = item.first.first == 0 ? first : remap.at(position(edited,item.second.boundary[1]));
        // These source incidences come only from the independently noded input
        // boundaries/intersections, never from the edited native adjacency.
        auto expected_sources = item.first.first == 0 ? endpoint_sources[first] : interval_sources[segment_key(first,second)];
        std::set<std::size_t> connected_sources;
        for (std::size_t i = 0; i < sources.size(); ++i) {
            if (expected_sources.count(i)) continue;
            coverage_work(budget,face_vertices(sources[i].face));
            const EntityKey source{2,static_cast<std::int32_t>(i+1U)};
            if (provenance[first].count(source) && provenance[second].count(source) &&
                (item.first.first == 0 ? projected_position(sources[i].face,first) :
                 projected_midpoint_position(sources[i].face,first,second)) >= 0) expected_sources.insert(i);
        }
        for (const auto& host : geometric_hosts(new_parents,item.first)) if (host.first == 2)
            for (const auto source : surface_sources.at(host.second)) connected_sources.insert(source);
        require(expected_sources == connected_sources,
                "surface intersection or overlapping boundary lacks its exact native point/curve connections");
    }
    std::map<std::int32_t,std::int32_t> volume_base;
    std::set<std::int32_t> represented;
    for (const auto& item : edited.entities) if (item.first.first == 3) {
        const auto sample = volume_interior(edited,item.first.second,after_faces,budget);
        std::vector<std::int32_t> owners;
        for (const auto& original : base.entities) if (original.first.first == 3) {
            coverage_work(budget,original.second.boundary.size());
            if (!volume_boundary_point(base,original.first.second,sample,base_faces) &&
                inside_general_volume(base,original.first.second,sample,base_faces)) owners.push_back(original.first.second);
        }
        require(owners.size() == 1U,"result volume has no unique original solid domain");
        const auto owner = owners.front();
        require(item.second.physical == base.entities.at({3,owner}).physical,"split volume lost or changed its original material");
        volume_base[item.first.second] = owner; represented.insert(owner);
        std::map<std::int32_t,std::size_t> shell_edges;
        for (const auto boundary : item.second.boundary) {
            const auto surface = absolute(boundary);
            for (const auto edge : edited.entities.at({2,surface}).boundary) ++shell_edges[absolute(edge)];
            const auto& face = after_faces.at(surface);
            for (const auto& ring : face.rings) for (const auto& p : ring) {
                coverage_work(budget,base.entities.at({3,owner}).boundary.size());
                require(volume_boundary_point(base,owner,p,base_faces) || inside_general_volume(base,owner,p,base_faces),
                        "split volume has a vertex outside its original material domain");
            }
        }
        for (const auto& edge : shell_edges) require(edge.second == 2U,"result volume shell is open or nonmanifold");
    }
    const auto original_volume_count = static_cast<std::size_t>(std::count_if(base.entities.begin(),base.entities.end(),
        [](const auto& item) { return item.first.first == 3; }));
    require(represented.size() == original_volume_count,"surface editing lost an original volume");
    for (const auto& item : after_faces) {
        std::vector<std::int32_t> boundary, embedded;
        const auto parents = new_parents.find({2,item.first});
        if (parents != new_parents.end()) for (const auto& parent : parents->second) if (parent.first == 3) {
            const auto& faces = edited.entities.at(parent).boundary;
            if (std::any_of(faces.begin(),faces.end(),[&](auto tag) { return absolute(tag) == item.first; }))
                boundary.push_back(parent.second);
            else embedded.push_back(parent.second);
        }
        std::sort(boundary.begin(),boundary.end()); std::sort(embedded.begin(),embedded.end());
        require(std::adjacent_find(boundary.begin(),boundary.end()) == boundary.end() &&
                std::adjacent_find(embedded.begin(),embedded.end()) == embedded.end(),"duplicate native surface-volume association");
        require(boundary.size() <= 2U && embedded.size() <= 1U && (boundary.empty() || embedded.empty()),
                "surface has nonmanifold or mixed boundary/embedded volume associations");
        std::multiset<std::int32_t> actual_hosts;
        for (const auto volume : boundary) actual_hosts.insert(volume_base.at(volume));
        for (const auto volume : embedded) actual_hosts.insert(volume_base.at(volume));
        const auto original = original_face.at(item.first);
        if (original) {
            std::multiset<std::int32_t> expected_hosts;
            const auto found = old_parents.find({2,original});
            if (found != old_parents.end()) for (const auto& host : found->second)
                if (host.first == 3) expected_hosts.insert(host.second);
            require(actual_hosts == expected_hosts,"original surface lost or acquired an unrelated adjacent volume");
        } else {
            const auto sample = face_interior(item.second,budget);
            std::vector<std::int32_t> expected_hosts;
            for (const auto& original_volume : base.entities) if (original_volume.first.first == 3) {
                coverage_work(budget,original_volume.second.boundary.size());
                if (inside_general_volume(base,original_volume.first.second,sample,base_faces))
                    expected_hosts.push_back(original_volume.first.second);
            }
            require(expected_hosts.size() <= 1U,"new surface lies in ambiguous independent solid domains");
            if (expected_hosts.empty()) require(actual_hosts.empty(),"free surface was attached to an unrelated volume");
            else {
                require((boundary.size() == 2U && embedded.empty()) || (boundary.empty() && embedded.size() == 1U),
                        "interior surface must split the solid or be embedded in it");
                for (const auto host : actual_hosts)
                    require(host == expected_hosts.front(),"interior surface is attached to the wrong original solid");
            }
        }
        if (boundary.size() == 2U)
            require(volume_face_side(edited,boundary[0],item.second,after_faces,budget) !=
                    volume_face_side(edited,boundary[1],item.second,after_faces,budget),
                    "two volumes overlap on the same side of their shared surface");
    }
    verify_surface_partitions(edited);
    verify_volume_partitions(edited,budget);
    SurfacePlanes planes;
    for (const auto& item : after_faces) planes.emplace(item.first,plane_support(item.second));
    if (curves) *curves = std::move(curve_certificates);
    if (lineage) *lineage = std::move(curve_lineage);
    return planes;
}

bool surface_is_reused(const Topology& topology, const SurfaceRequest& request) {
    validate_surface_request(request);
    try {
        for (const auto& p : request.vertices)
            if (locate_point(topology,p).dimension != 0) return false;
        verify_surface_edits(topology,topology,{request});
        return true;
    } catch (const std::runtime_error&) { return false; }
}

namespace {
std::optional<std::int32_t> native_declaration(std::string_view line, std::string_view prefix) {
    if (line.substr(0, prefix.size()) != prefix) return std::nullopt;
    auto rest = mesh::detail::trim(line.substr(prefix.size()));
    if (rest.empty() || rest.front() != '(') return std::nullopt;
    const auto close = rest.find(')');
    require(close != std::string_view::npos, "incomplete native declaration");
    return positive_tag(rest.substr(1, close-1));
}
void native_loop(std::ostream& out, std::string_view line, std::string_view kind,
                 std::string_view variable, std::string_view allocator, std::int32_t tag) {
    // OCC Plane Surface creation can allocate additional internal wire tags.
    // The exporter uses consecutive loop IDs, which would then collide while
    // reopening under OCC. Loops are construction handles, not mapped entities.
    out << variable << tag << " = " << allocator << ";\n" << kind << '(' << variable << tag << ')'
        << line.substr(line.find(')')+1U) << '\n';
}
void native_loop_references(std::ostream& out, std::string_view line, std::string_view kind,
                            std::string_view variable, std::int32_t tag) {
    const auto begin = line.find('{'), end = line.find('}');
    require(begin != std::string_view::npos && end != std::string_view::npos && begin < end,
            "invalid native loop reference");
    auto body = mesh::detail::trim(line.substr(begin+1U,end-begin-1U));
    out << kind << '(' << tag << ") = {";
    bool first=true;
    while (!body.empty()) {
        const auto comma = body.find(',');
        out << (first ? "" : ",") << variable << positive_tag(mesh::detail::trim(body.substr(0,comma)));
        first=false;
        if (comma == std::string_view::npos) break;
        body = mesh::detail::trim(body.substr(comma+1U));
    }
    require(!first,"native entity has no construction loop");
    out << "};\n";
}
void native_surface(std::ostream& out, const Topology& topology, std::int32_t tag) {
    const auto& entity = topology.entities.at({2,tag});
    auto face = make_face(topology,tag,entity);
    std::map<SegmentKey,std::int32_t> edges;
    for (const auto edge : entity.boundary) {
        const auto& ends = topology.entities.at({1,absolute(edge)}).boundary;
        const auto a = position(topology,ends[0]), b = position(topology,ends[1]);
        require(edges.emplace(segment_key(a,b),absolute(edge)).second,"duplicate native face edge");
    }
    const auto area = [&](const std::vector<XYZ>& ring) {
        long double sum{};
        const auto origin=project(face,ring.front());
        for (std::size_t i=0; i<ring.size(); ++i) {
            const auto a=project(face,ring[i]), b=project(face,ring[(i+1U)%ring.size()]);
            sum+=(static_cast<long double>(a[0])-origin[0])*(static_cast<long double>(b[1])-origin[1])-
                 (static_cast<long double>(a[1])-origin[1])*(static_cast<long double>(b[0])-origin[0]);
        }
        return std::fabs(sum);
    };
    const auto outer=std::max_element(face.rings.begin(),face.rings.end(),
        [&](const auto& a,const auto& b) { return area(a)<area(b); });
    std::iter_swap(face.rings.begin(),outer);
    // Gmsh's unrolled exporter can flatten an outer ring and holes into one
    // disconnected Curve Loop. OCC requires an independent wire for each ring.
    for (std::size_t i=0; i<face.rings.size(); ++i) {
        const auto& ring=face.rings[i];
        out << "geoeditLoop" << tag << '_' << i << " = newll;\nCurve Loop(geoeditLoop" << tag << '_' << i << ") = {";
        for (std::size_t j=0; j<ring.size(); ++j) {
            const auto& a=ring[j]; const auto& b=ring[(j+1U)%ring.size()];
            const auto edge=edges.at(segment_key(a,b));
            const auto& ends=topology.entities.at({1,edge}).boundary;
            out << (j ? "," : "") << (position(topology,ends[0]) == a ? edge : -edge);
        }
        out << "};\n";
    }
    out << "Plane Surface(" << tag << ") = {";
    for (std::size_t i=0; i<face.rings.size(); ++i)
        out << (i ? "," : "") << "geoeditLoop" << tag << '_' << i;
    out << "};\n";
}
class NativeCandidates {
    struct Entry { EntityKey key; std::array<double,6> bounds; };
    struct Node { std::array<double,6> bounds; std::size_t begin{},end{},left{},right{}; };
    std::vector<Entry> entries_;
    std::vector<Node> nodes_;
    std::size_t build(std::size_t begin,std::size_t end) {
        Node node; node.begin=begin; node.end=end; node.bounds=entries_[begin].bounds;
        for (auto i=begin+1U; i<end; ++i) for (std::size_t axis=0; axis<3U; ++axis) {
            node.bounds[axis]=std::min(node.bounds[axis],entries_[i].bounds[axis]);
            node.bounds[axis+3U]=std::max(node.bounds[axis+3U],entries_[i].bounds[axis+3U]);
        }
        const auto index=nodes_.size(); nodes_.push_back(node);
        if (end-begin > 16U) {
            std::size_t axis{};
            for (std::size_t i=1; i<3U; ++i)
                if (static_cast<long double>(node.bounds[i+3U])-node.bounds[i] >
                    static_cast<long double>(node.bounds[axis+3U])-node.bounds[axis]) axis=i;
            const auto middle=begin+(end-begin)/2U;
            std::nth_element(entries_.begin()+static_cast<std::ptrdiff_t>(begin),
                entries_.begin()+static_cast<std::ptrdiff_t>(middle),entries_.begin()+static_cast<std::ptrdiff_t>(end),
                [axis](const Entry& a,const Entry& b) {
                    const auto x=static_cast<long double>(a.bounds[axis])+a.bounds[axis+3U];
                    const auto y=static_cast<long double>(b.bounds[axis])+b.bounds[axis+3U];
                    return x == y ? a.key<b.key : x<y;
                });
            const auto left=build(begin,middle), right=build(middle,end);
            nodes_[index].left=left; nodes_[index].right=right;
        }
        return index;
    }
    static bool contains(const std::array<double,6>& bounds,const XYZ& point) {
        for (std::size_t axis=0; axis<3U; ++axis) {
            // Native MSH bounds are rounded text. Widen the search by two ULPs;
            // these are candidates only: all ownership predicates remain exact.
            auto low=bounds[axis], high=bounds[axis+3U];
            for (unsigned i=0; i<2U; ++i) {
                low=std::nextafter(low,-std::numeric_limits<double>::infinity());
                high=std::nextafter(high,std::numeric_limits<double>::infinity());
            }
            if (point[axis]<low || point[axis]>high) return false;
        }
        return true;
    }
    void collect(std::size_t index,const XYZ& point,std::vector<EntityKey>& result,std::size_t& budget) const {
        coverage_work(budget,1);
        const auto& node=nodes_[index];
        if (!contains(node.bounds,point)) return;
        if (node.end-node.begin <= 16U) {
            for (auto i=node.begin; i<node.end; ++i)
                if (contains(entries_[i].bounds,point)) result.push_back(entries_[i].key);
        } else { collect(node.left,point,result,budget); collect(node.right,point,result,budget); }
    }
public:
    NativeCandidates(const Topology& topology,int dimension) {
        for (const auto& item : topology.entities) if (item.first.first == dimension)
            entries_.push_back({item.first,item.second.bounds});
        if (!entries_.empty()) static_cast<void>(build(0,entries_.size()));
    }
    std::vector<EntityKey> at(const XYZ& point,std::size_t& budget) const {
        std::vector<EntityKey> result;
        if (!nodes_.empty()) collect(0,point,result,budget);
        return result;
    }
};
}

void qualify_native_planar(Topology& topology, const std::filesystem::path& native_geo) {
    Input input(native_geo, 1024ULL*1024ULL*1024ULL, 8U*1024U*1024U);
    std::set<std::int32_t> lines, faces;
    while (input.remaining_bytes()) {
        const auto line = mesh::detail::trim(input.next());
        if (const auto tag = native_declaration(line, "Line"))
            require(lines.insert(*tag).second, "duplicate native straight edge");
        if (const auto tag = native_declaration(line, "Plane Surface"))
            require(faces.insert(*tag).second, "duplicate native planar face");
    }
    for (const auto& item : topology.entities) {
        if (item.first.first == 1)
            require(lines.erase(item.first.second) == 1U && item.second.boundary.size() == 2U,
                    "native editing requires explicitly straight, open CAD edges");
        if (item.first.first == 2)
            require(faces.erase(item.first.second) == 1U, "native editing requires explicitly planar CAD faces");
    }
    require(lines.empty() && faces.empty(), "native declaration references unknown CAD entities");
    for (const auto& item : topology.entities) {
        if (item.first.first == 1) topology.straight_curves.insert(item.first.second);
        if (item.first.first == 2) topology.planar_surfaces.insert(item.first.second);
    }
    topology.general_planar = true;
    for (const auto& item : topology.entities) if (item.first.first == 2)
        static_cast<void>(make_face(topology, item.first.second, item.second));
}

std::map<EntityKey, EntityKey> inherit_native_ownership(const Topology& before, Topology& after) {
    require(before.general_planar && after.general_planar, "native ownership needs qualified planar geometry");
    std::map<EntityKey, EntityKey> result;
    std::map<XYZ,std::vector<EntityKey>> old_points;
    for (const auto& item : before.entities) if (item.first.first == 0)
        old_points[position(before,item.first.second)].push_back(item.first);
    const NativeCandidates curves(before,1), faces(before,2), volumes(before,3);
    std::map<std::int32_t, Face> old_faces, new_faces;
    for (const auto& item : before.entities) if (item.first.first == 2)
        old_faces.emplace(item.first.second, make_face(before, item.first.second, item.second));
    for (const auto& item : after.entities) if (item.first.first == 2)
        new_faces.emplace(item.first.second, make_face(after, item.first.second, item.second));
    std::map<XYZ,std::set<EntityKey>> original_face_vertices;
    for (const auto& face : old_faces) for (const auto& ring : face.second.rings)
        for (const auto& vertex : ring) original_face_vertices[vertex].insert({2,face.first});
    std::size_t budget{};
    for (auto& item : after.entities) {
        std::vector<EntityKey> candidates;
        const auto dimension = item.first.first;
        if (dimension == 0) {
            const auto p = position(after, item.first.second);
            const auto found=old_points.find(p);
            if (found != old_points.end()) candidates=found->second;
        } else if (dimension == 1) {
            require(item.second.boundary.size() == 2U, "native edge lacks two endpoints");
            const auto a = position(after, item.second.boundary[0]);
            const auto b = position(after, item.second.boundary[1]);
            for (const auto& key : curves.at(interpolate(a,b,0.5L),budget)) {
                const auto& old=before.entities.at(key);
                coverage_work(budget, 1);
                require(old.boundary.size() == 2U, "original edge lacks two endpoints");
                const auto c = position(before, old.boundary[0]);
                const auto d = position(before, old.boundary[1]);
                if (exact_on_segment(c,d,a) && exact_on_segment(c,d,b)) candidates.push_back(key);
            }
        } else if (dimension == 2) {
            const auto& face = new_faces.at(item.first.second);
            const auto sample = face_interior(face,budget);
            for (const auto& key : faces.at(sample,budget)) {
                const auto& old=old_faces.at(key.second);
                coverage_work(budget,face_vertices(face)+face_vertices(old));
                // Existing native boundary vertices already have exact CAD
                // incidence even if OCC returned a final coordinate rounding.
                // No proximity rule is applied to new vertices or other faces.
                if (same_plane(old,face,key.second,original_face_vertices) && projected_position(old,sample) == 1)
                    candidates.push_back(key);
            }
        } else {
            const auto sample = volume_interior(after,item.first.second,new_faces,budget);
            for (const auto& key : volumes.at(sample,budget)) {
                coverage_work(budget,before.entities.at(key).boundary.size());
                if (!volume_boundary_point(before,key.second,sample,old_faces) &&
                    inside_general_volume(before,key.second,sample,old_faces)) candidates.push_back(key);
            }
            require(candidates.size() == 1U,"edited volume lacks a unique original owner");
        }
        require(candidates.size() <= 1U,"native entity has ambiguous independent original owners");
        item.second.physical.clear();
        if (!candidates.empty()) {
            result.emplace(item.first,candidates.front());
            item.second.physical = before.entities.at(candidates.front()).physical;
        }
    }
    after.physical_names = before.physical_names;
    return result;
}

std::string render_native_geometry(const Topology& topology,
                                  const std::filesystem::path& native_geo, double meters_per_unit) {
    require(std::isfinite(meters_per_unit) && meters_per_unit > 0, "invalid native GEO dim");
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(17) << "// GDS2GEO native material bundle\ndim = " << meters_per_unit
        << ";\nSetFactory(\"OpenCASCADE\");\nGeometry.OCCBooleanPreserveNumbering = 1;\n";
    Input input(native_geo, 1024ULL*1024ULL*1024ULL, 8U*1024U*1024U);
    while (input.remaining_bytes()) {
        const auto line = mesh::detail::trim(input.next());
        if (line.empty() || line.substr(0,2) == "//" || line.substr(0,8) == "Physical") continue;
        if (const auto tag = native_declaration(line,"Point")) {
            const auto p = position(topology,*tag);
            out << "Point(" << *tag << ") = {" << p[0] << ',' << p[1] << ',' << p[2] << "};\n";
        } else if (native_declaration(line,"Line")) out << "Curve" << line.substr(4U) << '\n';
        else if (native_declaration(line,"Curve Loop")) continue;
        else if (const auto face = native_declaration(line,"Plane Surface"))
            native_surface(out,topology,*face);
        else if (const auto shell = native_declaration(line,"Surface Loop"))
            native_loop(out,line,"Surface Loop","geoeditShell","newsl",*shell);
        else if (const auto volume = native_declaration(line,"Volume"))
            native_loop_references(out,line,"Volume","geoeditShell",*volume);
        else out << line << '\n';
    }
    constexpr const char* dimensions[]{"Point","Curve","Surface","Volume"};
    for (const auto& group : topology.physical_names) {
        require(group.first.first >= 0 && group.first.first <= 3,"invalid Physical dimension");
        out << "Physical " << dimensions[group.first.first] << '(';
        if (!group.second.empty()) out << geo::render_physical_name_expression(group.second) << ',';
        out << group.first.second << ") = {";
        bool first = true;
        for (const auto& item : topology.entities)
            if (item.first.first == group.first.first &&
                std::find(item.second.physical.begin(),item.second.physical.end(),group.first.second) != item.second.physical.end()) {
                out << (first ? "" : ",") << item.first.second; first = false;
            }
        require(!first,"editing lost every member of an original Physical group");
        out << "};\n";
    }
    require(out.tellp() <= 1024LL*1024LL*1024LL,"native GEO exceeds size limit");
    return out.str();
}

void verify_native_roundtrip(const Topology& expected, const Topology& actual) {
    require(expected.entities.size() == actual.entities.size() &&
            expected.physical_names == actual.physical_names &&
            expected.point_embeddings == actual.point_embeddings &&
            expected.curve_embeddings == actual.curve_embeddings &&
            expected.surface_embeddings == actual.surface_embeddings,"native GEO roundtrip changed topology or constraints");
    std::map<EntityKey,int> orientation;
    for (const auto& item : expected.entities) {
        const auto found = actual.entities.find(item.first);
        require(found != actual.entities.end() && found->second.physical == item.second.physical,
                "native GEO roundtrip changed entity identity or Physical membership");
        auto wanted = item.second.boundary;
        for (auto& tag : wanted) {
            const auto child = orientation.find({item.first.first-1,absolute(tag)});
            if (child != orientation.end()) tag *= child->second;
        }
        auto observed = found->second.boundary;
        std::sort(wanted.begin(),wanted.end());
        std::sort(observed.begin(),observed.end());
        int direction=1;
        if (wanted != observed && item.first.first >= 2) {
            // OCC may reverse a reconstructed Plane Surface's parameterization.
            // Its entire oriented edge chain reverses; adjacent solid incidence
            // must reverse that face sign as well. Entity IDs and geometry stay.
            for (auto& tag : wanted) tag = -tag;
            std::sort(wanted.begin(),wanted.end());
            direction=-1;
        }
        if (wanted != observed) {
            std::ostringstream message;
            message << "geoedit topology: native GEO roundtrip changed entity (" << item.first.first << ','
                    << item.first.second << ") boundary [";
            for (const auto tag : item.second.boundary) message << tag << ',';
            message << "] -> [";
            if (found != actual.entities.end()) for (const auto tag : found->second.boundary) message << tag << ',';
            message << "] or Physical membership";
            throw std::runtime_error(message.str());
        }
        orientation.emplace(item.first,direction);
        if (item.first.first == 0)
            require(position(expected,item.first.second) == position(actual,item.first.second),
                    "native GEO roundtrip moved an original point");
    }
}

namespace {
constexpr std::string_view support_header = "// GDS2GEO GEOEDIT supports v1\n";
constexpr std::string_view support_digest = "// GDS2GEO GEOEDIT supports sha256 ";

std::array<std::int32_t, 2> support_endpoints(const Topology& topology, std::int32_t curve) {
    const auto found = topology.entities.find({1,curve});
    require(found != topology.entities.end() && found->second.boundary.size() == 2U &&
            topology.straight_curves.count(curve), "invalid native support curve");
    return {{absolute(found->second.boundary[0]),absolute(found->second.boundary[1])}};
}

bool same_coordinate_rounding(const XYZ& a, const XYZ& b) {
    for (std::size_t axis = 0; axis < a.size(); ++axis)
        if (!same_number(a[axis],b[axis])) return false;
    return true;
}

bool intersecting_planes(const Face& first, const Face& second) {
    const auto a = exact_normal(first), b = exact_normal(second);
    for (std::size_t axis = 0; axis < 3U; ++axis) {
        const auto j = (axis+1U)%3U, k = (axis+2U)%3U;
        auto cross = exact_product(a[j],b[k]);
        expansion_sum(cross,exact_product(a[k],b[j]),-1);
        if (!cross.empty()) return true;
    }
    return false;
}

void validate_curve_support(const CurveSupport& support, const std::array<XYZ,2>& native) {
    require(support.endpoints[0] != support.endpoints[1], "native support interval is empty");
    for (std::size_t i = 0; i < native.size(); ++i)
        require(same_coordinate_rounding(native[i],support.endpoints[i]), "native support vertex does not match the saved curve");
    if (support.affine_direction != XYZ{}) {
        for (const auto& point : support.endpoints)
            require(same_coordinate_rounding(affine_curve_sample(support,point),point),
                    "native support vertex is outside the bounded affine curve");
    } else if (support.intersection) {
        const auto first = support_plane(support.planes[0]), second = support_plane(support.planes[1]);
        require(intersecting_planes(first,second), "native support intersection requires non-parallel planes");
        for (const auto& point : support.endpoints)
            require(within_plane_rounding(first,point) && within_plane_rounding(second,point),
                    "native support vertex is outside the certified plane intersection");
    } else {
        const auto& a = support.line[0];
        const auto& b = support.line[1];
        require(a != b, "native line support requires two distinct anchors");
        const auto axis = dominant_axis(a,b);
        const auto direction = exact_direction(a,b);
        for (const auto& point : support.endpoints) {
            if (supported_point(support,point)) continue;
            const auto expected = rational_position(a,direction,exact_difference(point[axis],a[axis]),direction[axis]);
            require(same_coordinate_rounding(expected,point), "native support vertex is outside the certified straight line");
        }
    }
}

XYZ read_support_point(Entry& tokens) {
    return {{tokens.number(),tokens.number(),tokens.number()}};
}

void write_support_point(std::ostream& out, const XYZ& point) {
    for (const auto value : point) out << ' ' << value;
}

bool agrees_with_tangent(const std::array<XYZ,2>& bounds, const XYZ& tangent) {
    const auto axis = dominant_axis({},tangent);
    const auto span = static_cast<long double>(bounds[1][axis])-bounds[0][axis];
    if (tangent[axis] == 0 || span == 0) return false;
    for (std::size_t i = 0; i < 3U; ++i) if (i != axis) {
        const auto a = span*tangent[i];
        const auto b = (static_cast<long double>(bounds[1][i])-bounds[0][i])*tangent[axis];
        // Gmsh computes the unit tangent in floating point. This only
        // qualifies a representation of an edge whose identity is known.
        const auto error = 16*std::numeric_limits<double>::epsilon()*(std::fabs(a)+std::fabs(b));
        if (!std::isfinite(error) || std::fabs(a-b) > error) return false;
    }
    return true;
}

struct PlaneResidual {
    long double distance;
    long double limit;

    bool within_limit() const {
        return std::isfinite(distance) && std::isfinite(limit) && distance <= limit;
    }
};

PlaneResidual observed_plane_residual(const NativeSurface& plane, const XYZ& point) {
    long double residual{}, error{}, magnitude{};
    for (std::size_t i = 0; i < 3U; ++i) {
        const auto term = static_cast<long double>(plane.normal[i])*
                          (static_cast<long double>(point[i])-plane.origin[i]);
        residual += term;
        magnitude += std::fabs(term);
        error += std::fabs(plane.normal[i])*(ulp(point[i])+ulp(plane.origin[i]));
    }
    return {std::fabs(residual), 32*std::numeric_limits<double>::epsilon()*magnitude + 4*error};
}

bool agrees_with_normal(const Face& boundary, const NativeSurface& observed) {
    const auto axis = dominant_axis({},observed.normal);
    if (boundary.normal[axis] == 0) return false;
    for (std::size_t i = 0; i < 3U; ++i) if (i != axis) {
        const auto a = observed.normal[i]*boundary.normal[axis];
        const auto b = boundary.normal[i]*observed.normal[axis];
        const auto error = 16*std::numeric_limits<double>::epsilon()*(std::fabs(a)+std::fabs(b));
        if (std::fabs(a-b) <= error) continue;
        if (b != 0) return false;
        // Some CAD plane frames have a nonzero residual transverse
        // component even when their bounded image is indistinguishable from
        // the exact wire plane. Prove that its entire effect is sub-ULP.
        for (const auto& ring : boundary.rings) for (const auto& p : ring) {
            const auto shift = std::fabs((static_cast<long double>(p[i])-observed.origin[i])*
                                         observed.normal[i]/observed.normal[axis]);
            if (shift > ulp(p[axis])/4) return false;
        }
    }
    return true;
}

bool certified_horizontal_boundary(const Face& face, const NativeSurface& surface) {
    const auto z = face.origin[2];
    // Only reconcile two representations of this already identified face.
    // Bound the SDK frame offset in height ULPs, independently of the number
    // of edges or holes. This budget never applies to point or face selection.
    constexpr int maximum_origin_ulps = 32;
    const auto offset = std::fabs(static_cast<long double>(z) - surface.origin[2]);
    if (offset > maximum_origin_ulps * std::min(ulp(z), ulp(surface.origin[2]))) return false;
    for (const auto& ring : face.rings) for (const auto& point : ring)
        if (point[2] != z) return false;
    return agrees_with_normal(face, surface);
}

[[noreturn]] void reject_native_plane(const Topology& topology, std::int32_t surface_tag,
                                      const XYZ& point, PlaneResidual residual) {
    std::ostringstream message;
    message.imbue(std::locale::classic());
    message << "geoedit topology: cannot recover a bounded plane consistent with the native surface"
            << "; surface " << surface_tag;
    for (const auto edge : topology.entities.at({2,surface_tag}).boundary) {
        const auto vertices = support_endpoints(topology,absolute(edge));
        const auto found = std::find_if(vertices.begin(),vertices.end(),[&](auto id) {
            return position(topology,id) == point;
        });
        if (found != vertices.end()) {
            message << ", vertex " << *found;
            break;
        }
    }
    message << std::setprecision(std::numeric_limits<long double>::max_digits10)
            << " (" << point[0] << ", " << point[1] << ", " << point[2] << ")"
            << ", residual " << residual.distance << ", limit " << residual.limit;
    throw std::runtime_error(message.str());
}

bool uses_affine_plane(const PlaneSupport& plane) { return plane.affine.normal != XYZ{}; }

void write_plane_support(std::ostream& out, const PlaneSupport& plane, bool with_affine) {
    for (const auto& point : plane.basis) write_support_point(out,point);
    if (!with_affine) return;
    out << ' ' << uses_affine_plane(plane);
    if (!uses_affine_plane(plane)) return;
    write_support_point(out,plane.affine.origin);
    write_support_point(out,plane.affine.normal);
    for (const auto& tangent : plane.affine.tangents) write_support_point(out,tangent);
}

PlaneSupport read_plane_support(Entry& tokens, bool with_affine) {
    PlaneSupport support;
    for (auto& point : support.basis) point = read_support_point(tokens);
    if (!with_affine) return support;
    const auto mode = tokens.integer<int>();
    require(mode == 0 || mode == 1, "invalid native plane support mode");
    if (!mode) return support;
    support.affine.origin = read_support_point(tokens);
    support.affine.normal = read_support_point(tokens);
    for (auto& tangent : support.affine.tangents) tangent = read_support_point(tokens);
    require(uses_affine_plane(support), "native affine plane requires a normal");
    return support;
}
}

void certify_file_geometry(Topology& topology) {
    require(topology.general_planar, "native analytic supports require qualified planar geometry");
    for (const auto& item : topology.native_curves) {
        if (topology.curve_supports.count(item.first)) continue;
        const auto tags = support_endpoints(topology,item.first);
        const std::array<XYZ,2> vertices{{position(topology,tags[0]),position(topology,tags[1])}};
        CurveSupport support;
        support.endpoints = vertices;
        const auto& curve = item.second;
        for (std::size_t axis = 0; axis < 3U; ++axis) {
            for (std::size_t i = 0; i < 2U; ++i)
                require(same_number(vertices[i][axis],curve.endpoints[i][axis]),
                        "native curve parameter bounds disagree with its topological vertex");
            if (curve.direction[axis] != 0) continue;
            require(curve.endpoints[0][axis] == curve.origin[axis] &&
                    curve.endpoints[1][axis] == curve.origin[axis],
                    "native constant curve coordinate disagrees with its parameter bounds");
            for (auto& endpoint : support.endpoints) endpoint[axis] = curve.origin[axis];
        }
        support.line = support.endpoints;
        // The bounds can be rounded independently on an oblique curve. In
        // that case retain the native affine equation alongside the bounds.
        if (!agrees_with_tangent(support.endpoints,curve.direction)) {
            support.endpoints = curve.endpoints;
            support.line[0] = curve.origin;
            support.affine_direction = curve.direction;
        }
        validate_curve_support(support,vertices);
        topology.curve_supports.emplace(item.first,std::move(support));
    }

    for (const auto& item : topology.native_surfaces) {
        if (topology.surface_planes.count(item.first)) continue;
        const auto& surface = item.second;
        const auto face = make_face(topology,item.first,topology.entities.at({2,item.first}));
        if (certified_horizontal_boundary(face,surface)) {
            topology.surface_planes.emplace(item.first, PlaneSupport{face.basis,{}});
            continue;
        }
        auto basis = face.basis;
        for (const auto& ring : face.rings) for (const auto& point : ring) {
            const auto residual = observed_plane_residual(surface,point);
            if (!residual.within_limit()) reject_native_plane(topology,item.first,point,residual);
        }
        // An invariant coordinate follows from both native tangents. The
        // shared boundary coordinate resolves any rounding in the OCC origin
        // when all vertices agree.
        for (std::size_t axis = 0; axis < 3U; ++axis) {
            if (surface.tangents[0][axis] != 0 || surface.tangents[1][axis] != 0) continue;
            const auto coordinate = face.origin[axis];
            bool common = true;
            for (const auto& ring : face.rings) for (const auto& point : ring) {
                require(same_number(point[axis],surface.origin[axis]),
                        "native planar coordinate disagrees with its boundary");
                common = common && point[axis] == coordinate;
            }
            for (auto& point : basis) point[axis] = common ? coordinate : surface.origin[axis];
        }
        auto support = PlaneSupport{basis,{}};
        auto boundary = support_plane(support);
        boundary.rings = face.rings;
        if (!agrees_with_normal(boundary,surface)) support.affine = surface;
        topology.surface_planes.emplace(item.first,std::move(support));
    }
}

void append_native_supports(const Topology& topology, std::string& geo) {
    std::ostringstream rows;
    rows.imbue(std::locale::classic());
    rows << std::setprecision(17);
    for (const auto& item : topology.curve_supports) {
        const auto& support = item.second;
        const auto tags = support_endpoints(topology,item.first);
        const std::array<XYZ,2> native{{position(topology,tags[0]), position(topology,tags[1])}};
        const bool affine = support.affine_direction != XYZ{};
        const bool frame_intersection = support.intersection &&
            (uses_affine_plane(support.planes[0]) || uses_affine_plane(support.planes[1]));
        if (!affine && support.endpoints == native && supported_line(support,native[0],native[1])) continue;
        const auto kind = affine ? "affine" : frame_intersection ? "intersection-frames" :
            support.intersection ? "intersection" : "line";
        rows << "// " << kind << ' ' << item.first
             << ' ' << tags[0] << ' ' << tags[1];
        for (const auto& point : support.endpoints) write_support_point(rows,point);
        if (affine) {
            write_support_point(rows,support.line[0]);
            write_support_point(rows,support.affine_direction);
        } else if (support.intersection) {
            for (const auto& plane : support.planes) write_plane_support(rows,plane,frame_intersection);
        } else {
            for (const auto& point : support.line) write_support_point(rows,point);
        }
        rows << '\n';
    }
    for (const auto& item : topology.surface_planes) {
        const auto face = make_face(topology,item.first,topology.entities.at({2,item.first}));
        const auto needs_basis = std::any_of(face.rings.begin(),face.rings.end(),[&](const auto& ring) {
            return std::any_of(ring.begin(),ring.end(),[&](const auto& point) { return exact_plane_sign(face,point) != 0; });
        });
        const bool affine = uses_affine_plane(item.second);
        if (!affine && !needs_basis) continue;
        rows << (affine ? "// plane-affine " : "// plane ") << item.first;
        write_plane_support(rows,item.second,affine);
        rows << '\n';
    }
    if (rows.tellp() == 0) return;
    geo += support_header;
    geo += rows.str();
    const auto digest = crypto::sha256_hex(geo);
    geo += support_digest;
    geo += digest;
    geo += '\n';
    require(geo.size() <= 1024ULL * 1024ULL * 1024ULL, "native GEO exceeds size limit");
}

void restore_native_supports(Topology& topology, std::string_view geo) {
    const auto header = geo.rfind(support_header);
    if (header == std::string_view::npos || header == 0 || geo[header-1U] != '\n') return;
    const auto trailer = geo.rfind(support_digest);
    if (trailer == std::string_view::npos || trailer < header + support_header.size() || geo[trailer-1U] != '\n') return;
    const auto digest = geo.substr(trailer+support_digest.size());
    if (digest.size() != 65U || digest.back() != '\n' || crypto::sha256_hex(geo.substr(0,trailer)) != digest.substr(0,64U))
        return; // An externally changed GEO remains the sole geometry source.

    CurveSupports curves;
    SurfacePlanes planes;
    auto rows = geo.substr(header+support_header.size(),trailer-header-support_header.size());
    while (!rows.empty()) {
        const auto end = rows.find('\n');
        require(end != std::string_view::npos && end <= 1024U, "invalid native support row length");
        Entry tokens(rows.substr(0,end));
        rows.remove_prefix(end+1U);
        require(tokens.next() == "//", "native support must be a GEO comment");
        const auto kind = tokens.next();
        const auto tag = tokens.integer<std::int32_t>();
        if (kind == "plane" || kind == "plane-affine") {
            const auto plane = read_plane_support(tokens,kind == "plane-affine");
            require(topology.planar_surfaces.count(tag) && planes.emplace(tag,plane).second,
                    "unknown or duplicate native plane support");
            const auto support = support_plane(plane);
            const auto face = make_face(topology,tag,topology.entities.at({2,tag}));
            for (const auto& ring : face.rings) for (const auto& point : ring)
                require(uses_affine_plane(plane) ? observed_plane_residual(plane.affine,point).within_limit() :
                        within_plane_rounding(support,point), "native face is outside the certified support plane");
        } else {
            require(kind == "line" || kind == "intersection" || kind == "intersection-frames" || kind == "affine",
                    "unknown native support kind");
            const auto tags = support_endpoints(topology,tag);
            const auto first = tokens.integer<std::int32_t>(), second = tokens.integer<std::int32_t>();
            require(tags[0] == first && tags[1] == second, "native support curve endpoints changed identity");
            CurveSupport support;
            support.intersection = kind == "intersection" || kind == "intersection-frames";
            for (auto& point : support.endpoints) point = read_support_point(tokens);
            if (kind == "affine") {
                support.line[0] = read_support_point(tokens);
                support.affine_direction = read_support_point(tokens);
                require(support.affine_direction != XYZ{}, "native affine support requires a direction");
            } else if (support.intersection) {
                for (auto& plane : support.planes) plane = read_plane_support(tokens,kind == "intersection-frames");
            } else {
                for (auto& point : support.line) point = read_support_point(tokens);
            }
            validate_curve_support(support, {{position(topology,first),position(topology,second)}});
            require(curves.emplace(tag,support).second, "duplicate native curve support");
        }
        tokens.finish();
    }
    topology.curve_supports = std::move(curves);
    topology.surface_planes = std::move(planes);
}

} // namespace gds2geo::geoedit
