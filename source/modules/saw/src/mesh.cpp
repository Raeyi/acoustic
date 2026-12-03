#include "multipeec/saw.hpp"
#include "optical_fem/geometry/conformal_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace multipeec::saw {
namespace {

using Node = std::size_t;
using Edge = std::pair<Node, Node>;
using Group = std::pair<int, int>; // Gmsh (dimension, physical tag)
using Bus = std::pair<int, int>;   // electrical port, polarity

const std::map<std::string, Bus> bus_names{
    {"TxP", {1, 1}}, {"TxN", {1, -1}}, {"RxP", {2, 1}}, {"RxN", {2, -1}}};

std::runtime_error invalid(const std::string& reason) {
    return std::runtime_error("SAW Gmsh import: " + reason);
}

Edge edge(Node a, Node b) {
    return std::minmax(a, b);
}

struct PhysicalGroups {
    int substrate_tag = 0;
    std::map<int, Bus> electrical;
};

PhysicalGroups physical_groups(const std::filesystem::path& path) {
    std::ifstream input(path);
    if (!input) throw invalid("cannot open mesh");
    PhysicalGroups groups;
    std::set<Group> tags;
    std::set<std::string> required;
    bool found_names = false;
    std::string line;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line == "$Periodic") throw invalid("periodic mesh constraints are unsupported by this finite delay-line profile");
        if (line != "$PhysicalNames") continue;
        if (found_names) throw invalid("duplicate PhysicalNames section");
        found_names = true;
        int count = 0;
        if (!std::getline(input, line)) throw invalid("missing PhysicalNames count");
        std::istringstream header(line);
        std::string extra;
        if (!(header >> count) || count < 0 || (header >> extra)) throw invalid("invalid PhysicalNames count");
        for (int i = 0; i < count; ++i) {
            if (!std::getline(input, line)) throw invalid("truncated PhysicalNames");
            std::istringstream row(line);
            int dimension = -1, tag = 0;
            std::string name;
            if (!(row >> dimension >> tag) || dimension < 0 || dimension > 3 || tag < 1
                || (row >> std::ws).peek() != '"' || !(row >> std::quoted(name))
                || name.empty() || (row >> extra) || !tags.emplace(dimension, tag).second)
                throw invalid("invalid or duplicate physical group entry");
            auto bus = bus_names.find(name);
            if (name != "Substrate" && bus == bus_names.end()) continue;
            if (!required.insert(name).second) throw invalid("ambiguous physical name " + name);
            if (name == "Substrate" && dimension == 2) groups.substrate_tag = tag;
            else if (bus != bus_names.end() && dimension == 1) groups.electrical.emplace(tag, bus->second);
            else throw invalid("wrong dimension for " + name);
        }
        if (!std::getline(input, line)) throw invalid("truncated PhysicalNames section");
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line != "$EndPhysicalNames") throw invalid("expected EndPhysicalNames");
    }
    if (groups.substrate_tag == 0 || groups.electrical.size() != bus_names.size())
        throw invalid("required physical groups are Substrate (2D) and TxP, TxN, RxP, RxN (1D)");
    return groups;
}

} // namespace

MeshLayout read_mesh(const std::filesystem::path& msh) {
    const auto groups = physical_groups(msh);
    const auto mesh = optical_fem::ReadConformalMsh22(msh, 2, 1.0);
    const auto& points = mesh.points_m;
    std::map<Edge, std::vector<std::size_t>> owners;
    std::vector<std::vector<std::size_t>> neighbours;
    std::set<std::array<Node, 3>> triangles;
    std::map<Edge, Bus> electrodes;
    std::set<Edge> named_lines;
    double x_min = std::numeric_limits<double>::infinity(), x_max = -x_min, top = -x_min;
    for (const auto& cell : mesh.elements) {
        const auto& v = cell.vertices;
        if (v.size() == 1) continue;
        if (v.size() == 2) {
            const auto id = edge(v[0], v[1]);
            if (v[0] == v[1] || !named_lines.insert(id).second)
                throw invalid("zero-length or multiply tagged line element " + std::to_string(cell.source_id));
            auto bus = groups.electrical.find(cell.physical_tag);
            if (bus != groups.electrical.end()) electrodes.emplace(id, bus->second);
            continue;
        }
        if (v.size() != 3 || cell.physical_tag != groups.substrate_tag)
            throw invalid("expected all area elements to be linear Substrate triangles");
        const auto& a = points[v[0]];
        const auto& b = points[v[1]];
        const auto& c = points[v[2]];
        const double area2 = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        if (!std::isfinite(area2) || area2 == 0) throw invalid("degenerate substrate triangle " + std::to_string(cell.source_id));
        std::array<Node, 3> identity{v[0], v[1], v[2]};
        std::sort(identity.begin(), identity.end());
        if (!triangles.insert(identity).second) throw invalid("duplicate substrate triangle");
        const auto index = neighbours.size();
        neighbours.emplace_back();
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& p = points[v[i]];
            if (p[2] != 0) throw invalid("the 2-D SAW section must lie in the x-y plane (z=0)");
            x_min = std::min(x_min, p[0]); x_max = std::max(x_max, p[0]);
            top = std::max(top, p[1]);
            auto& adjacent = owners[edge(v[i], v[(i+1)%3])];
            if (adjacent.size() > 1) throw invalid("nonmanifold substrate edge");
            if (!adjacent.empty()) {
                neighbours[index].push_back(adjacent.front());
                neighbours[adjacent.front()].push_back(index);
            }
            adjacent.push_back(index);
        }
    }
    if (neighbours.empty() || !(x_min < x_max)) throw invalid("missing substrate");
    std::vector<bool> visited(neighbours.size(), false);
    std::vector<std::size_t> work{0};
    visited[0] = true;
    for (std::size_t i = 0; i < work.size(); ++i) {
        for (const auto other : neighbours[work[i]]) {
            if (!visited[other]) {
                visited[other] = true;
                work.push_back(other);
            }
        }
    }
    if (work.size() != neighbours.size()) throw invalid("substrate triangles are disconnected");
    for (const auto& item : electrodes) {
        auto owner = owners.find(item.first);
        if (owner == owners.end() || owner->second.size() != 1
            || points[item.first.first][1] != top || points[item.first.second][1] != top)
            throw invalid("electrode must own an exterior edge on the same planar substrate top");
    }
    std::vector<Edge> surface;
    for (const auto& item : owners) {
        auto [a,b] = item.first;
        if (item.second.size() != 1 || points[a][1] != top || points[b][1] != top) continue;
        if (points[a][0] > points[b][0]) std::swap(a,b);
        surface.emplace_back(a,b);
    }
    std::sort(surface.begin(), surface.end(), [&](Edge a, Edge b) { return points[a.first][0] < points[b.first][0]; });
    if (surface.empty() || points[surface.front().first][0] != x_min || points[surface.back().second][0] != x_max)
        throw invalid("the homogeneous substrate requires a planar top from x_min to x_max");
    MeshLayout result{};
    result.x_min_m = x_min;
    result.x_max_m = x_max;
    Bus active{};
    double finger_start = 0;
    std::set<Bus> used;
    Node previous_node = surface.front().first;
    for (const auto& [a,b] : surface) {
        if (previous_node != a || !(points[b][0] > points[a][0]))
            throw invalid("top edges overlap, have a gap or lack exact shared nodes");
        auto conductor = electrodes.find(edge(a,b));
        const Bus next = conductor == electrodes.end() ? Bus{} : conductor->second;
        if (next != active) {
            if (active.first != 0 && next.first != 0)
                throw invalid("distinct electrical buses touch on the substrate surface");
            if (active.first != 0)
                result.fingers.push_back({finger_start + (points[a][0]-finger_start)/2, active.first, active.second});
            if (next.first != 0) {
                finger_start = points[a][0];
                used.insert(next);
            }
            active = next;
        }
        previous_node = b;
    }
    if (active.first != 0)
        result.fingers.push_back({finger_start + (x_max-finger_start)/2, active.first, active.second});
    if (used.size() != bus_names.size()) throw invalid("each of TxP, TxN, RxP and RxN requires a finger");
    return result;
}

} // namespace multipeec::saw
