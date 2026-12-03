#include "multipeec/mems_field.hpp"
#include "optical_fem/geometry/conformal_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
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

namespace multipeec::mems {
namespace {
using Node = std::size_t;
using Point = std::array<double, 3>;
using Edge = std::pair<Node, Node>;
using Group = std::pair<int, int>; // dimension, physical tag

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error("MEMS Gmsh import: " + message);
}

const std::map<std::string, int> source_groups{
    {"InsulatorLayer",2}, {"SupportLayer",2}, {"PiezoLayer",2}, {"FrontFluid",2}, {"TopElectrode",1},
    {"BottomElectrode",1}, {"MembraneBare",1}, {"AxisAir",1}, {"Baffle",1},
    {"Clamp",1}, {"AxisSolid",1}, {"Underside",1}, {"Outer",1},
    {"PressureProbe",0}, {"CenterProbe",0}
};

std::map<Group, std::string> read_groups(const std::filesystem::path& path,
                                       const std::map<std::string,std::string>& physical_groups) {
    std::ifstream input(path);
    std::map<Group, std::string> names;
    std::map<std::string,std::string> host_to_role;
    require(physical_groups.size() == source_groups.size(), "incomplete physical-group role map");
    for (const auto& [role,name] : physical_groups) {
        require(source_groups.count(role) && !name.empty() && host_to_role.emplace(name,role).second,
                "unknown role, empty group name, or multiply assigned physical group");
    }
    std::set<std::string> seen;
    std::string line;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        require(line != "$Periodic", "periodic maps are outside the clamped membrane profile");
        if (line != "$PhysicalNames") continue;
        require(names.empty(), "duplicate PhysicalNames section");
        int count{};
        require(bool(input >> count) && count == static_cast<int>(source_groups.size()),
                "expected the axisymmetric air/stack/electrode/boundary/probe physical groups");
        std::getline(input, line);
        for (int i=0; i<count; ++i) {
            require(static_cast<bool>(std::getline(input, line)), "truncated physical names");
            std::istringstream row(line);
            int dimension{}, tag{};
            std::string name, extra;
            require(bool(row >> dimension >> tag >> std::ws) && row.peek() == '"'
                    && bool(row >> std::quoted(name)) && !(row >> extra), "invalid physical name record");
            const auto host = host_to_role.find(name);
            require(host != host_to_role.end() && source_groups.at(host->second) == dimension && tag > 0,
                    "unexpected or misdimensioned physical name " + name);
            require(names.emplace(Group{dimension, tag}, host->second).second && seen.insert(name).second,
                    "duplicate physical group " + name);
        }
        require(bool(input >> line) && line == "$EndPhysicalNames", "missing EndPhysicalNames");
    }
    require(names.size() == source_groups.size(), "missing physical groups");
    return names;
}

struct Element {
    std::string name;
    std::vector<Node> vertices;
};

struct HorizontalChain {
    std::vector<Edge> edges;
    Node first{}, last{};
    double height{};
};

HorizontalChain ordered_chain(const std::vector<Element>& elements, const std::vector<Point>& points,
                              const std::string& name) {
    HorizontalChain chain;
    for (const auto& element : elements) {
        if (element.name != name) continue;
        Node a = element.vertices.at(0), b = element.vertices.at(1);
        if (points[a][0] > points[b][0]) std::swap(a,b);
        require(points[a][1] == points[b][1] && points[a][0] < points[b][0],
                name + " requires horizontal edges of positive radial length");
        chain.edges.emplace_back(a,b);
    }
    require(!chain.edges.empty(), "empty " + name);
    std::sort(chain.edges.begin(), chain.edges.end(),
              [&](Edge a, Edge b) { return points[a.first][0] < points[b.first][0]; });
    chain.first = chain.edges.front().first;
    chain.last = chain.edges.back().second;
    chain.height = points[chain.first][1];
    Node previous = chain.first;
    for (auto [a,b] : chain.edges) {
        require(a == previous, name + " has a gap, branch or overlapping elements");
        previous = b;
    }
    return chain;
}

double signed_area2(const std::vector<Point>& points, const std::vector<Node>& v) {
    const auto& a = points.at(v[0]);
    const auto& b = points.at(v[1]);
    const auto& c = points.at(v[2]);
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]);
}

std::map<Node,Node> duplicate(const HorizontalChain& chain, const std::vector<Point>& source,
                              std::vector<Point>& points, double offset) {
    std::set<Node> nodes{chain.first};
    for (auto edge : chain.edges) nodes.insert(edge.second);
    std::map<Node,Node> copied;
    for (Node n : nodes) {
        Point point = source[n];
        point[1] += offset;
        copied.emplace(n,points.size());
        points.push_back(point);
    }
    return copied;
}

void replace_copies(std::vector<Node>& vertices, const std::map<Node,Node>& copies) {
    for (Node& n : vertices) {
        auto it = copies.find(n);
        if (it != copies.end()) n = it->second;
    }
}
} // namespace

double prepare_mesh(const std::filesystem::path& gmsh, const std::filesystem::path& ascii_grid,
                    double top_thickness_m, double bottom_thickness_m,
                    const std::map<std::string,std::string>& physical_groups) {
    require(std::isfinite(top_thickness_m) && top_thickness_m > 0
            && std::isfinite(bottom_thickness_m) && bottom_thickness_m > 0,
            "film thicknesses must be finite and positive");
    const auto names = read_groups(gmsh,physical_groups);
    const auto source = optical_fem::ReadConformalMsh22(gmsh, 2, 1.0);
    const auto& initial = source.points_m;
    for (const auto& point : initial)
        require(point[0] >= 0 && point[2] == 0, "expected a nonnegative radial coordinate and a planar r-z mesh");
    std::vector<Element> elements;
    std::map<std::string,std::size_t> counts;
    std::map<std::pair<Node,Node>,std::vector<std::string>> area_owners;
    std::map<std::string,Node> probes;
    for (const auto& cell : source.elements) {
        const auto& v = cell.vertices;
        const int dimension = static_cast<int>(v.size()) - 1;
        auto group = names.find({dimension,cell.physical_tag});
        require(group != names.end(), "unknown physical tag on element " + std::to_string(cell.source_id));
        const auto& name = group->second;
        ++counts[name];
        elements.push_back({name,v});
        if (dimension == 0) require(probes.emplace(name,v[0]).second, "multiple nodes for " + name);
        if (dimension == 2) {
            require(signed_area2(initial,v) != 0, "degenerate input triangle");
            for (int i=0; i<3; ++i) area_owners[std::minmax(v[i],v[(i+1)%3])].push_back(name);
        }
    }
    for (const auto& group : source_groups) require(counts[group.first] > 0, "empty group " + group.first);
    const auto top = ordered_chain(elements, initial, "TopElectrode");
    const auto bottom = ordered_chain(elements, initial, "BottomElectrode");
    const auto bare = ordered_chain(elements, initial, "MembraneBare");
    require(initial[top.first][0] == 0 && initial[bottom.first][0] == 0
            && top.last == bare.first && initial[bare.last][0] == initial[bottom.last][0]
            && top.height > bottom.height, "electrodes must form concentric disks on the clamped membrane");
    for (const auto& e : elements) {
        if (e.vertices.size()!=2) continue;
        std::vector<std::string> expected;
        if (e.name == "TopElectrode" || e.name == "MembraneBare") expected={"FrontFluid","PiezoLayer"};
        else if (e.name == "BottomElectrode") expected={"PiezoLayer","SupportLayer"};
        else continue;
        auto owners = area_owners[std::minmax(e.vertices[0],e.vertices[1])];
        std::sort(owners.begin(),owners.end());
        require(owners == expected, e.name + " has inconsistent adjacent regions");
    }
    const auto probe = probes.at("PressureProbe");
    require(probes.at("CenterProbe") == top.first && initial[probe][0] == 0
            && initial[probe][1] > top.height, "misplaced center or front acoustic probe");
    auto points = initial;
    for (auto& p : points) {
        if (p[1] < bottom.height) p[1] -= bottom_thickness_m;
        if (p[1] > top.height) p[1] += top_thickness_m;
    }
    const auto low = duplicate(bottom,initial,points,-bottom_thickness_m);
    const auto high = duplicate(top,initial,points,top_thickness_m);
    for (auto& e : elements) {
        const bool lower_edge = (e.name == "AxisSolid" || e.name == "Clamp")
            && (initial[e.vertices[0]][1] < bottom.height || initial[e.vertices[1]][1] < bottom.height);
        const double old_area = e.vertices.size() == 3 ? signed_area2(initial,e.vertices) : 0.0;
        if (e.name == "SupportLayer" || e.name == "InsulatorLayer" || lower_edge) replace_copies(e.vertices,low);
        else if (e.name == "FrontFluid" || e.name == "AxisAir") replace_copies(e.vertices,high);
        if (e.vertices.size() == 3) {
            const double area = signed_area2(points,e.vertices);
            require(std::isfinite(area) && area != 0 && (old_area > 0) == (area > 0),
                    "metal layer extrusion inverts or collapses a cell");
        }
    }
    for (auto [a,b] : bottom.edges) {
        elements.push_back({"BottomMetal",{low.at(a),low.at(b),a}});
        elements.push_back({"BottomMetal",{low.at(b),b,a}});
    }
    for (auto [a,b] : top.edges) {
        elements.push_back({"TopMetal",{a,b,high.at(a)}});
        elements.push_back({"TopMetal",{b,high.at(b),high.at(a)}});
        elements.push_back({"WetMetalFace",{high.at(a),high.at(b)}});
    }
    elements.push_back({"AxisSolid",{bottom.first,low.at(bottom.first)}});
    elements.push_back({"Clamp",{bottom.last,low.at(bottom.last)}});
    elements.push_back({"AxisSolid",{top.first,high.at(top.first)}});
    elements.push_back({"WetMetal",{top.last,high.at(top.last)}});
    // The first bare edge and exposed top metal side close the air gap at the electrode step.
    elements.push_back({"FrontFluid",{top.last,bare.edges.front().second,high.at(top.last)}});
    elements.push_back({"CenterMetal",{high.at(top.first)}});

    // Gmsh physical numbers are dimension-local. Emit globally unique tags for openCFS.
    std::map<std::string,int> tags;
    int max_tag=0;
    for (const auto& [g,name] : names) max_tag=std::max(max_tag,g.second);
    require(max_tag <= std::numeric_limits<int>::max()-static_cast<int>(names.size())-5, "tag overflow");
    std::map<int,std::pair<int,std::string>> output_groups;
    for (const auto& [g,name] : names) {
        int tag = output_groups.count(g.second) ? ++max_tag : g.second;
        output_groups[tag]={g.first,name};
        tags[name]=tag;
    }
    for (const auto& [name,dim] : std::vector<std::pair<std::string,int>>{
             {"BottomMetal",2},{"TopMetal",2},{"WetMetal",1},{"WetMetalFace",1},{"CenterMetal",0}}) {
        tags[name]=++max_tag;
        output_groups[max_tag]={dim,name};
    }
    std::ofstream out(ascii_grid);
    require(bool(out), "cannot write " + ascii_grid.string());
    out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n" << output_groups.size() << '\n';
    for (const auto& [tag,g] : output_groups)
        out << g.first << ' ' << tag << ' ' << std::quoted(g.second) << '\n';
    out << "$EndPhysicalNames\n$Nodes\n" << points.size() << '\n' << std::setprecision(17);
    for (Node i=0; i<points.size(); ++i)
        out << i+1 << ' ' << points[i][0] << ' ' << points[i][1] << ' ' << points[i][2] << '\n';
    out << "$EndNodes\n$Elements\n" << elements.size() << '\n';
    const std::array<int,4> types{0,15,1,2};
    std::size_t index=0;
    for (auto& e : elements) {
        const auto tag=tags.at(e.name);
        if (e.vertices.size() == 3 && signed_area2(points,e.vertices) < 0)
            std::swap(e.vertices[1],e.vertices[2]);
        out << ++index << ' ' << types.at(e.vertices.size()) << " 2 " << tag << ' ' << tag;
        for (Node n : e.vertices) out << ' ' << n+1;
        out << '\n';
    }
    out << "$EndElements\n";
    out.close();
    require(bool(out), "failed while writing derived mesh");
    return std::acos(-1.0) * initial[top.last][0] * initial[top.last][0];
}
} // namespace multipeec::mems
