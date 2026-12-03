#include "optical_fem/geometry/conformal_mesh.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

namespace optical_fem
{
namespace
{
using P = std::array<double, 3>;
using E = std::vector<double>;
using V = std::vector<std::size_t>;
int Sign(double x) { return (x > 0) - (x < 0); }
// Error-free transformations, evaluated with strict floating point semantics.
E Add(E a, double b)
{
   E out;
   for (double x : a)
   {
      const double s = b + x, bv = s - b;
      const double error = (b - (s - bv)) + (x - bv);
      if (error != 0)
         out.push_back(error);
      b = s;
   }
   if (b != 0 || out.empty())
      out.push_back(b);
   return out;
}
E Sum(E a, const E &b, double sign = 1)
{
   for (double x : b)
      a = Add(std::move(a), sign * x);
   return a;
}
E Mul(const E &a, const E &b)
{
   E out{0};
   for (double x : a)
      for (double y : b)
      {
         const double hi = x * y, lo = std::fma(x, y, -hi);
         out = Add(std::move(out), lo);
         out = Add(std::move(out), hi);
      }
   return out;
}
E Diff(double a, double b) { return Add(E{a}, -b); }
struct Predicates
{
   std::size_t exact{};
   int O2(const P &a, const P &b, const P &c, int x, int y)
   {
      if (a == b || a == c || b == c)
         return 0;
      const double u = (b[x] - a[x]) * (c[y] - a[y]);
      const double v = (b[y] - a[y]) * (c[x] - a[x]);
      const double r = u - v;
      if (std::abs(r) > 256 * std::numeric_limits<double>::epsilon())
         return Sign(r);
      ++exact;
      return Sign(
          Sum(Mul(Diff(b[x], a[x]), Diff(c[y], a[y])), Mul(Diff(b[y], a[y]), Diff(c[x], a[x])), -1)
              .back());
   }
   int O3(const P &a, const P &b, const P &c, const P &d)
   {
      if (a == b || a == c || a == d || b == c || b == d || c == d)
         return 0;
      P u{}, v{}, w{};
      for (int k = 0; k < 3; ++k)
      {
         u[k] = b[k] - a[k];
         v[k] = c[k] - a[k];
         w[k] = d[k] - a[k];
      }
      const double r = u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) +
                       u[2] * (v[0] * w[1] - v[1] * w[0]);
      if (std::abs(r) > 1024 * std::numeric_limits<double>::epsilon())
         return Sign(r);
      ++exact;
      E r0{0};
      for (int k = 0; k < 3; ++k)
      {
         const int j = (k + 1) % 3, l = (k + 2) % 3;
         auto cross = Sum(Mul(Diff(c[j], a[j]), Diff(d[l], a[l])),
                          Mul(Diff(c[l], a[l]), Diff(d[j], a[j])), -1);
         r0 = Sum(std::move(r0), Mul(Diff(b[k], a[k]), cross));
      }
      return Sign(r0.back());
   }
};
bool Has(const V &v, std::size_t n) { return std::find(v.begin(), v.end(), n) != v.end(); }
V Sorted(V v)
{
   std::sort(v.begin(), v.end());
   return v;
}
std::vector<V> Faces(const V &v)
{
   if (v.size() == 3)
      return {v};
   return {{v[0], v[1], v[2]}, {v[0], v[1], v[3]}, {v[0], v[2], v[3]}, {v[1], v[2], v[3]}};
}
std::vector<V> Edges(const V &v)
{
   std::vector<V> out;
   for (std::size_t i = 0; i < v.size(); ++i)
      for (std::size_t j = i + 1; j < v.size(); ++j)
         out.push_back({v[i], v[j]});
   return out;
}
struct GeometryTests
{
   const std::vector<P> &p;
   Predicates pred;
   std::array<int, 2> Projection(const V &t)
   {
      for (int k = 0; k < 3; ++k)
         if (pred.O2(p[t[0]], p[t[1]], p[t[2]], k, (k + 1) % 3))
            return {k, (k + 1) % 3};
      return {-1, -1};
   }
   bool InTri(std::size_t n, const V &t, int x, int y)
   {
      int a = pred.O2(p[t[0]], p[t[1]], p[n], x, y), b = pred.O2(p[t[1]], p[t[2]], p[n], x, y),
          c = pred.O2(p[t[2]], p[t[0]], p[n], x, y);
      return (a >= 0 && b >= 0 && c >= 0) || (a <= 0 && b <= 0 && c <= 0);
   }
   bool OnSegment(std::size_t n, const V &e, int x, int y)
   {
      return pred.O2(p[e[0]], p[e[1]], p[n], x, y) == 0 &&
             p[n][x] >= std::min(p[e[0]][x], p[e[1]][x]) &&
             p[n][x] <= std::max(p[e[0]][x], p[e[1]][x]) &&
             p[n][y] >= std::min(p[e[0]][y], p[e[1]][y]) &&
             p[n][y] <= std::max(p[e[0]][y], p[e[1]][y]);
   }
   bool BadEdges2(const V &a, const V &b, int x, int y)
   {
      if (Sorted(a) == Sorted(b))
         return false;
      const int a0 = pred.O2(p[a[0]], p[a[1]], p[b[0]], x, y),
                a1 = pred.O2(p[a[0]], p[a[1]], p[b[1]], x, y);
      const int b0 = pred.O2(p[b[0]], p[b[1]], p[a[0]], x, y),
                b1 = pred.O2(p[b[0]], p[b[1]], p[a[1]], x, y);
      if (a0 * a1 < 0 && b0 * b1 < 0)
         return true;
      for (auto n : a)
         if (!Has(b, n) && OnSegment(n, b, x, y))
            return true;
      for (auto n : b)
         if (!Has(a, n) && OnSegment(n, a, x, y))
            return true;
      return false;
   }
   bool BadEdgeFace(const V &e, const V &t)
   {
      if (Has(t, e[0]) && Has(t, e[1]))
         return false;
      const int a = pred.O3(p[t[0]], p[t[1]], p[t[2]], p[e[0]]),
                b = pred.O3(p[t[0]], p[t[1]], p[t[2]], p[e[1]]);
      if (a * b > 0)
         return false;
      if (a == 0 || b == 0)
      {
         const auto xy = Projection(t);
         if (a == 0 && !Has(t, e[0]) && InTri(e[0], t, xy[0], xy[1]))
            return true;
         if (b == 0 && !Has(t, e[1]) && InTri(e[1], t, xy[0], xy[1]))
            return true;
         if (a == 0 && b == 0)
            for (const auto &f : Edges(t))
               if (BadEdges2(e, f, xy[0], xy[1]))
                  return true;
         return false;
      }
      const int x = pred.O3(p[e[0]], p[e[1]], p[t[0]], p[t[1]]),
                y = pred.O3(p[e[0]], p[e[1]], p[t[1]], p[t[2]]),
                z = pred.O3(p[e[0]], p[e[1]], p[t[2]], p[t[0]]);
      return (x >= 0 && y >= 0 && z >= 0) || (x <= 0 && y <= 0 && z <= 0);
   }
   bool InTet(std::size_t n, const V &t)
   {
      for (std::size_t k = 0; k < 4; ++k)
      {
         V f;
         for (std::size_t j = 0; j < 4; ++j)
            if (j != k)
               f.push_back(t[j]);
         if (pred.O3(p[f[0]], p[f[1]], p[f[2]], p[n]) *
                 pred.O3(p[f[0]], p[f[1]], p[f[2]], p[t[k]]) <
             0)
            return false;
      }
      return true;
   }
   bool BadCells(const V &a, const V &b)
   {
      V common;
      for (auto n : a)
         if (Has(b, n))
            common.push_back(n);
      if (common.size() == a.size())
         return true;
      if (a.size() == 4 && common.size() == 3)
      {
         std::size_t u = 0, v = 0;
         for (auto n : a)
            if (!Has(common, n))
               u = n;
         for (auto n : b)
            if (!Has(common, n))
               v = n;
         return pred.O3(p[common[0]], p[common[1]], p[common[2]], p[u]) *
                    pred.O3(p[common[0]], p[common[1]], p[common[2]], p[v]) >=
                0;
      }
      if (a.size() == 4)
      {
         // Exact separating facet certificate: the only vertices of the other
         // simplex on this plane must be shared IDs. Its intersection with the
         // plane is then precisely a permitted common vertex/edge/face.
         const auto separated = [&](const V &u, const V &v)
         {
            for (const auto &f : Faces(u))
            {
               std::size_t opposite = 0;
               for (auto n : u)
                  if (!Has(f, n))
                     opposite = n;
               const int side = pred.O3(p[f[0]], p[f[1]], p[f[2]], p[opposite]);
               bool okay = true;
               for (auto n : v)
               {
                  const int s = pred.O3(p[f[0]], p[f[1]], p[f[2]], p[n]) * side;
                  if (s > 0 || (s == 0 && !Has(f, n)))
                  {
                     okay = false;
                     break;
                  }
               }
               if (okay)
                  return true;
            }
            return false;
         };
         if (separated(a, b) || separated(b, a))
            return false;
         for (auto n : a)
            if (!Has(b, n) && InTet(n, b))
               return true;
         for (auto n : b)
            if (!Has(a, n) && InTet(n, a))
               return true;
      }
      for (const auto &e : Edges(a))
         for (const auto &f : Faces(b))
            if (BadEdgeFace(e, f))
               return true;
      for (const auto &e : Edges(b))
         for (const auto &f : Faces(a))
            if (BadEdgeFace(e, f))
               return true;
      return false;
   }
};
struct Box
{
   P lo{}, hi{};
};
bool Overlap(const Box &a, const Box &b)
{
   for (int k = 0; k < 3; ++k)
      if (a.lo[k] > b.hi[k] || b.lo[k] > a.hi[k])
         return false;
   return true;
}
class Tree
{
   struct Node
   {
      Box box;
      std::size_t begin{}, end{}, left{}, right{};
   };
   std::vector<Node> nodes;
   const std::vector<Box> &boxes;
   std::vector<std::size_t> order;
   std::size_t Build(std::size_t begin, std::size_t end)
   {
      Node n;
      n.begin = begin;
      n.end = end;
      n.box = boxes[order[begin]];
      for (std::size_t i = begin + 1; i < end; ++i)
         for (int k = 0; k < 3; ++k)
         {
            n.box.lo[k] = std::min(n.box.lo[k], boxes[order[i]].lo[k]);
            n.box.hi[k] = std::max(n.box.hi[k], boxes[order[i]].hi[k]);
         }
      const auto id = nodes.size();
      nodes.push_back(n);
      if (end - begin > 8)
      {
         int axis = 0;
         for (int k = 1; k < 3; ++k)
            if (n.box.hi[k] - n.box.lo[k] > n.box.hi[axis] - n.box.lo[axis])
               axis = k;
         const auto mid = begin + (end - begin) / 2;
         std::nth_element(order.begin() + static_cast<std::ptrdiff_t>(begin),
                          order.begin() + static_cast<std::ptrdiff_t>(mid),
                          order.begin() + static_cast<std::ptrdiff_t>(end),
                          [&](auto a, auto b)
                          {
                             return boxes[a].lo[axis] + boxes[a].hi[axis] <
                                    boxes[b].lo[axis] + boxes[b].hi[axis];
                          });
         nodes[id].left = Build(begin, mid);
         nodes[id].right = Build(mid, end);
      }
      return id;
   }
   template <class F> void Visit(std::size_t id, std::size_t q, F &f) const
   {
      const auto &n = nodes[id];
      if (!Overlap(n.box, boxes[q]))
         return;
      if (n.end - n.begin <= 8)
      {
         for (auto i = n.begin; i < n.end; ++i)
            if (order[i] > q && Overlap(boxes[q], boxes[order[i]]))
               f(order[i]);
      }
      else
      {
         Visit(n.left, q, f);
         Visit(n.right, q, f);
      }
   }

 public:
   explicit Tree(const std::vector<Box> &b) : boxes(b), order(b.size())
   {
      std::iota(order.begin(), order.end(), 0);
      if (!b.empty())
         Build(0, b.size());
   }
   template <class F> void Query(std::size_t q, F f) const { Visit(0, q, f); }
};
} // namespace

MeshConformityCertificate AuditConformalMesh(const ConformalMesh &input)
{
   MeshConformityCertificate r;
   r.vertices = input.points_m.size();
   auto fail = [&](const char *code, std::size_t a = 0, std::size_t b = 0)
   { r.failures.push_back({code, a, b}); };
   if (input.dimension != 2 && input.dimension != 3)
   {
      fail("unsupported_dimension");
      return r;
   }
   auto p = input.points_m;
   double maxabs = 0;
   std::map<P, std::size_t> coordinates;
   for (std::size_t i = 0; i < p.size(); ++i)
   {
      for (double x : p[i])
      {
         if (!std::isfinite(x))
         {
            fail("nonfinite_coordinate", i);
            return r;
         }
         maxabs = std::max(maxabs, std::abs(x));
      }
      auto entry = coordinates.emplace(p[i], i);
      if (!entry.second)
         fail("coincident_distinct_nodes", entry.first->second, i);
   }
   if (!r.failures.empty())
      return r;
   int exponent = 0;
   std::frexp(maxabs, &exponent);
   for (auto &point : p)
      for (auto &x : point)
      {
         const double original = x;
         x = std::scalbn(x, -exponent);
         if (std::scalbn(x, exponent) != original)
         {
            fail("predicate_normalization_not_exact");
            return r;
         }
         if (x != 0 && std::abs(x) < std::ldexp(1., -200))
         {
            fail("predicate_dynamic_range_unsupported");
            return r;
         }
      }
   GeometryTests test{p, {}};
   std::vector<const GeometrySimplex *> cells;
   std::map<V, std::size_t> connectivity, facets, edges;
   std::set<std::size_t> used;
   for (const auto &e : input.elements)
   {
      if (e.vertices.empty() || e.vertices.size() > 4)
      {
         fail("unsupported_element", e.source_id);
         continue;
      }
      bool bad = false;
      for (auto n : e.vertices)
         if (n >= p.size())
            bad = true;
      if (bad)
      {
         fail("missing_node", e.source_id);
         continue;
      }
      const auto sorted = Sorted(e.vertices);
      if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
      {
         fail("repeated_element_node", e.source_id);
         continue;
      }
      if (e.vertices.size() == static_cast<std::size_t>(input.dimension + 1))
      {
         auto inserted = connectivity.emplace(sorted, e.source_id);
         if (!inserted.second)
            fail("duplicate_cell", inserted.first->second, e.source_id);
         if (e.physical_tag <= 0)
            fail("missing_material", e.source_id);
         if (input.dimension == 3)
         {
            const int sign = test.pred.O3(p[sorted[0]], p[sorted[1]], p[sorted[2]], p[sorted[3]]);
            if (sign == 0)
               fail("degenerate_tetrahedron", e.source_id);
            const auto &v = e.vertices;
            if (test.pred.O3(p[v[0]], p[v[1]], p[v[2]], p[v[3]]) < 0)
               fail("inverted_tetrahedron", e.source_id);
            for (const auto &f : Faces(e.vertices))
               ++facets[Sorted(f)];
         }
         else if (test.Projection(e.vertices)[0] < 0)
            fail("degenerate_triangle", e.source_id);
         for (const auto &edge : Edges(e.vertices))
            ++edges[Sorted(edge)];
         cells.push_back(&e);
         used.insert(e.vertices.begin(), e.vertices.end());
      }
      else if (e.vertices.size() > static_cast<std::size_t>(input.dimension + 1))
         fail("dimension_mismatch", e.source_id);
   }
   r.cells = cells.size();
   if (cells.empty())
      fail("missing_top_dimensional_cells");
   for (std::size_t i = 0; i < p.size(); ++i)
      if (!used.count(i))
         fail("orphan_node", i);
   for (const auto &[f, count] : facets)
      if (count > 2)
         fail("nonmanifold_face", f[0], count);
   std::set<V> explicit_entities;
   for (const auto &e : input.elements)
      if (e.vertices.size() < static_cast<std::size_t>(input.dimension + 1))
      {
         auto v = Sorted(e.vertices);
         if (!explicit_entities.insert(v).second)
            fail("duplicate_boundary_entity", e.source_id);
         if (v.size() == 3 && !facets.count(v))
            fail("orphan_or_hanging_face", e.source_id);
         if (v.size() == 2 && !edges.count(v))
            fail("orphan_or_hanging_edge", e.source_id);
         if (v.size() == 1 && !used.count(v[0]))
            fail("orphan_point", e.source_id);
      }
   if (!r.failures.empty())
   {
      r.exact_predicates = test.pred.exact;
      return r;
   }
   std::vector<Box> boxes;
   for (auto e : cells)
   {
      Box b{p[e->vertices[0]], p[e->vertices[0]]};
      for (auto n : e->vertices)
         for (int k = 0; k < 3; ++k)
         {
            b.lo[k] = std::min(b.lo[k], p[n][k]);
            b.hi[k] = std::max(b.hi[k], p[n][k]);
         }
      boxes.push_back(b);
   }
   Tree tree(boxes);
   for (std::size_t i = 0; i < cells.size(); ++i)
      tree.Query(i,
                 [&](std::size_t j)
                 {
                    ++r.candidate_pairs;
                    if (test.BadCells(cells[i]->vertices, cells[j]->vertices))
                       fail("nonconformal_cell_intersection", cells[i]->source_id,
                            cells[j]->source_id);
                 });
   r.exact_predicates = test.pred.exact;
   r.qualified = r.failures.empty();
   return r;
}

ConformalMesh ReadConformalMsh22(const std::filesystem::path &path, int dimension, double scale)
{
   if (!std::isfinite(scale) || scale <= 0)
      throw std::invalid_argument("Explicit positive coordinate scale required");
   std::ifstream in(path);
   if (!in)
      throw std::runtime_error("Cannot open MSH22");
   ConformalMesh m;
   m.dimension = dimension;
   std::string line;
   bool format = false, nodes = false, elements = false;
   std::map<std::size_t, std::size_t> ids;
   auto expect = [&](const char *s)
   {
      std::string token;
      if (!(in >> token) || token != s)
         throw std::runtime_error("Malformed MSH22 section");
      std::getline(in, line);
   };
   while (std::getline(in, line))
   {
      if (line == "$MeshFormat")
      {
         double version;
         int binary, bytes;
         in >> version >> binary >> bytes;
         if (!in || version != 2.2 || binary != 0 || bytes != 8 || format)
            throw std::runtime_error("Only ASCII MSH22 supported");
         format = true;
         expect("$EndMeshFormat");
      }
      else if (line == "$Nodes")
      {
         if (nodes || !format)
            throw std::runtime_error("Repeated/unordered nodes");
         nodes = true;
         std::size_t count;
         in >> count;
         if (!in || count > 100000000)
            throw std::runtime_error("Invalid node count");
         for (std::size_t i = 0; i < count; ++i)
         {
            std::size_t id;
            P point{};
            in >> id >> point[0] >> point[1] >> point[2];
            if (!in || id == 0 || !ids.emplace(id, i).second)
               throw std::runtime_error("Invalid node record");
            for (double &x : point)
            {
               const double original = x;
               x *= scale;
               if (original != 0 && x == 0)
                  throw std::runtime_error("Coordinate scale underflow");
               if (!std::isfinite(x))
                  throw std::runtime_error("Nonfinite node");
            }
            m.points_m.push_back(point);
         }
         expect("$EndNodes");
      }
      else if (line == "$Elements")
      {
         if (elements || !nodes)
            throw std::runtime_error("Repeated/unordered elements");
         elements = true;
         std::size_t count;
         in >> count;
         std::getline(in, line);
         if (!in || count > 100000000)
            throw std::runtime_error("Invalid element count");
         std::set<std::size_t> eid;
         for (std::size_t i = 0; i < count; ++i)
         {
            std::getline(in, line);
            std::istringstream row(line);
            GeometrySimplex e;
            int type, tags;
            row >> e.source_id >> type >> tags;
            if (!row || !eid.insert(e.source_id).second || e.source_id == 0 || tags < 0 ||
                tags > 128)
               throw std::runtime_error("Invalid element record");
            for (int k = 0; k < tags; ++k)
            {
               int t;
               row >> t;
               if (k == 0)
                  e.physical_tag = t;
               if (k == 1)
                  e.cad_entity_tag = t;
            }
            const int size = type == 15 ? 1 : type == 1 ? 2 : type == 2 ? 3 : type == 4 ? 4 : 0;
            if (size == 0)
               throw std::runtime_error("Only linear simplex geometry supported");
            for (int k = 0; k < size; ++k)
            {
               std::size_t id;
               row >> id;
               if (!row || !ids.count(id))
                  throw std::runtime_error("Missing node reference");
               e.vertices.push_back(ids.at(id));
            }
            std::string extra;
            if (row >> extra)
               throw std::runtime_error("Unexpected element data");
            m.elements.push_back(std::move(e));
         }
         expect("$EndElements");
      }
      else if (!line.empty() && line[0] == '$')
      {
         // Optional metadata is opaque, but must have a matching terminator.
         if (line.rfind("$End", 0) == 0)
            throw std::runtime_error("Unexpected section end");
         const auto end = "$End" + line.substr(1);
         bool found = false;
         while (std::getline(in, line))
            if (line == end)
            {
               found = true;
               break;
            }
         if (!found)
            throw std::runtime_error("Unterminated MSH metadata");
      }
      else if (!line.empty())
         throw std::runtime_error("Unexpected MSH content");
   }
   if (!format || !nodes || !elements)
      throw std::runtime_error("Incomplete MSH22");
   return m;
}
std::string SerializeMeshConformityCertificate(const MeshConformityCertificate &r)
{
   std::ostringstream o;
   o << "schema = mesh-conformity-v1\nqualified = " << (r.qualified ? "true" : "false")
     << "\nscope = linear-simplex-intersection-and-topology\nvertices = " << r.vertices
     << "\ncells = " << r.cells << "\ncandidate_pairs = " << r.candidate_pairs
     << "\nexact_predicates = " << r.exact_predicates << "\nfailures = " << r.failures.size()
     << '\n';
   for (const auto &f : r.failures)
      o << "failure = " << f.code << ' ' << f.first << ' ' << f.second << '\n';
   return o.str();
}
} // namespace optical_fem
