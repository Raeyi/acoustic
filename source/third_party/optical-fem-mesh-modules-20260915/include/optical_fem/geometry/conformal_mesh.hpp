#pragma once
#include <array>
#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

namespace optical_fem
{
struct GeometrySimplex
{
   std::vector<std::size_t> vertices;
   int physical_tag{};
   std::size_t source_id{};
   int cad_entity_tag{};
};
struct ConformalMesh
{
   std::vector<std::array<double, 3>> points_m;
   std::vector<GeometrySimplex> elements;
   int dimension{};
};
struct GeometryDiagnostic
{
   std::string code;
   std::size_t first{}, second{};
};
struct MeshConformityCertificate
{
   bool qualified{};
   std::size_t vertices{}, cells{}, candidate_pairs{}, exact_predicates{};
   std::vector<GeometryDiagnostic> failures;
};
// Strict linear MSH 2.2 reader; no MFEM/Gmsh types or implicit unit guessing.
ConformalMesh ReadConformalMsh22(const std::filesystem::path &, int dimension,
                                 double coordinate_scale_to_meters);
MeshConformityCertificate AuditConformalMesh(const ConformalMesh &);
std::string SerializeMeshConformityCertificate(const MeshConformityCertificate &);
} // namespace optical_fem
