#pragma once

#include "gds2geo/config/config.hpp"

#include <filesystem>
#include <map>
#include <optional>
#include <string>

namespace gds2geo::gds { struct Library; }

namespace gds2geo::technology {

enum class ZOrigin { stack, local };
enum class DielectricMode { capacitors, local, none, finite_stack };
enum class StackMode { strict_slots, embedded_top };
// The SiPh expression profile is retained as an identifier but is disabled.
enum class ImportProfile { none, cumec_siph_tsv_v1, dual_mesh };

struct ImportRequest {
    std::filesystem::path input_gds;
    std::filesystem::path technology_file;
    std::optional<std::string> top_cell;
    config::OutputUnit output_unit{config::OutputUnit::millimeter};
    ZOrigin z_origin{ZOrigin::local};
    DielectricMode dielectrics{DielectricMode::local};
    // An explicit absolute distance in output units overrides the factor below.
    // Zero disables expansion; omission uses the factor, which defaults to zero.
    std::optional<double> xy_margin;
    // The CLI requires this destination database for staged MATDB publication.
    // Pure source parsing does not load or write the database.
    std::filesystem::path matdb_json;
    // XTF placement interpretation. CSV uses explicit Height and accepts only
    // the default value here; embedded_top and capacitors are XTF-only.
    StackMode stack_mode{StackMode::strict_slots};
    ImportProfile profile{ImportProfile::none};
    // Shared import/convert resource budgets; serialized with imported models.
    config::SafetyLimits limits{};
    // Each side expands by factor * max(mapped XY width, mapped XY height).
    // Capacitor mode uses each Plate's own box. Explicit slab bounds are fixed.
    double dielectric_padding_factor{0.0};
};

struct ImportResult {
    bool success{};
    std::string message;
    std::string process_json;
    std::string material_definitions_json;
    std::string report_json;
    // Non-midplane sheet placements required to preserve a proven direct
    // contact with a thick C-type Metal. Keys are original Physical tags;
    // values use the generated process output unit.
    std::map<std::int32_t, double> thin_conductor_surface_z;

    [[nodiscard]] bool succeeded() const noexcept { return success; }
};

// Produces direct-layer process v2 with temporary source-code material references
// and source material definitions. adapt_import_to_matdb must allocate final
// database IDs before conversion. Expression profiles are disabled; neither
// input nor the database is modified by parsing. Geometry
// equivalence is checked against this GDS/top cell; generated mappings are
// not automatically portable to another layout. Publication belongs to CLI/UI.
// Defaults select finite dielectrics within the nonempty conductor Z span and
// translate that span's bottom to zero. The report records this local scope.
// finite_stack includes every finite dielectric without changing the origin
// rule. Default XY uses only nonempty mapped Metal/Via geometry, including
// dielectric-type Metal, plus padding. Optional Dielectric.GDS2GEO_Bounds
// specifies that slab's fixed lateral bounds.
// CSV accepts C/D rows with explicit Height/Thickness in mm, independent of
// output_unit. The dual_mesh profile also accepts explicit V rows with C-layer
// endpoints and optional thermal properties; other profiles reject V/I rows.
// It reuses mapping, contact checks, XY
// extent and MATDB adaptation; source rows never imply automatic air filling.
// On success the caller can reuse the parsed layout from this import.
[[nodiscard]] ImportResult import_technology(const ImportRequest& request, gds::Library* parsed_layout = nullptr);

}  // namespace gds2geo::technology
