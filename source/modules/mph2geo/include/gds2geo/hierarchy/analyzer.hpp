#pragma once

#include "gds2geo/gds/model.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace gds2geo::hierarchy {

struct Limits {
    std::uint64_t maximum_expanded_elements{100'000U};
    std::uint64_t maximum_expanded_coordinate_points{5'000'000U};
    std::uint64_t maximum_reference_instances{1'000'000U};
};

struct Reference {
    std::string source_cell;
    std::string target_cell;
    std::size_t element_index{};
    std::uint64_t instances{};
};

struct CellEstimate {
    std::string cell_name;
    std::uint64_t expanded_elements{};
    std::uint64_t expanded_coordinate_points{};
    std::uint64_t reference_instances{};
    std::uint64_t maximum_depth{};
    bool exceeds_element_limit{};
    bool exceeds_coordinate_point_limit{};
    bool arithmetic_saturated{};
    bool exceeds_reference_instance_limit{};
};

struct Report {
    std::vector<std::string> top_cells;
    std::vector<Reference> references;
    std::vector<CellEstimate> estimates;
};

struct AnalysisError {
    std::string message;
    std::optional<std::string> cell_name;
    std::optional<std::size_t> element_index;
};

struct AnalysisResult {
    std::optional<Report> report;
    std::optional<AnalysisError> error;

    [[nodiscard]] bool succeeded() const noexcept;
};

struct SelectionResult {
    std::optional<CellEstimate> selected;
    std::optional<AnalysisError> error;

    [[nodiscard]] bool succeeded() const noexcept;
};

[[nodiscard]] AnalysisResult analyze(const gds::Library& library, Limits limits = {});
[[nodiscard]] SelectionResult select_top_cell(
    const Report& report,
    const std::optional<std::string>& requested_top_cell);

}  // namespace gds2geo::hierarchy
