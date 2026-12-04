#pragma once

#include "gds2geo/gds/model.hpp"
#include "gds2geo/hierarchy/analyzer.hpp"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <initializer_list>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace gds2geo::hierarchy {

struct RealPoint {
    long double x{};
    long double y{};
};

struct AffineTransform {
    long double xx{1.0L};
    long double xy{};
    long double yx{};
    long double yy{1.0L};
    long double tx{};
    long double ty{};

    [[nodiscard]] RealPoint apply(const gds::Point& point) const noexcept;
    [[nodiscard]] RealPoint apply(RealPoint point) const noexcept;
};

struct ReferenceStep {
    std::string source_cell;
    std::size_t element_index{};
    std::string target_cell;
    std::optional<std::int32_t> column;
    std::optional<std::int32_t> row;
};

// Copies preserve the complete source path without duplicating its steps.
// Whole-value replacement is supported; individual steps remain immutable.
class ReferencePath {
public:
    using Container = std::vector<ReferenceStep>;
    using const_iterator = Container::const_iterator;

    ReferencePath() = default;
    ReferencePath(std::initializer_list<ReferenceStep> values)
        : values_(values.size() == 0U ? nullptr : std::make_shared<const Container>(values)) {}
    ReferencePath(Container values)
        : values_(values.empty() ? nullptr : std::make_shared<const Container>(std::move(values))) {}

    ReferencePath& operator=(Container values) {
        values_ = values.empty() ? nullptr : std::make_shared<const Container>(std::move(values));
        return *this;
    }
    ReferencePath& operator=(std::initializer_list<ReferenceStep> values) {
        values_ = values.size() == 0U ? nullptr : std::make_shared<const Container>(values);
        return *this;
    }

    [[nodiscard]] bool empty() const noexcept { return values().empty(); }
    [[nodiscard]] std::size_t size() const noexcept { return values().size(); }
    [[nodiscard]] const ReferenceStep& front() const { return values().front(); }
    [[nodiscard]] const ReferenceStep& back() const { return values().back(); }
    [[nodiscard]] const ReferenceStep& operator[](std::size_t index) const { return values()[index]; }
    [[nodiscard]] const_iterator begin() const noexcept { return values().begin(); }
    [[nodiscard]] const_iterator end() const noexcept { return values().end(); }
    [[nodiscard]] bool shares_storage_with(const ReferencePath& other) const noexcept {
        return values_ == other.values_;
    }

private:
    [[nodiscard]] const Container& values() const noexcept {
        static const Container empty;
        return values_ ? *values_ : empty;
    }

    std::shared_ptr<const Container> values_;
};

struct SourceTrace {
    std::string cell_name;
    std::size_t element_index{};
    std::uint64_t record_offset{};
    std::string element_type;
    ReferencePath reference_path;
};

struct ExpandedElement {
    const gds::Element* element{};
    AffineTransform transform;
    long double magnification{1.0L};
    long double angle_degrees{};
    bool reflected_about_x{};
    SourceTrace source;
};

struct ExpansionError {
    std::string message;
    std::optional<SourceTrace> source;
};

struct VisitSummary {
    std::string top_cell;
    std::uint64_t expanded_elements{};
    std::uint64_t expanded_coordinate_points{};
    std::uint64_t reference_instances{};
    std::uint64_t maximum_depth{1U};
};

struct VisitResult {
    std::optional<VisitSummary> summary;
    std::optional<ExpansionError> error;
    bool stopped{};

    [[nodiscard]] bool succeeded() const noexcept;
};

// Visits leaf instances with their composed transforms and source paths.
// The callback argument is valid
// only during the call; copying it retains the source path, while the original
// GDS element still belongs to library. Returning false stops immediately with
// a partial summary (including that leaf), stopped=true and no expansion error.
// Library errors have no summary. Exceptions from the callback propagate.
[[nodiscard]] VisitResult visit(
    const gds::Library& library,
    const std::string& top_cell,
    const std::function<bool(const ExpandedElement&)>& callback,
    Limits limits = {});

[[nodiscard]] std::string format_source(const SourceTrace& source);

}  // namespace gds2geo::hierarchy
