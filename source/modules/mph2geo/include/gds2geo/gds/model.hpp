#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <variant>
#include <vector>

namespace gds2geo::gds {

struct Point {
    std::int32_t x{};
    std::int32_t y{};

    friend constexpr bool operator==(const Point& left, const Point& right) noexcept {
        return left.x == right.x && left.y == right.y;
    }
    friend constexpr bool operator!=(const Point& left, const Point& right) noexcept {
        return !(left == right);
    }
};

struct Property {
    std::int16_t attribute{};
    std::string value;
};

struct SourceLocation {
    std::uint64_t record_offset{};
    std::size_t element_index{};
};

struct ElementMetadata {
    SourceLocation source;
    std::optional<std::uint16_t> flags;
    std::optional<std::int32_t> plex;
    std::vector<Property> properties;
};

struct Transform {
    std::uint16_t raw_flags{};
    bool reflected_about_x{};
    bool absolute_magnification{};
    bool absolute_angle{};
    std::optional<double> magnification;
    std::optional<double> angle_degrees;
};

struct Boundary {
    ElementMetadata metadata;
    std::int16_t layer{};
    std::int16_t data_type{};
    std::vector<Point> points;
};

struct Path {
    ElementMetadata metadata;
    std::int16_t layer{};
    std::int16_t data_type{};
    std::optional<std::int16_t> path_type;
    std::optional<std::int32_t> width;
    std::optional<std::int32_t> begin_extension;
    std::optional<std::int32_t> end_extension;
    std::vector<Point> points;
};

struct Box {
    ElementMetadata metadata;
    std::int16_t layer{};
    std::int16_t box_type{};
    std::vector<Point> points;
};

struct StructureReference {
    ElementMetadata metadata;
    std::string structure_name;
    Transform transform;
    Point origin;
};

struct ArrayReference {
    ElementMetadata metadata;
    std::string structure_name;
    Transform transform;
    std::int16_t columns{};
    std::int16_t rows{};
    Point origin;
    Point column_point;
    Point row_point;
};

struct Text {
    ElementMetadata metadata;
    std::int16_t layer{};
    std::int16_t text_type{};
    std::optional<std::uint16_t> presentation;
    std::optional<std::int16_t> path_type;
    std::optional<std::int32_t> width;
    Transform transform;
    Point origin;
    std::string value;
};

struct Node {
    ElementMetadata metadata;
    std::int16_t layer{};
    std::int16_t node_type{};
    std::vector<Point> points;
};

using Element = std::variant<
    Boundary,
    Path,
    Box,
    StructureReference,
    ArrayReference,
    Text,
    Node>;

struct Cell {
    std::string name;
    std::vector<Element> elements;
};

// Source UNITS spellings for decimal coordinate output. Values exactly
// representable by the historical binary64 reader use their shortest decimal;
// REAL8 values with additional mantissa bits retain their exact decimal value.
struct SourceUnits {
    std::string dbu_in_user_units;
    std::string dbu_in_meters;
};

struct Library {
    std::int16_t version{};
    std::string name;
    // Historical field name: the first UNITS real is user units per DBU.
    double user_unit_in_database_units{};
    double database_unit_in_meters{};
    std::vector<Cell> cells;
    std::optional<SourceUnits> source_units;

    [[nodiscard]] double meters_per_user_unit() const noexcept {
        return database_unit_in_meters / user_unit_in_database_units;
    }
};

}  // namespace gds2geo::gds
