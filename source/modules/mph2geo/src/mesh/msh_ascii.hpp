#pragma once

#include "msh_reader.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <utility>

namespace gds2geo::mesh::detail {

using AsciiPhysicalKey = std::pair<int, std::int32_t>;
struct AsciiEntity {
    std::array<double, 6> bounds{};
    std::vector<std::int32_t> physical;
    std::vector<std::int32_t> boundary;
};
struct AsciiNode {
    std::uint64_t id{};
    std::array<double, 3> xyz{};
    int dimension{-1};
    std::int32_t entity{};
};
struct AsciiElement {
    std::uint64_t id{};
    int type{};
    int dimension{};
    std::int32_t entity{};
    std::int32_t physical{};
    std::array<std::uint64_t, 6> nodes{};
    std::size_t node_count{};
};

// Read bounded ASCII2.2/4.1 without flattening the file or rewriting it. The
// caller still owns global ID uniqueness, connectivity and geometric checks.
// Only the current4.1 node block's tag list must be buffered (tags precede
// coordinates in that format). end_elements deliberately leaves port data.
class AsciiMeshReader {
    using Input = Lines<ReadMode::validation>;
    using Entry = Tokens<ReadMode::validation>;
    class Stream {
    public:
        explicit Stream(Input& input) : input_(input) {}
        template<class T> T integer() {
            Entry value(token());
            return value.template integer<T>();
        }
        double number() { Entry value(token()); return value.number(); }
        void finish() {
            if (!trim(remaining_).empty()) throw std::runtime_error("extra fields at end of MSH section");
            remaining_ = {};
        }
    private:
        std::string_view token() {
            while (trim(remaining_).empty()) remaining_ = input_.next();
            Entry entry(remaining_);
            const auto result = entry.next();
            remaining_ = entry.rest();
            return result;
        }
        Input& input_;
        std::string_view remaining_;
    };
public:
    AsciiMeshReader(Input& input, std::size_t maximum_nodes, std::size_t maximum_elements,
                    std::size_t maximum_groups, bool physical_selections = false)
        : input_(input), stream_(input), maximum_nodes_(maximum_nodes),
          maximum_elements_(maximum_elements), maximum_groups_(maximum_groups), physical_selections_(physical_selections) {
        check(maximum_nodes_ > 0U && maximum_elements_ > 0U && maximum_groups_ > 0U,
              "ASCII mesh limits must be positive");
        input_.require("$MeshFormat");
        Entry header(input_.next());
        const auto version = header.next();
        is41_ = version == "4.1";
        check((is41_ || version == "2.2") && header.integer<int>() == 0 && header.integer<int>() == 8,
              "mesh requires ASCII MSH2.2 or4.1 with8-byte coordinates");
        header.finish();
        input_.require("$EndMeshFormat");
        if (is41_) input_.enable_unit_metadata();
        auto marker = input_.next_section();
        if (marker == "$PhysicalNames") {
            const auto count = input_.count(maximum_groups_, "PhysicalNames");
            for (std::size_t i = 0; i < count; ++i) {
                Entry entry(input_.next());
                const auto dim = entry.integer<int>();
                const auto tag = entry.integer<std::int32_t>();
                const auto quoted = entry.rest();
                check(dim >= 0 && dim <= 3 && tag > 0 && quoted.size() >= 2U &&
                      quoted.front() == '"' && quoted.back() == '"', "invalid mesh Physical name");
                const auto name = quoted.substr(1U, quoted.size() - 2U);
                check(!name.empty(), "empty mesh Physical name");
                for (const auto character : name) {
                    const auto value = static_cast<unsigned char>(character);
                    check(value >= 32U && value != 127U, "control character in mesh Physical name");
                }
                check(names_.emplace(AsciiPhysicalKey{dim, tag}, std::string{name}).second,
                      "duplicate mesh Physical dimension/tag");
            }
            input_.require("$EndPhysicalNames");
            marker = input_.next();
        }
        if (is41_) {
            check(marker == "$Entities", "MSH4.1 requires Entities before Nodes");
            read_entities();
            marker = input_.next();
        }
        check(marker == "$Nodes", "expected MSH section marker $Nodes");
    }

    bool is41() const { return is41_; }
    // Final only after the caller consumes supported suffix data and finish().
    std::optional<double> meters_per_unit() const { return input_.meters_per_unit(); }
    const std::map<AsciiPhysicalKey, std::string>& names() const { return names_; }
    const std::map<AsciiPhysicalKey, AsciiEntity>& entities() const { return entities_; }
    std::size_t node_count() const { return node_count_; }
    std::size_t element_count() const { return element_count_; }

    void begin_nodes() {
        check(!nodes_started_, "Nodes already started");
        nodes_started_ = true;
        if (!is41_) {
            node_count_ = input_.count(maximum_nodes_, "Nodes");
        } else {
            Entry entry(input_.next());
            node_blocks_left_ = limited(entry.integer<std::uint64_t>(), 1'000'000U, "node block count");
            node_count_ = limited(entry.integer<std::uint64_t>(), maximum_nodes_, "node count");
            node_minimum_ = entry.integer<std::uint64_t>();
            node_maximum_ = entry.integer<std::uint64_t>();
            entry.finish();
            check_summary(node_blocks_left_, node_count_, node_minimum_, node_maximum_, "node");
        }
        check(node_count_ <= input_.remaining_bytes() / 4U, "node count cannot fit in remaining mesh bytes");
    }

    AsciiNode next_node() {
        check(nodes_started_ && !elements_started_ && nodes_read_ < node_count_, "node read outside Nodes");
        AsciiNode node;
        if (!is41_) {
            Entry entry(input_.next());
            node.id = entry.integer<std::uint64_t>();
            for (auto& coordinate : node.xyz) coordinate = entry.number();
            entry.finish();
        } else {
            while (node_block_offset_ == node_block_ids_.size()) read_node_block();
            node.id = node_block_ids_[node_block_offset_++];
            node.dimension = node_block_dimension_;
            node.entity = node_block_entity_;
            for (auto& coordinate : node.xyz) coordinate = stream_.number();
            if (node_block_parametric_) for (int i = 0; i < node.dimension; ++i) (void)stream_.number();
        }
        check(node.id > 0U, "zero mesh node tag");
        actual_node_minimum_ = std::min(actual_node_minimum_, node.id);
        actual_node_maximum_ = std::max(actual_node_maximum_, node.id);
        ++nodes_read_;
        return node;
    }

    void begin_elements() {
        check(nodes_started_ && !elements_started_ && nodes_read_ == node_count_, "Nodes not completely read");
        if (is41_) {
            // Native Gmsh keeps legal empty blocks for meshed CAD entities
            // with no interior nodes. They may also follow the last node.
            while (node_blocks_left_ > 0U) {
                check(node_block_offset_ == node_block_ids_.size(), "node block counts disagree");
                read_node_block();
                check(node_block_ids_.empty(), "node block counts disagree");
            }
            check(node_blocks_left_ == 0U && node_block_offset_ == node_block_ids_.size(), "node block counts disagree");
            stream_.finish();
            check_extrema(node_count_, node_minimum_, node_maximum_, actual_node_minimum_, actual_node_maximum_, "node");
        }
        input_.require("$EndNodes");
        input_.require("$Elements");
        elements_started_ = true;
        if (!is41_) {
            element_count_ = input_.count(maximum_elements_, "Elements");
        } else {
            Entry entry(input_.next());
            element_blocks_left_ = limited(entry.integer<std::uint64_t>(), 1'000'000U, "element block count");
            element_count_ = limited(entry.integer<std::uint64_t>(), maximum_elements_, "element count");
            element_minimum_ = entry.integer<std::uint64_t>();
            element_maximum_ = entry.integer<std::uint64_t>();
            entry.finish();
            check_summary(element_blocks_left_, element_count_, element_minimum_, element_maximum_, "element");
        }
        check(element_count_ <= input_.remaining_bytes() / 4U, "element count cannot fit in remaining mesh bytes");
    }

    AsciiElement next_element() {
        check(elements_started_ && !elements_ended_ && elements_read_ < element_count_, "element read outside Elements");
        AsciiElement element;
        if (!is41_) {
            Entry entry(input_.next());
            element.id = entry.integer<std::uint64_t>();
            element.type = entry.integer<int>();
            const auto tags = entry.integer<std::uint64_t>();
            check(tags >= 2U && tags <= 64U, "invalid mesh element tag count");
            element.physical = entry.integer<std::int32_t>();
            element.entity = entry.integer<std::int32_t>();
            for (std::uint64_t i = 2U; i < tags; ++i) (void)entry.integer<std::int32_t>();
            element_shape(element);
            for (std::size_t i = 0; i < element.node_count; ++i) element.nodes[i] = entry.integer<std::uint64_t>();
            entry.finish();
        } else {
            while (element_block_left_ == 0U) read_element_block();
            element.id = stream_.integer<std::uint64_t>();
            element.type = element_block_type_;
            element.dimension = element_block_dimension_;
            element.entity = element_block_entity_;
            element.physical = element_block_physical_;
            element_shape(element);
            check(element.dimension == element_block_dimension_, "element block dimension/type disagree");
            for (std::size_t i = 0; i < element.node_count; ++i) element.nodes[i] = stream_.integer<std::uint64_t>();
            --element_block_left_;
        }
        check(element.id > 0U && element.entity > 0 && element.physical >= 0, "invalid mesh element identity");
        for (std::size_t i = 0; i < element.node_count; ++i) check(element.nodes[i] > 0U, "zero element node tag");
        actual_element_minimum_ = std::min(actual_element_minimum_, element.id);
        actual_element_maximum_ = std::max(actual_element_maximum_, element.id);
        ++elements_read_;
        return element;
    }

    void end_elements() {
        check(elements_started_ && !elements_ended_ && elements_read_ == element_count_, "Elements not completely read");
        if (is41_) {
            while (element_blocks_left_ > 0U) {
                check(element_block_left_ == 0U, "element block counts disagree");
                read_element_block();
                check(element_block_left_ == 0U, "element block counts disagree");
            }
            check(element_blocks_left_ == 0U && element_block_left_ == 0U, "element block counts disagree");
            stream_.finish();
            check_extrema(element_count_, element_minimum_, element_maximum_, actual_element_minimum_, actual_element_maximum_, "element");
        }
        input_.require("$EndElements");
        elements_ended_ = true;
    }

private:
    static void check(bool condition, const char* message) {
        if (!condition) throw std::runtime_error(message);
    }
    static std::size_t limited(std::uint64_t value, std::size_t maximum, const char* label) {
        if (value > maximum) throw std::runtime_error(std::string{label} + " exceeds validation limit");
        return static_cast<std::size_t>(value);
    }
    static void check_summary(std::size_t blocks, std::size_t count, std::uint64_t low,
                              std::uint64_t high, const char* label) {
        if ((count == 0U && (low != 0U || high != 0U)) ||
            (count != 0U && (blocks == 0U || low == 0U || high < low || high - low < count - 1U)))
            throw std::runtime_error(std::string{"invalid MSH4.1 "} + label + " summary");
    }
    static void check_extrema(std::size_t count, std::uint64_t low, std::uint64_t high,
                              std::uint64_t actual_low, std::uint64_t actual_high, const char* label) {
        if (count && (low != actual_low || high != actual_high))
            throw std::runtime_error(std::string{"MSH4.1 "} + label + " extrema disagree");
    }
    static void element_shape(AsciiElement& element) {
        switch (element.type) {
        case 15: element.dimension = 0; element.node_count = 1U; break;
        case 1: element.dimension = 1; element.node_count = 2U; break;
        case 2: element.dimension = 2; element.node_count = 3U; break;
        case 3: element.dimension = 2; element.node_count = 4U; break;
        case 4: element.dimension = 3; element.node_count = 4U; break;
        case 6: element.dimension = 3; element.node_count = 6U; break;
        default: throw std::runtime_error("unsupported non-first-order MSH element type");
        }
    }
    void read_entities() {
        Entry count_line(input_.next());
        std::array<std::size_t, 4> counts{};
        std::size_t total{};
        // Cap independent CAD bookkeeping as well as nodes/elements. It must
        // not allocate unbounded entity/adjacency vectors from a short header.
        constexpr std::size_t maximum_entities = 1'000'000U;
        for (auto& count : counts) {
            count = limited(count_line.integer<std::uint64_t>(), maximum_entities - total, "entity count");
            total += count;
        }
        count_line.finish();
        check(total <= input_.remaining_bytes() / 10U, "entity count cannot fit in remaining mesh bytes");
        std::size_t boundaries{}, physical_references{};
        for (int dim = 0; dim <= 3; ++dim) for (std::size_t i = 0; i < counts[static_cast<std::size_t>(dim)]; ++i) {
            Entry entry(input_.next());
            const auto tag = entry.integer<std::int32_t>();
            check(tag > 0, "invalid MSH entity tag");
            AsciiEntity entity;
            for (std::size_t axis = 0; axis < (dim == 0 ? 3U : 6U); ++axis) entity.bounds[axis] = entry.number();
            if (dim == 0) std::copy_n(entity.bounds.begin(), 3U, entity.bounds.begin() + 3);
            for (std::size_t axis = 0; axis < 3U; ++axis)
                check(entity.bounds[axis] <= entity.bounds[axis + 3U], "reversed MSH entity bounds");
            const auto physical_count = entry.integer<std::uint64_t>();
            check((physical_selections_ || physical_count <= 1U) && physical_count <= maximum_groups_, "entity has too many Physical groups");
            check(physical_count <= maximum_entities - physical_references, "too many entity Physical references");
            physical_references += static_cast<std::size_t>(physical_count);
            for (std::uint64_t p = 0; p < physical_count; ++p) {
                const auto physical = entry.integer<std::int32_t>();
                check(physical > 0 && (physical_selections_ || names_.empty() || names_.count({dim, physical}) != 0U), "invalid entity Physical group/dimension");
                if (physical_selections_) {
                    names_.emplace(AsciiPhysicalKey{dim,physical},std::string{});
                    check(names_.size() <= maximum_groups_, "too many Physical groups");
                }
                entity.physical.push_back(physical);
            }
            std::sort(entity.physical.begin(),entity.physical.end());
            check(std::adjacent_find(entity.physical.begin(),entity.physical.end()) == entity.physical.end(),
                  "duplicate entity Physical group");
            if (dim > 0) {
                const auto count = limited(entry.integer<std::uint64_t>(), maximum_entities - boundaries, "entity boundary count");
                boundaries += count;
                entity.boundary.reserve(count);
                for (std::size_t j = 0; j < count; ++j) {
                    const auto boundary = entry.integer<std::int64_t>();
                    check(boundary != 0 && boundary >= -std::numeric_limits<std::int32_t>::max() &&
                          boundary <= std::numeric_limits<std::int32_t>::max(), "invalid signed entity boundary");
                    entity.boundary.push_back(static_cast<std::int32_t>(boundary));
                }
                auto unique = entity.boundary;
                // Closed curves and periodic surface seams use the same
                // boundary twice with opposite orientations in native Gmsh.
                std::sort(unique.begin(), unique.end());
                check(std::adjacent_find(unique.begin(), unique.end()) == unique.end(), "duplicate entity boundary");
            }
            entry.finish();
            check(entities_.emplace(AsciiPhysicalKey{dim, tag}, std::move(entity)).second, "duplicate entity dimension/tag");
        }
        for (const auto& item : entities_) for (const auto tag : item.second.boundary)
            check(entities_.count({item.first.first - 1, tag < 0 ? -tag : tag}) != 0U, "entity references missing boundary");
        input_.require("$EndEntities");
    }
    void read_node_block() {
        check(node_blocks_left_ > 0U, "missing MSH4.1 node block");
        node_block_dimension_ = stream_.integer<int>();
        node_block_entity_ = stream_.integer<std::int32_t>();
        const auto parametric = stream_.integer<int>();
        check((parametric == 0 || parametric == 1) && entities_.count({node_block_dimension_, node_block_entity_}) != 0U,
              "invalid node block entity/parametric flag");
        node_block_parametric_ = parametric == 1;
        const auto count = limited(stream_.integer<std::uint64_t>(), node_count_ - nodes_read_, "node block size");
        node_block_ids_.clear(); node_block_ids_.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            const auto id = stream_.integer<std::uint64_t>();
            check(id > 0U, "zero node block tag");
            node_block_ids_.push_back(id);
        }
        node_block_offset_ = 0U;
        --node_blocks_left_;
    }
    void read_element_block() {
        check(element_blocks_left_ > 0U, "missing MSH4.1 element block");
        element_block_dimension_ = stream_.integer<int>();
        element_block_entity_ = stream_.integer<std::int32_t>();
        element_block_type_ = stream_.integer<int>();
        const auto found = entities_.find({element_block_dimension_, element_block_entity_});
        check(found != entities_.end(), "element block references missing entity");
        element_block_physical_ = found->second.physical.empty() ? 0 : found->second.physical.front();
        element_block_left_ = limited(stream_.integer<std::uint64_t>(), element_count_ - elements_read_, "element block size");
        AsciiElement shape;
        shape.type = element_block_type_;
        element_shape(shape);
        check(shape.dimension == element_block_dimension_, "element block dimension/type disagree");
        --element_blocks_left_;
    }

    Input& input_;
    Stream stream_;
    std::size_t maximum_nodes_{}, maximum_elements_{}, maximum_groups_{};
    bool is41_{}, nodes_started_{}, elements_started_{}, elements_ended_{};
    std::map<AsciiPhysicalKey, std::string> names_;
    std::map<AsciiPhysicalKey, AsciiEntity> entities_;
    std::size_t node_count_{}, element_count_{}, nodes_read_{}, elements_read_{};
    std::size_t node_blocks_left_{}, node_block_offset_{}, element_blocks_left_{}, element_block_left_{};
    std::uint64_t node_minimum_{}, node_maximum_{}, element_minimum_{}, element_maximum_{};
    std::uint64_t actual_node_minimum_{std::numeric_limits<std::uint64_t>::max()}, actual_node_maximum_{};
    std::uint64_t actual_element_minimum_{std::numeric_limits<std::uint64_t>::max()}, actual_element_maximum_{};
    std::vector<std::uint64_t> node_block_ids_;
    int node_block_dimension_{}, element_block_dimension_{}, element_block_type_{};
    std::int32_t node_block_entity_{}, element_block_entity_{}, element_block_physical_{};
    bool node_block_parametric_{};
    bool physical_selections_{};
};

} // namespace gds2geo::mesh::detail
