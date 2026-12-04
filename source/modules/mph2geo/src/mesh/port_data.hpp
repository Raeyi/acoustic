#pragma once

#include "msh_reader.hpp"

#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>

namespace gds2geo::mesh::detail {

// The automatic export uses one scalar, static data set and exactly one value
// per independent excitation line. The keys are element IDs, not entity tags.
// Meshes without excitation lines have no data section. Consume EOF here so
// extra/duplicate data sets cannot be silently ignored by either reader.
template <ReadMode mode>
std::map<std::uint64_t, double> read_port_resistance(Lines<mode>& input,
                                                   std::size_t line_count) {
    std::map<std::uint64_t, double> result;
    if (line_count == 0U) {
        input.finish();
        return result;
    }
    try {
        if (line_count > 4096U) throw std::runtime_error("excitation line count exceeds 4096");
        if (input.next_section() != "$ElementData") throw std::runtime_error("expected MSH section marker $ElementData");
        if (input.count(1U) != 1U) throw std::runtime_error("expected one string tag");
        input.require("\"PortResistanceOhm\"");
        if (input.count(1U) != 1U) throw std::runtime_error("expected one real tag");
        Tokens<mode> time(input.next());
        if (time.number() != 0.0) throw std::runtime_error("time must be zero");
        time.finish();
        if (input.count(3U) != 3U) throw std::runtime_error("expected three integer tags");
        if (input.count(0U) != 0U) throw std::runtime_error("time step must be zero");
        if (input.count(1U) != 1U) throw std::runtime_error("expected one scalar component");
        if (input.count(4096U) != line_count)
            throw std::runtime_error("entry count differs from excitation line count");
        for (std::size_t index = 0; index < line_count; ++index) {
            Tokens<mode> entry(input.next());
            const auto id = entry.template integer<std::uint64_t>();
            const auto resistance = entry.number();
            entry.finish();
            if (id == 0U || !(resistance > 0.0))
                throw std::runtime_error("element ID and resistance must be positive");
            if (!result.emplace(id, resistance).second)
                throw std::runtime_error("duplicate element ID");
        }
        input.require("$EndElementData");
        input.finish();
    } catch (const std::exception& error) {
        throw std::runtime_error("invalid PortResistanceOhm ElementData: " + std::string{error.what()});
    }
    return result;
}

}  // namespace gds2geo::mesh::detail
