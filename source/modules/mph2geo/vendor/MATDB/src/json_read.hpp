#pragma once

#include <nlohmann/json.hpp>

#include <istream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace matdb::detail {

// Reject duplicate decoded keys before the JSON DOM can discard their values.
// Used for both database and CLI material input, including nested optical data.
inline nlohmann::json read_unique_json(std::istream& input) {
    std::vector<std::unordered_set<std::string>> object_keys;
    const auto callback = [&](int depth, nlohmann::json::parse_event_t event,
                              nlohmann::json& parsed) {
        if (depth > 64) throw std::invalid_argument("JSON nesting exceeds 64 levels");
        using Event = nlohmann::json::parse_event_t;
        if (event == Event::object_start) {
            object_keys.emplace_back();
        } else if (event == Event::key) {
            const auto key = parsed.get<std::string>();
            if (object_keys.empty() || !object_keys.back().insert(key).second) {
                throw std::invalid_argument("duplicate JSON key: " + key);
            }
        } else if (event == Event::object_end) {
            object_keys.pop_back();
        }
        return true;
    };
    auto result = nlohmann::json::parse(input, callback);
    if (input.bad()) throw std::runtime_error("failed while reading JSON input");
    return result;
}

}  // namespace matdb::detail
