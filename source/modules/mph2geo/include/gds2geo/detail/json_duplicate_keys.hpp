#pragma once

#include <cstddef>
#include <functional>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace gds2geo::detail {

template <typename Json>
class JsonDuplicateKeyDetector final {
public:
    using Event = typename Json::parse_event_t;
    using JsonPointer = typename Json::json_pointer;
    using String = typename Json::string_t;

    [[nodiscard]] bool operator()(int, Event event, Json& parsed) {
        switch (event) {
            case Event::object_start:
                start_container(ContainerKind::object);
                break;
            case Event::array_start:
                start_container(ContainerKind::array);
                break;
            case Event::key:
                record_key(parsed.template get_ref<const String&>());
                break;
            case Event::value:
                static_cast<void>(consume_value_token());
                break;
            case Event::object_end:
            case Event::array_end:
                if (!frames_.empty()) {
                    frames_.pop_back();
                }
                break;
        }
        return true;
    }

    [[nodiscard]] const std::optional<String>& duplicate_path() const noexcept {
        return duplicate_path_;
    }

private:
    enum class ContainerKind {
        object,
        array,
    };

    struct Frame {
        Frame(ContainerKind container_kind, std::optional<String> container_token)
            : kind(container_kind), path_token(std::move(container_token)) {}

        ContainerKind kind;
        // The root has no token; an empty object key is an engaged empty string.
        std::optional<String> path_token;
        std::set<String> seen_keys;
        std::optional<String> pending_key;
        std::size_t next_index{};
    };

    [[nodiscard]] std::optional<String> consume_value_token() {
        if (frames_.empty()) {
            return std::nullopt;
        }

        auto& parent = frames_.back();
        if (parent.kind == ContainerKind::array) {
            auto token = std::to_string(parent.next_index);
            ++parent.next_index;
            return token;
        }
        return std::exchange(parent.pending_key, std::nullopt);
    }

    void start_container(ContainerKind kind) {
        auto token = consume_value_token();
        frames_.emplace_back(kind, std::move(token));
    }

    void record_key(const String& key) {
        if (frames_.empty() || frames_.back().kind != ContainerKind::object) {
            return;
        }

        auto& object = frames_.back();
        if (!object.seen_keys.insert(key).second && !duplicate_path_) {
            // Materialize the full path only for the first diagnostic, rather
            // than retaining every ancestor prefix throughout deep parsing.
            JsonPointer path;
            for (const auto& frame : frames_) {
                if (frame.path_token) {
                    path /= *frame.path_token;
                }
            }
            path /= key;
            duplicate_path_ = path.to_string();
        }
        object.pending_key = key;
    }

    std::vector<Frame> frames_;
    std::optional<String> duplicate_path_;
};

}  // namespace gds2geo::detail
