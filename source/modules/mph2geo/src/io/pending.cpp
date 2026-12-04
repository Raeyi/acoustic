#include "gds2geo/io/pending.hpp"

#include "gds2geo/io/atomic_write.hpp"
#include "gds2geo/io/path_text.hpp"
#include "gds2geo/io/path_safety.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <system_error>
#include <utility>

namespace gds2geo::io {
namespace {

[[nodiscard]] bool valid_batch_id(std::string_view id) {
    if (id.empty() || id.size() > 128U) { return false; }
    for (const auto character : id) {
        if (!(character >= 'a' && character <= 'z') &&
            !(character >= 'A' && character <= 'Z') &&
            !(character >= '0' && character <= '9') &&
            character != '.' && character != '_' && character != '-') { return false; }
    }
    return id != "." && id != "..";
}

[[nodiscard]] std::string generated_batch_id() {
    const auto ticks = static_cast<std::uint64_t>(
        std::chrono::high_resolution_clock::now().time_since_epoch().count());
    std::random_device device;
    const auto salt = (static_cast<std::uint64_t>(device()) << 32U) ^ device();
    return "batch-" + std::to_string(ticks) + "-" + std::to_string(salt);
}

[[nodiscard]] PendingResult failure(std::string message) {
    return {false, std::move(message)};
}

[[nodiscard]] bool is_within(
    const std::filesystem::path& child,
    const std::filesystem::path& parent) {
    auto current = child;
    while (!current.empty()) {
        if (current == parent) { return true; }
        const auto next = current.parent_path();
        if (next == current) { break; }
        current = next;
    }
    return false;
}

[[nodiscard]] bool is_safe_directory(
    const std::filesystem::path& path,
    std::error_code& error) {
    if (is_link_or_reparse(path, error) || error) { return false; }
    return std::filesystem::is_directory(path, error) && !error;
}

[[nodiscard]] std::vector<std::filesystem::path> missing_ancestors(
    const std::filesystem::path& path) {
    require_plain_path_chain(path);
    std::vector<std::filesystem::path> result;
    auto current = path;
    while (!current.empty()) {
        std::error_code error;
        const auto status = std::filesystem::symlink_status(current, error);
        if (error && status.type() != std::filesystem::file_type::not_found) {
            throw std::runtime_error("cannot inspect directory: " + error.message());
        }
        error.clear();
        if (status.type() != std::filesystem::file_type::not_found) {
            if (!std::filesystem::is_directory(status)) {
                throw std::runtime_error("directory path contains a non-directory component");
            }
            break;
        }
        result.push_back(current);
        const auto parent = current.parent_path();
        if (parent == current) { break; }
        current = parent;
    }
    return result;
}

void create_owned_directory_chain(
    const std::filesystem::path& path,
    std::vector<std::filesystem::path>& owned) {
    auto missing = missing_ancestors(path);
    for (auto iterator = missing.rbegin(); iterator != missing.rend(); ++iterator) {
        require_plain_path_chain(*iterator);
        std::error_code error;
        const bool created = std::filesystem::create_directory(*iterator, error);
        if (!created && error) {
            throw std::runtime_error("cannot create directory: " + error.message());
        }
        if (created) owned.push_back(*iterator);
    }
    require_plain_path_chain(path);
    std::error_code error;
    if (!is_safe_directory(path, error) || error) {
        throw std::runtime_error("directory is not safe: " + path_to_utf8(path));
    }
}

void remove_plain_tree(const std::filesystem::path& path) {
    // Check each entry rather than remove_all: the standard library may treat
    // a Windows junction as an ordinary directory and delete its target.
    require_plain_path_chain(path);
    std::error_code error;
    if (std::filesystem::is_directory(path, error) && !error) {
        for (std::filesystem::directory_iterator iterator{path, error}, end;
             !error && iterator != end; iterator.increment(error)) {
            try { remove_plain_tree(iterator->path()); }
            catch (const std::exception&) {} // Leave redirected/inaccessible entries.
        }
    }
    if (!error) std::filesystem::remove(path, error);
}

void remove_owned_directories(
    const std::vector<std::filesystem::path>& owned,
    const std::filesystem::path& content_root = {}) noexcept {
    std::error_code error;
    for (auto iterator = owned.rbegin(); iterator != owned.rend(); ++iterator) {
        try {
            require_plain_path_chain(*iterator);
            if (!is_safe_directory(*iterator, error) || error) { error.clear(); continue; }
            if (!content_root.empty() && *iterator == content_root) {
                remove_plain_tree(*iterator);
            } else {
                // Parent directories are removed only when empty, so a
                // concurrent or unrelated file cannot be deleted.
                std::filesystem::remove(*iterator, error);
            }
        } catch (const std::exception&) {} // Cleanup must not follow a replaced ancestor.
        error.clear();
    }
}

void validate_existing_chain(
    const std::filesystem::path& root,
    const std::filesystem::path& relative_parent) {
    require_plain_path_chain(root);
    auto current = root;
    for (const auto& component : relative_parent) {
        current /= component;
        std::error_code error;
        if (is_link_or_reparse(current, error))
            throw std::runtime_error("staging path component is not a directory or is a symlink/reparse point");
        if (error) throw std::runtime_error("cannot inspect staging path: " + error.message());
        const auto status = std::filesystem::symlink_status(current, error);
        if (error && status.type() != std::filesystem::file_type::not_found) {
            throw std::runtime_error("cannot inspect staging path: " + error.message());
        }
        error.clear();
        if (status.type() == std::filesystem::file_type::not_found) { break; }
        if (!std::filesystem::is_directory(status)) {
            throw std::runtime_error("staging path component is not a directory or is a symlink");
        }
    }
}

}  // namespace

struct PendingBatch::State {
    std::vector<std::filesystem::path> owned_dirs;
    bool preserved{};
};

PendingBatch::PendingBatch()
    : state_(std::make_unique<State>()) {}

PendingBatch PendingBatch::create(
    const std::filesystem::path& parent,
    std::string_view batch_id) {
    return create_impl(parent, batch_id, false);
}

PendingBatch PendingBatch::create_temporary(const std::filesystem::path& temporary_parent) {
    return create_impl(temporary_parent, {}, true);
}

PendingBatch PendingBatch::create_impl(
    const std::filesystem::path& parent,
    std::string_view batch_id, bool direct_child) {
    if (parent.empty()) { throw std::invalid_argument("pending parent must not be empty"); }
    if (!batch_id.empty() && !valid_batch_id(batch_id)) {
        throw std::invalid_argument("pending batch id is not a safe path component");
    }
    std::error_code error;
    const auto absolute_parent = std::filesystem::absolute(parent, error).lexically_normal();
    if (error || absolute_parent.empty()) { throw std::runtime_error("cannot resolve pending parent"); }
    auto state = std::make_unique<State>();
    const auto pending_root = direct_child ? absolute_parent : absolute_parent / ".pending";
    try {
        if (direct_child) {
            require_plain_path_chain(pending_root, "temporary staging parent");
            if (!std::filesystem::is_directory(pending_root))
                throw std::runtime_error("temporary staging parent must be an existing directory");
        } else {
            create_owned_directory_chain(absolute_parent, state->owned_dirs);
            create_owned_directory_chain(pending_root, state->owned_dirs);
        }
        const auto requested = batch_id.empty() ? std::string{} : std::string{batch_id};
        for (unsigned attempt = 0; attempt < 64U; ++attempt) {
            auto candidate_id = requested.empty() ? generated_batch_id() : requested;
            if (!requested.empty() && attempt != 0U) { candidate_id += "-" + std::to_string(attempt); }
            const auto candidate = pending_root / (direct_child ? "gds2geo-" + candidate_id : candidate_id);
            require_plain_path_chain(candidate);
            if (std::filesystem::create_directory(candidate, error)) {
                state->owned_dirs.push_back(candidate);
                return PendingBatch{pending_root, candidate, std::move(state)};
            }
            if (error) { throw std::runtime_error("cannot create pending batch: " + error.message()); }
        }
        throw std::runtime_error("cannot reserve a unique pending batch directory");
    } catch (...) {
        remove_owned_directories(state->owned_dirs);
        throw;
    }
}

PendingBatch::PendingBatch(
    std::filesystem::path pending_root,
    std::filesystem::path directory,
    std::unique_ptr<State> state) noexcept
    : pending_root_(std::move(pending_root)), directory_(std::move(directory)),
      state_(std::move(state)), active_(true) {}

PendingBatch::PendingBatch(PendingBatch&& other) noexcept
    : pending_root_(std::move(other.pending_root_)), directory_(std::move(other.directory_)),
      state_(std::move(other.state_)), active_(std::exchange(other.active_, false)) {}

PendingBatch& PendingBatch::operator=(PendingBatch&& other) noexcept {
    if (this != &other) {
        discard();
        pending_root_ = std::move(other.pending_root_);
        directory_ = std::move(other.directory_);
        state_ = std::move(other.state_);
        active_ = std::exchange(other.active_, false);
    }
    return *this;
}

PendingBatch::~PendingBatch() { discard(); }

std::filesystem::path PendingBatch::path_for(const std::filesystem::path& relative) const {
    if (!active_) { throw std::logic_error("pending batch is no longer active"); }
    if (relative.empty() || relative.is_absolute()) {
        throw std::invalid_argument("pending file path must be relative and nonempty");
    }
    for (const auto& component : relative) {
        if (component == "..") { throw std::invalid_argument("pending file path must not contain '..'"); }
    }
    const auto normalized = relative.lexically_normal();
    if (normalized.empty() || normalized == "." || normalized.has_root_path()) {
        throw std::invalid_argument("pending file path must stay inside the batch directory");
    }
    validate_existing_chain(directory_, normalized.parent_path());
    const auto target = directory_ / normalized;
    require_plain_path_chain(target);
    return target;
}

void PendingBatch::prepare_target(const std::filesystem::path& target) {
    const auto relative_parent = target.parent_path().lexically_relative(directory_);
    validate_existing_chain(directory_, relative_parent);
    if (target.parent_path() != directory_) {
        create_owned_directory_chain(target.parent_path(), state_->owned_dirs);
    }
    std::error_code error;
    const auto status = std::filesystem::symlink_status(target, error);
    if (error && status.type() != std::filesystem::file_type::not_found) {
        throw std::runtime_error("cannot inspect pending target: " + error.message());
    }
    error.clear();
    if (is_link_or_reparse(target, error) || error) {
        throw std::runtime_error("pending target must not be a symlink");
    }
}

PendingResult PendingBatch::stage_text(
    const std::filesystem::path& relative,
    std::string_view content) {
    try {
        const auto target = path_for(relative);
        prepare_target(target);
        const auto result = atomic_write_text(target, content);
        if (!result.written) { return failure("cannot stage " + path_to_utf8(relative) + ": " + result.error); }
        return {true, {}};
    } catch (const std::exception& exception) { return failure(exception.what()); }
}

PendingResult PendingBatch::stage_copy(
    const std::filesystem::path& source,
    const std::filesystem::path& relative) {
    try {
        if (source.empty()) { return failure("pending source path must not be empty"); }
        std::error_code error;
        const auto source_status = std::filesystem::symlink_status(source, error);
        if (error || !std::filesystem::is_regular_file(source_status)) {
            return failure("pending source must be a regular file");
        }
        const auto target = path_for(relative);
        prepare_target(target);
        std::filesystem::copy_file(source, target, std::filesystem::copy_options::overwrite_existing, error);
        if (error) { return failure("cannot stage " + path_to_utf8(relative) + ": " + error.message()); }
        return {true, {}};
    } catch (const std::exception& exception) { return failure(exception.what()); }
}

PendingResult PendingBatch::commit_directory(
    const std::filesystem::path& destination,
    const std::function<std::string()>& before_rename) {
    if (!active_) { return failure("pending batch is no longer active"); }
    if (destination.empty() || destination.filename().empty()) { return failure("pending destination must name a directory"); }
    std::error_code error;
    const auto absolute_destination = std::filesystem::absolute(destination, error).lexically_normal();
    if (error || absolute_destination.empty()) { return failure("cannot resolve pending destination"); }
    const auto parent = absolute_destination.parent_path();
    try {
        require_plain_path_chain(parent);
        require_plain_path_chain(directory_);
    } catch (const std::exception& exception) { return failure(exception.what()); }
    if (!is_safe_directory(parent, error) || error) { return failure("pending destination parent is not an accessible directory"); }
    if (!is_safe_directory(directory_, error) || error) { return failure("pending staging directory is not an accessible directory"); }
    if (is_within(absolute_destination, pending_root_)) {
        return failure("pending destination must be outside the staging directory");
    }
    if (is_link_or_reparse(absolute_destination, error) || error) { return failure("pending destination must not be a symlink or reparse point"); }
    const bool existed = std::filesystem::exists(absolute_destination, error);
    if (error) { return failure("cannot inspect pending destination: " + error.message()); }
    if (existed && (!std::filesystem::is_directory(absolute_destination, error) || error ||
                    !std::filesystem::is_empty(absolute_destination, error) || error)) {
        return failure("pending destination must be new or an empty directory");
    }
    bool removed_empty = false;
    if (existed) {
        if (!std::filesystem::remove(absolute_destination, error) || error) {
            return failure("cannot remove empty pending destination: " + error.message());
        }
        removed_empty = true;
    }
    const auto restore_empty = [&](std::string& message) {
        if (!removed_empty) return;
        try {
            require_plain_path_chain(absolute_destination);
            std::error_code restore_error;
            std::filesystem::create_directory(absolute_destination, restore_error);
            if (restore_error) message += "; cannot restore empty destination: " + restore_error.message();
        } catch (const std::exception& exception) {
            message += "; cannot restore empty destination: " + std::string{exception.what()};
        }
    };
    std::string injected;
    try {
        if (before_rename) injected = before_rename();
        // The callback models publication-time changes. Recheck both sides
        // before rename, including replaced staging roots and ancestors.
        require_plain_path_chain(directory_);
        require_plain_path_chain(absolute_destination);
    }
    catch (const std::exception& exception) { injected = exception.what(); }
    if (!injected.empty()) {
        restore_empty(injected);
        return failure(injected);
    }
    std::filesystem::rename(directory_, absolute_destination, error);
    if (error) {
        std::string message = "cannot publish pending directory: " + error.message();
        restore_empty(message);
        return failure(message);
    }
    active_ = false;
    directory_.clear();
    clean_pending_root();
    return {true, {}};
}

void PendingBatch::preserve() noexcept {
    if (state_) { state_->preserved = true; }
    active_ = false;
}

void PendingBatch::clean_pending_root() noexcept {
    if (!state_) { return; }
    if (std::find(state_->owned_dirs.begin(), state_->owned_dirs.end(), pending_root_) ==
        state_->owned_dirs.end()) {
        return;
    }
    std::error_code error;
    try {
        require_plain_path_chain(pending_root_);
        if (is_safe_directory(pending_root_, error) && !error && std::filesystem::is_empty(pending_root_, error))
            std::filesystem::remove(pending_root_, error);
    } catch (const std::exception&) {}
}

void PendingBatch::discard() noexcept {
    if (!active_ || !state_ || state_->preserved) { return; }
    // Remove only directories created by this batch, deepest first. A replaced
    // path or symlink is left untouched rather than recursively following it.
    remove_owned_directories(state_->owned_dirs, directory_);
    active_ = false;
    directory_.clear();
}

}  // namespace gds2geo::io
