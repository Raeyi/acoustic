#include "mph2geo.hpp"

#include "mesh_command.hpp"
#include "shared_material_paths.hpp"
#include "gds2geo/detail/json_duplicate_keys.hpp"
#include "gds2geo/detail/terminal_text.hpp"
#include "gds2geo/io/file_read.hpp"
#include "gds2geo/io/pending.hpp"
#include "gds2geo/io/portable_filename.hpp"
#include "gds2geo/mph/materials.hpp"
#include "gds2geo/mph/runtime.hpp"
#include "gds2geo/version.hpp"
#include "../../src/mesh/direct_geo_source.hpp"

#include <CLI/CLI.hpp>
#include <matdb/material_store.hpp>
#include <nlohmann/json.hpp>

#include <array>
#include <chrono>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <locale>
#include <map>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace gds2geo::cli {
namespace {

constexpr unsigned char mph_worker[] = {
#include "gds2geo/mph_bridge.inc"
};

constexpr std::uintmax_t maximum_manifest_bytes = 32U * 1024U * 1024U;
constexpr std::uintmax_t maximum_geo_bytes = 1024ULL * 1024ULL * 1024ULL;

class ConversionStage {
public:
    ConversionStage(std::ostream& output, std::string_view name) : output_(output), name_(name) {
        report("started");
        started_ = std::chrono::steady_clock::now();
    }

    void complete() const {
        const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started_).count();
        std::ostringstream status;
        status.imbue(std::locale::classic());
        status << "completed seconds=" << std::fixed << std::setprecision(6) << seconds;
        report(status.str());
    }

    void skip() const { report("skipped"); }

private:
    void report(std::string_view status) const {
        output_ << "mph2geo: stage=" << name_ << " status=" << status << '\n' << std::flush;
    }

    std::ostream& output_;
    std::string_view name_;
    std::chrono::steady_clock::time_point started_;
};

std::filesystem::path file_option(const std::string& text, std::string_view name) {
    const auto path = io::path_from_utf8(text);
    if (!detail::is_nonempty_without_control_characters(text) || !path.has_filename() ||
        path.filename() == "." || path.filename() == ".." ||
        (path.has_root_path() && !path.is_absolute()))
        throw std::invalid_argument(std::string{name} + " must name an absolute or cwd-relative file");

    const auto& native = path.native();
    const auto separator = [](wchar_t ch) { return ch == L'/' || ch == L'\\'; };
    if (native.size() >= 4 && separator(native[0]) && separator(native[1]) &&
        (native[2] == L'?' || native[2] == L'.') && separator(native[3]))
        throw std::invalid_argument(std::string{name} + " does not support Windows device namespace paths");
    for (const auto& part : path.relative_path()) {
        if (part.empty() || part == "." || part == "..") continue;
        const auto& component = part.native();
        if (component.find_first_of(L"<>:\"|?*") != std::wstring::npos || component.back() == L'.' ||
            component.back() == L' ' || io::is_windows_device_name(part))
            throw std::invalid_argument(std::string{name} + " contains an invalid path component: " + text);
    }
    const auto absolute = std::filesystem::absolute(path);
    io::require_plain_path_chain(absolute, name);
    return absolute.lexically_normal();
}

std::filesystem::path bridge_interpreter() {
    constexpr auto variable = L"GDS2GEO_MPH_PYTHON";
    const auto size = GetEnvironmentVariableW(variable, nullptr, 0);
    if (size == 0)
        throw std::runtime_error("set GDS2GEO_MPH_PYTHON to the absolute path to the Python interpreter for COMSOL");
    std::wstring value(size, L'\0');
    const auto written = GetEnvironmentVariableW(variable, value.data(), size);
    if (written == 0 || written >= size)
        throw std::runtime_error("cannot read GDS2GEO_MPH_PYTHON");
    value.resize(written);
    const std::filesystem::path path{value};
    if (!path.is_absolute() || io::ascii_lower(io::path_to_utf8(path.extension())) != ".exe" ||
        !std::filesystem::is_regular_file(path))
        throw std::runtime_error("GDS2GEO_MPH_PYTHON must name an existing absolute Python .exe path");
    return path;
}

void require_output_path(const std::filesystem::path& path) {
    io::require_plain_path_chain(path, "mph2geo output");
    const auto status = std::filesystem::status(path);
    if (std::filesystem::exists(status) && !std::filesystem::is_regular_file(status))
        throw std::runtime_error("mph2geo output must name a regular file: " + io::path_to_utf8(path));
}

void require_no_path_aliases(const std::vector<std::filesystem::path>& library_paths,
                             const std::filesystem::path& source,
                             const std::array<std::filesystem::path, 2>& destinations) {
    io::require_plain_path_chain(source, "COMSOL source");
    for (const auto& destination : destinations) require_output_path(destination);
    auto paths = library_paths;
    paths.push_back(source);
    paths.insert(paths.end(), destinations.begin(), destinations.end());
    const auto result = io::require_distinct_paths(paths);
    if (!result.distinct)
        throw std::runtime_error("MPH, library and sidecars, and output paths must be distinct: " + result.error);
    // Includes still-missing directories that would otherwise take the name
    // of a reserved library sidecar or of the other requested output file.
    for (const auto& destination : destinations) {
        for (auto parent = destination.parent_path(); parent != parent.root_path(); parent = parent.parent_path()) {
            for (const auto& file : paths)
                if (io::paths_refer_to_same_file(parent, file))
                    throw std::runtime_error("mph2geo output directory conflicts with a file path: " +
                        io::path_to_utf8(parent));
        }
    }
}

nlohmann::json read_manifest(const std::filesystem::path& path) {
    io::require_plain_path_chain(path, "COMSOL bridge manifest");
    const auto bytes = io::read_whole_file(path, maximum_manifest_bytes);
    if (!bytes.succeeded()) throw std::runtime_error("cannot read bounded COMSOL bridge manifest");
    detail::JsonDuplicateKeyDetector<nlohmann::json> duplicates;
    auto manifest = nlohmann::json::parse(bytes.as_string_view(), std::ref(duplicates));
    if (duplicates.duplicate_path()) throw std::runtime_error("duplicate field in COMSOL bridge manifest");
    return manifest;
}

void verify_generated_geo(const std::filesystem::path& path, double expected_dim) {
    io::require_plain_path_chain(path, "COMSOL bridge GEO");
    const auto geo = io::read_whole_file(path, maximum_geo_bytes);
    if (!geo.succeeded()) throw std::runtime_error("cannot read bounded COMSOL bridge GEO");
    bool assigned{};
    const auto dim = mesh::detail::require_self_contained_geo(geo.as_string_view(), &assigned);
    if (!assigned || !dim || *dim != expected_dim)
        throw std::runtime_error("generated GEO dim disagrees with the COMSOL geometry length unit");
}

void convert(const std::array<std::string, 4>& values, std::ostream& output) {
    const auto source = file_option(values[0], "--mph");
    const auto library = file_option(values[1], "--materials-library");
    const std::array destinations{file_option(values[2], "--output-geo"),
                                  file_option(values[3], "--output-mapping")};
    if (!std::filesystem::is_regular_file(source))
        throw std::invalid_argument("--mph must name an existing regular COMSOL model file");
    require_shared_library_request(library);
    const ::matdb::MaterialStore store{library};
    const auto library_paths = shared_material_library_paths(library, store.path());
    require_no_path_aliases(library_paths, source, destinations);

    std::map<std::string, std::filesystem::path> directories;
    for (const auto& destination : destinations) {
        const auto directory = destination.parent_path();
        directories.emplace(io::process_mutex_name(directory), directory);
    }
    std::vector<io::ProcessMutex> output_locks;
    output_locks.reserve(directories.size());
    for (const auto& entry : directories) {
        output_locks.emplace_back(entry.second);
        io::require_no_pending_file_set_transaction(entry.second);
    }
    auto work = io::PendingBatch::create_temporary(std::filesystem::temp_directory_path());
    const ConversionStage unpack{output, "unpack_runtime"};
    const auto embedded = mph::stage_embedded_runtime(work);
    if (embedded) unpack.complete();
    else unpack.skip();
    const auto python = embedded ? *embedded : bridge_interpreter();
    const auto script = work.stage_text("mph_bridge.py",
        {reinterpret_cast<const char*>(mph_worker), sizeof(mph_worker)});
    if (!script.succeeded) throw std::runtime_error(script.error);
    const auto source_copy = work.stage_copy(source, "source.mph");
    if (!source_copy.succeeded) throw std::runtime_error(source_copy.error);
    std::vector<std::string> bridge_arguments{"-I", "-B", "-u", "-X", "utf8", "mph_bridge.py",
        "--mph", "source.mph", "--geo", "model.geo", "--manifest", "manifest.json"};
    for (const auto property : mph::supported_material_properties()) {
        bridge_arguments.emplace_back("--material-property");
        bridge_arguments.emplace_back(property);
    }
    if (embedded) bridge_arguments.emplace_back("--embedded-runtime");
    const auto bridge_log = run_mph_bridge_worker(python, std::move(bridge_arguments), work.directory(), output);

    const auto manifest = work.path_for("manifest.json");
    const auto geo = work.path_for("model.geo");
    if (!std::filesystem::is_regular_file(manifest) || !std::filesystem::is_regular_file(geo)) {
        const auto tail = bridge_log.size() > 4000U ? bridge_log.size() - 4000U : 0U;
        throw std::runtime_error("COMSOL bridge exited before producing verified GEO and correspondence: " +
            bridge_log.substr(tail));
    }
    const ConversionStage mapping{output, "write_material_mapping"};
    const auto input = mph::read_material_input(read_manifest(manifest));
    verify_generated_geo(geo, input.dim);
    require_no_path_aliases(shared_material_library_paths(library, store.path()), source, destinations);
    for (const auto& entry : directories) {
        io::require_plain_path_chain(entry.second, "mph2geo output directory");
        std::filesystem::create_directories(entry.second);
        if (io::process_mutex_name(entry.second) != entry.first)
            throw std::runtime_error("mph2geo output directory identity changed during conversion");
    }
    require_no_path_aliases(shared_material_library_paths(library, store.path()), source, destinations);

    const auto verify = [&](const std::filesystem::path&) -> std::string {
        // GEO content has already been validated and is checked by digest in
        // the transaction. Recheck original and final paths against aliases.
        require_no_path_aliases(shared_material_library_paths(library, store.path()), source, destinations);
        for (const auto& entry : directories) {
            if (io::process_mutex_name(entry.second) != entry.first)
                return "mph2geo output directory identity changed during publication";
            io::require_no_pending_file_set_transaction(entry.second);
        }
        return {};
    };
    const auto result = mph::publish(input, store, library_paths.front(), work, geo,
        destinations[0], destinations[1], verify);
    if (!result.written) throw std::runtime_error(result.error);
    mapping.complete();
    if (!result.warning.empty())
        output << "mph2geo: " << detail::escape_terminal_text(result.warning) << '\n';
    output << "mph2geo: wrote GEO and material mapping for " << input.entities.size() << " COMSOL domains\n" << std::flush;
}

}  // namespace

int run_mph2geo_cli(int argc, char* argv[], std::ostream& output, std::ostream& error) {
    CLI::App app{"Convert saved 3D COMSOL geometry to self-contained Gmsh GEO and shared material mapping.",
                 "mph2geo"};
    app.set_version_flag("--version", std::string{"mph2geo "} + std::string{version});
    std::array<std::string, 4> values;
    app.add_option("--mph", values[0], "Input COMSOL .mph file")->required();
    app.add_option("--materials-library", values[1], "Existing writable schema-2 materials JSON file")->required();
    app.add_option("--output-geo", values[2], "Full output GEO file path")->required();
    app.add_option("--output-mapping", values[3], "Full output material mapping JSON file path")->required();
    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& exception) {
        return app.exit(exception, output, error) == 0 ? 0 : 2;
    }
    try {
        convert(values, output);
        return 0;
    } catch (const std::exception& exception) {
        error << "mph2geo: " << detail::escape_terminal_text(exception.what()) << '\n';
        return 5;
    }
}

}  // namespace gds2geo::cli
