#include "mesh_command.hpp"

#include "gds2geo/detail/json_duplicate_keys.hpp"
#include "gds2geo/io/atomic_write.hpp"
#include "gds2geo/io/file_read.hpp"
#include "gds2geo/io/path_safety.hpp"
#include "gds2geo/io/path_text.hpp"
#include "gds2geo/matdb/database.hpp"
#include "../../src/geoedit/native_cad.hpp"
#include "../../src/mesh/direct_geo_source.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <locale>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <thread>

#ifdef _WIN32
#include "windows_command_line.hpp"
#ifndef NOMINMAX
#define NOMINMAX
#endif
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <cerrno>
#include <csignal>
#include <fcntl.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace gds2geo::cli {
namespace {

constexpr std::uintmax_t maximum_log_bytes = 16U * 1024U * 1024U;
constexpr std::uintmax_t maximum_mesh_bytes = 1024ULL * 1024ULL * 1024ULL;
// Expanded physical domains can exceed the former 2 GiB recovery budget even
// when the mesh is within the existing node and element limits. Keep a hard,
// bounded allowance without changing geometry, sizing or the meshing method.
constexpr std::uintmax_t maximum_gmsh_memory_bytes = 4ULL * 1024ULL * 1024ULL * 1024ULL;
// Large thin domains can exceed ten minutes in Gmsh before mesh import starts.
constexpr unsigned tetrahedral_timeout_seconds = 1800U;

std::string read_text(const std::filesystem::path& path, std::uintmax_t limit) {
    const auto read = io::read_whole_file(path, limit);
    if (!read.succeeded()) throw std::runtime_error("cannot read bounded file: " + io::path_to_utf8(path));
    return std::string{read.as_string_view()};
}

std::string environment(const char* name) {
#ifdef _WIN32
    const auto wide_name = io::path_from_utf8(name).wstring();
    const auto length = GetEnvironmentVariableW(wide_name.c_str(), nullptr, 0);
    if (length == 0) return {};
    std::wstring value(length, L'\0');
    const auto copied = GetEnvironmentVariableW(wide_name.c_str(), value.data(), length);
    if (copied == 0 || copied >= length) throw std::runtime_error("environment changed while locating Gmsh");
    value.resize(copied);
    return io::path_to_utf8(std::filesystem::path{value});
#else
    const auto* value = std::getenv(name);
    return value == nullptr ? std::string{} : std::string{value};
#endif
}

std::filesystem::path gmsh_executable(const std::filesystem::path& package) {
#ifdef _WIN32
    constexpr auto name = "gmsh.exe";
    constexpr char separator = ';';
#else
    constexpr auto name = "gmsh";
    constexpr char separator = ':';
#endif
    if (std::filesystem::is_regular_file(package / name)) return package / name;
    const auto configured = environment("GDS2GEO_GMSH_EXECUTABLE");
    if (!configured.empty()) {
        const auto path = io::path_from_utf8(configured);
        if (!path.is_absolute() || !std::filesystem::is_regular_file(path))
            throw std::runtime_error("GDS2GEO_GMSH_EXECUTABLE must name an existing absolute executable path");
        return path;
    }
    std::istringstream search{environment("PATH")};
    for (std::string entry; std::getline(search, entry, separator);) {
        if (entry.empty()) continue;
        const auto candidate = io::path_from_utf8(entry) / name;
        if (std::filesystem::is_regular_file(candidate)) return std::filesystem::absolute(candidate);
    }
    throw std::runtime_error("Gmsh 4.11.1 not found; place gmsh.exe beside the mesh executable or set GDS2GEO_GMSH_EXECUTABLE");
}

bool exceeds(const std::filesystem::path& path, std::uintmax_t limit) {
    if (path.empty()) return false;
    std::error_code error;
    const auto size = std::filesystem::file_size(path, error);
    return !error && size > limit;
}

std::filesystem::path worker_executable(const std::filesystem::path& package, const char* fallback) {
#ifdef _WIN32
    std::wstring path(32768, L'\0');
    const auto length = GetModuleFileNameW(nullptr, path.data(), static_cast<DWORD>(path.size()));
    if (length > 0 && length < path.size()) {
        path.resize(length);
        return path;
    }
    return package / (std::string{fallback} + ".exe");
#else
#if defined(__linux__)
    std::error_code error;
    const auto path = std::filesystem::read_symlink("/proc/self/exe", error);
    if (!error && path.is_absolute()) return path;
#endif
    return package / fallback;
#endif
}

const char* optimized_mesh_name(const std::filesystem::path& raw_name) {
    if (raw_name == "thermal-raw.msh") return "thermal-optimized.msh";
    if (raw_name == "electromagnetic-raw.msh") return "electromagnetic-optimized.msh";
    throw std::runtime_error("unexpected staged mesh name for tetrahedral optimization");
}

// Follow bounded child progress and report elapsed time during quiet periods.
// Version probes leave output null and stay silent.
class ProcessProgress {
public:
    ProcessProgress(const std::filesystem::path& log, std::ostream* output,
                    const std::string& program, std::chrono::steady_clock::time_point started)
        : log_(log), output_(output), program_(program), started_(started), last_message_(started) {}

    void poll(bool finished = false) {
        if (output_ == nullptr) return;
        if (!input_.is_open()) input_.open(log_, std::ios::binary);
        input_.clear();
        input_.seekg(static_cast<std::streamoff>(forwarded_));
        if (!input_) throw std::runtime_error("cannot follow " + program_ + " log: " + io::path_to_utf8(log_));
        const auto now = std::chrono::steady_clock::now();
        std::array<char, 4096> buffer{};
        bool received = false;
        while (forwarded_ < maximum_log_bytes) {
            const auto capacity = std::min<std::uintmax_t>(buffer.size(), maximum_log_bytes - forwarded_);
            input_.read(buffer.data(), static_cast<std::streamsize>(capacity));
            const auto count = input_.gcount();
            if (count == 0) break;
            forwarded_ += static_cast<std::uintmax_t>(count);
            // Normalize CRLF (including across reads) before the console's
            // own Windows text translation, and treat bare CR as a new line.
            std::size_t normalized = 0;
            for (std::streamsize index = 0; index < count; ++index) {
                const auto character = buffer[static_cast<std::size_t>(index)];
                const bool skip = character == '\n' && previous_return_;
                previous_return_ = character == '\r';
                if (!skip) buffer[normalized++] = character == '\r' ? '\n' : character;
            }
            if (normalized != 0U) {
                output_->write(buffer.data(), static_cast<std::streamsize>(normalized));
                line_ended_ = buffer[normalized - 1U] == '\n';
            }
            received = true;
        }
        if (input_.bad()) throw std::runtime_error("cannot read live " + program_ + " log: " + io::path_to_utf8(log_));
        if (received) {
            output_->flush();
            last_message_ = now;
        } else if (!finished && now - last_message_ >= std::chrono::seconds{10}) {
            if (!line_ended_) *output_ << '\n';
            *output_ << program_ << ": still running (elapsed "
                     << std::chrono::duration_cast<std::chrono::seconds>(now - started_).count()
                     << " s; waiting for further " << program_ << " output)...\n" << std::flush;
            line_ended_ = true;
            last_message_ = now;
        }
    }

private:
    std::filesystem::path log_;
    std::ostream* output_;
    const std::string& program_;
    std::ifstream input_;
    std::chrono::steady_clock::time_point started_;
    std::chrono::steady_clock::time_point last_message_;
    std::uintmax_t forwarded_{};
    bool line_ended_{true};
    bool previous_return_{};
};

#ifdef _WIN32
class Handle {
public:
    explicit Handle(HANDLE value = nullptr) : value_(value) {}
    ~Handle() { if (value_ != nullptr && value_ != INVALID_HANDLE_VALUE) CloseHandle(value_); }
    Handle(const Handle&) = delete;
    Handle& operator=(const Handle&) = delete;
    HANDLE get() const { return value_; }
private:
    HANDLE value_;
};

// Keep the process handle alive until failed launches and exception paths have
// terminated and reaped the child. Merely closing a kill-on-close job is
// asynchronous and can otherwise race private staging-directory cleanup.
class ProcessGuard {
public:
    ProcessGuard(HANDLE process, HANDLE job) : process_(process), job_(job) {}
    ~ProcessGuard() { static_cast<void>(stop()); }
    ProcessGuard(const ProcessGuard&) = delete;
    ProcessGuard& operator=(const ProcessGuard&) = delete;
    void contained() noexcept { contained_ = true; }
    void completed() noexcept { completed_ = true; }
    bool stop() noexcept {
        if (completed_) return true;
        if (contained_) static_cast<void>(TerminateJobObject(job_, 1));
        // Also terminate the root directly if assignment/termination failed.
        static_cast<void>(TerminateProcess(process_, 1));
        completed_ = WaitForSingleObject(process_, 5000) == WAIT_OBJECT_0;
        return completed_;
    }
private:
    HANDLE process_;
    HANDLE job_;
    bool contained_{};
    bool completed_{};
};

#else
class ProcessGuard {
public:
    explicit ProcessGuard(pid_t child) : child_(child) {}
    ~ProcessGuard() {
        if (completed_) return;
        ::kill(-child_, SIGKILL);
        ::kill(child_, SIGKILL);
        int status = 0;
        while (::waitpid(child_, &status, 0) < 0 && errno == EINTR) {}
    }
    ProcessGuard(const ProcessGuard&) = delete;
    ProcessGuard& operator=(const ProcessGuard&) = delete;
    void completed() noexcept { completed_ = true; }
private:
    pid_t child_;
    bool completed_{};
};
#endif

std::string run_process(const std::filesystem::path& executable,
                        const std::vector<std::string>& arguments,
                        const std::filesystem::path& directory,
                        const std::filesystem::path& log,
                        unsigned timeout_seconds,
                        const std::filesystem::path& mesh_path = {},
                        std::ostream* output_stream = nullptr,
                        const std::string& program = "Gmsh",
                        std::uintmax_t memory_limit = maximum_gmsh_memory_bytes,
                        const std::filesystem::path& progress_log = {}) {
    const auto started = std::chrono::steady_clock::now();
    ProcessProgress progress{progress_log.empty() ? log : progress_log, output_stream, program, started};
    const auto limit_exceeded = [&] {
        return std::chrono::steady_clock::now() - started > std::chrono::seconds{timeout_seconds} ||
            exceeds(log, maximum_log_bytes) || exceeds(progress_log, maximum_log_bytes) ||
            exceeds(mesh_path, maximum_mesh_bytes);
    };
    int exit_code = -1;
#ifdef _WIN32
    SECURITY_ATTRIBUTES security{sizeof(SECURITY_ATTRIBUTES), nullptr, TRUE};
    Handle output{CreateFileW(log.c_str(), GENERIC_WRITE, FILE_SHARE_READ, &security,
                             CREATE_ALWAYS, FILE_ATTRIBUTE_NORMAL, nullptr)};
    Handle input{CreateFileW(L"NUL", GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE, &security,
                            OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr)};
    Handle job{CreateJobObjectW(nullptr, nullptr)};
    if (output.get() == INVALID_HANDLE_VALUE || input.get() == INVALID_HANDLE_VALUE || !job.get())
        throw std::runtime_error("cannot prepare " + program + " process/log");
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits{};
    limits.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE | JOB_OBJECT_LIMIT_PROCESS_MEMORY;
    if (memory_limit > std::numeric_limits<SIZE_T>::max())
        throw std::runtime_error(program + " memory budget requires a 64-bit process");
    limits.ProcessMemoryLimit = static_cast<SIZE_T>(memory_limit);
    if (!SetInformationJobObject(job.get(), JobObjectExtendedLimitInformation, &limits, sizeof(limits)))
        throw std::runtime_error("cannot apply " + program + " memory limit");
    std::wstring command = quote_argument(executable.wstring());
    for (const auto& argument : arguments) command += L" " + quote_argument(io::path_from_utf8(argument).wstring());
    STARTUPINFOW startup{};
    startup.cb = sizeof(startup);
    startup.dwFlags = STARTF_USESTDHANDLES;
    startup.hStdInput = input.get();
    startup.hStdOutput = output.get();
    startup.hStdError = output.get();
    PROCESS_INFORMATION process{};
    if (!CreateProcessW(executable.c_str(), command.data(), nullptr, nullptr, TRUE,
                        CREATE_NO_WINDOW | CREATE_SUSPENDED, nullptr, directory.c_str(), &startup, &process))
        throw std::runtime_error("cannot launch " + program + " (Windows error " + std::to_string(GetLastError()) + ")");
    Handle process_handle{process.hProcess};
    Handle thread_handle{process.hThread};
    ProcessGuard guard{process_handle.get(), job.get()};
    if (!AssignProcessToJobObject(job.get(), process_handle.get())) {
        throw std::runtime_error("cannot contain " + program + " in its resource-limited job");
    }
    guard.contained();
    if (ResumeThread(thread_handle.get()) == static_cast<DWORD>(-1))
        throw std::runtime_error("cannot start contained " + program + " process");
    for (;;) {
        const auto wait = WaitForSingleObject(process_handle.get(), 50);
        if (wait == WAIT_OBJECT_0) { guard.completed(); break; }
        if (wait == WAIT_FAILED) throw std::runtime_error("cannot wait for " + program);
        if (limit_exceeded()) {
            if (!guard.stop())
                throw std::runtime_error(program + " exceeded a resource limit and process termination did not complete");
            throw std::runtime_error(program + " exceeded the time or output size limit; previous output was preserved");
        }
        progress.poll();
    }
    DWORD code = 0;
    if (!GetExitCodeProcess(process_handle.get(), &code)) throw std::runtime_error("cannot read " + program + " exit status");
    exit_code = static_cast<int>(code);
    FlushFileBuffers(output.get());
#else
    const auto output = ::open(log.c_str(), O_CREAT | O_WRONLY | O_TRUNC, 0600);
    if (output < 0) throw std::runtime_error("cannot create " + program + " log");
    std::vector<std::string> strings{executable.string()};
    strings.insert(strings.end(), arguments.begin(), arguments.end());
    if (memory_limit > std::numeric_limits<rlim_t>::max()) {
        ::close(output);
        throw std::runtime_error(program + " memory budget requires a 64-bit address-space limit");
    }
    std::vector<char*> argv;
    for (auto& text : strings) argv.push_back(text.data());
    argv.push_back(nullptr);
    const auto child = ::fork();
    if (child == 0) {
        ::setpgid(0, 0);
        const auto budget = static_cast<rlim_t>(memory_limit);
        const rlimit memory{budget, budget};
        if (::setrlimit(RLIMIT_AS, &memory) != 0 || ::chdir(directory.c_str()) != 0 ||
            ::dup2(output, STDOUT_FILENO) < 0 || ::dup2(output, STDERR_FILENO) < 0) ::_exit(126);
        ::close(output);
        ::execv(executable.c_str(), argv.data());
        ::_exit(127);
    }
    ::close(output);
    if (child < 0) throw std::runtime_error("cannot launch " + program);
    ProcessGuard guard{child};
    ::setpgid(child, child);
    int status = 0;
    for (;;) {
        const auto waited = ::waitpid(child, &status, WNOHANG);
        if (waited == child) { guard.completed(); break; }
        if (waited < 0 && errno != EINTR) {
            throw std::runtime_error("cannot wait for " + program);
        }
        if (limit_exceeded()) {
            throw std::runtime_error(program + " exceeded the time or output size limit; previous output was preserved");
        }
        progress.poll();
        std::this_thread::sleep_for(std::chrono::milliseconds{50});
    }
    exit_code = WIFEXITED(status) ? WEXITSTATUS(status) : 128;
#endif
    progress.poll(true);
    const auto text = read_text(log, maximum_log_bytes);
    if (exit_code != 0) {
        const auto detail = output_stream != nullptr && progress_log.empty() ? std::string{"see Gmsh output above"}
            : text.substr(text.size() > 4000 ? text.size() - 4000 : 0);
        throw std::runtime_error(program + " failed (exit " + std::to_string(exit_code) +
            "; child memory limit " + std::to_string(memory_limit / (1024ULL * 1024ULL * 1024ULL)) + " GiB): " + detail);
    }
    return text;
}

}  // namespace

std::string run_mph_bridge_worker(const std::filesystem::path& python,
                                  std::vector<std::string> arguments,
                                  const std::filesystem::path& staging,
                                  std::ostream& output) {
    constexpr unsigned timeout_seconds = 600U;
    constexpr std::uintmax_t memory_limit = 8ULL * 1024ULL * 1024ULL * 1024ULL;
    constexpr auto progress_name = "mph-progress.log";
    const auto progress_log = staging / progress_name;
    const auto written = io::atomic_write_text(progress_log, {});
    if (!written.written) throw std::runtime_error(written.error);
    arguments.insert(arguments.end(), {"--progress", progress_name});
    return run_process(python, arguments, staging, staging / "mph2geo.log",
        timeout_seconds, staging / "model.geo", &output, "COMSOL bridge", memory_limit, progress_log);
}

MeshSettings load_mesh_settings(const std::filesystem::path& path) {
    MeshSettings settings;
    if (!std::filesystem::exists(path)) return settings;
    detail::JsonDuplicateKeyDetector<nlohmann::json> duplicates;
    const auto root = nlohmann::json::parse(read_text(path, 64U * 1024U), std::ref(duplicates));
    if (duplicates.duplicate_path() || !root.is_object()) throw std::runtime_error("mesh.json must be an object without duplicate fields");
    for (auto item = root.begin(); item != root.end(); ++item)
        if (item.key() != "size" && item.key() != "timeout_seconds") throw std::runtime_error("unknown mesh.json field: " + item.key());
    if (root.contains("size")) {
        if (!root.at("size").is_number()) throw std::runtime_error("mesh size must be a positive number in mm");
        const auto size = root.at("size").get<double>();
        if (!std::isfinite(size) || size <= 0.0) throw std::runtime_error("mesh size must be finite and positive");
        settings.size = size;
    }
    if (root.contains("timeout_seconds")) {
        const auto& value = root.at("timeout_seconds");
        if (!value.is_number_integer() || value < 1 || value > 3600)
            throw std::runtime_error("mesh timeout_seconds must be an integer from 1 to 3600");
        settings.timeout_seconds = value.get<unsigned>();
    }
    return settings;
}

std::vector<mesh::PhysicalExpectation> mesh_materials(const std::filesystem::path& matdb) {
    const auto database = matdb_bridge::load_database(matdb);
    std::vector<mesh::PhysicalExpectation> expected;
    for (const auto& material : database.list()) {
        // The reserved Curve record has no GEO geometry. Its MSH group is
        // added only after meshing, when ports.csv actually defines lines.
        if (material.dimension == ::matdb::MaterialDimension::Curve) {
            if (!matdb_bridge::is_excitation_reservation(material))
                throw std::runtime_error("unsupported Curve material: expected reserved excitation material 1");
            continue;
        }
        expected.push_back({material.dimension == ::matdb::MaterialDimension::Surface ? 2 : 3,
                            static_cast<std::int32_t>(material.id), material.name});
    }
    if (expected.empty()) throw std::runtime_error("cannot mesh an empty material model");
    return expected;
}

mesh::ValidationOptions mesh_validation_options(const std::filesystem::path& geo,
                                               const std::vector<mesh::PhysicalExpectation>& expected) {
    mesh::ValidationOptions options;
    // Read only explicit shell membership and the adjacent material binding
    // marker from our validated ordinary writer, never interpret GEO expressions.
    std::ifstream input{geo};
    std::set<int> volume_surfaces;
    std::map<int, std::set<int>> group_surfaces;
    constexpr std::string_view shell_prefix{"Surface Loop("};
    constexpr std::string_view binding_prefix{"// GDS2GEO materialBinding: 2|"};
    std::optional<int> current_group;
    const auto id = [](std::string_view text, bool signed_shell) {
        while (!text.empty() && text.front() == ' ') text.remove_prefix(1);
        while (!text.empty() && text.back() == ' ') text.remove_suffix(1);
        std::int64_t value{};
        const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
        constexpr auto maximum = static_cast<std::int64_t>(std::numeric_limits<int>::max());
        if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() ||
            value == 0 || value > maximum || value < (signed_shell ? -maximum : 1))
            throw std::runtime_error("invalid generated GEO entity tag");
        return static_cast<int>(value < 0 ? -value : value);
    };
    const auto ids = [&](std::string_view text, bool signed_shell) {
        std::set<int> result;
        for (;;) {
            const auto comma = text.find(',');
            if (!result.insert(id(text.substr(0, comma), signed_shell)).second)
                throw std::runtime_error("duplicate generated GEO entity membership");
            if (comma == std::string_view::npos) break;
            text.remove_prefix(comma + 1U);
        }
        return result;
    };
    for (std::string line; std::getline(input, line);) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const std::string_view text{line};
        if (text.substr(0, shell_prefix.size()) == shell_prefix) {
            const auto opening = text.find(") = {", shell_prefix.size());
            if (opening == std::string_view::npos || text.size() < opening + 7U ||
                text.substr(text.size() - 2U) != "};")
                throw std::runtime_error("cannot read generated volume shell membership");
            static_cast<void>(id(text.substr(shell_prefix.size(), opening - shell_prefix.size()), false));
            // Built-in shells use signed tags; membership uses their magnitude.
            const auto members = ids(text.substr(opening + 5U, text.size() - opening - 7U), true);
            volume_surfaces.insert(members.begin(), members.end());
        }
        if (text.substr(0, binding_prefix.size()) == binding_prefix) {
            const auto values = text.substr(binding_prefix.size());
            const auto separator = values.find('|');
            if (separator == std::string_view::npos)
                throw std::runtime_error("cannot read generated surface material binding");
            current_group = id(values.substr(0, separator), false);
            static_cast<void>(id(values.substr(separator + 1U), false));
            continue;
        }
        if (current_group && line.rfind("Physical Surface(", 0) == 0) {
            const auto opening = line.rfind(" = {");
            const auto closing = line.rfind("};");
            if (opening == std::string::npos || closing == std::string::npos || closing < opening + 4U)
                throw std::runtime_error("cannot read generated surface membership");
            group_surfaces[*current_group] = ids(text.substr(opening + 4U, closing - opening - 4U), false);
        }
        current_group.reset();
    }
    if (!input.eof()) throw std::runtime_error("cannot read generated GEO topology");
    for (const auto& group : expected) {
        const auto found = group_surfaces.find(group.tag);
        if (group.dimension == 2 && found != group_surfaces.end() && !found->second.empty() &&
            std::all_of(found->second.begin(), found->second.end(), [&](int tag) { return volume_surfaces.count(tag) != 0U; }))
            options.require_volume_boundary_surface_tags.insert(group.tag);
    }
    return options;
}

std::string gmsh_geo_path_literal(const std::filesystem::path& path) {
    std::string escaped = "\"";
    for (const auto c : std::filesystem::absolute(path).generic_u8string()) {
        if (static_cast<unsigned char>(c) < 32U)
            throw std::runtime_error("control character in geometry staging path");
        if (c == '\\' || c == '"') escaped += '\\';
        escaped += c;
    }
    return escaped + '"';
}

void generate_geometry_topology(const std::filesystem::path& package,
                               const std::filesystem::path& geo,
                               const std::filesystem::path& msh,
                               std::ostream& output,
                               const std::filesystem::path& unit_source,
                               unsigned timeout_seconds) {
    const auto executable = gmsh_executable(package);
    const auto directory = geo.parent_path();
    if (geo.extension() != ".geo" || msh.filename() != "geoedit-topology.msh" ||
        msh.parent_path() != directory)
        throw std::runtime_error("unexpected staged GEOEDIT topology paths");
    const auto version = run_process(executable, {"--version"}, directory,
        directory / "gmsh-version.log", 10);
    const auto first = version.find_first_not_of(" \t\r\n");
    const auto last = version.find_last_not_of(" \t\r\n");
    if (first == std::string::npos || version.substr(first, last - first + 1) != "4.11.1")
        throw std::runtime_error("geometry verification requires Gmsh 4.11.1");
    const auto work = directory / ".geoedit-cad";
    if (!std::filesystem::create_directory(work))
        throw std::runtime_error("geometry topology staging directory already exists");
    // ASCII MSH rounds coordinates to about sixteen significant digits. Read
    // native OCC points with round-trip precision for exact repeated requests;
    // this temporary wrapper/coordinate snapshot is never a model dependency.
    const auto coordinates = gmsh_geo_path_literal(directory / "geoedit-points.txt");
    const auto constraints = gmsh_geo_path_literal(directory / "geoedit-constraints.geo_unrolled");
    const auto bytes = io::read_whole_file(unit_source.empty() ? geo : unit_source, 1024ULL*1024ULL*1024ULL);
    if (!bytes.succeeded()) throw std::runtime_error("cannot read staged geometry for unit verification");
    const auto script = "Include " + gmsh_geo_path_literal(geo) + ";\n" +
        mesh::detail::native_geo_dim_check(bytes.as_string_view()) +
        "geoeditPoints() = Point{:};\n"
        "Printf(\"GEOEDIT_POINTS_V1 %.0f\", #geoeditPoints()) > " + coordinates + ";\n"
        "If (#geoeditPoints() > 0)\nFor geoeditI In {0:#geoeditPoints()-1}\n"
        "geoeditXYZ() = Point{geoeditPoints(geoeditI)};\n"
        "Printf(\"%.0f %.17g %.17g %.17g\", geoeditPoints(geoeditI), geoeditXYZ(0), geoeditXYZ(1), geoeditXYZ(2)) >> "
        + coordinates + ";\nEndFor\nEndIf\n"
        // MSH Entities contains boundaries but omits embedded point relations.
        // Export native constraints as a second, strictly temporary audit.
        "Mesh.Format = 10;\nSave " + constraints + ";\n"
        "Printf(\"// GEOEDIT_CONSTRAINTS_V1_END\") >> " + constraints + ";\n"
        "Mesh.Format = 1;\nMesh.MshFileVersion = 4.1;\nMesh.Binary = 0;\n";
    const auto staged = io::atomic_write_text(work / "topology.geo", script);
    if (!staged.written) throw std::runtime_error(staged.error);
    output << "Gmsh: verifying native geometry with Gmsh 4.11.1...\n" << std::flush;
    const auto log = run_process(executable,
        {"topology.geo", "-0", "-format", "msh4", "-o",
         io::path_to_utf8(std::filesystem::absolute(msh)), "-nt", "1", "-v", "4", "-nopopup",
         "-setnumber", "Mesh.SaveAll", "1"},
        work, work / "gmsh-topology.log", timeout_seconds, msh, &output);
    std::istringstream lines{log};
    for (std::string line; std::getline(lines, line);)
        if (line.rfind("Error", 0) == 0)
            throw std::runtime_error("Gmsh reported a geometry error: " + line);
    if (!std::filesystem::is_regular_file(msh) || std::filesystem::file_size(msh) == 0U)
        throw std::runtime_error("Gmsh did not write the geometry topology");
}

void generate_geoedit_native_supports(geoedit::Topology& topology, const std::filesystem::path& geo,
                                      const std::filesystem::path& package) {
    if (geo.filename() != "model.geo") throw std::runtime_error("unexpected staged GEOEDIT SDK input");
    const auto directory = geo.parent_path();
    const auto snapshot = directory / geoedit::native_snapshot_name;
    const auto log = directory / ".geoedit-cad" / "gmsh-sdk.log";
    io::require_plain_path_chain(snapshot, "GEOEDIT SDK snapshot");
    io::require_plain_path_chain(log, "GEOEDIT SDK log");
    if (std::filesystem::exists(snapshot)) throw std::runtime_error("GEOEDIT SDK snapshot already exists");
    if (std::filesystem::exists(log)) throw std::runtime_error("GEOEDIT SDK log already exists");
    const auto executable = worker_executable(package, "geoedit");
    const auto gmsh_directory = gmsh_executable(package).parent_path();
    static_cast<void>(run_process(executable, {geoedit::native_snapshot_flag, io::path_to_utf8(gmsh_directory)},
                                  directory, log, 120, snapshot));
    io::require_plain_path_chain(snapshot, "GEOEDIT SDK snapshot");
    if (!std::filesystem::is_regular_file(snapshot) || std::filesystem::file_size(snapshot) > maximum_mesh_bytes)
        throw std::runtime_error("GEOEDIT SDK did not write a complete bounded snapshot");
    std::ifstream stream(snapshot, std::ios::binary);
    geoedit::load_native_snapshot(topology, stream);
}

void generate_planar_mesh(const std::filesystem::path& package,
                          const std::filesystem::path& geo,
                          const std::filesystem::path& msh,
                          std::ostream& output) {
    const auto executable = gmsh_executable(package);
    const auto directory = geo.parent_path();
    if ((geo.filename() != "planar.geo" && geo.filename() != "model.geo") || msh.filename() != "planar.msh" ||
        msh.parent_path() != directory)
        throw std::runtime_error("unexpected staged planar GEO/MSH paths");
    const auto version = run_process(executable, {"--version"}, directory, directory / "gmsh-version.log", 10);
    const auto first = version.find_first_not_of(" \t\r\n");
    const auto last = version.find_last_not_of(" \t\r\n");
    if (first == std::string::npos || version.substr(first, last - first + 1) != "4.11.1")
        throw std::runtime_error("automatic meshing requires Gmsh 4.11.1");
    output << "Gmsh: triangulating the persistent thermal GEO with Gmsh 4.11.1...\n" << std::flush;
    std::vector<std::string> arguments{
        io::path_to_utf8(geo.filename()), "-2", "-format", "msh2", "-o", "planar.msh", "-nt", "1", "-v", "4", "-nopopup"};
    if (geo.filename() == "model.geo")
        arguments.insert(arguments.end(), {"-setnumber", "GDS2GEO_MESH_MODE", "1"});
    const auto log = run_process(executable, arguments,
        directory, directory / "gmsh-planar.log", 120, msh, &output);
    std::istringstream lines{log};
    for (std::string line; std::getline(lines, line);) {
        if (line.rfind("Error", 0) == 0) throw std::runtime_error("Gmsh reported a mesh error: " + line);
    }
    if (!std::filesystem::is_regular_file(msh) || std::filesystem::file_size(msh) == 0U)
        throw std::runtime_error("Gmsh did not write the planar mesh");
}

void generate_tetrahedral_mesh(const std::filesystem::path& package,
                              const std::filesystem::path& geo,
                              const std::filesystem::path& msh,
                              std::ostream& output, bool msh41) {
    const auto executable = gmsh_executable(package);
    const auto directory = geo.parent_path();
    const auto filename = geo.filename();
    const bool thermal = filename == "thermal-tetrahedral.geo";
    const auto* mesh_name = thermal ? "thermal-raw.msh" : "electromagnetic-raw.msh";
    const auto* label = thermal ? "thermal" : "EM";
    const auto* log_name = thermal ? "gmsh-thermal.log" : "gmsh-em.log";
    const auto* version_name = thermal ? "gmsh-thermal-version.log" : "gmsh-em-version.log";
    if ((!thermal && filename != "electromagnetic.geo" && filename != "model.geo") || msh.filename() != mesh_name ||
        msh.parent_path() != directory)
        throw std::runtime_error("unexpected staged tetrahedral GEO/MSH paths");
    const auto version = run_process(executable, {"--version"}, directory, directory / version_name, 10);
    const auto first = version.find_first_not_of(" \t\r\n");
    const auto last = version.find_last_not_of(" \t\r\n");
    if (first == std::string::npos || version.substr(first, last - first + 1) != "4.11.1")
        throw std::runtime_error("automatic meshing requires Gmsh 4.11.1");
    output << "Gmsh: generating " << label << " material mesh with Gmsh 4.11.1...\n" << std::flush;
    std::vector<std::string> arguments{
        io::path_to_utf8(geo.filename()), "-3", "-format", msh41 ? "msh41" : "msh2", "-o", mesh_name,
        "-nt", "1", "-v", "4", "-nopopup"};
    if (geo.filename() == "model.geo")
        arguments.insert(arguments.end(), {"-setnumber", "GDS2GEO_MESH_MODE", "2"});
    const auto log = run_process(executable, arguments,
        directory, directory / log_name, tetrahedral_timeout_seconds, msh, &output);
    std::istringstream lines{log};
    for (std::string line; std::getline(lines, line);) {
        if (line.rfind("Error", 0) == 0) throw std::runtime_error("Gmsh reported a tetrahedral mesh error: " + line);
    }
    if (!std::filesystem::is_regular_file(msh) || std::filesystem::file_size(msh) == 0U)
        throw std::runtime_error("Gmsh did not write the tetrahedral mesh");
}

void run_tetrahedral_optimizer_worker(const std::filesystem::path& package,
    const std::filesystem::path& raw_name, const std::filesystem::path& gmsh_directory) {
    const auto directory = std::filesystem::current_path();
    const auto candidate = directory / optimized_mesh_name(raw_name);
    const auto raw = directory / raw_name;
    io::require_plain_path_chain(raw, "tetrahedral optimization input");
    io::require_plain_path_chain(candidate, "tetrahedral optimization candidate");
    if (std::filesystem::exists(candidate))
        throw std::runtime_error("tetrahedral optimization candidate already exists");
    if (!std::filesystem::is_regular_file(raw) || exceeds(raw, maximum_mesh_bytes))
        throw std::runtime_error("expected a bounded regular raw tetrahedral mesh");
    geoedit::optimize_native_tetrahedra(raw, candidate, package, gmsh_directory);
}

std::filesystem::path optimize_raw_tetrahedral_mesh(const std::filesystem::path& package,
    const std::filesystem::path& raw, std::ostream& output) {
    const auto directory = raw.parent_path();
    const auto candidate = directory / optimized_mesh_name(raw.filename());
    const auto log = directory / (candidate.stem().string() + ".log");
    io::require_plain_path_chain(log, "tetrahedral optimization log");
    if (std::filesystem::exists(log)) throw std::runtime_error("tetrahedral optimization log already exists");
    const auto gmsh_directory = gmsh_executable(package).parent_path();
    static_cast<void>(run_process(worker_executable(package, "geo2msh"),
        {optimize_tetrahedra_worker_flag, io::path_to_utf8(raw.filename()), io::path_to_utf8(gmsh_directory)},
        directory, log, tetrahedral_timeout_seconds, candidate, &output, "Gmsh tetrahedral optimizer"));
    io::require_plain_path_chain(candidate, "tetrahedral optimization candidate");
    if (!std::filesystem::is_regular_file(candidate) || std::filesystem::file_size(candidate) == 0U ||
        exceeds(candidate, maximum_mesh_bytes))
        throw std::runtime_error("Gmsh did not write a valid-sized tetrahedral optimization candidate");
    return candidate;
}

void generate_electromagnetic_mesh(const std::filesystem::path& package,
                                   const std::filesystem::path& geo,
                                   const std::filesystem::path& msh,
                                   std::ostream& output, bool msh41) {
    generate_tetrahedral_mesh(package, geo, msh, output, msh41);
}

mesh::MeshValidationResult generate_mesh(const std::filesystem::path& package,
                                         const std::filesystem::path& geo,
                                         const std::filesystem::path& msh,
                                         const std::vector<mesh::PhysicalExpectation>& expected,
                                         const mesh::ValidationOptions& options,
                                         const MeshSettings& settings,
                                         std::ostream& output) {
    const auto executable = gmsh_executable(package);
    const auto directory = geo.parent_path();
    const auto version = run_process(executable, {"--version"}, directory, directory / "gmsh-version.log", 10);
    const auto first = version.find_first_not_of(" \t\r\n");
    const auto last = version.find_last_not_of(" \t\r\n");
    if (first == std::string::npos || version.substr(first, last - first + 1) != "4.11.1")
        throw std::runtime_error("automatic meshing requires Gmsh 4.11.1");
    const bool volume = std::any_of(expected.begin(), expected.end(), [](const auto& group) { return group.dimension == 3; });
    // Both paths are private, fixed-name generated files, not user script text.
    if (geo.filename() != "model.geo" || msh.filename() != "model.msh" ||
        msh.parent_path() != directory)
        throw std::runtime_error("unexpected staged GEO/MSH paths");
    std::ostringstream script;
    script.imbue(std::locale::classic());
    script << std::setprecision(17) << "Include \"model.geo\";\n";
    if (settings.size) script << "gds2geo_mesh_size = " << *settings.size << ";\n";
    else script << "gds2geo_surfaces() = Surface{:};\n"
                   "gds2geo_bbox() = BoundingBox Surface{gds2geo_surfaces()};\n"
                   "gds2geo_mesh_size = Max(Max(gds2geo_bbox(3)-gds2geo_bbox(0), gds2geo_bbox(4)-gds2geo_bbox(1)), gds2geo_bbox(5)-gds2geo_bbox(2))/20;\n";
    script << "Mesh.MeshSizeFactor = 1;\nMesh.MeshSizeMin = gds2geo_mesh_size;\nMesh.MeshSizeMax = gds2geo_mesh_size;\n"
              "Mesh.MeshSizeFromPoints = 0;\nMesh.MeshSizeFromCurvature = 0;\nMesh.MeshSizeExtendFromBoundary = 0;\n"
              "Mesh.Algorithm = 6;\nMesh.Algorithm3D = 1;\nMesh.Optimize = 1;\nMesh.OptimizeNetgen = 0;\n"
              "Mesh.ElementOrder = 1;\nMesh.RecombineAll = 0;\nMesh.SaveAll = 0;\nMesh.Binary = 0;\nMesh.MshFileVersion = 2.2;\n"
              "Printf(\"GDS2GEO target mesh size: %.17g mm\", gds2geo_mesh_size);\n";
    const auto wrapper = directory / "mesh-job.geo";
    const auto written = io::atomic_write_text(wrapper, script.str());
    if (!written.written) throw std::runtime_error(written.error);
    output << "gds2geo: meshing " << (volume ? "2D surfaces and 3D volumes" : "2D surfaces") << " with Gmsh 4.11.1...\n" << std::flush;
    // Gmsh 4.11.1 itself may decode argv through a narrow CRT. Keep its file
    // arguments ASCII; CreateProcessW establishes the actual Unicode directory.
    const auto log = run_process(executable, {io::path_to_utf8(wrapper.filename()), volume ? "-3" : "-2", "-format", "msh2",
                                  "-o", io::path_to_utf8(msh.filename()), "-nt", "1", "-v", "4", "-nopopup"},
                                  directory, directory / "gmsh-mesh.log", settings.timeout_seconds, msh, &output);
    std::istringstream lines{log};
    for (std::string line; std::getline(lines, line);) {
        if (line.rfind("Error", 0) == 0) throw std::runtime_error("Gmsh reported a mesh error: " + line);
    }
    const auto result = mesh::verify_msh2(msh, expected, options);
    if (!result.valid) throw std::runtime_error("generated mesh validation failed: " + result.message);
    output << "gds2geo: mesh validated: nodes=" << result.node_count << ", triangles=" << result.triangle_count
           << ", tetrahedra=" << result.tetrahedron_count << '\n';
    if (result.tetrahedron_count != 0U && result.min_tetrahedron_quality < 0.01)
        output << "Warning: low tetrahedron mean-ratio quality (minimum " << result.min_tetrahedron_quality
               << "); inspect thin regions and verify solver convergence.\n";
    return result;
}

}  // namespace gds2geo::cli
