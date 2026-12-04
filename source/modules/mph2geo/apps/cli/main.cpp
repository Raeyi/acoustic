#include "gds2geo/cli.hpp"
#include "gds2geo/io/atomic_write.hpp"
#include "gds2geo/io/path_safety.hpp"
#include "gds2geo/io/process_mutex.hpp"
#include "gds2geo/detail/terminal_text.hpp"
#include "automatic_input.hpp"
#include "geo2msh.hpp"
#include "geo_prepare.hpp"
#include "geoedit.hpp"
#ifdef GDS2GEO_MPH_EXECUTABLE
#include "mph2geo.hpp"
#endif

#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <streambuf>
#include <string>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <shellapi.h>
#endif

namespace {

class TeeBuffer final : public std::streambuf {
public:
    TeeBuffer(std::streambuf* console, std::streambuf* log, bool& log_failed)
        : console_(console), log_(log), log_failed_(log_failed) {}

private:
    std::streamsize xsputn(const char* text, std::streamsize size) override {
        const auto written = console_->sputn(text, size);
        if (log_->sputn(text, size) != size || log_->pubsync() != 0) log_failed_ = true;
        return written;
    }

    int_type overflow(int_type character) override {
        if (traits_type::eq_int_type(character, traits_type::eof())) return traits_type::not_eof(character);
        const auto text = traits_type::to_char_type(character);
        return xsputn(&text, 1) == 1 ? character : traits_type::eof();
    }

    int sync() override {
        if (log_->pubsync() != 0) log_failed_ = true;
        return console_->pubsync();
    }

    std::streambuf* console_;
    std::streambuf* log_;
    bool& log_failed_;
};

class AutomaticRunLog {
public:
    explicit AutomaticRunLog(const std::filesystem::path& path)
        : output_(std::cout.rdbuf(), file_.rdbuf(), failed_),
          error_(std::cerr.rdbuf(), file_.rdbuf(), failed_) {
        // Replace the directory entry first: truncating an existing hard link
        // would also truncate the unrelated file to which it refers.
        const auto prepared = gds2geo::io::atomic_write_text(path, {});
        if (!prepared.written) throw std::runtime_error("cannot create automatic-run log: " + prepared.error);
        file_.open(path, std::ios::binary | std::ios::app);
        if (!file_) throw std::runtime_error("cannot create automatic-run log: " + gds2geo::io::path_to_utf8(path));
        original_output_ = std::cout.rdbuf(&output_);
        original_error_ = std::cerr.rdbuf(&error_);
    }

    ~AutomaticRunLog() {
        std::cout.flush();
        std::cerr.flush();
        std::cout.rdbuf(original_output_);
        std::cerr.rdbuf(original_error_);
        if (failed_) std::cerr << "Warning: automatic-run log could not be fully written.\n";
    }

    AutomaticRunLog(const AutomaticRunLog&) = delete;
    AutomaticRunLog& operator=(const AutomaticRunLog&) = delete;

private:
    std::ofstream file_;
    bool failed_{};
    TeeBuffer output_;
    TeeBuffer error_;
    std::streambuf* original_output_{};
    std::streambuf* original_error_{};
};

void describe_start(const char* name) {
    const auto now = std::time(nullptr);
    std::tm utc{};
#ifdef _MSC_VER
    gmtime_s(&utc, &now);
#else
    if (const auto* converted = std::gmtime(&now)) utc = *converted;
#endif
    std::cout << name << ": automatic run started at "
              << std::put_time(&utc, "%Y-%m-%dT%H:%M:%SZ") << '\n' << std::flush;
}

bool owns_interactive_console() {
#ifdef _WIN32
    DWORD processes[2]{};
    if (GetConsoleProcessList(processes, 2) != 1 || processes[0] != GetCurrentProcessId()) return false;
    for (const auto handle : {STD_INPUT_HANDLE, STD_OUTPUT_HANDLE, STD_ERROR_HANDLE}) {
        DWORD mode{};
        if (!GetConsoleMode(GetStdHandle(handle), &mode)) return false;
    }
    return true;
#else
    return false;
#endif
}

using EntryPoint = int (*)(int, char*[], std::ostream&, std::ostream&);

#ifdef GDS2GEO_MESH_EXECUTABLE
constexpr auto mesh_target = static_cast<gds2geo::cli::MeshTarget>(GDS2GEO_MESH_EXECUTABLE);

int run_mesh_entry(int argc, char* argv[], std::ostream& output, std::ostream& error) {
    return gds2geo::cli::run_geo2msh_cli(argc, argv, output, error, mesh_target);
}
#endif

int invoke(int argc, char* argv[], EntryPoint entry_point) {
#if defined(GDS2GEO_EDIT_EXECUTABLE) || defined(GDS2GEO_MPH_EXECUTABLE)
    // These entry points always use explicit paths and report directly to the caller.
    return entry_point(argc, argv, std::cout, std::cerr);
#endif
#ifdef GDS2GEO_PREPARE_EXECUTABLE
    constexpr auto name = "geo_prepare";
#elif defined(GDS2GEO_MESH_EXECUTABLE)
    constexpr auto name = gds2geo::cli::mesh_program_name(mesh_target);
#else
    constexpr auto name = "gds2geo";
#endif
    gds2geo::cli::RuntimeArguments arguments;
    try {
        arguments = gds2geo::cli::parse_runtime_arguments(argc, argv);
        if (arguments.informational) return entry_point(argc, argv, std::cout, std::cerr);
        gds2geo::cli::validate_runtime_override(arguments, name);
    } catch (const std::exception& exception) {
        std::cerr << name << ": invalid runtime option: "
                  << gds2geo::detail::escape_terminal_text(exception.what()) << '\n';
        return 2;
    }
    if (argc != 1 && !arguments.directory) return entry_point(argc, argv, std::cout, std::cerr);
    const bool wait_for_enter = arguments.arguments.size() == 1U && owns_interactive_console();
    std::unique_ptr<gds2geo::io::ProcessMutex> log_mutex;
    std::unique_ptr<AutomaticRunLog> log;
    try {
        auto paths = gds2geo::cli::automatic_paths(argv[0], false);
        paths.runtime_override = arguments.directory;
        const auto path = gds2geo::cli::runtime_directory(paths) / (std::string{name} + ".log");
        // Directory creation can introduce a Windows short-name alias. Recheck
        // before opening a redirected log in what might now be a package path.
        if (arguments.directory) gds2geo::cli::validate_runtime_override(arguments, name);
        gds2geo::io::require_plain_path_chain(path, "automatic-run log");
        // Own the log before replacing its directory entry. A rejected second
        // invocation must not truncate the active invocation's diagnostics.
        try {
            log_mutex = std::make_unique<gds2geo::io::ProcessMutex>(path, "log");
        } catch (const std::exception& exception) {
            std::cerr << name << ": cannot acquire log process mutex: "
                      << gds2geo::detail::escape_terminal_text(exception.what()) << '\n';
            return 5;
        }
        log = std::make_unique<AutomaticRunLog>(path);
        std::cout << name << ": log: " << gds2geo::io::path_to_utf8(path) << '\n';
    } catch (const std::exception& exception) {
        std::cerr << name << ": cannot record automatic-run log: " << exception.what() << '\n';
        if (arguments.directory) return 2; // Never fall back into a read-only installation.
    }
    describe_start(name);
    const auto result = entry_point(argc, argv, std::cout, std::cerr);
    std::cout << name << (result == 0 ? ": completed successfully" : ": FAILED")
              << " (exit code " << result << ").\n" << std::flush;
    if (wait_for_enter) {
        std::cout << "Press Enter to close this window.\n" << std::flush;
        std::string line;
        std::getline(std::cin, line);
    }
    return result;
}

#ifdef _WIN32
[[nodiscard]] std::string wide_to_utf8(const wchar_t* text) {
    if (text == nullptr) {
        return {};
    }
    const auto required = WideCharToMultiByte(CP_UTF8, 0, text, -1, nullptr, 0, nullptr, nullptr);
    if (required <= 0) {
        return {};
    }
    std::string result(static_cast<std::size_t>(required), '\0');
    WideCharToMultiByte(
        CP_UTF8,
        0,
        text,
        -1,
        result.data(),
        required,
        nullptr,
        nullptr);
    result.pop_back();
    return result;
}
#endif

}  // namespace

int main(int argc, char* argv[]) {
#ifdef GDS2GEO_MPH_EXECUTABLE
    const auto entry_point = gds2geo::cli::run_mph2geo_cli;
#elif defined(GDS2GEO_EDIT_EXECUTABLE)
    const auto entry_point = gds2geo::cli::run_geoedit_cli;
#elif defined(GDS2GEO_PREPARE_EXECUTABLE)
    const auto entry_point = gds2geo::cli::run_geo_prepare_cli;
#elif defined(GDS2GEO_MESH_EXECUTABLE)
    const auto entry_point = run_mesh_entry;
#else
    const auto entry_point = gds2geo::run_cli;
#endif
#ifdef _WIN32
    int wide_argument_count = 0;
    auto* wide_arguments = CommandLineToArgvW(GetCommandLineW(), &wide_argument_count);
    if (wide_arguments != nullptr && wide_argument_count > 0) {
        std::vector<std::string> utf8_arguments;
        utf8_arguments.reserve(static_cast<std::size_t>(wide_argument_count));
        for (int index = 0; index < wide_argument_count; ++index) {
            utf8_arguments.push_back(wide_to_utf8(wide_arguments[index]));
        }
        LocalFree(wide_arguments);

        std::vector<char*> argument_pointers;
        argument_pointers.reserve(utf8_arguments.size());
        for (auto& argument : utf8_arguments) {
            argument_pointers.push_back(argument.data());
        }
        return invoke(
            static_cast<int>(argument_pointers.size()),
            argument_pointers.data(),
            entry_point);
    }
#endif
    return invoke(argc, argv, entry_point);
}
