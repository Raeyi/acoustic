#include "gds2geo/geoedit/native.hpp"
#include "native_cad.hpp"

#include "gds2geo/io/path_text.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <istream>
#include <limits>
#include <locale>
#include <ostream>
#include <stdexcept>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <dlfcn.h>
#endif

namespace gds2geo::geoedit {
namespace {
namespace fs = std::filesystem;
using XYZ = std::array<double, 3>;

void require(bool condition, std::string_view message) {
    if (!condition) throw std::runtime_error(std::string(message));
}

fs::path environment_path(const char* name) {
#ifdef _WIN32
    const std::wstring wide_name(name, name + std::strlen(name));
    const auto length = GetEnvironmentVariableW(wide_name.c_str(), nullptr, 0);
    if (length <= 1) return {};
    std::wstring value(length, L'\0');
    const auto copied = GetEnvironmentVariableW(wide_name.c_str(), value.data(), length);
    require(copied > 0 && copied < length, std::string("environment changed while locating ") + name);
    value.resize(copied);
    return fs::path(value);
#else
    const auto* value = std::getenv(name);
    return value ? io::path_from_utf8(value) : fs::path{};
#endif
}

fs::path library_path(const fs::path& runtime_directory, const fs::path& gmsh_directory) {
#if defined(_WIN32)
    constexpr auto name = "gmsh-4.11.dll";
#elif defined(__APPLE__)
    constexpr auto name = "libgmsh.4.11.dylib";
#else
    constexpr auto name = "libgmsh.so.4.11";
#endif
    const auto bundled = runtime_directory / name;
    if (fs::is_regular_file(bundled)) return fs::absolute(bundled);
    const auto explicit_path = environment_path("GDS2GEO_GMSH_LIBRARY");
    if (!explicit_path.empty()) {
        require(explicit_path.is_absolute() && fs::is_regular_file(explicit_path),
                "GDS2GEO_GMSH_LIBRARY must name an existing absolute shared-library path");
        return explicit_path;
    }
    if (gmsh_directory.is_absolute()) {
        const auto sibling = gmsh_directory / name;
        if (fs::is_regular_file(sibling)) return sibling;
    }
    throw std::runtime_error(std::string("Gmsh 4.11.1 SDK required; place ") +
                             name + " beside the executable or set GDS2GEO_GMSH_LIBRARY");
}

class SharedLibrary {
public:
    explicit SharedLibrary(const fs::path& path) {
#ifdef _WIN32
        handle_ = LoadLibraryExW(path.c_str(), nullptr,
            LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR | LOAD_LIBRARY_SEARCH_SYSTEM32);
#else
        handle_ = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
#endif
        require(handle_ != nullptr, "cannot load Gmsh SDK: " + io::path_to_utf8(path));
    }
    ~SharedLibrary() {
#ifdef _WIN32
        FreeLibrary(handle_);
#else
        dlclose(handle_);
#endif
    }
    SharedLibrary(const SharedLibrary&) = delete;
    SharedLibrary& operator=(const SharedLibrary&) = delete;

    template<typename Function>
    Function symbol(const char* name) const {
#ifdef _WIN32
        const auto address = GetProcAddress(handle_, name);
#else
        const auto address = dlsym(handle_, name);
#endif
        require(address != nullptr, std::string("Gmsh SDK is missing ") + name);
        static_assert(sizeof(Function) == sizeof(address), "unexpected shared-library pointer ABI");
        Function function{};
        std::memcpy(&function, &address, sizeof(function));
        return function;
    }

private:
#ifdef _WIN32
    HMODULE handle_{};
#else
    void* handle_{};
#endif
};

using Free = void (*)(void*);

template<typename Value>
class Buffer {
public:
    explicit Buffer(Free release) : release_(release) {}
    ~Buffer() { if (data) release_(data); }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;

    Value* data{};
    std::size_t size{};

private:
    Free release_;
};

class NativeModel {
    using Initialize = void (*)(int, char**, int, int, int*);
    using Finalize = void (*)(int*);
    using NumberOption = void (*)(const char*, double, int*);
    using StringOption = void (*)(const char*, char**, int*);
    using FileOperation = void (*)(const char*, int*);
    using Optimize = void (*)(const char*, int, int, const int*, std::size_t, int*);
    using Entities = void (*)(int**, std::size_t*, int, int*);
    using Boundary = void (*)(const int*, std::size_t, int**, std::size_t*, int, int, int, int*);
    using Type = void (*)(int, int, char**, int*);
    using Bounds = void (*)(int, int, double**, std::size_t*, double**, std::size_t*, int*);
    using Evaluate = void (*)(int, int, const double*, std::size_t, double**, std::size_t*, int*);
    using Normal = void (*)(int, const double*, std::size_t, double**, std::size_t*, int*);

    static void check(int error, const char* operation) {
        if (error) throw std::runtime_error(std::string("Gmsh SDK failed to ") + operation);
    }

    template<std::size_t Size>
    static std::array<double, Size> finite_values(const Buffer<double>& buffer) {
        require(buffer.data && buffer.size == Size, "unexpected Gmsh SDK coordinate count");
        std::array<double, Size> result{};
        std::copy_n(buffer.data, Size, result.begin());
        require(std::all_of(result.begin(), result.end(), [](double x) { return std::isfinite(x); }),
                "Gmsh SDK returned a non-finite coordinate");
        return result;
    }

    template<std::size_t Size>
    std::array<double, Size> evaluate(Evaluate function, int dim, int tag,
                                     const double* parameters, std::size_t count) const {
        Buffer<double> result(free_);
        int error{};
        function(dim, tag, parameters, count, &result.data, &result.size, &error);
        check(error, "evaluate native geometry");
        return finite_values<Size>(result);
    }

    SharedLibrary library_;
    Free free_ = library_.symbol<Free>("gmshFree");
    Finalize finalize_ = library_.symbol<Finalize>("gmshFinalize");
    NumberOption set_number_ = library_.symbol<NumberOption>("gmshOptionSetNumber");
    Entities entities_ = library_.symbol<Entities>("gmshModelGetEntities");
    Entities occ_entities_ = library_.symbol<Entities>("gmshModelOccGetEntities");
    Boundary boundary_ = library_.symbol<Boundary>("gmshModelGetBoundary");
    Type type_ = library_.symbol<Type>("gmshModelGetType");
    Bounds bounds_ = library_.symbol<Bounds>("gmshModelGetParametrizationBounds");
    Evaluate value_ = library_.symbol<Evaluate>("gmshModelGetValue");
    Evaluate derivative_ = library_.symbol<Evaluate>("gmshModelGetDerivative");
    Normal normal_ = library_.symbol<Normal>("gmshModelGetNormal");

public:
    explicit NativeModel(const fs::path& shared_library) : library_(shared_library) {
        int error{};
        library_.symbol<Initialize>("gmshInitialize")(0, nullptr, 0, 0, &error);
        check(error, "initialize Gmsh");
    }
    ~NativeModel() {
        int error{};
        finalize_(&error);
    }

    void set_number(const char* name, double value) const {
        int error{};
        set_number_(name, value, &error);
        check(error, name);
    }

    void open(const fs::path& path, bool terminal = false) const {
        set_number("General.Terminal", terminal ? 1 : 0);
        set_number("General.NumThreads", 1);
        int error{};
        Buffer<char> version(free_);
        library_.symbol<StringOption>("gmshOptionGetString")("General.Version", &version.data, &error);
        check(error, "read runtime version");
        require(version.data && std::string_view(version.data) == "4.11.1",
                "Gmsh SDK version 4.11.1 is required");
        library_.symbol<FileOperation>("gmshOpen")(io::path_to_utf8(fs::absolute(path)).c_str(), &error);
        check(error, "open staged model");
    }

    void optimize_tetrahedra(const fs::path& candidate) const {
        set_number("Mesh.SaveAll", 1);
        set_number("Mesh.MshFileVersion", 4.1);
        set_number("Mesh.Binary", 0);
        int error{};
        // Reopening MSH creates discrete entities. Gmsh skips them unless force is set.
        library_.symbol<Optimize>("gmshModelMeshOptimize")("", 1, 1, nullptr, 0, &error);
        check(error, "optimize discrete tetrahedra");
        library_.symbol<FileOperation>("gmshWrite")(io::path_to_utf8(fs::absolute(candidate)).c_str(), &error);
        check(error, "write optimized tetrahedral mesh");
    }

    bool entities_match(const Topology& topology, bool occ_only = false) const {
        int error{};
        Buffer<int> result(free_);
        const auto query = occ_only ? occ_entities_ : entities_;
        query(&result.data, &result.size, -1, &error);
        check(error, "read native entity inventory");
        if (result.size != 2 * topology.entities.size() || (result.size && !result.data)) return false;
        std::set<EntityKey> visited;
        for (std::size_t i = 0; i < result.size; i += 2) {
            const EntityKey key{result.data[i], result.data[i + 1]};
            if (!topology.entities.count(key) || !visited.insert(key).second) return false;
        }
        return true;
    }

    void verify_boundary(EntityKey key, std::vector<std::int32_t> tags) const {
        int error{};
        const int entity[]{key.first, key.second};
        Buffer<int> result(free_);
        boundary_(entity, 2, &result.data, &result.size, 0, 0, 0, &error);
        check(error, "read native boundary");
        require(result.size == 2 * tags.size() && (result.size == 0 || result.data),
                "Gmsh SDK boundary count differs from verified topology");
        std::vector<int> actual;
        actual.reserve(tags.size());
        for (std::size_t i = 0; i < result.size; i += 2) {
            require(result.data[i] == key.first - 1 && result.data[i + 1] > 0,
                    "Gmsh SDK returned an invalid boundary");
            actual.push_back(result.data[i + 1]);
        }
        for (auto& tag : tags) tag = std::abs(tag);
        std::sort(tags.begin(), tags.end());
        std::sort(actual.begin(), actual.end());
        require(tags == actual, "Gmsh SDK boundary differs from verified topology");
    }

    void verify_type(EntityKey key, std::string_view expected) const {
        int error{};
        Buffer<char> result(free_);
        type_(key.first, key.second, &result.data, &error);
        check(error, "read native entity type");
        require(result.data && expected == result.data, "unexpected native CAD entity type");
    }

    XYZ point(int tag) const { return evaluate<3>(value_, 0, tag, nullptr, 0); }

    NativeCurve curve(int tag, const XYZ& first, const XYZ& second) const {
        int error{};
        Buffer<double> lower(free_), upper(free_);
        bounds_(1, tag, &lower.data, &lower.size, &upper.data, &upper.size, &error);
        check(error, "read native curve parameter bounds");
        const auto begin = finite_values<1>(lower)[0];
        const auto end = finite_values<1>(upper)[0];
        require(begin < end, "empty native curve parameter interval");
        NativeCurve result;
        result.endpoints = {{evaluate<3>(value_, 1, tag, &begin, 1), evaluate<3>(value_, 1, tag, &end, 1)}};
        const double anchor = begin <= 0 && end >= 0 ? 0 : begin;
        result.origin = evaluate<3>(value_, 1, tag, &anchor, 1);
        result.direction = evaluate<3>(derivative_, 1, tag, &anchor, 1);
        const auto direction = std::max_element(result.direction.begin(), result.direction.end(),
            [](double a, double b) { return std::abs(a) < std::abs(b); });
        const auto axis = static_cast<std::size_t>(direction - result.direction.begin());
        require(*direction != 0 && first[axis] != second[axis] &&
                result.endpoints[0][axis] != result.endpoints[1][axis],
                "cannot determine native curve endpoint identities");
        if ((first[axis] < second[axis]) != (result.endpoints[0][axis] < result.endpoints[1][axis]))
            std::swap(result.endpoints[0], result.endpoints[1]);
        return result;
    }

    NativeSurface surface(int tag) const {
        const double uv[]{0, 0};
        NativeSurface result;
        result.origin = evaluate<3>(value_, 2, tag, uv, 2);
        const auto tangents = evaluate<6>(derivative_, 2, tag, uv, 2);
        std::copy_n(tangents.begin(), 3, result.tangents[0].begin());
        std::copy_n(tangents.begin() + 3, 3, result.tangents[1].begin());
        int error{};
        Buffer<double> normal(free_);
        normal_(tag, uv, 2, &normal.data, &normal.size, &error);
        check(error, "read native plane normal");
        result.normal = finite_values<3>(normal);
        require(result.normal != XYZ{}, "native plane has no normal");
        return result;
    }
};

} // namespace

void optimize_native_tetrahedra(const fs::path& raw, const fs::path& candidate, const fs::path& runtime_directory,
                                const fs::path& gmsh_directory) {
    NativeModel model(library_path(runtime_directory, gmsh_directory));
    model.set_number("General.Verbosity", 2);
    model.open(raw, true);
    model.optimize_tetrahedra(candidate);
}

void read_native_supports(Topology& topology, const fs::path& geo, const fs::path& runtime_directory,
                          const fs::path& gmsh_directory) {
    NativeModel model(library_path(runtime_directory, gmsh_directory));
    model.open(geo);
    require(model.entities_match(topology), "Gmsh SDK entity inventory differs from verified topology");
    const auto native_occ = !topology.entities.empty() && model.entities_match(topology, true);
    decltype(topology.native_curves) curves;
    decltype(topology.native_surfaces) surfaces;
    for (const auto& item : topology.entities) {
        const auto key = item.first;
        const auto tag = key.second;
        const auto& entity = item.second;
        if (key.first == 0) {
            const auto xyz = model.point(tag);
            require(std::equal(xyz.begin(), xyz.end(), entity.bounds.begin()),
                    "Gmsh SDK vertex differs from verified topology");
            continue;
        }
        model.verify_boundary(key, entity.boundary);
        if (key.first == 1) {
            model.verify_type(key, "Line");
            require(entity.boundary.size() == 2, "native line must have two boundary vertices");
            const auto point = [&](std::int32_t vertex) {
                const auto& bounds = topology.entities.at({0, std::abs(vertex)}).bounds;
                return XYZ{bounds[0], bounds[1], bounds[2]};
            };
            curves.emplace(tag, model.curve(tag, point(entity.boundary[0]), point(entity.boundary[1])));
        } else if (key.first == 2) {
            model.verify_type(key, "Plane");
            surfaces.emplace(tag, model.surface(tag));
        }
    }
    topology.native_curves = std::move(curves);
    topology.native_surfaces = std::move(surfaces);
    topology.native_occ = native_occ;
}

void write_native_snapshot(const Topology& topology, std::ostream& stream) {
    stream.imbue(std::locale::classic());
    stream << std::setprecision(std::numeric_limits<double>::max_digits10) << "GEOEDIT_NATIVE_CAD_V1\n";
    stream << static_cast<int>(topology.native_occ) << '\n';
    const auto write = [&](const XYZ& point) {
        for (const auto coordinate : point) stream << ' ' << coordinate;
    };
    for (const auto& item : topology.native_curves) {
        const auto& curve = item.second;
        stream << 1 << ' ' << item.first;
        for (const auto& point : curve.endpoints) write(point);
        write(curve.origin);
        write(curve.direction);
        stream << '\n';
    }
    for (const auto& item : topology.native_surfaces) {
        const auto& surface = item.second;
        stream << 2 << ' ' << item.first;
        write(surface.origin);
        write(surface.normal);
        for (const auto& tangent : surface.tangents) write(tangent);
        stream << '\n';
    }
    stream << "END\n";
}

void load_native_snapshot(Topology& topology, std::istream& stream) {
    stream.imbue(std::locale::classic());
    std::string marker;
    require(static_cast<bool>(stream >> std::setw(25) >> marker) && marker == "GEOEDIT_NATIVE_CAD_V1",
            "missing Gmsh SDK geometry snapshot");
    int native_occ{};
    require(static_cast<bool>(stream >> native_occ) && (native_occ == 0 || native_occ == 1),
            "invalid Gmsh SDK snapshot kernel flag");
    const auto row = [&](int dimension, std::int32_t entity) {
        int dim{};
        std::int32_t tag{};
        require(static_cast<bool>(stream >> dim >> tag) && dim == dimension && tag == entity,
                "Gmsh SDK snapshot entity differs from verified topology");
    };
    const auto read = [&] {
        XYZ point{};
        for (auto& coordinate : point)
            require(static_cast<bool>(stream >> coordinate) && std::isfinite(coordinate),
                    "invalid Gmsh SDK snapshot coordinate");
        return point;
    };
    decltype(topology.native_curves) curves;
    decltype(topology.native_surfaces) surfaces;
    for (const auto tag : topology.straight_curves) {
        row(1, tag);
        NativeCurve curve;
        for (auto& point : curve.endpoints) point = read();
        curve.origin = read();
        curve.direction = read();
        require(curve.direction != XYZ{} && curve.endpoints[0] != curve.endpoints[1],
                "invalid Gmsh SDK snapshot curve interval");
        curves.emplace(tag, curve);
    }
    for (const auto tag : topology.planar_surfaces) {
        row(2, tag);
        NativeSurface surface;
        surface.origin = read();
        surface.normal = read();
        for (auto& tangent : surface.tangents) tangent = read();
        require(surface.normal != XYZ{}, "invalid Gmsh SDK snapshot plane normal");
        surfaces.emplace(tag, surface);
    }
    require(static_cast<bool>(stream >> std::setw(4) >> marker) && marker == "END",
            "incomplete Gmsh SDK geometry snapshot");
    stream >> std::ws;
    require(stream.eof() && !stream.bad(), "unexpected content after Gmsh SDK geometry snapshot");
    topology.native_curves = std::move(curves);
    topology.native_surfaces = std::move(surfaces);
    topology.native_occ = native_occ != 0;
}

} // namespace gds2geo::geoedit
