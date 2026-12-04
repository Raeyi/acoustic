cmake_minimum_required(VERSION 3.24)
project(mph2geo VERSION 1.4.0 LANGUAGES CXX RC)

if(NOT WIN32 OR NOT CMAKE_SIZEOF_VOID_P EQUAL 8)
    message(FATAL_ERROR "mph2geo requires a Windows x64 toolchain")
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

include(cmake/ProjectWarnings.cmake)
include(cmake/StaticRuntime.cmake)

set(generated "${CMAKE_CURRENT_BINARY_DIR}/generated")
configure_file(cmake/version.hpp.in "${generated}/gds2geo/version.hpp" @ONLY)

# The Python worker is compiled into the executable as a byte array.
set(mph_bridge_source "${CMAKE_CURRENT_SOURCE_DIR}/src/mph2geo/mph_bridge.py")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${mph_bridge_source}")
file(READ "${mph_bridge_source}" mph_bridge_hex HEX)
string(REGEX REPLACE "(................................)" "\\1\n" mph_bridge_hex "${mph_bridge_hex}")
string(REGEX REPLACE "([0-9a-f][0-9a-f])" "0x\\1," mph_bridge_bytes "${mph_bridge_hex}")
file(CONFIGURE OUTPUT "${generated}/gds2geo/mph_bridge.inc" CONTENT "${mph_bridge_bytes}\n")

set(GDS2GEO_MPH_RUNTIME_PAYLOAD "${CMAKE_CURRENT_SOURCE_DIR}/runtime/mph-runtime.bin"
    CACHE FILEPATH "Embedded Windows x64 runtime produced by scripts/build_mph_runtime.py")
cmake_path(ABSOLUTE_PATH GDS2GEO_MPH_RUNTIME_PAYLOAD NORMALIZE OUTPUT_VARIABLE mph_runtime_payload)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${mph_runtime_payload}")
file(SHA256 "${mph_runtime_payload}" mph_runtime_sha)
set(mph_runtime_rc "${generated}/gds2geo/mph_runtime.rc")
file(CONFIGURE OUTPUT "${mph_runtime_rc}"
    CONTENT "// SHA-256 ${mph_runtime_sha}\n601 RCDATA \"${mph_runtime_payload}\"\n")
set_source_files_properties("${mph_runtime_rc}" PROPERTIES OBJECT_DEPENDS "${mph_runtime_payload}")

add_library(matdb_core STATIC
    vendor/MATDB/src/bundle.cpp
    vendor/MATDB/src/database.cpp
    vendor/MATDB/src/material_store.cpp
    vendor/MATDB/src/model.cpp
    vendor/MATDB/src/write_lock.cpp
)
target_include_directories(matdb_core PUBLIC vendor/MATDB/include vendor/MATDB/third_party)

add_library(gds2geo_core STATIC
    src/crypto/sha256.cpp
    src/geoedit/native_cad.cpp
    src/geoedit/topology.cpp
    src/io/atomic_write.cpp
    src/io/file_read.cpp
    src/io/file_write_support.cpp
    src/io/file_set_write.cpp
    src/io/pending.cpp
    src/io/path_identity.cpp
    src/io/process_mutex.cpp
    src/mesh/validator.cpp
    src/matdb/database.cpp
    src/matdb/bundle.cpp
    src/mph/materials.cpp
)
target_include_directories(gds2geo_core PUBLIC include vendor/nlohmann_json/include)
target_link_libraries(gds2geo_core PUBLIC matdb_core)
gds2geo_set_project_warnings(gds2geo_core)

add_library(gds2geo_cli STATIC apps/cli/mesh_command.cpp)
target_include_directories(gds2geo_cli PRIVATE "${generated}")
target_link_libraries(gds2geo_cli PUBLIC gds2geo_core gds2geo_cli_runtime)
gds2geo_set_project_warnings(gds2geo_cli)

add_executable(mph2geo
    apps/cli/main.cpp
    apps/cli/mph2geo.cpp
    src/mph/runtime.cpp
    "${mph_runtime_rc}"
)
target_compile_definitions(mph2geo PRIVATE GDS2GEO_MPH_EXECUTABLE=1 _WIN32_WINNT=0x0602)
target_include_directories(mph2geo PRIVATE "${generated}")
target_include_directories(mph2geo SYSTEM PRIVATE vendor/CLI11/include)
target_link_libraries(mph2geo PRIVATE gds2geo_cli cabinet shell32)
gds2geo_set_project_warnings(mph2geo)
