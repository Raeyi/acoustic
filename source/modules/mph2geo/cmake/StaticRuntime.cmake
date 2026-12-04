# Runtime linkage is a property of the final CLI executable, not of its
# static core/dependency archives. Propagate this policy to every CLI entry.
add_library(gds2geo_cli_runtime INTERFACE)

if(MINGW AND NOT GDS2GEO_ENABLE_SANITIZERS)
    # The driver flags select static GCC/C++ runtimes. Full static library
    # selection also keeps the POSIX-thread toolchain's winpthread runtime
    # inside the EXE; the two driver flags alone do not guarantee that.
    # Windows system DLL imports (kernel32, UCRT, etc.) remain normal.
    target_link_options(gds2geo_cli_runtime INTERFACE
        -static
        -static-libgcc
        -static-libstdc++
    )
endif()

# Keep toolchain defaults for MSVC and instrumented builds. In particular,
# vs2026-asan still uses its existing dynamically loaded ASan runtime; this
# policy does not change CMAKE_MSVC_RUNTIME_LIBRARY or introduce /MT.
