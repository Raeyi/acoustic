function(gds2geo_set_project_warnings target_name)
    if(MSVC)
        target_compile_options(${target_name} PRIVATE /W4 /permissive-)
    else()
        # Reject newer-language extensions even when the compiler accepts them
        # as an extension in C++17 mode (for example, designated initializers).
        target_compile_options(${target_name} PRIVATE -Wall -Wextra -Wpedantic -pedantic-errors)
    endif()
endfunction()
