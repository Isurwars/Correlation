# Vendored Spglib v2.8.0 static library (BSD-3-Clause)

add_library(correlation_spglib STATIC
    src/arithmetic.c
    src/cell.c
    src/debug.c
    src/delaunay.c
    src/determination.c
    src/hall_symbol.c
    src/kgrid.c
    src/kpoint.c
    src/magnetic_spacegroup.c
    src/mathfunc.c
    src/msg_database.c
    src/niggli.c
    src/overlap.c
    src/pointgroup.c
    src/primitive.c
    src/refinement.c
    src/site_symmetry.c
    src/sitesym_database.c
    src/spacegroup.c
    src/spg_database.c
    src/spglib.c
    src/spin.c
    src/symmetry.c
)

set_target_properties(correlation_spglib PROPERTIES
    C_STANDARD 11
    POSITION_INDEPENDENT_CODE ON
)

target_compile_definitions(correlation_spglib PRIVATE SPG_BUILD)
if(WIN32)
    target_compile_definitions(correlation_spglib PUBLIC SPG_STATIC_LIBRARY)
endif()

target_include_directories(correlation_spglib
    SYSTEM PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
)

if(MSVC)
    target_compile_options(correlation_spglib PRIVATE /W0)
    set_target_properties(correlation_spglib PROPERTIES MSVC_DEBUG_INFORMATION_FORMAT Embedded)
else()
    target_compile_options(correlation_spglib PRIVATE -w)
    target_link_libraries(correlation_spglib PUBLIC m)
endif()
