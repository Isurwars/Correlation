# Vendored PDFGen static library (Unlicense / Public Domain)

add_library(correlation_pdfgen STATIC
    src/pdfgen.c
)

set_target_properties(correlation_pdfgen PROPERTIES
    C_STANDARD 11
    POSITION_INDEPENDENT_CODE ON
)

target_include_directories(correlation_pdfgen
    SYSTEM PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

if(MSVC)
    target_compile_options(correlation_pdfgen PRIVATE /W0)
    set_target_properties(correlation_pdfgen PROPERTIES MSVC_DEBUG_INFORMATION_FORMAT Embedded)
else()
    target_compile_options(correlation_pdfgen PRIVATE -w)
endif()
