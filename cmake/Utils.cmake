# -----------------------------------------------------------
# Helper Function for Bundling DLLs on Windows
# -----------------------------------------------------------
function(bundle_windows_dlls target_name)
    if(WIN32)
        add_custom_command(
            TARGET ${target_name} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E $<IF:$<BOOL:$<TARGET_RUNTIME_DLLS:${target_name}>>,copy_if_different,echo>
                $<TARGET_RUNTIME_DLLS:${target_name}>
                $<TARGET_FILE_DIR:${target_name}>
            COMMAND_EXPAND_LISTS
            COMMENT "Copying runtime DLLs for ${target_name}"
        )
    endif()
endfunction()

# -----------------------------------------------------------
# Helper: Link platform-specific dependencies for static Slint
# -----------------------------------------------------------
# When Slint is built from source as a static library, its Rust
# internals depend on system frameworks/libraries that are NOT
# propagated transitively through CMake.  Call this function on
# every target that links Slint::Slint.
function(link_slint_platform_deps target_name)
    if (APPLE)
        get_target_property(_target_link_dirs ${target_name} LINK_DIRECTORIES)
        if(_target_link_dirs)
            list(FILTER _target_link_dirs EXCLUDE REGEX "CommandLineTools")
            set_target_properties(${target_name} PROPERTIES LINK_DIRECTORIES "${_target_link_dirs}")
        endif()
        foreach(_fw IN ITEMS
            OpenGL CoreVideo Cocoa Carbon IOKit QuartzCore
            AppKit CoreGraphics Metal CoreFoundation Foundation Security)
            find_library(_${_fw}_FW ${_fw} REQUIRED)
            target_link_libraries(${target_name} PRIVATE ${_${_fw}_FW})
            unset(_${_fw}_FW CACHE)          # don't pollute the cache
        endforeach()
    elseif (NOT WIN32)
        find_package(Fontconfig REQUIRED)
        target_link_libraries(${target_name} PRIVATE ${Fontconfig_LIBRARIES})
    endif()
endfunction()

# Ensure that runtime DLLs (including transitive DLLs of prebuilt packages like Arrow/Parquet)
# are correctly included in the CPack installation.
function(install_windows_dlls target_name dest_dir)
    if(WIN32)
        # Direct CMake target runtime DLLs (built or imported targets)
        install(FILES $<TARGET_RUNTIME_DLLS:${target_name}>
                DESTINATION ${dest_dir}
                COMPONENT correlation
                OPTIONAL)

        # Transitive runtime DLLs (e.g., thrift/zstd/snappy/lz4 required by prebuilt Arrow/Parquet)
        install(CODE "
            file(GET_RUNTIME_DEPENDENCIES
                EXECUTABLES \"$<TARGET_FILE:${target_name}>\"
                RESOLVED_DEPENDENCIES_VAR _resolved_deps
                UNRESOLVED_DEPENDENCIES_VAR _unresolved_deps
                DIRECTORIES \"$<TARGET_FILE_DIR:${target_name}>\"
                PRE_EXCLUDE_REGEXES
                    \"^api-ms-.*\"
                    \"^ext-ms-.*\"
                    \"^hvsifiletrust\\\\.dll$\"
                    \"^pdmutilities\\\\.dll$\"
                POST_EXCLUDE_REGEXES
                    \".*[Ss][Yy][Ss][Tt][Ee][Mm]32/.*\"
                    \".*[Ss][Yy][Ss][Ww][Oo][Ww]64/.*\"
                    \".*[Ww][Ii][Nn][Ss][Xx][Ss]/.*\"
            )
            foreach(_dep IN LISTS _resolved_deps)
                file(INSTALL
                    DESTINATION \"\${CMAKE_INSTALL_PREFIX}/${dest_dir}\"
                    TYPE SHARED_LIBRARY
                    FOLLOW_SYMLINK_CHAIN
                    FILES \"\${_dep}\"
                )
            endforeach()
        " COMPONENT correlation)
    endif()
endfunction()
