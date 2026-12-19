# src/CMakeLists.txt
#
# Builds the SIMPLE shared library (${SIMPLELIB})

# ------------------------------------------------------------------------------
# Generated sources (simple_args + varlist)
# ------------------------------------------------------------------------------
set(SIMPLE_GEN_DIR "${SIMPLE_BINARY_LIB_DIR}")  # from root

add_custom_command(
    OUTPUT
        "${SIMPLE_GEN_DIR}/simple_args.f90"
        "${SIMPLE_GEN_DIR}/simple_varlist.txt"
    # the generator writes into the directory given as its argument, exactly
    # the OUTPUT above; left to itself it would pick build/lib64 once an
    # install has created it, and the build would compile a stale copy
    COMMAND SIMPLE_PATH=${CMAKE_BINARY_DIR}
            "${CMAKE_SOURCE_DIR}/scripts/simple_args_generator.pl" "${SIMPLE_GEN_DIR}"
    DEPENDS
        "${CMAKE_SOURCE_DIR}/scripts/simple_args_generator.pl"
        "${CMAKE_CURRENT_SOURCE_DIR}/main/params/simple_parameters.f90"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/main/params"
    COMMENT "Generating simple_args.f90 and simple_varlist.txt"
    VERBATIM
)

add_custom_target(simple_args
    DEPENDS
        "${SIMPLE_GEN_DIR}/simple_args.f90"
        "${SIMPLE_GEN_DIR}/simple_varlist.txt"
)

# Generated UI display-default lookup.  The generator reads the parameter and
# commander sources but emits a Fortran module consumed only by the UI layer;
# it never changes command execution.
set(SIMPLE_UI_DEFAULTS_FILE "${SIMPLE_GEN_DIR}/simple_ui_default_values.f90")
file(GLOB_RECURSE SIMPLE_UI_DEFAULTS_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_SOURCE_DIR}/production/simple_exec.f90"
    "${CMAKE_SOURCE_DIR}/production/single_exec.f90"
    "${CMAKE_SOURCE_DIR}/production/simple_stream.f90"
    "${CMAKE_SOURCE_DIR}/production/simple_viewer.f90"
    "${CMAKE_CURRENT_SOURCE_DIR}/defs/*.f90"
    "${CMAKE_CURRENT_SOURCE_DIR}/main/params/*.f90"
    "${CMAKE_CURRENT_SOURCE_DIR}/main/exec/*.f90"
    "${CMAKE_CURRENT_SOURCE_DIR}/main/commanders/*.f90"
    "${CMAKE_CURRENT_SOURCE_DIR}/main/stream/*.f90")
add_custom_command(
    OUTPUT "${SIMPLE_UI_DEFAULTS_FILE}"
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/scripts/default_audit.py"
            --source-root "${CMAKE_SOURCE_DIR}"
            --output-fortran "${SIMPLE_UI_DEFAULTS_FILE}"
    DEPENDS
        "${CMAKE_SOURCE_DIR}/scripts/default_audit.py"
        "${CMAKE_SOURCE_DIR}/scripts/house/fsrc.py"
        ${SIMPLE_UI_DEFAULTS_SOURCES}
    COMMENT "Generating UI display-default lookup"
    VERBATIM
)
add_custom_target(simple_ui_defaults DEPENDS "${SIMPLE_UI_DEFAULTS_FILE}")

# Git commit hash insertion (side-effect script)
add_custom_target(simple_git
    COMMAND SIMPLE_PATH=${CMAKE_BINARY_DIR}
            "${CMAKE_SOURCE_DIR}/scripts/insert_git_commit_hash.pl"
    DEPENDS "${CMAKE_SOURCE_DIR}/scripts/insert_git_commit_hash.pl"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/main"
    COMMENT "Inserting git commit hash"
    VERBATIM
)

# ------------------------------------------------------------------------------
# Sources
# ------------------------------------------------------------------------------
file(GLOB DEFS_src               "defs/*.[Ff][90][08]")
file(GLOB GNUFOR_src             "extlibs/gnufor/*.[Ff][90][08]")
file(GLOB JSON_src               "extlibs/json/*.[Ff][90][08]")
file(GLOB NETLIB_src             "extlibs/netlib/*.[Ff][90][08]")
file(GLOB STARFILE_src           "extlibs/starfile/*.cpp")
file(GLOB UNIX_src               "extlibs/unix/src/*.[Ff][90][08]")
# the library's non-variadic C wrappers (c_fcntl, ...) are POSIX; Windows gets c_fcntl from
# fileio/posix_stubs_win32.c instead
if(NOT WIN32)
    list(APPEND UNIX_src "extlibs/unix/src/unix_macro.c")
endif()
file(GLOB CURL_src               "extlibs/curl/src/*.[Ff][90][08]" "extlibs/curl/src/*.c")
file(GLOB CPLOT2D_src            "extlibs/CPlot2D/*.cpp" "extlibs/CPlot2D/*.[Ff][90][08]")
file(GLOB_RECURSE UTILS_src      "utils/*.[Ff][90][08]")
file(GLOB FILEIO_src             "fileio/*.[Ff][90][08]")
file(GLOB_RECURSE SIMPLE_src     "main/*.[Ff][90][08]")

# JPG sources including C
file(GLOB JPG_src "extlibs/jpg/*.[Ff][90][08]")
list(APPEND JPG_src "extlibs/jpg/stb_image_write.c")
list(APPEND JPG_src "extlibs/tiff/libtiff_funs.c")

# FILEIO C/C++ sources


list(APPEND FILEIO_src
    "fileio/simple_float16.cpp"
    "fileio/simple_posix.c")

# Bundled third-party sources compile with warnings off: the one source-property
# declaration in the build. Every SIMPLE-owned source, including the two SIMPLE
# wrappers kept under extlibs, builds under the project warning policy. The vendored
# sources stay in the library target, so they compile alongside SIMPLE's own (a
# separate vendor target made all of SIMPLE wait for all vendored code).
set(SIMPLE_VENDOR_SOURCES
    ${GNUFOR_src}
    ${JSON_src}
    ${NETLIB_src}
    ${STARFILE_src}
    ${UNIX_src}
    ${CURL_src}
    ${CPLOT2D_src}
    ${JPG_src}
)
list(FILTER SIMPLE_VENDOR_SOURCES EXCLUDE REGEX "/extlibs/.*/simple_[^/]*\\.[Ff]90$")
set(SIMPLE_EXTLIB_WRAPPER_SOURCES
    "${CMAKE_CURRENT_SOURCE_DIR}/extlibs/CPlot2D/simple_CPlot2D_wrapper.f90"
    "${CMAKE_CURRENT_SOURCE_DIR}/extlibs/jpg/simple_jpg.f90"
)

set_source_files_properties(${SIMPLE_VENDOR_SOURCES} PROPERTIES COMPILE_OPTIONS "-w")

# Only GNU libgomp needs the loop-start lock on Apple silicon. Pixi's
# libgomp.dylib points to LLVM libomp, which can wait for the team inside
# loop start and deadlock if the other threads are waiting for the lock.
if(APPLE AND USE_OPENMP AND CMAKE_SYSTEM_PROCESSOR STREQUAL "arm64")
    set(_simple_gomp "${OpenMP_gomp_LIBRARY}")
    if(NOT _simple_gomp)
        execute_process(COMMAND "${CMAKE_Fortran_COMPILER}" -print-file-name=libgomp.dylib
            OUTPUT_VARIABLE _simple_gomp OUTPUT_STRIP_TRAILING_WHITESPACE)
    endif()
    file(REAL_PATH "${_simple_gomp}" _simple_gomp)
    if(_simple_gomp MATCHES "/libgomp([.][0-9]+)*[.]dylib$")
        list(APPEND UTILS_src "utils/parallel/simple_omp_loop_start.c")
    endif()
endif()

# Add Windows-only stubs
if(WIN32)
    list(APPEND FILEIO_src "fileio/symlink_stub.c")
    list(APPEND FILEIO_src "fileio/posix_stubs_win32.c")
endif()

# Generated simple_args.f90
list(APPEND SIMPLE_src "${SIMPLE_GEN_DIR}/simple_args.f90")
list(APPEND SIMPLE_src "${SIMPLE_UI_DEFAULTS_FILE}")

set(SIMPLE_ALL_SOURCES
    ${DEFS_src}
    ${UTILS_src}
    ${FILEIO_src}
    ${SIMPLE_VENDOR_SOURCES}
    ${SIMPLE_EXTLIB_WRAPPER_SOURCES}
    ${SIMPLE_src}
)

# Test-only code: the simple_test_exec front end (its commanders, exec routers
# and API module) and the *_tester modules. No production executable uses any
# of it, so it is compiled only with BUILD_TESTS=ON.
if(NOT BUILD_TESTS)
    list(FILTER SIMPLE_ALL_SOURCES EXCLUDE REGEX "/main/commanders/test/")
    list(FILTER SIMPLE_ALL_SOURCES EXCLUDE REGEX "/main/exec/simple_test_exec[^/]*\\.[Ff]90$")
    list(FILTER SIMPLE_ALL_SOURCES EXCLUDE REGEX "/main/apis/simple_test_exec_api\\.[Ff]90$")
    list(FILTER SIMPLE_ALL_SOURCES EXCLUDE REGEX "_tester\\.[Ff]90$")
endif()

# GTK code (USE_GTK=OFF, cmake/Dependencies.cmake): src/main/gtk, the commanders of simple_viewer
# (main/commanders/viewer) and its router (main/exec/simple_viewer_*) are left out, and
# production/CMakeLists.txt builds no simple_viewer. The GTK tester stays: without USE_GTK it reports
# that it was skipped (simple_gtk_tester.f90). Every other source is GTK-free and built either way.
if(NOT USE_GTK)
    set(SIMPLE_GTK_SOURCES ${SIMPLE_ALL_SOURCES})
    list(FILTER SIMPLE_GTK_SOURCES INCLUDE REGEX "/main/(gtk|commanders/viewer)/|/main/exec/simple_viewer_[^/]*\\.[Ff]90$")
    list(FILTER SIMPLE_GTK_SOURCES EXCLUDE REGEX "_tester\\.[Ff]90$")
    if(SIMPLE_GTK_SOURCES)
        list(REMOVE_ITEM SIMPLE_ALL_SOURCES ${SIMPLE_GTK_SOURCES})
    endif()
endif()

# MLX device code (USE_MLX=OFF, cmake/MLXF.cmake): a class's device folder src/main/<class>/mlx/ is left out;
# its factory compiles to the branch without a device. The general GPU classes in src/main/mlx/ are built
# either way; the look at the node (simple_gpu_device.f90) compiles to its branch without the library.
# scripts/checks/mlx_seam.py holds what may import what.
if(NOT USE_MLX)
    list(FILTER SIMPLE_ALL_SOURCES EXCLUDE REGEX "/src/main/[^/]+/mlx/[^/]+$")
endif()

# ------------------------------------------------------------------------------
# Library target
# ------------------------------------------------------------------------------

add_library(${SIMPLELIB} STATIC ${SIMPLE_ALL_SOURCES})

add_dependencies(${SIMPLELIB} simple_args simple_ui_defaults simple_git)
if(SIMPLE_DEPENDENCY_TARGETS)
    add_dependencies(${SIMPLELIB} ${SIMPLE_DEPENDENCY_TARGETS})
endif()

set_target_properties(${SIMPLELIB} PROPERTIES
    VERSION                 ${PROJECT_VERSION}
    SOVERSION               ${PROJECT_VERSION_MAJOR}
    Fortran_MODULE_DIRECTORY "${CMAKE_Fortran_MODULE_DIRECTORY}"
    POSITION_INDEPENDENT_CODE ON
)

target_link_libraries(${SIMPLELIB}
    PUBLIC
        ${SIMPLE_LIBRARIES}
        $<$<PLATFORM_ID:Windows>:ws2_32>
)
# Attach mlx-fortran to each SIMPLE library so its consumers inherit matching Fortran modules.
if(USE_MLX)
    target_link_libraries(${SIMPLELIB} PUBLIC mlxf::mlxf)
endif()

# GNU Fortran module files and derived-type initialization metadata are not safe
# to mix between normal and -fcoarray=lib compilation modes. Keep the primary
# library in normal mode for controllers and unit tests, and build a separate
# consistently coarray-enabled copy only for coarray image executables.
if(USE_COARRAYS)
    file(MAKE_DIRECTORY "${SIMPLE_COARRAY_MODULE_DIRECTORY}")

    add_library(${SIMPLE_COARRAYLIB} STATIC ${SIMPLE_ALL_SOURCES})

    add_dependencies(${SIMPLE_COARRAYLIB} simple_args simple_ui_defaults simple_git)
    if(SIMPLE_DEPENDENCY_TARGETS)
        add_dependencies(${SIMPLE_COARRAYLIB} ${SIMPLE_DEPENDENCY_TARGETS})
    endif()

    set_target_properties(${SIMPLE_COARRAYLIB} PROPERTIES
        VERSION                  ${PROJECT_VERSION}
        SOVERSION                ${PROJECT_VERSION_MAJOR}
        Fortran_MODULE_DIRECTORY "${SIMPLE_COARRAY_MODULE_DIRECTORY}"
        POSITION_INDEPENDENT_CODE ON
    )

    target_link_libraries(${SIMPLE_COARRAYLIB}
        PUBLIC
            ${SIMPLE_LIBRARIES}
            Coarray::Coarray
            $<$<PLATFORM_ID:Windows>:ws2_32>
    )
    if(USE_MLX)
        target_link_libraries(${SIMPLE_COARRAYLIB} PUBLIC simple_mlxf_coarray)
    endif()

    target_include_directories(${SIMPLE_COARRAYLIB}
        PUBLIC
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/inc>
            $<BUILD_INTERFACE:${SIMPLE_COARRAY_MODULE_DIRECTORY}>
            $<INSTALL_INTERFACE:include>
            $<BUILD_INTERFACE:${SIMPLE_GEN_DIR}>
    )
    if(USE_GTK)
        target_include_directories(${SIMPLE_COARRAYLIB} PRIVATE "${SIMPLE_GTK_FORTRAN_MODULE_DIR}")
    endif()
endif()

target_include_directories(${SIMPLELIB}
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/inc>
        $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
        $<INSTALL_INTERFACE:include>
        $<BUILD_INTERFACE:${SIMPLE_GEN_DIR}>
)
# the module files of the pinned gtk-fortran build (cmake/Dependencies.cmake), for src/main/gtk
if(USE_GTK)
    target_include_directories(${SIMPLELIB} PRIVATE "${SIMPLE_GTK_FORTRAN_MODULE_DIR}")
endif()

# ------------------------------------------------------------------------------
# Installation
# ------------------------------------------------------------------------------
install(TARGETS ${SIMPLELIB}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
# Install Fortran modules
install(DIRECTORY "${CMAKE_Fortran_MODULE_DIRECTORY}/"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/simple"
    FILES_MATCHING PATTERN "*.mod"
)
# Install varlist for command line argument error checking
# simple_varlist.txt is written together with simple_args.f90 by one custom
# command, so it is not the unique output of a build target and CMake >= 4.5
# cannot infer which target builds it for the "install_prep/" targets (it warns
# otherwise). Name the producing target explicitly; BUILD_DEPENDS is only known
# to install(FILES) from CMake 4.5 on.
set(SIMPLE_VARLIST_BUILD_DEPENDS "")
if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.5)
    set(SIMPLE_VARLIST_BUILD_DEPENDS BUILD_DEPENDS simple_args)
endif()
install(FILES "${SIMPLE_GEN_DIR}/simple_varlist.txt"
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/simple"
    ${SIMPLE_VARLIST_BUILD_DEPENDS}
)
