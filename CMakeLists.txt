cmake_minimum_required(VERSION 3.25 FATAL_ERROR)

# Make sure CMake can see our helper modules early
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")

# Auto-detect GCC/GFortran BEFORE project() if user didn’t set compilers
include(AutoDetectGCC)

# ------------------------------------------------------------------------------
# Project
# ------------------------------------------------------------------------------
project(SIMPLE
    VERSION 4.0.0
    DESCRIPTION "SIMPLE cryo-EM image processing"
    HOMEPAGE_URL "https://github.com/hael/SIMPLE"
    LANGUAGES Fortran C CXX)

# Export compile_commands.json for tooling
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ------------------------------------------------------------------------------
# Build options
# ------------------------------------------------------------------------------
# OpenMP is effectively required (always ON by default)
option(USE_OPENMP "Use OpenMP for parallelization" ON)

# Future / optional parallel models
option(USE_COARRAYS "Use Fortran coarrays for parallelization (experimental)" OFF)
option(USE_MPI      "Use MPI for parallelization" OFF)
option(USE_ARCHOPT  "Use architecture optimization" ON)
option(BUILD_TESTS  "Build test executables" ON)
option(NICE         "Install NICE" OFF)
# OFF builds SIMPLE without GTK 3 (HPC hosts): no simple_viewer, no pkg-config, GTK 3 or gtk-fortran needed
option(USE_GTK      "Build the GTK 3 viewer simple_viewer (needs GTK 3 and pkg-config; builds the pinned gtk-fortran)" ON)
option(FORTLS       "Install the fortls Fortran language server and its Claude Code plugin in the build tree" ON)
# The interpreter of the build's scripts and of the fast gate (scripts/run_fast_gate.sh reads
# SIMPLE_PYTHON3), not the python3 on PATH; the floor is the newest Python those scripts need.
find_package(Python3 3.7 REQUIRED COMPONENTS Interpreter)
set(SIMPLE_PYTHON3 "${Python3_EXECUTABLE}" CACHE INTERNAL "Python of the build scripts and the fast gate")
# mlx-fortran (MLX on the GPU), fetched and built with SIMPLE as OpenBLAS is (cmake/MLXF.cmake): ON by default
# where MLX has a GPU to run on, which is Apple silicon (Homebrew's MLX and mlx-c) and Linux with NVIDIA's
# driver as the loader finds it (a CUDA MLX, mlx-fortran's own test of the host); OFF by default elsewhere
set(_simple_use_mlx_default OFF)
if(APPLE AND CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64")
    set(_simple_use_mlx_default ON)
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    execute_process(COMMAND "${Python3_EXECUTABLE}" -I -c "import ctypes; ctypes.CDLL('libcuda.so.1')"
        RESULT_VARIABLE _simple_nvidia_driver_status OUTPUT_QUIET ERROR_QUIET)
    if(_simple_nvidia_driver_status EQUAL 0)
        set(_simple_use_mlx_default ON)
    endif()
endif()
option(USE_MLX      "Build with mlx-fortran (MLX on the GPU); ON by default on Apple silicon and with NVIDIA's driver" ${_simple_use_mlx_default})

# Always build static library (faster compilation while developing)
set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build as shared or static" FORCE)

# ------------------------------------------------------------------------------
# Install layout & default build type
# ------------------------------------------------------------------------------
include(GNUInstallDirs)
if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    # Local install by default (easy testing / packaging)
    set(CMAKE_INSTALL_PREFIX
        "${CMAKE_BINARY_DIR}"
        CACHE PATH "Installation prefix" FORCE)
endif()
# Reasonable default build type
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
endif()

# ------------------------------------------------------------------------------
# Fortran modules & generated headers
# ------------------------------------------------------------------------------
set(CMAKE_Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/modules")
file(MAKE_DIRECTORY "${CMAKE_Fortran_MODULE_DIRECTORY}")
# Where various generated files go
set(SIMPLE_BINARY_LIB_DIR "${CMAKE_BINARY_DIR}/lib/simple")
file(MAKE_DIRECTORY "${SIMPLE_BINARY_LIB_DIR}")
include_directories("${SIMPLE_BINARY_LIB_DIR}")
# Git version information (best-effort)
set(SIMPLE_GIT_VERSION "not known")
if(EXISTS "${CMAKE_SOURCE_DIR}/.git")
    find_package(Git QUIET)
    if(Git_FOUND)
        execute_process(
            COMMAND "${GIT_EXECUTABLE}" describe --abbrev=8 --always
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            OUTPUT_VARIABLE SIMPLE_GIT_VERSION
            ERROR_QUIET
            OUTPUT_STRIP_TRAILING_WHITESPACE
        )
        set(SIMPLE_GIT_VERSION "git${SIMPLE_GIT_VERSION}")
    else()
        set(SIMPLE_GIT_VERSION "-${PROJECT_VERSION}")
    endif()
else()
    set(SIMPLE_GIT_VERSION "-${PROJECT_VERSION}")
endif()
message(STATUS "Git version: ${SIMPLE_GIT_VERSION}")
# Generate SimpleGitVersion.h
configure_file(
    "${CMAKE_SOURCE_DIR}/cmake/GitVersion.h.in"
    "${SIMPLE_BINARY_LIB_DIR}/SimpleGitVersion.h"
    @ONLY
)

# ------------------------------------------------------------------------------
# Compiler configuration (GCC/GFortran 14+, flags, RPATH, etc.)
# ------------------------------------------------------------------------------
include(CompilerConfig)

# ------------------------------------------------------------------------------
# Dependencies (OpenMP, FFTW, TIFF, MPI, etc.)
#   -> populates SIMPLE_LIBRARIES
# ------------------------------------------------------------------------------
include(Dependencies)
# # Library target name used in subdirs
set(SIMPLELIB "SIMPLE${PROJECT_VERSION}")
set(SIMPLE_COARRAYLIB "${SIMPLELIB}_coarray")
set(SIMPLE_COARRAY_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/modules_coarray")

# ------------------------------------------------------------------------------
# Subdirectories
# ------------------------------------------------------------------------------
add_subdirectory(src)         # builds shared library ${SIMPLELIB}
add_subdirectory(production)  # executables + tests
add_subdirectory(scripts)
if(EXISTS "${CMAKE_SOURCE_DIR}/nice" AND NICE)
    add_subdirectory(nice)
endif()

# ------------------------------------------------------------------------------
# Testing
# ------------------------------------------------------------------------------
include(CTest)
if(BUILD_TESTS)
    enable_testing()
    # `make check` is the fast gate by hand: the same thing every compile_*.sh
    # runs between build and install unless given --exclude-tests
    # (scripts/run_fast_gate.sh).
    add_custom_target(check
        COMMAND "${CMAKE_SOURCE_DIR}/scripts/run_fast_gate.sh" "${CMAKE_BINARY_DIR}"
        USES_TERMINAL
    )
endif()

# ------------------------------------------------------------------------------
# Environment setup scripts
# ------------------------------------------------------------------------------
configure_file(
    "${CMAKE_SOURCE_DIR}/scripts/add2.bashrc.template"
    "${CMAKE_BINARY_DIR}/add2.bashrc"
    @ONLY
)
configure_file(
    "${CMAKE_SOURCE_DIR}/scripts/add2.tcshrc.template"
    "${CMAKE_BINARY_DIR}/add2.tcshrc"
    @ONLY
)
install(FILES
    "${CMAKE_BINARY_DIR}/add2.bashrc"
    "${CMAKE_BINARY_DIR}/add2.tcshrc"
    DESTINATION "${CMAKE_INSTALL_PREFIX}"
)

# ------------------------------------------------------------------------------
# Summary
# ------------------------------------------------------------------------------
message(STATUS "========================================")
message(STATUS "SIMPLE Configuration Summary")
message(STATUS "========================================")
message(STATUS "Version:              ${PROJECT_VERSION}")
message(STATUS "Git version:          ${SIMPLE_GIT_VERSION}")
message(STATUS "Build type:           ${CMAKE_BUILD_TYPE}")
message(STATUS "Install prefix:       ${CMAKE_INSTALL_PREFIX}")
message(STATUS "Fortran compiler:     ${CMAKE_Fortran_COMPILER} (${CMAKE_Fortran_COMPILER_ID} ${CMAKE_Fortran_COMPILER_VERSION})")
message(STATUS "C compiler:           ${CMAKE_C_COMPILER} (${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION})")
message(STATUS "C++ compiler:         ${CMAKE_CXX_COMPILER} (${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION})")
message(STATUS "----------------------------------------")
message(STATUS "OpenMP:               ${USE_OPENMP}")
message(STATUS "NICE:                 ${NICE}")
message(STATUS "GTK (simple_viewer):  ${USE_GTK}")
message(STATUS "MLX (mlx-fortran):    ${USE_MLX}")
message(STATUS "Coarrays:             ${USE_COARRAYS}")
message(STATUS "MPI:                  ${USE_MPI}")
message(STATUS "ARCHOPT:              ${USE_ARCHOPT}")
message(STATUS "Build tests:          ${BUILD_TESTS}")
message(STATUS "========================================")

# Add message at end of installation
add_subdirectory(${CMAKE_SOURCE_DIR}/cmake/PostInstall)
