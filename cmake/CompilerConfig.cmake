# cmake/CompilerConfig.cmake
#
# Compiler and platform configuration for SIMPLE.
# Requires: CMake >= 3.25, GCC/GFortran >= 14 (Linux), GFortran + AppleClang (macOS).
# ------------------------------------------------------------------------------
# Basic compiler sanity checks
# ------------------------------------------------------------------------------
if(NOT CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    message(FATAL_ERROR "Only GFortran is supported for Fortran. Found: ${CMAKE_Fortran_COMPILER_ID}")
endif()
if(APPLE)
    # On macOS, allow AppleClang for C/C++ if GFortran is used
    if(NOT (CMAKE_C_COMPILER_ID MATCHES "Clang|AppleClang" OR CMAKE_C_COMPILER_ID STREQUAL "GNU"))
        message(FATAL_ERROR "C compiler must be GCC or AppleClang on macOS. Found: ${CMAKE_C_COMPILER_ID}")
    endif()
    if(NOT (CMAKE_CXX_COMPILER_ID MATCHES "Clang|AppleClang" OR CMAKE_CXX_COMPILER_ID STREQUAL "GNU"))
        message(FATAL_ERROR "C++ compiler must be G++ or AppleClang on macOS. Found: ${CMAKE_CXX_COMPILER_ID}")
    endif()
else()
    # On Linux, enforce GCC/G++
    if(NOT CMAKE_C_COMPILER_ID STREQUAL "GNU")
        message(FATAL_ERROR "Only GCC is supported for C on Linux. Found: ${CMAKE_C_COMPILER_ID}")
    endif()

    if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        message(FATAL_ERROR "Only G++ is supported for C++ on Linux. Found: ${CMAKE_CXX_COMPILER_ID}")
    endif()
endif()

# Require modern GFortran
if(CMAKE_Fortran_COMPILER_VERSION VERSION_LESS "14.0")
    message(FATAL_ERROR "GFortran 14.0 or higher required. Found: ${CMAKE_Fortran_COMPILER_VERSION}")
endif()

# ------------------------------------------------------------------------------
# Language standards
# ------------------------------------------------------------------------------
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ------------------------------------------------------------------------------
# Platform-specific tuning
# ------------------------------------------------------------------------------
if( USE_ARCHOPT )
    if(APPLE)
        execute_process(
            COMMAND sysctl -n machdep.cpu.brand_string
            OUTPUT_VARIABLE APPLE_CPU
            OUTPUT_STRIP_TRAILING_WHITESPACE
        )
        if(APPLE_CPU MATCHES "Apple M")
            set(ARCH_FLAG "-mtune=generic")
        else()
            set(ARCH_FLAG "-mtune=native")
        endif()
    else()
        set(ARCH_FLAG "-march=native")
    endif()
else()
    set(ARCH_FLAG "")
endif()

# ------------------------------------------------------------------------------
# Global preprocessor definitions
# ------------------------------------------------------------------------------
if(APPLE)
    add_compile_definitions(__FreeBSD__ MACOSX)
elseif(WIN32)
    add_compile_definitions(_WIN32 WINDOWS)
else()
    add_compile_definitions(__linux__ LINUX)
endif()
add_compile_definitions(
    GNU       # your historic define
    USE_F08=1 # Fortran 2008 support
    $<$<CONFIG:Debug>:_DEBUG>
)

# ------------------------------------------------------------------------------
# Fortran compile flags
#   Use target_compile_options where possible, but keep defaults for all targets.
# ------------------------------------------------------------------------------
# Common Fortran flags (apply to all configurations)
string(APPEND CMAKE_Fortran_FLAGS
       " -cpp -ffree-form -fimplicit-none -ffree-line-length-none"
       " -fno-second-underscore -Wall -Waliasing -Wampersand"
       " -Wsurprising -Wline-truncation"
       # GCC's maybe-uninitialized analysis is too speculative for SIMPLE's allocatable and
       # derived-type code (false positives on hidden descriptor fields); off in every build type.
       " -Wno-maybe-uninitialized"
       # Passed-object and other interface dummies are intentionally retained
       # across SIMPLE's commander/strategy hierarchy.
       " -Wno-unused-dummy-argument"
       # SIMPLE consistently uses kill for lifecycle methods; the GNU signal
       # intrinsic is not intended at those declaration sites.
       " -Wno-intrinsic-shadow"
       " -D__FILENAME__='\"\\$(notdir \\$<)\"'")

# Release flags for Fortran
# for checking vectorization:
#-O3 -march=native -fopenmp -fopt-info-vec-optimized -fopt-info-vec-missed
# inspect vectorization reports: -qopt-report, -fopt-info-vec
# -ffast-math is unsafe, causes bugs
# Release shows the same warnings as Debug; vendored sources keep their own -w.
set(CMAKE_Fortran_FLAGS_RELEASE "-O3 ${ARCH_FLAG} -fPIC"
    CACHE STRING "Release flags for Fortran" FORCE)

# Debug flags for Fortran
if(APPLE)
    # GNU Fortran 16 on macOS can segfault in the debug runtime when runtime descriptor checks
    # instrument C-interoperable FFTW-backed pointers (08aa2d5de dropped every check but do,mem).
    # Bounds checking is back (2026-09-25): without it a non-conforming array expression in a
    # tester passed on macOS and failed on Linux. Pointer, recursion and array-temps checks stay
    # off here; if the macOS debug runtime crashes again, fix the FFTW-pointer sources rather than
    # reducing the checks (SIMPLE-owned sources take no per-file compile options).
    set(CMAKE_Fortran_FLAGS_DEBUG "-O0 -g -fbacktrace -fcheck=bounds,do,mem -Wuninitialized -Wunused -fPIC"
        CACHE STRING "Debug flags for Fortran" FORCE)
else()
    set(CMAKE_Fortran_FLAGS_DEBUG "-O0 -g -fbacktrace -fbounds-check -fcheck=all -Wuninitialized -Wunused -fPIC"
        CACHE STRING "Debug flags for Fortran" FORCE)
endif()

# Opt-in floating-point diagnostics for a Debug build (./compile_debug.sh --traps): stop on an
# invalid operation, a division by zero or an overflow, and start every real as a signalling NaN,
# so that a real used before it is set stops at its first use
option(SIMPLE_DEBUG_TRAPS "Debug build: trap invalid, zero and overflow; initialise reals to signalling NaN" OFF)
if(SIMPLE_DEBUG_TRAPS)
    string(APPEND CMAKE_Fortran_FLAGS_DEBUG " -ffpe-trap=invalid,zero,overflow -finit-real=snan")
endif()

# ------------------------------------------------------------------------------
# C / C++ compile flags
# ------------------------------------------------------------------------------
set(CMAKE_C_FLAGS_RELEASE "-O3 ${ARCH_FLAG} -fPIC"
    CACHE STRING "Release flags for C" FORCE)
set(CMAKE_C_FLAGS_DEBUG "-O0 -g -fPIC"
    CACHE STRING "Debug flags for C" FORCE)

set(CMAKE_CXX_FLAGS_RELEASE "-O3 ${ARCH_FLAG} -fPIC"
    CACHE STRING "Release flags for C++" FORCE)
set(CMAKE_CXX_FLAGS_DEBUG "-O0 -g -fPIC"
    CACHE STRING "Debug flags for C++" FORCE)
# Pixi's macOS G++ uses libc++. Its headers select the Apple silicon std::string
# layout only under Clang. A different layout from the dylib corrupts STAR labels
# before main. Homebrew G++ uses libstdc++ and needs no override.
if(APPLE AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(arm64|aarch64)$"
        AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND "c++" IN_LIST CMAKE_CXX_IMPLICIT_LINK_LIBRARIES)
    add_compile_definitions($<$<COMPILE_LANGUAGE:CXX>:_LIBCPP_ABI_ALTERNATE_STRING_LAYOUT>)
endif()

# Suppress Clang deployment version warning on macOS
if(APPLE AND CMAKE_C_COMPILER_ID MATCHES "Clang|AppleClang")
    string(APPEND CMAKE_C_FLAGS " -Wno-overriding-deployment-version")
    string(APPEND CMAKE_CXX_FLAGS " -Wno-overriding-deployment-version")
endif()

# Installation rewrites executable RPATHs with install_name_tool. Reserve
# enough Mach-O load-command space so that longer installed paths fit.
if(APPLE)
    string(APPEND CMAKE_EXE_LINKER_FLAGS " -Wl,-headerpad_max_install_names")
    if(DEFINED ENV{PIXI_PROJECT_ROOT} AND CMAKE_Fortran_COMPILER STREQUAL "$ENV{CONDA_PREFIX}/bin/gfortran")
        # Pixi's compiler already adds the environment's lib directory. The
        # driver's default paths add it twice more. Link with the final paths
        # so install_name_tool need not rewrite the signed executables.
        string(APPEND CMAKE_EXE_LINKER_FLAGS " -nodefaultrpaths")
        set(CMAKE_BUILD_WITH_INSTALL_RPATH TRUE)
    endif()
endif()

# Linux: link the compiler's own Fortran runtime into the executables. A
# toolset compiler (e.g. gcc-toolset-15 on Oracle/RHEL 8) otherwise loads the
# system's older libgfortran.so.5 (GCC 8.5 there), whose internal WRITE frees
# its unit number without the unit lock: internal I/O on several OpenMP threads
# at once corrupted the heap (2026-11-17). The bundled OpenBLAS is compiled by
# the same gfortran and linked statically, so no shared Fortran runtime loads.
if(NOT APPLE)
    string(APPEND CMAKE_EXE_LINKER_FLAGS " -static-libgfortran")
endif()

# ------------------------------------------------------------------------------
# RPATH for installed shared libraries
# ------------------------------------------------------------------------------
if(APPLE)
    set(CMAKE_INSTALL_RPATH "@executable_path/../lib;${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}")
    set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
else()
    set(CMAKE_INSTALL_RPATH "$ORIGIN/../lib:${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}")
    set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
endif()
