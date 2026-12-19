# Run before project(). Leave toolchain files and explicit compiler choices to CMake.
if(CMAKE_Fortran_COMPILER OR CMAKE_TOOLCHAIN_FILE OR NOT "$ENV{FC}" STREQUAL ""
        OR NOT "$ENV{CMAKE_TOOLCHAIN_FILE}" STREQUAL "")
    return()
endif()

# find_program reuses a successful result even if NAMES changes. Each probe
# needs a fresh variable, and only the final compiler choices belong in the cache.
set(_best_gfortran "")
set(_best_version "")
foreach(_name IN ITEMS gfortran-16 gfortran-15 gfortran-14 gfortran)
    unset(_candidate_fc)
    find_program(_candidate_fc NAMES "${_name}" NO_CACHE)
    if(NOT _candidate_fc)
        continue()
    endif()
    execute_process(COMMAND "${_candidate_fc}" -dumpfullversion
        RESULT_VARIABLE _status OUTPUT_VARIABLE _version
        ERROR_QUIET OUTPUT_STRIP_TRAILING_WHITESPACE)
    if(NOT _status STREQUAL "0" OR NOT _version MATCHES "^[0-9]+([.][0-9]+)+$"
            OR _version VERSION_LESS "14.2")
        continue()
    endif()
    if(NOT _best_gfortran OR _version VERSION_GREATER _best_version)
        set(_best_gfortran "${_candidate_fc}")
        set(_best_version "${_version}")
    endif()
endforeach()

if(NOT _best_gfortran)
    message(STATUS "AutoDetectGCC: no gfortran >= 14.2 found, leaving compiler selection to CMake")
    return()
endif()

message(STATUS "AutoDetectGCC: selected ${_best_gfortran} (version ${_best_version})")
set(CMAKE_Fortran_COMPILER "${_best_gfortran}" CACHE FILEPATH "Auto-detected gfortran")
get_filename_component(_fc_dir "${_best_gfortran}" DIRECTORY)
string(REGEX MATCH "^[0-9]+" _major "${_best_version}")

# Prefer siblings from this GCC release. CMake supplies any missing compiler.
function(_simple_find_sibling lang env_name driver)
    if(CMAKE_${lang}_COMPILER OR NOT "$ENV{${env_name}}" STREQUAL "")
        return()
    endif()
    find_program(_sibling NAMES "${driver}-${_major}" "${driver}"
        PATHS "${_fc_dir}" NO_DEFAULT_PATH NO_CACHE)
    if(_sibling)
        set(CMAKE_${lang}_COMPILER "${_sibling}" CACHE FILEPATH "Auto-detected ${driver}")
    endif()
endfunction()
_simple_find_sibling(C CC gcc)
_simple_find_sibling(CXX CXX g++)
