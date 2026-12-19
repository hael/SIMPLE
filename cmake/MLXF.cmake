# cmake/MLXF.cmake
#
# mlx-fortran (MLX on the GPU from Fortran), built by SIMPLE's build with SIMPLE's compilers, as OpenBLAS is,
# and linked as its installed package. Included by cmake/Dependencies.cmake when USE_MLX is ON (the default on
# Apple silicon and on Linux with a visible NVIDIA GPU). Plan: AI_notes/notes/planned/mlx_backend_polar_matching.md, decisions 9 to 12.
#
# The source follows mlx-fortran's main; nothing is pinned while the two repositories are developed together:
#   - by default SIMPLE keeps its own clone in <SIMPLE_MLX_CACHE_ROOT>/src and moves it to the head of main at
#     every configure (without a network it warns and builds the clone it has);
#   - SIMPLE_MLXF_SOURCE_DIR names a local checkout instead, built as it is, uncommitted edits included
#     (cmake -S . -B build -DSIMPLE_MLXF_SOURCE_DIR=$HOME/src/mlx-fortran, once per build tree).
# The library's build tree and prefix lie in the cache, keyed by system, Fortran compiler and source, so that a
# second build tree of SIMPLE can reuse them. USE_COARRAYS adds a sibling build with -fcoarray=lib.
# Each build installs its own Fortran modules and archive. Both use the same mlx-c package.
# Every make refreshes the library from its source before SIMPLE's own files compile.
#
# mlx-c is the library's to find (mlx-fortran's cmake/Dependencies.cmake): on a Mac, Homebrew's (decision 12);
# on Apple the library is told never to build MLX itself, so a Mac without Homebrew's mlx-c stops here with a
# banner. On Linux the library builds MLX into the cache once when it finds no mlx-c: a CUDA MLX with NVIDIA's
# driver (it needs the CUDA toolkit and cuDNN 9), a CPU-only one without. On a GPU host the preflight selects a
# compatible toolchain and separates the CUDA caches by toolchain and GPU architecture. MLXC_ROOT names an
# mlx-c already built instead.
#
# Off macOS the library's steps run with TMPDIR=<SIMPLE_MLX_CACHE_ROOT>/tmp unless the shell sets TMPDIR: the
# compilers' temporary files of an MLX build at full width do not fit a small /tmp.

set(SIMPLE_MLXF_REPOSITORY "https://github.com/hael/mlx-fortran.git" CACHE STRING
    "The repository whose main SIMPLE's clone of mlx-fortran follows")
set(SIMPLE_MLXF_SOURCE_DIR "" CACHE PATH
    "A local mlx-fortran checkout to build as it is, instead of SIMPLE's clone of main")
set(SIMPLE_MLX_CACHE_ROOT "${CMAKE_SOURCE_DIR}/.deps/mlx" CACHE PATH
    "Persistent cache of SIMPLE's mlx-fortran: its clone, its builds and the MLX it may build")

# simple_mlxf_stop(WHAT DETAIL): the configure stops, naming how to build without MLX
function(simple_mlxf_stop what detail)
    message(FATAL_ERROR
        "================================================================================\n"
        "  mlx-fortran: ${what}\n"
        "================================================================================\n"
        "${detail}\n"
        "  On a Mac, MLX and mlx-c come from Homebrew:\n"
        "    brew install mlx mlx-c\n"
        "  On Linux with NVIDIA's driver, a CUDA MLX is built once: it needs the CUDA toolkit\n"
        "  (12.8, 12.9 or 13.0) and cuDNN 9 (the log above says what was not found), or an\n"
        "  mlx-c already built, named by MLXC_ROOT in the environment.\n"
        "  Or build SIMPLE without MLX (no GPU route; everything else is unchanged):\n"
        "    ./compile_clean.sh --exclude-mlx (every compile_*.sh takes it)\n"
        "    or: cmake -B build -DUSE_MLX=OFF\n"
        "================================================================================\n"
    )
endfunction()

# simple_mlxf_step(NAME COMMAND...): one step of the library's build, its output in ${_simple_mlxf_logs}/NAME.log
function(simple_mlxf_step name)
    execute_process(COMMAND ${_simple_mlxf_env} ${ARGN} RESULT_VARIABLE _status
        OUTPUT_FILE "${_simple_mlxf_logs}/${name}.log" ERROR_FILE "${_simple_mlxf_logs}/${name}.log")
    if(NOT _status EQUAL 0)
        execute_process(COMMAND tail -n 40 "${_simple_mlxf_logs}/${name}.log" OUTPUT_VARIABLE _tail ERROR_QUIET)
        set(_what "the library's ${name} step failed (${_status})")
        set(_full "")
        if(_tail MATCHES "No space left on device")
            # the log's own advice (toolkit, cuDNN) does not apply: say what filled
            set(_what "a disk filled during the library's ${name} step")
            string(CONCAT _full
                "  The compilers' temporary files go to ${_simple_mlxf_tmp_shown}; the build itself to\n"
                "  ${SIMPLE_MLX_CACHE_ROOT}. Free space there (df -h), or set TMPDIR to a directory\n"
                "  with room, and run the compile script again (an MLX build starts over).\n")
        endif()
        simple_mlxf_stop("${_what}" "${_full}  The end of ${_simple_mlxf_logs}/${name}.log:\n${_tail}")
    endif()
endfunction()

# Check before configuring the dependency, which can spend minutes compiling CUDA kernels.
function(simple_mlxf_cuda_preflight output)
    execute_process(COMMAND "${SIMPLE_PYTHON3}" -I "${CMAKE_SOURCE_DIR}/scripts/mlx_cuda_preflight.py" --json ${ARGN}
        RESULT_VARIABLE _status OUTPUT_VARIABLE _selection ERROR_VARIABLE _diagnostic
        OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_STRIP_TRAILING_WHITESPACE)
    if(NOT _status STREQUAL "0")
        message(FATAL_ERROR "MLX CUDA preflight failed\n${_diagnostic}\n"
            "For a CPU-only build, use ./compile_clean.sh --exclude-mlx or -DUSE_MLX=OFF.")
    elseif(NOT _diagnostic STREQUAL "")
        message(NOTICE "${_diagnostic}")
    endif()
    set(${output} "${_selection}" PARENT_SCOPE)
endfunction()

set(_simple_mlxf_named_prefix "${MLXC_ROOT}")
if(NOT _simple_mlxf_named_prefix)
    set(_simple_mlxf_named_prefix "$ENV{MLXC_ROOT}")
endif()
if(_simple_mlxf_named_prefix)
    get_filename_component(_simple_mlxf_named_prefix "${_simple_mlxf_named_prefix}" ABSOLUTE)
endif()
set(_simple_mlxf_deps "${SIMPLE_MLX_CACHE_ROOT}/deps")
set(_simple_mlxf_cuda "")
set(_simple_mlxf_cuda_key "")
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT CMAKE_CROSSCOMPILING)
    if(_simple_mlxf_named_prefix)
        simple_mlxf_cuda_preflight(_checked --package "${_simple_mlxf_named_prefix}")
    else()
        simple_mlxf_cuda_preflight(_selection)
        if(NOT _selection STREQUAL "{}")
            foreach(_field IN ITEMS cuda cuda_version arch driver cudnn_dir cudnn_version cxx cc gcc_version)
                string(JSON _simple_mlxf_${_field} GET "${_selection}" "${_field}")
            endforeach()
            # Recheck the driver each time. Its release alone does not change the binaries we compile.
            string(JSON _identity REMOVE "${_selection}" driver)
            string(SHA256 _simple_mlxf_cuda_key "${_identity}")
            string(SUBSTRING "${_simple_mlxf_cuda_key}" 0 16 _simple_mlxf_cuda_key)
            set(_simple_mlxf_deps "${_simple_mlxf_deps}/cuda-${_simple_mlxf_cuda_key}")
            math(EXPR _cudnn_major "${_simple_mlxf_cudnn_version} / 10000")
            math(EXPR _cudnn_minor "${_simple_mlxf_cudnn_version} / 100 % 100")
            math(EXPR _cudnn_patch "${_simple_mlxf_cudnn_version} % 100")
            string(REGEX MATCH "^[0-9]+" _cuda_major "${_simple_mlxf_cuda_version}")
            message(STATUS "mlx-fortran: selected CUDA ${_simple_mlxf_cuda_version} for ${_simple_mlxf_arch} "
                "on NVIDIA driver ${_simple_mlxf_driver}, cuDNN ${_cudnn_major}.${_cudnn_minor}.${_cudnn_patch} "
                "for CUDA ${_cuda_major}, host GCC ${_simple_mlxf_gcc_version}")
        endif()
    endif()
endif()

find_package(Git QUIET)

# ---- the source ----------------------------------------------------------------------------------------------
if(SIMPLE_MLXF_SOURCE_DIR)
    get_filename_component(_simple_mlxf_source "${SIMPLE_MLXF_SOURCE_DIR}" ABSOLUTE)
    if(NOT EXISTS "${_simple_mlxf_source}/CMakeLists.txt")
        simple_mlxf_stop("SIMPLE_MLXF_SOURCE_DIR holds no mlx-fortran"
            "  ${_simple_mlxf_source} has no CMakeLists.txt.")
    endif()
    set(_simple_mlxf_origin "local checkout ${_simple_mlxf_source}")
else()
    set(_simple_mlxf_source "${SIMPLE_MLX_CACHE_ROOT}/src")
    set(_simple_mlxf_origin "SIMPLE's clone of ${SIMPLE_MLXF_REPOSITORY} main")
    if(NOT Git_FOUND)
        if(EXISTS "${_simple_mlxf_source}/CMakeLists.txt")
            message(WARNING "mlx-fortran: no git; building the clone it has (${_simple_mlxf_source})")
        else()
            simple_mlxf_stop("git is needed to clone it" "  No git was found and there is no clone yet.")
        endif()
    elseif(NOT EXISTS "${_simple_mlxf_source}/.git")
        file(REMOVE_RECURSE "${_simple_mlxf_source}")
        file(MAKE_DIRECTORY "${SIMPLE_MLX_CACHE_ROOT}")
        message(STATUS "mlx-fortran: cloning ${SIMPLE_MLXF_REPOSITORY} (main) into ${_simple_mlxf_source}")
        execute_process(
            COMMAND "${GIT_EXECUTABLE}" clone --quiet --branch main --single-branch
                    "${SIMPLE_MLXF_REPOSITORY}" "${_simple_mlxf_source}"
            RESULT_VARIABLE _simple_mlxf_git_status ERROR_VARIABLE _simple_mlxf_git_err)
        if(NOT _simple_mlxf_git_status EQUAL 0)
            file(REMOVE_RECURSE "${_simple_mlxf_source}")
            simple_mlxf_stop("the clone failed (no network?)" "  git: ${_simple_mlxf_git_err}")
        endif()
    else()
        # the clone is SIMPLE's own and nobody edits it: it is moved to the head of main
        execute_process(COMMAND "${GIT_EXECUTABLE}" -C "${_simple_mlxf_source}" fetch --quiet origin main
            RESULT_VARIABLE _simple_mlxf_git_status ERROR_VARIABLE _simple_mlxf_git_err)
        if(_simple_mlxf_git_status EQUAL 0)
            execute_process(COMMAND "${GIT_EXECUTABLE}" -C "${_simple_mlxf_source}" checkout --quiet --detach FETCH_HEAD
                RESULT_VARIABLE _simple_mlxf_git_status ERROR_VARIABLE _simple_mlxf_git_err)
        endif()
        if(NOT _simple_mlxf_git_status EQUAL 0)
            string(STRIP "${_simple_mlxf_git_err}" _simple_mlxf_git_err)
            message(WARNING "mlx-fortran: could not move the clone to the head of main; building the clone it has "
                "(${_simple_mlxf_source}). git: ${_simple_mlxf_git_err}")
        endif()
    endif()
endif()

# ---- the library's build, in the cache -----------------------------------------------------------------------
# one build per system, Fortran compiler (a module file is the compiler's: the package refuses another) and source
string(MAKE_C_IDENTIFIER
    "${CMAKE_SYSTEM_NAME}-${CMAKE_SYSTEM_PROCESSOR}-${CMAKE_Fortran_COMPILER_ID}-${CMAKE_Fortran_COMPILER_VERSION}"
    _simple_mlxf_key)
set(_simple_mlxf_source_key "${_simple_mlxf_source}")
if(_simple_mlxf_cuda_key OR _simple_mlxf_named_prefix)
    string(APPEND _simple_mlxf_source_key "|${_simple_mlxf_cuda_key}|${_simple_mlxf_named_prefix}")
endif()
string(SHA1 _simple_mlxf_source_hash "${_simple_mlxf_source_key}")
string(SUBSTRING "${_simple_mlxf_source_hash}" 0 10 _simple_mlxf_source_hash)
set(_simple_mlxf_root    "${SIMPLE_MLX_CACHE_ROOT}/${_simple_mlxf_key}/${_simple_mlxf_source_hash}")
set(_simple_mlxf_prefix  "${_simple_mlxf_root}/install")
# the steps' environment: off macOS a temporary directory in the cache, unless the shell names one
set(_simple_mlxf_env_vars "")
set(_simple_mlxf_tmp_shown "TMPDIR of the shell, or /tmp")
if(NOT APPLE)
    if("$ENV{TMPDIR}" STREQUAL "")
        set(_simple_mlxf_tmp "${SIMPLE_MLX_CACHE_ROOT}/tmp")
        file(MAKE_DIRECTORY "${_simple_mlxf_tmp}")
        list(APPEND _simple_mlxf_env_vars "TMPDIR=${_simple_mlxf_tmp}")
        set(_simple_mlxf_tmp_shown "${_simple_mlxf_tmp}")
    else()
        set(_simple_mlxf_tmp_shown "$ENV{TMPDIR} (TMPDIR of the shell)")
    endif()
endif()
if(_simple_mlxf_cuda)
    # mlx-fortran looks for matching g++-N/gcc-N on PATH. Expose the selected host compiler without
    # replacing SIMPLE's own C and Fortran compilers or changing the caller's modules.
    string(REGEX MATCH "^[0-9]+" _simple_mlxf_gcc_major "${_simple_mlxf_gcc_version}")
    set(_host_bin "${_simple_mlxf_root}/cuda-host-bin")
    file(MAKE_DIRECTORY "${_host_bin}")
    file(CREATE_LINK "${_simple_mlxf_cc}" "${_host_bin}/gcc-${_simple_mlxf_gcc_major}" SYMBOLIC)
    file(CREATE_LINK "${_simple_mlxf_cxx}" "${_host_bin}/g++-${_simple_mlxf_gcc_major}" SYMBOLIC)
    set(_simple_mlxf_ld_path "${_simple_mlxf_cudnn_dir}:${_simple_mlxf_cuda}/lib64")
    # A host compiler with a C++ runtime of its own (a site's GCC module, where SIMPLE's compiler uses the
    # system's libstdc++.so.6): libmlx.so and libmlxc.so then need symbol versions the system's runtime lacks.
    # A directory holding that libstdc++.so.6 alone (never the host compiler's lib64, whose libgfortran and
    # libgomp are not SIMPLE's) goes on the loader's path of the library's steps, whose links read it, and on
    # SIMPLE's run paths below.
    set(_simple_mlxf_host_lib "")
    foreach(_who IN ITEMS host own)
        set(_driver "${_simple_mlxf_cxx}")
        if(_who STREQUAL "own")
            set(_driver "${CMAKE_CXX_COMPILER}")
        endif()
        execute_process(COMMAND "${_driver}" -print-file-name=libstdc++.so.6
            OUTPUT_VARIABLE _simple_mlxf_${_who}_stdcxx OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
        if(IS_ABSOLUTE "${_simple_mlxf_${_who}_stdcxx}")
            file(REAL_PATH "${_simple_mlxf_${_who}_stdcxx}" _simple_mlxf_${_who}_stdcxx)
        endif()
    endforeach()
    # The newer of the two runtimes serves both (libstdc++ keeps its older symbol versions): the host's is taken
    # only when it is the newer one, read from the files' names (libstdc++.so.6.0.<n>). A host GCC older than
    # SIMPLE's leaves SIMPLE's own runtime in place, which MLX's libraries load as well.
    set(_simple_mlxf_take_host OFF)
    if(IS_ABSOLUTE "${_simple_mlxf_host_stdcxx}" AND NOT _simple_mlxf_host_stdcxx STREQUAL _simple_mlxf_own_stdcxx)
        set(_simple_mlxf_take_host ON)
        string(REGEX MATCH "libstdc\\+\\+\\.so\\.([0-9]+\\.[0-9]+\\.[0-9]+)$" _m "${_simple_mlxf_host_stdcxx}")
        set(_simple_mlxf_host_stdcxx_version "${CMAKE_MATCH_1}")
        string(REGEX MATCH "libstdc\\+\\+\\.so\\.([0-9]+\\.[0-9]+\\.[0-9]+)$" _m "${_simple_mlxf_own_stdcxx}")
        set(_simple_mlxf_own_stdcxx_version "${CMAKE_MATCH_1}")
        if(_simple_mlxf_host_stdcxx_version AND _simple_mlxf_own_stdcxx_version)
            if(NOT _simple_mlxf_host_stdcxx_version VERSION_GREATER _simple_mlxf_own_stdcxx_version)
                set(_simple_mlxf_take_host OFF)
                message(STATUS "mlx-fortran: the host GCC's C++ runtime (${_simple_mlxf_host_stdcxx}) is not newer than "
                    "SIMPLE's (${_simple_mlxf_own_stdcxx}); MLX loads SIMPLE's")
            endif()
        else()
            message(WARNING "mlx-fortran: the versions of the two C++ runtimes (${_simple_mlxf_host_stdcxx}, "
                "${_simple_mlxf_own_stdcxx}) cannot be read from their names; the host GCC's is taken")
        endif()
    endif()
    if(_simple_mlxf_take_host)
        set(_simple_mlxf_host_lib "${_simple_mlxf_deps}/host-lib")
        file(MAKE_DIRECTORY "${_simple_mlxf_host_lib}")
        file(CREATE_LINK "${_simple_mlxf_host_stdcxx}" "${_simple_mlxf_host_lib}/libstdc++.so.6" SYMBOLIC)
        string(PREPEND _simple_mlxf_ld_path "${_simple_mlxf_host_lib}:")
        message(STATUS "mlx-fortran: the host GCC's C++ runtime (${_simple_mlxf_host_stdcxx}) is not SIMPLE's; "
            "MLX and SIMPLE's executables load it through ${_simple_mlxf_host_lib}")
    endif()
    if(NOT "$ENV{LD_LIBRARY_PATH}" STREQUAL "")
        string(APPEND _simple_mlxf_ld_path ":$ENV{LD_LIBRARY_PATH}")
    endif()
    list(APPEND _simple_mlxf_env_vars "CUDA_HOME=${_simple_mlxf_cuda}"
        "PATH=${_host_bin}:${_simple_mlxf_cuda}/bin:$ENV{PATH}" "LD_LIBRARY_PATH=${_simple_mlxf_ld_path}")
endif()
set(_simple_mlxf_env "")
if(_simple_mlxf_env_vars)
    set(_simple_mlxf_env "${CMAKE_COMMAND}" -E env ${_simple_mlxf_env_vars})
endif()
cmake_host_system_information(RESULT _simple_mlxf_jobs QUERY NUMBER_OF_LOGICAL_CORES)
if(NOT _simple_mlxf_jobs OR _simple_mlxf_jobs LESS 1)
    set(_simple_mlxf_jobs 2)
endif()

# Configure and install one variant, then register its build-time refresh target.
# The ordinary build selects mlx-c. A second variant can reuse that exact package.
function(simple_mlxf_install refresh_target cache_root)
    cmake_parse_arguments(PARSE_ARGV 2 variant "" "REUSE_MLXC_DIR" "CMAKE_ARGS")
    set(_simple_mlxf_build "${cache_root}/build")
    set(_simple_mlxf_logs "${cache_root}/logs")
    set(_simple_mlxf_prefix "${cache_root}/install")
    set(_simple_mlxf_args
        -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=OFF -DFORTLS=OFF
        "-DMLXF_DEPS_ROOT=${_simple_mlxf_deps}"
        "-DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}" "-DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}"
        "-DCMAKE_INSTALL_PREFIX=${_simple_mlxf_prefix}" -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_INSTALL_MESSAGE=LAZY)
    if(_simple_mlxf_named_prefix)
        list(APPEND _simple_mlxf_args "-DMLXC_ROOT:PATH=${_simple_mlxf_named_prefix}")
    endif()
    if(APPLE)
        # Homebrew's mlx-c (decision 12); a Mac without it stops with the banner instead of building MLX
        list(APPEND _simple_mlxf_args -DMLXF_BUILD_MLX=OFF)
    endif()
    if(variant_REUSE_MLXC_DIR)
        list(APPEND _simple_mlxf_args "-DMLXC_DIR:PATH=${variant_REUSE_MLXC_DIR}")
        if(NOT _simple_mlxf_named_prefix)
            # MLXC_ROOT is the install prefix. MLXC_DIR is three levels below it, e.g. <prefix>/share/cmake/MLXC.
            get_filename_component(_mlxc_prefix "${variant_REUSE_MLXC_DIR}/../../.." ABSOLUTE)
            list(APPEND _simple_mlxf_args "-DMLXC_ROOT:PATH=${_mlxc_prefix}")
        endif()
        if(NOT APPLE)
            list(APPEND _simple_mlxf_args -DMLXF_BUILD_MLX=OFF)
        endif()
    endif()
    list(APPEND _simple_mlxf_args ${variant_CMAKE_ARGS})
    string(JOIN " " _simple_mlxf_recipe "source=${_simple_mlxf_source}" ${_simple_mlxf_args})
    set(_simple_mlxf_stamp "${cache_root}/simple-mlxf-recipe.txt")
    set(_simple_mlxf_current FALSE)
    if(EXISTS "${_simple_mlxf_stamp}")
        file(READ "${_simple_mlxf_stamp}" _simple_mlxf_had)
        string(STRIP "${_simple_mlxf_had}" _simple_mlxf_had)
        if(_simple_mlxf_had STREQUAL _simple_mlxf_recipe)
            set(_simple_mlxf_current TRUE)
        endif()
    endif()
    if(NOT _simple_mlxf_current)
        # another recipe (compilers, arguments): the library's build starts afresh
        file(REMOVE "${_simple_mlxf_stamp}")
        file(REMOVE_RECURSE "${_simple_mlxf_build}" "${_simple_mlxf_prefix}")
    endif()
    file(MAKE_DIRECTORY "${_simple_mlxf_logs}")
    message(STATUS "mlx-fortran: ${_simple_mlxf_origin}; building what changed into ${_simple_mlxf_prefix} "
        "(logs: ${_simple_mlxf_logs})")
    simple_mlxf_step(configure "${CMAKE_COMMAND}" -S "${_simple_mlxf_source}" -B "${_simple_mlxf_build}"
        ${_simple_mlxf_args})
    # Keep the parent and child on the same mlx-c when a build switches prefixes.
    load_cache("${_simple_mlxf_build}" READ_WITH_PREFIX _simple_mlxf_cached_ MLXC_DIR)
    if(_simple_mlxf_cached_MLXC_DIR)
        if(variant_REUSE_MLXC_DIR AND NOT _simple_mlxf_cached_MLXC_DIR STREQUAL variant_REUSE_MLXC_DIR)
            simple_mlxf_stop("the coarray and ordinary builds found different mlx-c packages"
                "  Expected ${variant_REUSE_MLXC_DIR}; found ${_simple_mlxf_cached_MLXC_DIR}.")
        endif()
        set(MLXC_DIR "${_simple_mlxf_cached_MLXC_DIR}")
        set(MLXC_DIR "${MLXC_DIR}" PARENT_SCOPE)
        if(_simple_mlxf_named_prefix)
            get_filename_component(_named_real_path "${_simple_mlxf_named_prefix}" REALPATH)
            get_filename_component(_mlxc_real_path "${MLXC_DIR}" REALPATH)
            cmake_path(IS_PREFIX _named_real_path "${_mlxc_real_path}" NORMALIZE _uses_named_prefix)
            if(NOT _uses_named_prefix)
                simple_mlxf_stop("configured mlx-c is outside MLXC_ROOT"
                    "  Requested ${_simple_mlxf_named_prefix}; found ${MLXC_DIR}.")
            endif()
        elseif(_simple_mlxf_cuda)
            get_filename_component(_selected_mlxc_prefix "${MLXC_DIR}/../../.." ABSOLUTE)
            simple_mlxf_cuda_preflight(_checked --package "${_selected_mlxc_prefix}"
                --expected-toolkit "${_simple_mlxf_cuda}" --expected-version "${_simple_mlxf_cuda_version}")
        endif()
    endif()
    simple_mlxf_step(build "${CMAKE_COMMAND}" --build "${_simple_mlxf_build}" --parallel "${_simple_mlxf_jobs}")
    simple_mlxf_step(install "${CMAKE_COMMAND}" --install "${_simple_mlxf_build}" --component mlxf)
    file(WRITE "${_simple_mlxf_stamp}" "${_simple_mlxf_recipe}\n")

    # The refresh: every make builds and installs what changed in the library's source before SIMPLE's own files
    # compile. With nothing changed no file of the prefix is touched and nothing of SIMPLE is rebuilt. The library's
    # build is a make of its own with its own jobs: handed the outer make's flags, make warns that it leaves the outer
    # job server.
    add_custom_target(${refresh_target}
        COMMAND ${_simple_mlxf_env} "${CMAKE_COMMAND}" -E env --unset=MAKEFLAGS --unset=MFLAGS --unset=MAKELEVEL
                "${CMAKE_COMMAND}" --build "${_simple_mlxf_build}" --parallel "${_simple_mlxf_jobs}"
        COMMAND "${CMAKE_COMMAND}" --install "${_simple_mlxf_build}" --component mlxf
        COMMENT "mlx-fortran: refreshing ${_simple_mlxf_prefix}"
        VERBATIM)
endfunction()

# Every MLX-enabled build exposes the ordinary package as mlxf::mlxf.
simple_mlxf_install(simple_mlxf_refresh "${_simple_mlxf_root}")

# the package of that prefix and no other: it brings mlx-c, OpenMP and, with a CUDA MLX, what the toolkit needs
set(mlxf_DIR "${_simple_mlxf_prefix}/lib/cmake/mlxf")
# the fast gate runs the library's own checker of its consumers from this install (scripts/run_fast_gate.sh)
set(SIMPLE_MLXF_PREFIX "${_simple_mlxf_prefix}" CACHE INTERNAL "the mlx-fortran install this build links")
# Homebrew symlinks the package into its common prefix. Import it from the
# formula so only mlx-c's directory enters the run path ahead of Pixi's libraries.
if(APPLE AND IS_SYMLINK "${MLXC_DIR}")
    file(REAL_PATH "${MLXC_DIR}" MLXC_DIR)
endif()
find_package(mlxf CONFIG PATHS "${_simple_mlxf_prefix}" NO_DEFAULT_PATH)
if(NOT mlxf_FOUND)
    simple_mlxf_stop("no usable package in ${_simple_mlxf_prefix}" "  ${mlxf_NOT_FOUND_MESSAGE}")
endif()
set(SIMPLE_MLXF_STATUS "commit ${mlxf_SOURCE_COMMIT}")
if(mlxf_SOURCE_DIRTY)
    string(APPEND SIMPLE_MLXF_STATUS " with uncommitted edits")
endif()
string(APPEND SIMPLE_MLXF_STATUS ", mlx-c ${mlxf_MLXC_VERSION} (${MLXC_DIR})")
message(STATUS "mlx-fortran: ${SIMPLE_MLXF_STATUS}")

# The installed executables' run path. CMAKE_INSTALL_RPATH_USE_LINK_PATH (cmake/CompilerConfig.cmake) adds the
# directories of linked libraries only when they lie outside the source and build trees, and an mlx-c the
# library built lies in the cache, inside the source tree: its directory is named here (libmlx.so is found
# beside it through libmlxc.so's own run path). Homebrew's and the CUDA toolkit's lie outside and need nothing.
get_target_property(_simple_mlxc_file mlxc LOCATION)
if(_simple_mlxc_file)
    get_filename_component(_simple_mlxc_dir "${_simple_mlxc_file}" DIRECTORY)
    foreach(_simple_mlxf_tree IN ITEMS "${CMAKE_SOURCE_DIR}" "${CMAKE_BINARY_DIR}")
        cmake_path(IS_PREFIX _simple_mlxf_tree "${_simple_mlxc_dir}" NORMALIZE _simple_mlxc_inside)
        if(_simple_mlxc_inside AND NOT _simple_mlxc_dir IN_LIST CMAKE_INSTALL_RPATH)
            list(APPEND CMAKE_INSTALL_RPATH "${_simple_mlxc_dir}")
            message(STATUS "mlx-fortran: installed executables find mlx-c in ${_simple_mlxc_dir}")
        endif()
    endforeach()
else()
    message(WARNING "mlx-fortran: the mlxc target names no library file; installed executables may not find mlx-c")
endif()
# The host compiler's C++ runtime (above): SIMPLE's executables link the system's libstdc++ themselves, so the
# linker cannot resolve what MLX needs of the newer one and is told to leave that to the loader, which finds
# the newer runtime first through the run path, in the build tree and installed.
if(_simple_mlxf_host_lib)
    list(APPEND CMAKE_BUILD_RPATH "${_simple_mlxf_host_lib}")
    list(APPEND CMAKE_INSTALL_RPATH "${_simple_mlxf_host_lib}")
    add_link_options("LINKER:--allow-shlib-undefined")
endif()

add_dependencies(mlxf::mlxf simple_mlxf_refresh)

if(USE_COARRAYS)
    # The child CMake project runs its own Fortran compiler and OpenMP link checks.
    # Give those checks the runtime in link order so static libcaf can resolve MPI and pthread.
    set(_coarray_link_flags "${MPI_Fortran_LINK_FLAGS}")
    foreach(_lib IN ITEMS "${Coarray_CAF_LIBRARY}" ${MPI_Fortran_LIBRARIES})
        string(APPEND _coarray_link_flags " \"${_lib}\"")
    endforeach()
    string(APPEND _coarray_link_flags " ${CMAKE_THREAD_LIBS_INIT}")
    string(STRIP "${_coarray_link_flags}" _coarray_link_flags)

    # GNU writes different derived-type metadata with -fcoarray=lib. Give each runtime
    # its own Fortran modules and archive, including when switching MPI installations.
    string(SHA256 _coarray_key "${CMAKE_Fortran_COMPILER}|${MPI_Fortran_COMPILER}|${_coarray_link_flags}|${MLXC_DIR}")
    string(SUBSTRING "${_coarray_key}" 0 16 _coarray_key)
    set(_coarray_root "${_simple_mlxf_root}-coarray-${_coarray_key}")
    set(_coarray_prefix "${_coarray_root}/install")
    simple_mlxf_install(simple_mlxf_coarray_refresh "${_coarray_root}"
        REUSE_MLXC_DIR "${MLXC_DIR}"
        CMAKE_ARGS
            -DCMAKE_Fortran_FLAGS=-fcoarray=lib
            "-DCMAKE_Fortran_STANDARD_LIBRARIES:STRING=${_coarray_link_flags}"
            -DCMAKE_TRY_COMPILE_PLATFORM_VARIABLES=CMAKE_Fortran_STANDARD_LIBRARIES)

    # Both installations export the name mlxf::mlxf. Mirror the installed package
    # interface, substituting the coarray prefix for its module path and archive.
    get_target_property(_mlxf_archive mlxf::mlxf IMPORTED_LOCATION_RELEASE)
    get_target_property(_mlxf_modules mlxf::mlxf INTERFACE_INCLUDE_DIRECTORIES)
    get_target_property(_mlxf_links mlxf::mlxf INTERFACE_LINK_LIBRARIES)
    file(RELATIVE_PATH _archive_in_prefix "${_simple_mlxf_prefix}" "${_mlxf_archive}")
    string(REPLACE "${_simple_mlxf_prefix}/" "${_coarray_prefix}/" _coarray_modules "${_mlxf_modules}")
    add_library(simple_mlxf_coarray STATIC IMPORTED)
    set_target_properties(simple_mlxf_coarray PROPERTIES
        IMPORTED_LOCATION "${_coarray_prefix}/${_archive_in_prefix}"
        INTERFACE_INCLUDE_DIRECTORIES "${_coarray_modules}"
        INTERFACE_LINK_LIBRARIES "${_mlxf_links};Coarray::Coarray")
    add_dependencies(simple_mlxf_coarray simple_mlxf_coarray_refresh)

    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT _simple_mlxf_named_prefix)
        file(REAL_PATH "${_simple_mlxf_deps}" _mlxf_deps_real)
        file(REAL_PATH "${MLXC_DIR}" _mlxc_dir_real)
        cmake_path(IS_PREFIX _mlxf_deps_real "${_mlxc_dir_real}" _mlxf_owns_mlxc)
        if(_mlxf_owns_mlxc)
            # The ordinary refresh may replace this shared MLX/mlx-c installation.
            add_dependencies(simple_mlxf_coarray_refresh simple_mlxf_refresh)
        endif()
    endif()
endif()
add_compile_definitions(USE_MLX)
