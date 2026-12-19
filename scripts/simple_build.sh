# Shared by compile_clean.sh, compile_debug.sh, compile_gui.sh and recompile.sh.
# Keep this compatible with the system Bash on macOS.
source "$(dirname "${BASH_SOURCE[0]}")/simple_build_jobs.sh" || exit $?

simple_build_usage() {
    local options='[--exclude-tests] [--exclude-gtk] [--exclude-mlx]'
    case "$1" in
        debug) options="$options [--traps]" ;;
        incremental) options='[--no-gate] [--reconfigure] [--build-dir DIR]' ;;
    esac
    echo "usage: ${0##*/} $options [--exclude-archopt] [--jobs N]"
    echo "--exclude-archopt disables native CPU tuning for mixed clusters."
    echo "Default jobs: available CPUs, or CMAKE_BUILD_PARALLEL_LEVEL when set."
    if [[ $1 == incremental ]]; then
        echo "Use SIMPLE_BUILD_DIR or --build-dir to select a configured tree. --no-gate skips the fast tests."
    else
        echo "Recreates build/ after static checks pass. --exclude-tests skips building and running tests."
    fi
}

# NICE's NumPy wheels need Python 3.10 to 3.13 with sqlite3 and venv.
simple_nice_python() {
    local candidate path
    local candidates=(python3.12 python3.13 python3.11 python3.10 python3)
    if [[ -n ${NICE_PYTHON3:-} ]]; then candidates=("$NICE_PYTHON3"); fi
    for candidate in "${candidates[@]}"; do
        path=$(command -v "$candidate") || continue
        if "$path" -c 'import sqlite3, sys, venv; raise SystemExit(0 if (3, 10) <= sys.version_info[:2] < (3, 14) else 1)' >/dev/null 2>&1; then
            printf '%s\n' "$path"
            return 0
        fi
    done
    echo "NICE requires Python 3.10-3.13 with sqlite3 and venv. Install Python 3.12 or set NICE_PYTHON3." >&2
    return 1
}

simple_build() {
    set -euo pipefail
    local mode=$1 root build jobs="" tests=ON gtk=ON mlx=auto traps=OFF gate=yes reconfigure=no
    local sources stamp python gate_python="" archopt=auto
    local options
    shift
    root=$(CDPATH= cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
    build="$root/build"
    if [[ $mode == incremental ]]; then build=${SIMPLE_BUILD_DIR:-$build}; fi

    while (( $# )); do
        case "$mode:$1" in
            *:-h|*:--help) simple_build_usage "$mode"; return 0 ;;
            *:--jobs|*:-j)
                if [[ -z ${2:-} ]]; then echo "${0##*/}: --jobs requires a positive integer" >&2; return 1; fi
                jobs=$2
                shift ;;
            *:--jobs=) echo "${0##*/}: --jobs requires a positive integer" >&2; return 1 ;;
            *:--jobs=*) jobs=${1#*=} ;;
            *:--exclude-archopt) archopt=OFF; reconfigure=yes ;;
            incremental:--no-gate) gate=no ;;
            incremental:--reconfigure) reconfigure=yes ;;
            incremental:--build-dir)
                if [[ -z ${2:-} ]]; then echo "recompile.sh: --build-dir requires a directory" >&2; return 1; fi
                build=$2
                shift ;;
            debug:--traps) traps=ON ;;
            incremental:*) echo "${0##*/}: unknown option: $1 (see --help)" >&2; return 1 ;;
            *:--exclude-tests) tests=OFF ;;
            *:--exclude-gtk) gtk=OFF ;;
            *:--exclude-mlx) mlx=OFF ;;
            *) echo "${0##*/}: unknown option: $1 (see --help)" >&2; return 1 ;;
        esac
        shift
    done
    jobs=$(simple_build_jobs "$jobs")
    if [[ $build != /* ]]; then build="$PWD/$build"; fi
    options=(-S "$root" -B "$build")
    if [[ $archopt == OFF ]]; then options+=(-DUSE_ARCHOPT=OFF); fi

    case "$mode" in
        incremental)
            if [[ ! -f "$build/CMakeCache.txt" ]]; then
                echo "recompile.sh: no configured build in $build. Run ./compile_clean.sh or ./compile_debug.sh first." >&2
                return 1
            fi
            gate_python=$(sed -n 's/^SIMPLE_PYTHON3:INTERNAL=//p' "$build/CMakeCache.txt") ;;
        clean) options+=(-DCMAKE_BUILD_TYPE=Release) ;;
        debug) options+=(-DCMAKE_BUILD_TYPE=Debug "-DSIMPLE_DEBUG_TRAPS=$traps") ;;
        gui)
            python=$(simple_nice_python)
            echo "NICE Python: $python"
            options+=(-DCMAKE_BUILD_TYPE=Release -DNICE=ON "-DPython3_EXECUTABLE:FILEPATH=$python")
            # NICE needs a temporary directory where programs can run.
            export TMPDIR="$HOME/tmp"
            mkdir -p "$TMPDIR" ;;
        *) echo "Unknown build mode: $mode" >&2; return 1 ;;
    esac

    # Catch a broken tree before replacing a working build, even without tests.
    if [[ -x $gate_python ]]; then
        "$root/scripts/check_tree.sh" "$gate_python"
    else
        "$root/scripts/check_tree.sh"
    fi
    # The library globs sources at configure time. Record only a successful configure.
    sources=$(cd "$root/src" && find . -type f \( -name '*.[Ff][90][08]' -o -name '*.c' -o -name '*.cpp' \) | LC_ALL=C sort)
    stamp="$build/recompile_sources.txt"
    if [[ $mode != incremental ]]; then
        options+=("-DBUILD_TESTS=$tests" "-DUSE_GTK=$gtk")
        if [[ $mlx == OFF ]]; then options+=(-DUSE_MLX=OFF); fi
        rm -rf "$root/build"
        reconfigure=yes
    fi
    if [[ $reconfigure == yes || ! -f $stamp || $sources != "$(cat "$stamp")" ]]; then
        cmake "${options[@]}"
        printf '%s\n' "$sources" > "$stamp"
    fi

    make -C "$build" -j"$jobs"
    if [[ $mode == incremental ]] && ! grep -Eiq '^BUILD_TESTS:[A-Z]+=(ON|1|YES|TRUE)$' "$build/CMakeCache.txt"; then
        gate=no
    fi
    if [[ $tests == ON && $gate == yes ]]; then
        "$root/scripts/run_fast_gate.sh" "$build" --after-static
    fi
    make -C "$build" -j"$jobs" install
}
