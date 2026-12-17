#!/bin/bash
# scripts/run_fast_gate.sh — run the build-time test gate on a build with tests
# (BUILD_TESTS=ON) and check it against the budget.
#
#   scripts/run_fast_gate.sh [BUILD_DIR]        (default: build)
#
# Runs only `ctest -L fast` in BUILD_DIR with half the cores,
# rounded up. The long `highlevel` label is intentionally excluded and must be
# requested explicitly. Tees
# the output to BUILD_DIR/test_runs/ctest_fast.log and hands it to
# `scripts/simple_check.py ctest_budget`. What is printed is ctest's own report;
# the budget checker is silent when the gate passes within budget and speaks
# only when an entry failed or the run went over budget (Phase 2 of
# doc/refactoring_notes/completed/uniform_test_environment_refactoring.md, 2026-09-22).
# The per-entry timing table is always written beside the log
# (ctest_fast.log.timing.txt), so a suite that grows is visible from build to
# build. Budget overruns only warn; failed entries still fail the gate.
# Exit status is the budget checker's.
#
# Before ctest, `scripts/simple_check.py all` runs the static checks (`--list` names them: source
# boundary/descriptor, registry, FLEX dependency DAG, guide imports, cleanup, command-line chain,
# submodule linkage, import tiers, declaration layout, comment references); a mismatch, multi-unit source, upward
# dependency, cycle, layout drift or comment that cites a document fails the gate before any test runs. Source files under src/ and production/ that
# git does not track are listed as a warning: the library globs its sources, so
# such a file builds here and is missing from a commit of the tree.
#
# Called by every compile_*.sh between `make` and `make install` unless
# --exclude-tests is given (a failed gate installs nothing), and by
# `make check`. The fast suites run in-process from the build tree and need
# nothing from the install tree.
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BUILD="${1:-$ROOT/build}"
case "$BUILD" in /*) ;; *) BUILD="$ROOT/$BUILD" ;; esac
[ -f "$BUILD/CTestTestfile.cmake" ] || { echo "run_fast_gate: no CTest configuration in $BUILD (built with --exclude-tests? rebuild without it)" >&2; exit 2; }
# nproc answers with OMP_NUM_THREADS or OMP_THREAD_LIMIT when the caller exports them; the workers are processes, so count the cores.
if command -v nproc >/dev/null 2>&1; then ncpu=$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc); else ncpu=$(sysctl -n hw.ncpu); fi
# Round up so the standard three-core GitHub macOS runner gets two workers
# instead of serializing the gate and missing the 60 s wall-time budget.
jobs=$(( (ncpu + 1) / 2 )); [ "$jobs" -lt 1 ] && jobs=1
# The build's interpreter (SIMPLE_PYTHON3, CMakeLists.txt): the python3 on PATH is 3.6 on the Linux build machines.
PY=$(sed -n 's/^SIMPLE_PYTHON3:INTERNAL=//p' "$BUILD/CMakeCache.txt")
[ -x "$PY" ] || { echo "run_fast_gate: no SIMPLE_PYTHON3 in $BUILD/CMakeCache.txt (reconfigure); using python3" >&2; PY=python3; }
# The formatter's own tests say nothing when they pass
if ! unit_out=$("$PY" -m unittest discover -s "$ROOT/scripts/tests" -p test_align_fortran_decls.py 2>&1); then
    echo "$unit_out" >&2; exit 1
fi
"$PY" "$ROOT/scripts/simple_check.py" --root "$ROOT" all || exit 1
# In a build with MLX the library's installed checker of handle lifetimes reads the device and glue files.
# The configure records the library's install in the cache (SIMPLE_MLXF_PREFIX, cmake/MLXF.cmake).
if grep -q '^USE_MLX:BOOL=ON' "$BUILD/CMakeCache.txt"; then
    MLXF_CHECKER="$(sed -n 's/^SIMPLE_MLXF_PREFIX:INTERNAL=//p' "$BUILD/CMakeCache.txt")/share/mlxf/check_consumer.py"
    [ -f "$MLXF_CHECKER" ] || { echo "run_fast_gate: no check_consumer.py in the mlx-fortran install of $BUILD (configure it again)" >&2; exit 1; }
    find "$ROOT/src/main" -path '*/mlx/*' -name '*.[fF]90' -print0 | xargs -0 "$PY" "$MLXF_CHECKER" > "$BUILD/mlxf_check_consumer.log" 2>&1 ||
        { cat "$BUILD/mlxf_check_consumer.log" >&2; exit 1; }
fi
# The nightly build broke twice on commits that left out a new source file
# (2026-10-28, 2026-10-31). Untracked work in progress is normal: warn, never fail.
if git -C "$ROOT" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    untracked=$(git -C "$ROOT" ls-files --others --exclude-standard -- src production |
        grep -E '\.([Ff](90|08)|c|cpp|h|hpp|inc)$')
    if [ -n "$untracked" ]; then
        echo "run_fast_gate: warning: $(echo "$untracked" | wc -l) source file(s) git does not track compiled into this build; a commit without them does not build:" >&2
        echo "$untracked" | head -n 20 | sed 's/^/    /' >&2
    fi
fi
mkdir -p "$BUILD/test_runs"
LOG="$BUILD/test_runs/ctest_fast.log"
( cd "$BUILD" && ctest -L fast --output-on-failure --parallel "$jobs" --timeout 600 2>&1 ) | tee "$LOG"
"$PY" "$ROOT/scripts/simple_check.py" --root "$ROOT" ctest_budget "$LOG" --budget 60 --quiet
