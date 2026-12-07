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
# scripts/ctest_budget.py. What is printed is ctest's own report;
# the budget checker is silent when the gate passes within budget and speaks
# only when an entry failed or the run went over budget (Phase 2 of
# doc/refactoring_notes/completed/uniform_test_environment_refactoring.md, 2026-09-22).
# The per-entry timing table is always written beside the log
# (ctest_fast.log.timing.txt), so a suite that grows is visible from build to
# build. Budget overruns only warn; failed entries still fail the gate.
# Exit status is the budget checker's.
#
# Before ctest, the source-boundary/descriptor, registry, FLEX dependency-DAG,
# guide-import, command-line-chain and tester-linkage checks run; a mismatch, multi-unit source, upward dependency or cycle fails
# the gate before any test runs. Source files under src/ and production/ that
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
if command -v nproc >/dev/null 2>&1; then ncpu=$(nproc); else ncpu=$(sysctl -n hw.ncpu); fi
# Round up so the standard three-core GitHub macOS runner gets two workers
# instead of serializing the gate and missing the 60 s wall-time budget.
jobs=$(( (ncpu + 1) / 2 )); [ "$jobs" -lt 1 ] && jobs=1
# The build's interpreter (SIMPLE_PYTHON3, CMakeLists.txt): the python3 on PATH is 3.6 on the Linux build machines.
PY=$(sed -n 's/^SIMPLE_PYTHON3:INTERNAL=//p' "$BUILD/CMakeCache.txt")
[ -x "$PY" ] || { echo "run_fast_gate: no SIMPLE_PYTHON3 in $BUILD/CMakeCache.txt (reconfigure); using python3" >&2; PY=python3; }
"$PY" "$ROOT/scripts/check_test_registry.py" "$ROOT" || exit 1
"$PY" "$ROOT/scripts/check_descr.py" "$ROOT" || exit 1
"$PY" "$ROOT/scripts/check_flex_dag.py" "$ROOT" || exit 1
"$PY" "$ROOT/scripts/check_guide_imports.py" "$ROOT" || exit 1
"$PY" "$ROOT/scripts/check_final_rec_cleanup.py" || exit 1
"$PY" "$ROOT/scripts/check_cli_chain.py" "$ROOT" || exit 1
"$PY" "$ROOT/scripts/check_submodule_linkage.py" "$ROOT" || exit 1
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
"$PY" "$ROOT/scripts/ctest_budget.py" "$LOG" --budget 60 --quiet
