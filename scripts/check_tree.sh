#!/usr/bin/env bash
# scripts/check_tree.sh -- the static gate: every check that needs no compiler, in seconds.
#
#     scripts/check_tree.sh [PYTHON]        (default: python3 if 3.7+, else the newest usable python3.N)
#
# Runs, and fails on the first that fails:
#   test_align_fortran_decls.py   the declaration formatter's own tests
#   test_build_scripts.py         build order, options and error propagation
#   test_probe_entity_users.py    the compiler probe's type lookup
#   house/check.py all            the checks shared with XEMA and mlx-fortran (scripts/house/) and SIMPLE's own
#                                 (scripts/checks/); --list names them, scripts/simple_check.py is the same by hand
# Warn about untracked sources, then run test_autodetect_gcc.py with stand-in drivers.
# Missing CMake leaves just that suite untested (status 2). A failed check returns 1.
# Builds run this before compilation, standalone fast gates before tests, and CI on every push.
. "$(dirname "$0")/house/gate.sh"
gate_start "$@"
gate_run -m unittest discover -s scripts/tests -p test_align_fortran_decls.py
gate_run -m unittest discover -s scripts/tests -p test_build_scripts.py
gate_run -m unittest discover -s scripts/tests -p test_probe_entity_users.py
gate_run scripts/house/check.py all
gate_untracked src production
if ! command -v cmake >/dev/null 2>&1; then
    echo "check_tree: NOT RUN: cmake is required for the compiler selection tests" >&2
    exit 2
fi
gate_run -m unittest discover -s scripts/tests -p test_autodetect_gcc.py
gate_end
