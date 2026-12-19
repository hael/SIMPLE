#!/usr/bin/env bash
# scripts/check_tree.sh -- the static gate: every check that needs no compiler, in seconds.
#
#     scripts/check_tree.sh [PYTHON]        (default: the first Python 3.7 or newer on PATH)
#
# Runs, and fails on the first that fails:
#   test_align_fortran_decls.py   the declaration formatter's own tests
#   test_autodetect_gcc.py        CMake compiler selection with stand-in drivers
#   test_build_scripts.py         build order, options and error propagation
#   test_probe_entity_users.py    the compiler probe's type lookup
#   house/check.py all            the checks shared with XEMA and mlx-fortran (scripts/house/) and SIMPLE's own
#                                 (scripts/checks/); --list names them, scripts/simple_check.py is the same by hand
# then warns about sources git does not track. Builds run this before compilation, standalone fast gates
# before tests, and .github/workflows/static_gate.yml on every push. Status: scripts/house/gate.sh.
. "$(dirname "$0")/house/gate.sh"
gate_start "$@"
gate_run -m unittest discover -s scripts/tests -p test_align_fortran_decls.py
gate_run -m unittest discover -s scripts/tests -p test_autodetect_gcc.py
gate_run -m unittest discover -s scripts/tests -p test_build_scripts.py
gate_run -m unittest discover -s scripts/tests -p test_probe_entity_users.py
gate_run scripts/house/check.py all
gate_untracked src production
gate_end
