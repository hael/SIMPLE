# shellcheck shell=bash
# scripts/house/gate.sh -- the frame of the static gate, scripts/check_tree.sh: the same in SIMPLE, XEMA and
# mlx-fortran. Each repository's check_tree.sh sources it and lists its own checks:
#
#     . "$(dirname "$0")/house/gate.sh"
#     gate_start "$@"                   [PYTHON]: the interpreter; by default python3 when it is 3.7 or newer, else the
#                                       newest python3.N on PATH
#     gate_run scripts/<check>.py ...   one check: the last line of its standard output, or all it printed and the end
#                                       of the gate if it fails
#     gate_untracked src production     warn, never fail, about sources there that git does not track
#     gate_end
#
# Status of the gate: 0 every check passed, 1 a rule is broken, 2 it could not run (no Python 3.7 or newer).
set -u
GATE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

gate_python() {
    "$1" -c 'import sys; sys.exit(sys.version_info < (3, 7))' > /dev/null 2>&1
}

gate_start() {
    local c d
    cd "$GATE_ROOT" || exit 2
    GATE_PY=""
    if [ $# -gt 0 ]; then
        gate_python "$1" && GATE_PY="$1"
    else
        for c in python3 $(IFS=:; for d in $PATH; do ls "$d" 2>/dev/null; done | grep -E '^python3\.[0-9]+$' | sort -u -t. -k2,2nr); do
            if gate_python "$c"; then GATE_PY="$c"; break; fi
        done
    fi
    if [ -z "$GATE_PY" ]; then
        echo "check_tree: NOT RUN: ${1:-PATH} has no Python 3.7 or newer" >&2
        exit 2
    fi
    GATE_OUT=$(mktemp "${TMPDIR:-/tmp}/check_tree.XXXXXX") || exit 2
    trap 'rm -f "$GATE_OUT" "$GATE_OUT.err"' EXIT
}

# -I: nothing of the caller's environment or directory is imported; -B: no bytecode is written into the tree
gate_run() {
    if ! "$GATE_PY" -I -B "$@" > "$GATE_OUT" 2> "$GATE_OUT.err"; then
        cat "$GATE_OUT" "$GATE_OUT.err"
        echo "check_tree: FAILED: $*"
        exit 1
    fi
    tail -n 1 "$GATE_OUT"
}

# the builds glob their sources, so an untracked file compiles here and is missing from a commit
gate_untracked() {
    local files
    git --no-optional-locks rev-parse --is-inside-work-tree > /dev/null 2>&1 || return 0
    files=$(git --no-optional-locks ls-files --others --exclude-standard -- "$@" | grep -E '\.([Ff](90|08)|inc|c|cpp|h|hpp)$')
    [ -n "$files" ] || return 0
    echo "check_tree: warning: $(echo "$files" | wc -l | tr -d ' ') source file(s) git does not track build here and are missing from a commit:" >&2
    echo "$files" | head -n 20 | sed 's/^/    /' >&2
}

gate_end() {
    echo "check_tree: passed"
}
