#!/bin/bash
# run_layout.sh <run dir> <install prefix> <project.simple> [solve3D keys...]
# One solve3D run of the mixed-lanes experiment in a new directory <run dir>, on the build installed at
# <install prefix> (the directory holding bin/), from a copy of <project.simple>.
#   LANES="<GPU lanes> <GPU threads> <CPU lanes> <CPU threads> <endgame yes|no>" in the environment writes the layout
#   file mixed_lanes.txt, which the patched build reads; without LANES the run is an ordinary one (a control).
#   SIMPLE_SEED (default 1) is the run's seed. COREBUSY, if it names the corebusy binary (macOS), records the busy
#   seconds per core kind over the run.
# With a layout give nparts = K x (GPU lanes + CPU lanes), ncunits = GPU lanes + CPU lanes, mlx=yes:
#   LANES="3 5 3 5 no" ./run_layout.sh runs/bgal_g3c3x5_k3 $PREFIX bgal.simple nsample=1500 mskdiam=180 \
#       pgrp=d2 pgrp_start=c1 nparts=18 ncunits=6 nthr=5 mlx=yes
# Leaves in <run dir>: run_info.txt (build, load, command, exit status), solve3D.log, time.txt, the layout file,
# corebusy.txt (macOS), and SIMPLE's own records under <n>_solve3D/.
set -u
[ $# -ge 3 ] || { sed -n 2,13p "$0"; exit 2; }
d=$1; prefix=$(cd "$2" && pwd -P); proj=$(cd "$(dirname "$3")" && pwd -P)/$(basename "$3"); shift 3
[ -e "$d" ] && { echo "exists: $d"; exit 3; }
[ -x "$prefix/bin/simple_exec" ] || { echo "no simple_exec under $prefix/bin"; exit 4; }
[ -f "$proj" ] || { echo "no project $proj"; exit 5; }
mkdir -p "$d" && cd "$d" || exit 1
export SIMPLE_PATH=$prefix SIMPLE_QSYS=local PATH=$prefix/bin:$prefix/scripts:$PATH
unset OMP_NUM_THREADS MLX_ENABLE_TF32 MallocNanoZone
seed=${SIMPLE_SEED:-1}
if [ -n "${LANES:-}" ]; then
    set -- $LANES "$@"
    printf 'gpu_lanes %s\ngpu_nthr %s\ncpu_lanes %s\ncpu_nthr %s\nendgame %s\n' "$1" "$2" "$3" "$4" "$5" > mixed_lanes.txt
    shift 5
fi
cp "$proj" input.simple || exit 6
CMD="simple_exec prg=solve3D projfile=input.simple memreport=yes $*"
load() { uptime | sed 's/.*load averages*: *//'; }
{   which simple_exec; uptime
    [ -f mixed_lanes.txt ] && echo "layout: $(tr '\n' ' ' < mixed_lanes.txt)"
    echo "OMP_PROC_BIND=${OMP_PROC_BIND:-} OMP_PLACES=${OMP_PLACES:-}"
    echo "cmd: SIMPLE_SEED=$seed $CMD"; echo "start $(date '+%F %T') load $(load)"; } > run_info.txt
{ which simple_exec; uptime; } > solve3D.log
[ -x "${COREBUSY:-}" ] && "$COREBUSY" snap busy_start.txt
if /usr/bin/time -l true 2>/dev/null; then     # BSD time (macOS)
    SIMPLE_SEED=$seed /usr/bin/time -l -o time.txt $CMD >> solve3D.log 2>&1; rc=$?
else                                           # GNU time (Linux): the same first line, "<seconds> real"
    SIMPLE_SEED=$seed /usr/bin/time -f '%e real\n%M maximum resident set size (KiB)' -o time.txt $CMD >> solve3D.log 2>&1; rc=$?
fi
if [ -x "${COREBUSY:-}" ]; then
    "$COREBUSY" snap busy_end.txt; "$COREBUSY" diff busy_start.txt busy_end.txt > corebusy.txt
fi
{ echo "end $(date '+%F %T') load $(load) status $rc"; uptime; } >> run_info.txt
exit $rc
