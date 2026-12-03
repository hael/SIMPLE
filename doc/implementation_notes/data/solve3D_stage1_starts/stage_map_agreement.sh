#!/bin/bash
# Agreement of the stage-N low-pass snapshots of solve3D runs, all pairs, both hands.
# usage: stage_map_agreement.sh <simple_exec> <stage> <smpd> <lp> <mskdiam> <workdir> <run_dir>...
# prints "<run_a> <run_b> <agreement>": the mean FSC over the shells from 80 A to <lp> A after
# docking b onto a (dock_volpair at <lp>), the better of b and its x-mirror.
set -u
S=$1; st=$(printf %02d "$2"); sm=$3; lp=$4; msk=$5; work=$6; shift 6
mkdir -p "$work"; cd "$work" || exit 1
runs=("$@")
for ((i=0; i<${#runs[@]}; i++)); do for ((j=i+1; j<${#runs[@]}; j++)); do
    v1=${runs[$i]}/recvol_state01_stage${st}_lp.mrc
    v2=${runs[$j]}/recvol_state01_stage${st}_lp.mrc
    [ -f "$v1" ] && [ -f "$v2" ] || continue
    "$S" prg=volops vol1="$v2" mirr=x smpd="$sm" outvol=mirr.mrc nthr=8 >/dev/null 2>&1
    best=0
    for src in "$v2" mirr.mrc; do
        "$S" prg=dock_volpair vol1="$v1" vol2="$src" smpd="$sm" lp="$lp" mskdiam="$msk" nthr=16 outvol=docked.mrc >/dev/null 2>&1
        c=$("$S" prg=fsc vol1="$v1" vol2=docked.mrc smpd="$sm" mskdiam="$msk" nthr=8 2>&1 | \
            awk -v lp="$lp" '/RESOLUTION:/{r=$3; c=$6; if(r>=lp && r<=80){s+=c; n++}} END{if(n>0) printf "%.3f", s/n; else print 0}')
        best=$(echo "$c $best" | awk '{print ($1>$2)?$1:$2}')
    done
    echo "$(basename "${runs[$i]}") $(basename "${runs[$j]}") $best"
done; done
