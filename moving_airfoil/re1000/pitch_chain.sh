#!/bin/bash
# pitch_chain.sh <np> <case> <stageA PHASES> <stageB PHASES> [wait_pid [wait_log]]   (2026-12-14, RE1000_DESIGN.md)
# Mid-chord pitch ramp in two stages:
#   A: mover ON (constant/dynamicMeshDict, correctPhi yes) to the end of stageA (t = 2): the twin's schedule.
#   B: mover OFF.  dynamicMeshDict is moved aside; the static mesh then reads the rotated points that stage A wrote
#      in processor*/<tA>/polyMesh/points (latest points instance).  The mesh stopped moving at t0 + T_p < tA.
# Optional wait: start only after <wait_pid> exits, and only if <wait_log> then contains "SERIES COMPLETE"
# (a queue behind another series on the same machine).
# MPIRUN is passed through to run_plunge.sh (cfd-test: MPIRUN="mpirun --oversubscribe").
cd "$(dirname "$(readlink -f "$0")")" || exit 1
NP=$1; C=$2; PA=${3//,/ }; PB=${4//,/ }; WP=$5; WL=$6
B=/opt/openfoam14/etc/bashrc
say() { echo "$(date '+%F %T')  $*"; }
if [ -n "$WP" ]; then
  say "waiting for pid $WP"
  while kill -0 $WP 2>/dev/null; do sleep 60; done
  [ -z "$WL" ] || grep -q "SERIES COMPLETE" "$WL" || { say "$WL has no SERIES COMPLETE: $C NOT started"; exit 1; }
fi
tA=${PA##* }; tA=${tA#*:}; tA=${tA%%:*}           # end time of the last stage-A phase
say "START $C stage A (mover on) PHASES=$PA"
PHASES="$PA" ./run_plunge.sh $B $NP $C 40 > $C.stageA.log 2>&1 || { say "stage A FAILED"; exit 1; }
tail -1 $C.stageA.log
for p in $C/processor*; do
  [ -f $p/$tA/polyMesh/points ] || { say "missing $p/$tA/polyMesh/points: stage B NOT started"; exit 1; }
done
L=$(ls -d $C/processor0/[0-9]* | xargs -n1 basename | sort -g | tail -1)
[ "$L" = "$tA" ] || { say "latest time $L != $tA: stage B NOT started"; exit 1; }
mv $C/constant/dynamicMeshDict $C/constant/dynamicMeshDict.stageA
# Belt and braces: make the rotated points the base mesh too, so whichever points instance is read, it is rotated.
for p in $C/processor*; do
  mv $p/constant/polyMesh/points $p/constant/polyMesh/points.unrotated
  cp -p $p/$tA/polyMesh/points $p/constant/polyMesh/points
done
say "mover OFF: dynamicMeshDict -> dynamicMeshDict.stageA; processor*/constant/polyMesh/points <- t = $tA rotated points (originals: points.unrotated); restart from t = $tA"
say "START $C stage B (static mesh) PHASES=$PB"
PHASES="$PB" ./run_plunge.sh $B $NP $C 40 > $C.stageB.log 2>&1 || { say "stage B FAILED"; exit 1; }
tail -1 $C.stageB.log
say "SERIES COMPLETE"
