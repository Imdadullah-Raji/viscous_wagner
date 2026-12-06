#!/bin/bash
# run_steady_cfdtest.sh <case> <np>: SIMPLE 0 deg base flow for the domain-size study (R = 100, 2026-12-06).
# 10000 production iterations from the mapped E800 solution -- the same (untightened) stage as plunge_frame's base.
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
HERE=$(cd "$(dirname "$0")" && pwd); C=$1; NP=$2
cd $HERE/$C || exit 1
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains  $NP;/" system/decomposeParDict
[ -d processor0 ] || decomposePar > log.decomposePar 2>&1
mpirun --oversubscribe -np $NP foamRun -parallel > log.steady 2>&1 || { echo "$(date '+%F %T') $C FAILED"; exit 1; }
reconstructPar -latestTime > log.reconstructPar 2>&1
echo "$(date '+%F %T') $C DONE  $(ls -d [0-9]* | sort -g | tail -1)"; touch DONE
