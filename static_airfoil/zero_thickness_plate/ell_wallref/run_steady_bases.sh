#!/bin/bash
# run_steady_bases.sh <case> <np>: SIMPLE 0 deg base flow for the mesh-refinement rate steps (2026-12-06):
# 10000 production iterations, then 3000 with fvSolution.tight (tighten_case.sh), reconstruct the last time.
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
HERE=$(cd "$(dirname "$0")" && pwd); C=$1; NP=$2
cd $HERE/$C || exit 1
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains  $NP;/" system/decomposeParDict
[ -d processor0 ] || decomposePar > log.decomposePar 2>&1
mpirun -np $NP foamRun -parallel > log.steady 2>&1 || { echo "$(date '+%F %T') $C FAILED stage 1"; exit 1; }
$HERE/../tighten_case.sh 3000 $HERE/$C
mpirun -np $NP foamRun -parallel > log.steady 2>&1 || { echo "$(date '+%F %T') $C FAILED tight"; exit 1; }
reconstructPar -latestTime > log.reconstructPar 2>&1
echo "$(date '+%F %T') $C DONE  $(ls -d [0-9]* | sort -g | tail -1)"
