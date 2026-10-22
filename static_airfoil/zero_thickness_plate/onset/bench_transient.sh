#!/bin/bash
# bench_transient.sh <aoa> <steadyCase> [np]  -- cost of a transient run on the zero-thickness plate (E800, Re 500)
# 2026-10-21: before measuring the shedding onset by perturbation decay rates (the NACA0012 method,
# run_marginal.sh + eigenvalue.py), measure what a transient run costs on this mesh, whose tip cells are
# 1.5e-5 c.  Builds a TRANSIENT case with make_case.sh (baffles, same mesh, same angle), drops in the
# converged steady U, p and phi (so it starts AT the fixed point with a consistent flux), then runs 100
# steps at each of dt = 4e-5, 2e-4, 1e-3 and reports max/mean Courant, s/step and the C_L departure from
# the steady value (a quiet start should not move it).
set -e
cd "$(dirname "$0")/.." || exit 1          # zero_thickness_plate/
A=$1; S=$2; NP=${3:-6}
C=onset/bench_a$A
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
TS=$(ls -d $S/[0-9]* | xargs -n1 basename | sort -g | tail -1)
CLS=$(awk 'END{print $4}' $(ls -d $S/postProcessing/forceCoeffs/*/ | tail -1)/forceCoeffs.dat)
rm -rf $C
( cd .. && BAFFLES=$PWD/zero_thickness_plate/createBafflesDict ./make_case.sh zero_thickness_plate/$C 500 $A \
      zero_thickness_plate/meshes/ell_nnu800_nmu210_re500.msh > zero_thickness_plate/$C.build.log 2>&1 )
grep -q "Mesh OK" $C/log.checkMesh || { echo "ABORT: checkMesh"; exit 1; }
for F in U p phi; do cp $S/$TS/$F $C/0/$F; done
sed -i "s/^writePrecision .*/writePrecision  12;/" $C/system/controlDict
( cd $C && decomposePar -force > log.decomposePar 2>&1 )
echo "steady base $S @ $TS, C_L_steady = $CLS, $NP ranks"
T=0
for DT in 4e-5 2e-4 1e-3; do
  T1=$(awk -v t=$T -v d=$DT 'BEGIN{printf "%.10g", t + 100*d}')
  ( cd $C && sed -i -e 's/^startFrom .*/startFrom       latestTime;/' -e "s/^deltaT .*/deltaT          $DT;/" \
      -e "s/^endTime .*/endTime         $T1;/" -e "s/^writeInterval .*/writeInterval   $T1;/" system/controlDict
    s0=$(date +%s%N); mpirun -np $NP foamRun -parallel > log.bench_$DT 2>&1 || true; s1=$(date +%s%N)
    grep -qa "^End" log.bench_$DT || { echo "dt=$DT FAILED"; tail -3 log.bench_$DT; exit 1; }
    n=$(grep -ac "^Time = " log.bench_$DT)
    co=$(grep -a "^Courant" log.bench_$DT | awk '{m=$6>m?$6:m; s+=$4; k++} END{printf "max %.3f mean %.2e", m, s/k}')
    cl=$(awk 'END{print $4}' $(ls -d postProcessing/forceCoeffs/*/ | tail -1)/forceCoeffs.dat)
    awk -v d=$DT -v n=$n -v e0=$s0 -v e1=$s1 -v co="$co" -v cl=$cl -v cls=$CLS 'BEGIN{
      printf "dt=%-6s %3d steps  Courant %s  %.3f s/step  C_L %.9f (steady %+.2e)\n", d, n, co, (e1-e0)/1e9/n, cl, cl-cls}' )
  T=$T1
done
