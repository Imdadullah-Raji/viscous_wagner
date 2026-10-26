#!/bin/bash
# bench_colab.sh <case> <nsteps> <np>...   (2026-10-25)
# Per-step cost of the production workload on a new machine: the 12 deg onset case restarted from its t = 80.1
# state (a developed flow, not a start-up transient), static mesh, fixed dt 5e-3, NO field writes.
# References: cfd-test 4 ranks 0.93 s/step, local 6 ranks ~0.5-0.66, $HOST_B 8 ranks ~0.50 (same case type).
# Reports the mean ExecutionTime per step, skipping the first 20 (startup, phi rebuild: this copy has no phi).
cd "$1" || exit 1; N=$2; shift 2
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
E=$(awk -v n=$N 'BEGIN{printf "%.10g", 80.1 + n*5e-3}')
sed -i -e 's/^startFrom .*/startFrom       startTime;/' -e 's/^startTime .*/startTime       80.1;/' \
       -e "s/^endTime .*/endTime         $E;/" -e 's/^deltaT .*/deltaT          5e-3;/' \
       -e 's/^writeControl .*/writeControl    runTime;/' -e 's/^writeInterval .*/writeInterval   1000;/' \
       -e 's/^adjustTimeStep .*/adjustTimeStep  no;/' system/controlDict
for NP in "$@"; do
  rm -rf processor* postProcessing
  sed -i "s/^numberOfSubdomains .*/numberOfSubdomains  $NP;/" system/decomposeParDict
  decomposePar -force -time 80.1 > log.decompose_$NP 2>&1
  OVS=; [ $NP -gt $(lscpu -p=core | grep -v '^#' | sort -u | wc -l) ] && OVS=--oversubscribe
  mpirun --allow-run-as-root $OVS -np $NP foamRun -parallel > log.bench_$NP 2>&1
  grep -qa "^End" log.bench_$NP || { echo "np=$NP FAILED"; tail -5 log.bench_$NP; continue; }
  grep -a "^ExecutionTime" log.bench_$NP | awk -v np=$NP 'NR==20{a=$3;n=NR} {b=$3;m=NR} END{printf "np=%d  %d steps  %.3f s/step (mean of steps 21-%d)\n", np, m, (b-a)/(m-n), m}'
  grep -a "^Courant" log.bench_$NP | awk '{m=$NF>m?$NF:m} END{print "   max Co", m}'
done
echo BENCH DONE
