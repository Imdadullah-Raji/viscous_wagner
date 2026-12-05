#!/bin/bash
# cfd-test series (2026-12-05): rate-step plunges for the early kernel (PITCHUP_DESIGN.md §13), one after another,
# 8 ranks = 4 cores x 2 hyperthreads.  Single fine-dt phase (TEND = T1 = t0 + Tr + tau + 0.5), dt = tau/200.
cd $(dirname $(readlink -f $0))
R=./run_plunge.sh; B=/opt/openfoam14/etc/bashrc
export MPIRUN="mpirun --oversubscribe"
for spec in "rs_da0.5_tau0.005 2.5e-5 1.105" "rs_da1_tau0.01 5e-5 1.11"; do
  set -- $spec
  echo "$(date '+%F %T')  START $1"
  DT1=$2 WI1=0.05 $R $B 8 $1 $3 || { echo "$(date '+%F %T')  SERIES STOPPED at $1"; exit 1; }
  touch $1/DONE
done
echo "$(date '+%F %T')  SERIES COMPLETE"
