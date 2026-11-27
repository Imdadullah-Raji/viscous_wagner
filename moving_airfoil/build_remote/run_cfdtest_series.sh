#!/bin/bash
# cfd-test series (2026-10-25): the two amplitude-linearity plunges (PITCHUP_DESIGN.md §6), T_p = 0.1, one after
# another, 8 ranks = 4 cores x 2 hyperthreads (benchmark: 0.645 s/step vs 0.926 at 4 ranks).  T_end 40.
cd $(dirname $(readlink -f $0))
R=./run_plunge.sh; B=/opt/openfoam14/etc/bashrc
export MPIRUN="mpirun --oversubscribe"
for c in plunge_da0.25_Tp0.1 plunge_da1_Tp0.1; do
  echo "$(date '+%F %T')  START $c"
  DT1=5e-4 WI1=0.05 WI=2 $R $B 8 $c 40 || { echo "$(date '+%F %T')  SERIES STOPPED at $c"; exit 1; }
  touch $c/DONE
done
echo "$(date '+%F %T')  SERIES COMPLETE"
