#!/bin/bash
# Local series (2026-10-25): the plunge cases of PITCHUP_DESIGN.md §6 that run here, one after another, 6 ranks.
# T_end 40 (tail fit of the colab T_p = 0.1 run: algebraic ~1/t, t = 20 leaves ~1.2% of the step).
# Ramp dt = T_p/200 capped at 5e-4; field snapshots every 0.05 through the ramp phase, every 2 in the hold.
cd $(dirname $(readlink -f $0))
R=../run_plunge.sh; B=/opt/openfoam14/etc/bashrc
for spec in "plunge_da0.5_Tp0.05 2.5e-4" "plunge_da0.5_Tp0.2 5e-4" "plunge_da0.5_Tp0.5 5e-4" "plunge_da0.5_Tp1 5e-4"; do
  set -- $spec
  echo "$(date '+%F %T')  START $1 (ramp dt $2)"
  DT1=$2 WI1=0.05 WI=2 $R $B 6 $1 40 || { echo "$(date '+%F %T')  SERIES STOPPED at $1"; exit 1; }
  touch $1/DONE
done
echo "$(date '+%F %T')  SERIES COMPLETE"
