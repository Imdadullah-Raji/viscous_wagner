#!/bin/bash
# Local series (2026-12-06), LINEAR_RANGE_DESIGN.md phase 1: T_p = 0.1 ramps at 8, 4, 2 deg, 6 ranks, one after another.
# Default run_plunge.sh dt schedule = that of the 0.5 deg reference (5e-4 to 0.7, 1e-3 to 2, 2.5e-3 to 40).
# Snapshots every 0.05 in the ramp phase, every 2 in the hold (writes do not change the solution).
cd $(dirname $(readlink -f $0))
R=../run_plunge.sh; B=/opt/openfoam14/etc/bashrc
for c in plunge_da8_Tp0.1 plunge_da4_Tp0.1 plunge_da2_Tp0.1; do
  echo "$(date '+%F %T')  START $c"
  WI1=0.05 WI=2 $R $B 6 $c 40 || { echo "$(date '+%F %T')  SERIES STOPPED at $c"; exit 1; }
  touch $c/DONE
done
echo "$(date '+%F %T')  SERIES COMPLETE"
