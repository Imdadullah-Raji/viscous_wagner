#!/bin/bash
# 2026-12-30: collaborator's dense restarts, local, one case at a time.
cd /home/raji/Research/Thesis/moving_airfoil
for c in ratestep/rs_da0.5_tau0.005_w0.0025 ratestep/rs_da0.5_tau0.01_W2_w0.0025 re100/HS0.01_w0.0025; do
  echo "$(date '+%F %T')  BEGIN $c"
  $c/run_restart.sh > $c/run_restart.log 2>&1
  tail -1 $c/run_restart.log | grep -q COMPLETE || { echo "$(date '+%F %T')  STOP: $c failed"; exit 1; }
  echo "$(date '+%F %T')  DONE $c"
done
echo "$(date '+%F %T')  ALL DONE"
