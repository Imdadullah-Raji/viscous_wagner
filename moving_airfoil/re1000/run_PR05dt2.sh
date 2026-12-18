#!/bin/bash
# check T, pitch half: PR0.5-x50 from t = 2 (frozen rotated mesh, mover off), hold dt 6.25e-4 to t = 6.
# 8 ranks oversubscribed = cfd-test's decomposition of the production run.
cd "$(dirname "$(readlink -f "$0")")" || exit 1
export MPIRUN="mpirun --oversubscribe"
echo "$(date '+%F %T')  START PR0.5-x50-dt2 PHASES=6.25e-4:6:2:2"
PHASES="6.25e-4:6:2:2" ./run_plunge.sh /opt/openfoam14/etc/bashrc 8 PR0.5-x50-dt2 40 || { echo "$(date '+%F %T')  FAILED"; exit 1; }
echo "$(date '+%F %T')  SERIES COMPLETE"
