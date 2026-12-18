#!/bin/bash
# mover-off check: PR0.5-x50 from t=1.1 (plate at rest since t=0.6), 8 ranks oversubscribed (same decomposition as cfd-test).
cd "$(dirname "$(readlink -f "$0")")" || exit 1
export MPIRUN="mpirun --oversubscribe"; B=/opt/openfoam14/etc/bashrc
echo "$(date '+%F %T')  START mover OFF 1.1->1.3"
PHASES="5e-4:1.3" ./run_plunge.sh $B 8 PR0.5-x50-moffchk 40 || { echo FAILED off; exit 1; }
echo "$(date '+%F %T')  START mover ON control 1.1->1.13"
PHASES="5e-4:1.13" ./run_plunge.sh $B 8 PR0.5-x50-monchk 40 || { echo FAILED on; exit 1; }
echo "$(date '+%F %T')  SERIES COMPLETE"
