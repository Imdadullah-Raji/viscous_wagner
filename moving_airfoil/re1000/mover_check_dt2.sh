#!/bin/bash
# mover-off check, half step: from PR0.5-x50 t=1.1, dt 2.5e-4 to 1.3, mover OFF then ON. 8 ranks oversubscribed.
cd "$(dirname "$(readlink -f "$0")")" || exit 1
export MPIRUN="mpirun --oversubscribe"; B=/opt/openfoam14/etc/bashrc
echo "$(date '+%F %T')  START mover OFF dt 2.5e-4 1.1->1.3"
PHASES="2.5e-4:1.3" ./run_plunge.sh $B 8 PR0.5-x50-moffchk-dt2 40 || { echo FAILED off; exit 1; }
echo "$(date '+%F %T')  START mover ON dt 2.5e-4 1.1->1.3"
PHASES="2.5e-4:1.3" ./run_plunge.sh $B 8 PR0.5-x50-monchk-dt2 40 || { echo FAILED on; exit 1; }
echo "$(date '+%F %T')  SERIES COMPLETE"
