#!/bin/bash
# HS0.02 (plunge rate step, tau 0.02, Tr 0.5, dA 0.5), Re 500 R20 recipe: dt 1e-4 (tau/200) single phase to 1.12, writes every 0.05. Local 6 ranks.
cd "$(dirname "$(readlink -f "$0")")" || exit 1
echo "$(date '+%F %T')  START HS0.02"
DT1=1e-4 WI1=0.05 ./run_plunge.sh /opt/openfoam14/etc/bashrc 6 HS0.02 1.11 > HS0.02.run.log 2>&1 && touch HS0.02/DONE
tail -2 HS0.02.run.log; echo "$(date '+%F %T')  END HS0.02"
