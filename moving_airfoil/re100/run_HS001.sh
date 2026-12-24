#!/bin/bash
# Re 100 HS0.01 pilot: dt 5e-5 (tau/200) to 1.11, writes every 0.05, 6 ranks (case decomposed by decompose_coded.sh).
cd "$(dirname "$(readlink -f "$0")")" || exit 1
echo "$(date '+%F %T')  START HS0.01"
DT1=5e-5 WI1=0.05 ./run_plunge.sh /opt/openfoam14/etc/bashrc 6 HS0.01 1.11 > HS0.01.run.log 2>&1 && touch HS0.01/DONE
tail -2 HS0.01.run.log; echo "$(date '+%F %T')  END HS0.01"
