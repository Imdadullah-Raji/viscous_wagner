#!/bin/bash
# check_B.sh ($HOST_B ztp_re400, 2026-12-25, user: "run the checks on 400 on the idle machines"):
# builds and runs the Re 400 hold dt check (plunge half) HR0.5-dt2 and the splice check PS0.01-x50-monchk (Re 300 recipe).
cd "$(dirname "$(readlink -f "$0")")" || exit 1
echo $$ > check_B.pid
say() { echo "$(date '+%F %T')  $*"; }
B=/opt/openfoam14/etc/bashrc
grep -q "CHAIN COMPLETE" chain_B.log || { say "Re 400 chain not complete: nothing started"; exit 1; }
# HR0.5-dt2: copy of HR0.5 (0, constant, system, freestreamValue.coded, processor*/{0,constant,2}); t 2 -> 4 at dt 6.25e-4
C=HR0.5-dt2
if [ ! -d $C ]; then
  mkdir $C && cp -a HR0.5/{0,constant,system,freestreamValue.coded} $C/ || exit 1
  for p in HR0.5/processor*; do q=$C/$(basename $p); mkdir $q && cp -a $p/{0,constant,2} $q/ || exit 1; done
  say "built $C"
fi
say "START $C (t 2 -> 4, dt 6.25e-4)"
PHASES="6.25e-4:4:1:2" ./run_plunge.sh $B 8 $C 40 > $C.run.log 2>&1 < /dev/null && say "DONE $C" || say "FAILED $C"
# PS0.01-x50-monchk: PS0.01-x50 state t = 0.65 with the mover ON (stage-A dynamicMeshDict, unrotated constant points)
C=PS0.01-x50-monchk
if [ ! -d $C ]; then
  mkdir $C && cp -a PS0.01-x50/{0,system} $C/ && cp -a PS0.01-x50/constant $C/ || exit 1
  mv $C/constant/dynamicMeshDict.stageA $C/constant/dynamicMeshDict || exit 1
  for p in PS0.01-x50/processor*; do q=$C/$(basename $p); mkdir $q && cp -a $p/{constant,0.65} $q/ || exit 1
    mv $q/constant/polyMesh/points.unrotated $q/constant/polyMesh/points || exit 1; done
  say "built $C"
fi
say "START $C (t 0.65 -> 0.70, mover on)"
PHASES="5e-5:0.7:0.05:0.65" ./run_plunge.sh $B 8 $C 40 > $C.run.log 2>&1 < /dev/null && say "DONE $C" || say "FAILED $C"
say "Re 400 $HOST_B CHECKS DONE"
