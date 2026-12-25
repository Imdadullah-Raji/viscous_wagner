#!/bin/bash
# check_cfdtest.sh (cfd-test ztp_re400, 2026-12-25, user: "run the checks on 400 on the idle machines"):
# hold dt check (pitch half) PR0.5-x50-dt2: copy of PR0.5-x50 after stage B (mover off), t 2 -> 4 at dt 6.25e-4.
cd "$(dirname "$(readlink -f "$0")")" || exit 1
echo $$ > check_cfdtest.pid
say() { echo "$(date '+%F %T')  $*"; }
B=/opt/openfoam14/etc/bashrc; export MPIRUN="mpirun --oversubscribe"
grep -q "CHAIN COMPLETE" chain_cfdtest.log || { say "Re 400 chain not complete: nothing started"; exit 1; }
C=PR0.5-x50-dt2
if [ ! -d $C ]; then
  mkdir $C && cp -a PR0.5-x50/{0,constant,system} $C/ || exit 1
  for p in PR0.5-x50/processor*; do q=$C/$(basename $p); mkdir $q && cp -a $p/{constant,2} $q/ || exit 1; done
  say "built $C"
fi
say "START $C (t 2 -> 4, dt 6.25e-4, mover off)"
PHASES="6.25e-4:4:1:2" ./run_plunge.sh $B 8 $C 40 > $C.run.log 2>&1 < /dev/null && say "DONE $C" || say "FAILED $C"
say "Re 400 cfd-test CHECKS DONE"
