#!/bin/bash
# resume_one.sh -- machine B, 2026-10-21.  The machine rebooted at ~23:35 on 2026-10-20 and killed two 4-rank
# jobs: B_ext.sh queue A (Re 900 0 and 0.75 deg, tight) and ext_wait.sh (fold extension 10, 10.5, 11 deg).
# The user asked for ONE run at a time, so both resume here as a single 4-rank queue, in that order.
# The dead runs wrote nothing but their force history, so each restarts from its last write (0 deg: 6000,
# 10 deg: 10000).  Their partial postProcessing/forceCoeffs/<start>/ is moved aside FIRST: a restart at the
# same time appends to that same directory and would leave duplicate times in the series (CLAUDE.md).
# DRY=1 only checks and prints.
set -e
cd "$(dirname "$0")/.." || exit 1          # .../raji
B=/opt/openfoam14/etc/bashrc
quarantine() {  # quarantine <case> <startTime>
  local d=$1/postProcessing/forceCoeffs/$2
  [ -d "$d" ] || { echo "  $d: nothing to move"; return; }
  echo "  $d -> $1/postProcessing/forceCoeffs_dead_$2"
  [ -n "$DRY" ] || mv "$d" "$1/postProcessing/forceCoeffs_dead_$2"
}
for c in ztp_tight/re900/steady_aoa0 ztp_fold/re500_ext/steady_aoa10; do
  grep -qa "^End" $c/log.steady && { echo "ABORT: $c has End, not a dead run"; exit 1; }
done
quarantine ztp_tight/re900/steady_aoa0 6000
quarantine ztp_fold/re500_ext/steady_aoa10 10000
[ -n "$DRY" ] && { echo "dry run: nothing started"; exit 0; }
( cd ztp_tight && ONLY="0 0.75" ./run_batch.sh $B 4 re900 )
( cd ztp_fold && ONLY="10 10.5 11" ./run_batch.sh $B 4 re500_ext )
echo "$(date '+%F %T')  RESUME COMPLETE"
