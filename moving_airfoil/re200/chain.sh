#!/bin/bash
# chain.sh <np> <item> [<item> ...]   (2026-12-24, Re 200+ campaign)
# Runs items one after another, stopping at the first failure.  Item forms:
#   plunge:<case>:<PHASES with , between phases>          -> series.sh (run_plunge.sh)
#   pitch:<case>:<stageA PHASES>:<stageB PHASES>          -> pitch_chain.sh  (PHASES use , between phases; ; is not used)
# Phase fields inside PHASES use '/' instead of ':' here, e.g. plunge:HR1:2.5e-4/1.6,5e-4/2,1.25e-3/40/2/2
cd "$(dirname "$(readlink -f "$0")")" || exit 1
NP=$1; shift
say() { echo "$(date '+%F %T')  $*"; }
for it in "$@"; do
  IFS=: read -r kind C A B <<< "$it"; A=${A//\//:}; B=${B//\//:}
  if [ "$kind" = plunge ]; then
    ./series.sh $NP "$C:$A" > $C.series.log 2>&1 && grep -q "SERIES COMPLETE" $C.series.log || { say "FAILED $C"; exit 1; }
  else
    ./pitch_chain.sh $NP $C "$A" "$B" > $C.chain.log 2>&1 && grep -q "SERIES COMPLETE" $C.chain.log || { say "FAILED $C"; exit 1; }
  fi
  say "DONE $C"
done
say "CHAIN COMPLETE"
