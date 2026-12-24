#!/bin/bash
# series.sh <np> <case>:<PHASES> [<case>:<PHASES> ...]   (2026-12-13, Re 1000 ramps)
# Runs the cases one after another with run_plunge.sh; stops at the first failure.
cd "$(dirname "$(readlink -f "$0")")" || exit 1
NP=$1; shift
for spec in "$@"; do
  C=${spec%%:*}; P=${spec#*:}; P=${P//,/ }
  echo "$(date '+%F %T')  START $C  PHASES=$P"
  PHASES="$P" ./run_plunge.sh /opt/openfoam14/etc/bashrc $NP $C 40 > $C.run.log 2>&1 < /dev/null || { echo "$(date '+%F %T')  FAILED $C"; exit 1; }
  echo "$(date '+%F %T')  DONE $C"
done
echo "$(date '+%F %T')  SERIES COMPLETE"
