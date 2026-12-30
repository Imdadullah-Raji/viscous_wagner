#!/bin/bash
# Restart of rs_da0.5_tau0.01 from its t = 0.1 fields; only change: endTime 0.4, writeInterval 0.0025 (2026-12-22).
cd "$(dirname "$(readlink -f "$0")")"
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
echo "$(date '+%F %T')  START"
mpirun -np 6 foamRun -parallel > log.run_0.4 2>&1
grep -qa "^End" log.run_0.4 && echo "$(date '+%F %T')  COMPLETE" || echo "$(date '+%F %T')  FAILED"
