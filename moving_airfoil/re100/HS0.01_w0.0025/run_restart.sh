#!/bin/bash
# Dense restart from the t = 0.1 per-rank state (2026-12-30): endTime 0.4, writeInterval 0.0025; all else as the source case.
cd "$(dirname "$(readlink -f "$0")")"
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
echo "$(date '+%F %T')  START"
mpirun -np 6 foamRun -parallel > log.run_0.4 2>&1
grep -qa "^End" log.run_0.4 && echo "$(date '+%F %T')  COMPLETE" || echo "$(date '+%F %T')  FAILED"
