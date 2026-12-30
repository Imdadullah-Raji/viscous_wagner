#!/bin/bash
# E1120 dense run (2026-12-30): phase 1 t = 0 -> 0.1 (write at 0.1 only), phase 2 0.1 -> 0.4 writing every 0.0025.
# dt = 5e-5 (original E1120 run used 4e-5, which does not divide 0.0025); everything else as rs_da0.5_tau0.01_E1120.
cd "$(dirname "$(readlink -f "$0")")"
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
echo "$(date '+%F %T')  START phase 1"
mpirun -np 8 foamRun -parallel > log.run_0.1 2>&1
grep -qa "^End" log.run_0.1 || { echo "$(date '+%F %T')  FAILED phase 1"; exit 1; }
sed -i -E 's/^endTime\s+[^;]+;/endTime         0.4;/; s/^writeInterval\s+[^;]+;/writeInterval   0.0025;/' system/controlDict
echo "$(date '+%F %T')  START phase 2"
mpirun -np 8 foamRun -parallel > log.run_0.4 2>&1
grep -qa "^End" log.run_0.4 && echo "$(date '+%F %T')  COMPLETE" || echo "$(date '+%F %T')  FAILED"
