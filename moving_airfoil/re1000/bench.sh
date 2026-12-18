#!/bin/bash
# bench.sh (2026-12-14): timing only. dt 1e-3 to 0.099 (idle), then 320 steps at dt 5e-5 through the rate rise (t0 = 0.1, tau = 0.01). Local 6 ranks.
cd "$(dirname "$(readlink -f "$0")")"
for c in HS0.01_bench PS0.01-x50_bench; do
  echo "$(date '+%F %T') START $c"
  PHASES="1e-3:0.099:0.099 5e-5:0.115:0.115" ./run_plunge.sh /opt/openfoam14/etc/bashrc 6 $c 0.115 > $c.run.log 2>&1 || echo "$(date '+%F %T') FAILED $c"
  echo "$(date '+%F %T') DONE $c"
done
