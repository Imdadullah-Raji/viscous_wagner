#!/bin/bash
# ext_wait.sh -- machine B, 2026-10-20: steady convergence is lost between 9 and 9.5 deg at Re 500 (the
# ascending chain's C_L still wanders by 4.5e-4 to 3.4e-3 over its last 2000 iterations at 9.5-11 deg).
# Continue those four cases 10000 -> 30000 SIMPLE iterations at PRODUCTION tolerances (the question is
# the iteration's behaviour, not a 1e-9 value): slow creep toward a solution would fit a fold (critical
# slowing down), persistent wandering an unstable steady state.  Waits for queue B of B_ext.sh so the
# 8 physical cores are never oversubscribed.
cd "$(dirname "$0")" || exit 1
until grep -q "BATCH COMPLETE: re900" ../ztp_tight/run_ext_b.log 2>/dev/null; do sleep 300; done
./extend_case.sh 30000 re500_ext/steady_aoa9.5 re500_ext/steady_aoa10 re500_ext/steady_aoa10.5 re500_ext/steady_aoa11
ONLY="9.5 10 10.5 11" ./run_batch.sh /opt/openfoam14/etc/bashrc 4 re500_ext
echo "$(date '+%F %T')  FOLD EXTENSION COMPLETE"
