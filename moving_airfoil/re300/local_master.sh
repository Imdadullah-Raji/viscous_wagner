#!/bin/bash
# local queue 2026-12-24: Re 200 hold dt check (HR0.5-dt2, PR0.5-x50-dt2, t 2 -> 4), then the Re 300 local chain.
/home/raji/Research/Thesis/moving_airfoil/re200/run_dtcheck.sh > /home/raji/Research/Thesis/moving_airfoil/re200/dtcheck.log 2>&1 || { echo "DTCHECK FAILED"; exit 1; }
echo "$(date '+%F %T') DTCHECK done"
/home/raji/Research/Thesis/moving_airfoil/re300/local_chain.sh
