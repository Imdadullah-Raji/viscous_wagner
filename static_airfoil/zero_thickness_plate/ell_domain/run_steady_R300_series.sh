#!/bin/bash
# R = 300 steady pair (2026-12-06): 0 deg (plunge-frame base) then 0.5 deg (L_inf), 8 ranks each, one after the other.
cd $(dirname $(readlink -f $0))
for c in steady_aoa0_R300 steady_aoa0.5_R300; do ./run_steady_cfdtest.sh $c 8 || exit 1; done
echo "$(date '+%F %T') R300 STEADY SERIES COMPLETE"
