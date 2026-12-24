#!/bin/bash
# waits for the PS0.01-x50-monchk run (pid in ../monchk.pid), then reruns the pitch kernel with the mover-on splice
cd "$(dirname "$(readlink -f "$0")")"
while kill -0 $(cat ../monchk.pid) 2>/dev/null; do sleep 60; done
grep -q "PLUNGE RUN COMPLETE" ../PS0.01-x50-monchk.run.log || { echo "$(date '+%F %T') monchk did not complete"; exit 1; }
python3 pitch_B_rs_re200.py > pitch_B_rs_re200.log 2>&1 && python3 kernels_final_re200.py > kernels_final_re200.log 2>&1 && echo "$(date '+%F %T') RERUN DONE (spliced)"
