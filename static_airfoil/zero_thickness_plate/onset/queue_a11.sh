#!/bin/bash
# queue_a11.sh -- this machine, 2026-10-21: start the 11 deg onset run the moment the 10 deg run ends, so
# the 6 cores are never shared.
cd "$(dirname "$0")" || exit 1
until grep -q "ONSET RUN COMPLETE\|FAILED" run_a10.log 2>/dev/null; do sleep 60; done
./run_onset_chunks.sh /opt/openfoam14/etc/bashrc 6 marg_a11 > run_a11.log 2>&1
