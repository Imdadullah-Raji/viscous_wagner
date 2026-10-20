#!/bin/bash
# B_ext.sh -- 2026-10-20, machine B free for long (the user's go-ahead): finish the tight angles that
# were not converged (report section 11, item 3).  3000 tight iterations proved too few above ~3 deg, so
# 5000 here; the Re 900 0-deg case stopped at 6000 production iterations and gets 6000 tight.  Two 4-rank
# queues = all 8 physical cores; disjoint ONLY lists, so they never touch the same case.
cd "$(dirname "$0")" || exit 1
B=/opt/openfoam14/etc/bashrc
./tighten_case.sh 5000 re500/steady_aoa4.5 re500/steady_aoa4.75 re500/steady_aoa5 re900/steady_aoa0.75 \
                       re900/steady_aoa3 re900/steady_aoa3.25 re900/steady_aoa3.75 re900/steady_aoa4.25 re900/steady_aoa4.5
./tighten_case.sh 6000 re900/steady_aoa0
( ONLY="4.5 4.75 5" ./run_batch.sh $B 4 re500; ONLY="0 0.75" ./run_batch.sh $B 4 re900 ) > run_ext_a.log 2>&1 &
( ONLY="3 3.25 3.75 4.25 4.5" ./run_batch.sh $B 4 re900 ) > run_ext_b.log 2>&1 &
wait
echo "$(date '+%F %T')  EXT COMPLETE"
