#!/bin/bash
# wait for the correctPhi-yes bench (pid $(cat bench.pid)), then run the correctPhi-no bench over the same 600 steps
P=$(cat bench.pid); while kill -0 $P 2>/dev/null; do sleep 30; done
cd /home/raji/Research/Thesis/moving_airfoil && PHASES="5e-4:0.3:0.3" ./run_plunge.sh /opt/openfoam14/etc/bashrc 6 pitch/pitch_mid_da0.5_Tp1_bench_noCP 0.3
