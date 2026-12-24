#!/bin/bash
# check T at Re 200 (copied from re100, path edited 2026-12-24): pitch hold (mover off) + plunge twin from t = 2 at dt/2 to t = 4
cd /home/raji/Research/Thesis/moving_airfoil/re200
for C in PR0.5-x50-dt2 HR0.5-dt2; do
  PHASES="6.25e-4:4:1:2" MPIRUN="mpirun --oversubscribe" ./run_plunge.sh /opt/openfoam14/etc/bashrc 8 $C 40 > $C.run.log 2>&1 < /dev/null || exit 1
done
echo DTCHECK COMPLETE
