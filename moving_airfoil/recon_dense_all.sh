#!/bin/bash
# 2026-12-26: reconstruct the dense windows of Re 200/300/400 HS0.01 and PS0.01-x50 (all six in parallel).
D=/home/raji/Research/Thesis/moving_airfoil
for r in 200 300 400; do
  $D/recon_dense.sh $D/re$r/HS0.01 1 > $D/re$r/recon_dense_HS0.01.log 2>&1 &
  $D/recon_dense.sh $D/re$r/results_B/PS0.01-x50 0 > $D/re$r/recon_dense_PS0.01-x50.log 2>&1 &
done
wait; echo ALLDONE
