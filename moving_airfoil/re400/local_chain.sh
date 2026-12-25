#!/bin/bash
# Re 400 local chain (2026-12-24): plunge rate steps (HS0.01 with dense writes 0.0025 on [0.1, 0.6]), then the static sweep
# extension 6000 -> 12000 it (6 ranks, one angle at a time).
cd "$(dirname "$(readlink -f "$0")")" || exit 1
./chain.sh 6 plunge:HS0.01:5e-5/0.1/0.05,5e-5/0.6/0.0025/0.1,5e-5/1.11/0.05/0.6 \
             plunge:HS0.005:2.5e-5/1.105/0.05 plunge:HS0.02:1e-4/1.12/0.05 || exit 1
Z=/home/raji/Research/Thesis/static_airfoil/zero_thickness_plate
cd $Z && ./extend_case.sh 12000 $(ls -d ell_re_scaling/steady_re400/steady_aoa* | grep -v "aoa0$\|build.log") \
  && ./run_batch.sh /opt/openfoam14/etc/bashrc 6 ell_re_scaling/steady_re400
