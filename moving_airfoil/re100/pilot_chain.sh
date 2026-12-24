#!/bin/bash
# Re 100 pilot chain (2026-12-17): wait for the 0 deg steady case, build the plate-frame base (nu reset to 1e-2) and
# the rate-step case HS0.01 (tau 0.01, Tr 0.5, dA 0.5, t0 0.1); wait for the two 2 deg static pilots to free the cores;
# run HS0.01 to t = 1.11 at dt 5e-5 (tau/200, as Re 500/1000), writes every 0.05, 6 ranks.
cd "$(dirname "$(readlink -f "$0")")" || exit 1
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
Z=/home/raji/Research/Thesis/static_airfoil/zero_thickness_plate/ell_re_scaling
log(){ echo "$(date '+%F %T')  $*"; }
while kill -0 15737 2>/dev/null; do sleep 60; done
S=$Z/steady_re100/steady_aoa0
grep -qa "^End" $S/log.steady || { log "0 deg steady did not end cleanly, STOP"; exit 1; }
log "0 deg steady done: $(grep -a '^Time =' $S/log.steady | tail -1)"
../make_frame_base.sh $S frame_base
sed -i 's/^nu .*/nu  1.000000000e-02 [m^2\/s];/' frame_base/constant/physicalProperties
grep -q "^nu  1.000000000e-02" frame_base/constant/physicalProperties || { log "nu reset FAILED, STOP"; exit 1; }
log "frame_base: $(grep '^nu' frame_base/constant/physicalProperties)"
SRC=$PWD/frame_base ../make_ratestep.sh HS0.01 0.5 0.01 0.5 || { log "make_ratestep FAILED"; exit 1; }
grep -q "^nu  1.000000000e-02" HS0.01/constant/physicalProperties || { log "HS0.01 nu wrong, STOP"; exit 1; }
./decompose_coded.sh HS0.01 6 > /dev/null || { log "decompose FAILED"; exit 1; }   # added after the 00:24 failure
for p in 15738 15739; do while kill -0 $p 2>/dev/null; do sleep 60; done; done
log "static pilots ended; START HS0.01"
DT1=5e-5 WI1=0.05 ./run_plunge.sh /opt/openfoam14/etc/bashrc 6 HS0.01 1.11 > HS0.01.run.log 2>&1 && touch HS0.01/DONE
tail -2 HS0.01.run.log; log "END HS0.01"
