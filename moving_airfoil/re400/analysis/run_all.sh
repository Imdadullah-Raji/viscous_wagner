#!/bin/bash
# run_all.sh (2026-12-26): crossconv -> 5-ramp deconvolution -> early A -> pitch B rate step (spliced) -> final kernels -> figure
cd "$(dirname "$(readlink -f "$0")")" || exit 1
RE=$(basename $(dirname $PWD)); RE=${RE#re}
say() { echo "$(date '+%F %T')  $*"; }
python3 crossconv_re$RE.py > crossconv_re${RE}_$(date +%F).txt 2>&1 && say "crossconv done" || { say "crossconv FAILED"; exit 1; }
python3 deconv5_re$RE.py > deconv5_re$RE.log 2>&1 && say "deconv5 done" || { say "deconv5 FAILED"; exit 1; }
python3 early_A_re$RE.py > early_A_re$RE.log 2>&1 && say "early_A done" || { say "early_A FAILED"; exit 1; }
python3 pitch_B_rs_re$RE.py > pitch_B_rs_re$RE.log 2>&1 && say "pitch_B_rs done" || { say "pitch_B_rs FAILED"; exit 1; }
python3 kernels_final_re$RE.py > kernels_final_re$RE.log 2>&1 && say "kernels_final done" || { say "kernels_final FAILED"; exit 1; }
python3 fig_deconv_5run.py > fig_deconv_5run.log 2>&1 && say "figure done" || say "figure FAILED"
say "ALL DONE"
