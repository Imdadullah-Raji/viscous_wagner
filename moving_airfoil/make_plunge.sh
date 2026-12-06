#!/bin/bash
# make_plunge.sh <dst> <dA_deg> <T_p>   (2026-10-25)
# A plate-frame plunge case (PITCHUP_DESIGN.md §11) cloned from the validated plunge_frame (dA 0.5 deg,
# T_p 0.1): same mesh, same t = 0 state, only the two coded constants changed.  They appear TWICE -- the
# freestream in 0/U and the frame acceleration in constant/fvModels -- and must agree, so both are rewritten
# from one sed and then checked against each other.
set -e
SRC=${SRC:-$(dirname $(readlink -f $0))/plunge_frame}   # SRC=<frame base> for another mesh (make_frame_base.sh)
DST=$1; DA=$2; TP=$3
[ -e "$DST" ] && { echo "$DST exists"; exit 1; }
mkdir -p $DST; cp -r $SRC/0 $SRC/constant $SRC/system $DST/
for f in $DST/0/U $DST/constant/fvModels; do
  sed -i -e "s|tan(0.5\*3.14159265358979324/180);   // U\*tan(dA), dA = 0.5 deg|tan($DA*3.14159265358979324/180);   // U*tan(dA), dA = $DA deg|" \
         -e "s|const scalar Tp = 0.1, t0 = 0.1;|const scalar Tp = $TP, t0 = 0.1;|" $f
done
a=$(grep -h "const scalar V \|const scalar Tp" $DST/0/U | tr -s ' ')
b=$(grep -h "const scalar V \|const scalar Tp" $DST/constant/fvModels | tr -s ' ')
[ "$a" = "$b" ] && echo "$a" | grep -q "tan($DA\*" && echo "$a" | grep -q "Tp = $TP," || { echo "PARAMETER MISMATCH"; echo "$a"; echo "$b"; exit 1; }
echo "$DST: dA $DA deg, T_p $TP"; echo "$a"
