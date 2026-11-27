#!/bin/bash
# make_harmonic.sh <dst> <dA_deg> <k>   (2026-10-31)
# Plate-frame SINUSOIDAL plunge, cloned from the validated plunge_frame like make_plunge.sh:
#     s(t) = e(t) sin(w (t - t0)),  w = 2k (c = U = 1),  e = smootherstep over one period Te = 2 pi/w from t0 = 0.1
# The test case for analysis/predict_harmonic.py (blind prediction written first).  The coded block appears TWICE --
# freestream (1, V s) in 0/U and the frame velocity (0, V s) in constant/fvModels -- and both are rewritten from one
# template and then checked identical.  "Tp" keeps its name so run_plunge.sh reads the envelope as its first phase:
# the first phase ends at t0 + Te + 0.5.
set -e
SRC=$(dirname $(readlink -f $0))/plunge_frame
DST=$1; DA=$2; K=$3
[ -e "$DST" ] && { echo "$DST exists"; exit 1; }
mkdir -p $DST; cp -r $SRC/0 $SRC/constant $SRC/system $DST/
python3 - "$DST" "$DA" "$K" <<'EOF'
import sys, math, re
dst, da, k = sys.argv[1], sys.argv[2], float(sys.argv[3]); w = 2 * k; te = 2 * math.pi / w
body = (f"            const scalar V  = tan({da}*3.14159265358979324/180);   // U*tan(dA), dA = {da} deg\n"
        f"            const scalar Tp = {te:.15g}, t0 = 0.1;   // Tp = ENVELOPE length = one period (k = {k})\n"
        f"            const scalar w  = {w:.15g};\n"
        f"            const scalar xr = min(max((x - t0)/Tp, 0.0), 1.0);\n"
        f"            const scalar e  = xr*xr*xr*(6*xr*xr - 15*xr + 10);           // smootherstep envelope\n"
        f"            const scalar s  = (x > t0) ? e*sin(w*(x - t0)) : 0.0;         // enveloped sinusoid\n")
pat = re.compile(r"            const scalar V  = .*?// smootherstep\n", re.S)
for f in (dst + '/0/U', dst + '/constant/fvModels'):
    s = open(f).read(); assert len(pat.findall(s)) == 1, f; open(f, 'w').write(pat.sub(body, s))
    if f.endswith('U'):
        s = open(f).read().replace("PLATE FRAME (PITCHUP_DESIGN.md): the freestream turns, (1, V*s(t)).",
                                   "PLATE FRAME, SINUSOIDAL plunge (make_harmonic.sh): freestream (1, V*s(t)).")
        open(f, 'w').write(s)
EOF
a=$(grep -h "const scalar" $DST/0/U | tr -s ' '); b=$(grep -h "const scalar" $DST/constant/fvModels | tr -s ' ')
[ "$a" = "$b" ] && echo "$a" | grep -q "sin(w\*(x - t0))" && echo "$a" | grep -q "tan($DA\*" || { echo "PARAMETER MISMATCH"; echo "$a"; echo "$b"; exit 1; }
echo "$DST: dA $DA deg, k $K"; echo "$a"
