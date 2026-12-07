#!/bin/bash
# make_ratestep.sh <dst> <dA_deg> <tau> [Tr=0.5]   (2026-12-05)   env: SRC=<frame base>, T0=<motion start, default 0.1>
# A plate-frame RATE-STEP plunge case (PITCHUP_DESIGN.md §13), cloned from the validated plunge_frame (same mesh,
# same t = 0 state).  Instead of a smootherstep in the incidence x, the RATE xdot is stepped:
#     xdot(t) = (V/Tr) [ s((t-t0)/tau) - s((t-t0-Tr)/tau) ],   V = tan(dA),  s = smootherstep
#     x(t)    = (V/Tr) [ F(t-t0) - F(t-t0-Tr) ],
#     F(u)    = tau X^4 (X^2 - 3X + 2.5), X = u/tau, for 0 <= u <= tau;  u - tau/2 for u > tau;  0 for u < 0.
# During the hold xdot is constant, so the added-mass lift m xdot is a constant and dL/dt = xdot0 A_c(t - t0).
# The coded block appears TWICE (freestream in 0/U, frame velocity in constant/fvModels); both are written from
# one template and checked equal.  "const scalar Tp = Tr + tau" is the duration of the motion: run_plunge.sh
# reads it and ends its first (fine-dt) phase at t0 + Tp + 0.5.
set -e
SRC=${SRC:-$(dirname $(readlink -f $0))/plunge_frame}   # SRC=<frame base> for another mesh (make_frame_base.sh)
DST=$1; DA=$2; TAU=$3; TR=${4:-0.5}; T0=${T0:-0.1}   # T0=<motion start> (default 0.1; 2026-12-07)
[ -n "$TAU" ] || { echo "usage: $0 <dst> <dA_deg> <tau> [Tr]"; exit 1; }
[ -e "$DST" ] && { echo "$DST exists"; exit 1; }
TP=$(awk -v a=$TR -v b=$TAU 'BEGIN{printf "%.10g", a + b}')
mkdir -p $DST; cp -r $SRC/0 $SRC/constant $SRC/system $DST/
python3 - "$DST" "$DA" "$TAU" "$TR" "$TP" "$T0" <<'PY'
import sys, re
dst, da, tau, tr, tp, t0 = sys.argv[1:]
body = lambda comp: f'''
            const scalar V  = tan({da}*3.14159265358979324/180);   // U*tan(dA), dA = {da} deg  (RATE STEP)
            const scalar Tp = {tp}, t0 = {t0};   // Tp = Tr + tau: duration of the motion
            const scalar tau = {tau}, Tr = {tr};
            auto F = [&](const scalar u) -> scalar
            {{
                if (u <= 0) return 0;
                if (u >= tau) return u - 0.5*tau;
                const scalar X = u/tau;
                return tau*X*X*X*X*(X*X - 3*X + 2.5);                // integral of smootherstep
            }};
            const scalar w = V/Tr*(F(x - t0) - F(x - t0 - Tr));
            return vector({comp}, w, 0);
'''
for f, comp in ((dst + '/0/U', '1'), (dst + '/constant/fvModels', '0')):
    s = open(f).read()
    pat = re.compile(r'(#\{)\s*const scalar V .*?return vector\([01], V\*s, 0\);\s*(#\};)', re.S)
    assert len(pat.findall(s)) == 1, f
    s = pat.sub(lambda m: m.group(1) + body(comp) + '        ' + m.group(2), s)
    open(f, 'w').write(s)
PY
a=$(grep -h "const scalar V \|const scalar Tp\|const scalar tau\|scalar w " $DST/0/U | tr -s ' ')
b=$(grep -h "const scalar V \|const scalar Tp\|const scalar tau\|scalar w " $DST/constant/fvModels | tr -s ' ')
[ "$a" = "$b" ] && echo "$a" | grep -q "tan($DA\*" && echo "$a" | grep -q "tau = $TAU," || { echo "PARAMETER MISMATCH"; echo "$a"; echo "$b"; exit 1; }
# 12 digits in the force files (dL/dt per step is ~1e-6 of an O(0.03) lift); times like 0.1000125 need 9.
sed -i -e 's/^writePrecision .*/writePrecision  12;/' -e 's/^timePrecision .*/timePrecision   9;/' $DST/system/controlDict
echo "$DST: dA $DA deg, tau $TAU, Tr $TR (motion starts t0 = $T0, ends t = $(awk -v p=$TP -v t=$T0 'BEGIN{print t+p}'))"; echo "$a"
