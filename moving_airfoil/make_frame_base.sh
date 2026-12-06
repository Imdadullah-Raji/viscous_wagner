#!/bin/bash
# make_frame_base.sh <steadyCase> <dst>   (2026-12-06)
# A plate-frame base like plunge_frame, on ANOTHER mesh: plunge_frame's system/ and constant/ (solver settings,
# acceleration fvModel, force functions), the steady case's mesh, and the steady case's converged U, p, phi (latest
# reconstructed time) as 0/.  The farfield freestreamValue of U is replaced by plunge_frame's coded block, so
# make_ratestep.sh (SRC=<dst>) can rewrite it exactly as for E800.
set -e
HERE=$(dirname $(readlink -f $0)); PF=$HERE/plunge_frame
S=$(readlink -f $1); DST=$2
[ -e "$DST" ] && { echo "$DST exists"; exit 1; }
T=$(ls -d $S/[0-9]* | xargs -n1 basename | sort -g | tail -1); [ "$T" != 0 ] || { echo "no converged time in $S"; exit 1; }
mkdir -p $DST/0; cp -r $PF/system $PF/constant $DST/; rm -rf $DST/constant/polyMesh; cp -r $S/constant/polyMesh $DST/constant/
cp $S/$T/U $S/$T/p $S/$T/phi $DST/0/
python3 - "$PF/0/U" "$DST/0/U" "$PF/0/p" "$DST/0/p" <<'PY'
import sys, re
pfU, dU, pfp, dp = sys.argv[1:]
src = open(pfU).read()
i = src.index('freestreamValue', src.index('farfield')); j = src.index('{', i); depth = 0
for k in range(j, len(src)):
    depth += {'{': 1, '}': -1}.get(src[k], 0)
    if depth == 0: break
block = src[i:k + 1]                                     # freestreamValue { type timeFunction; function { coded } }
s = open(dU).read()
f = s.index('farfield'); m = re.compile(r'freestreamValue\s+uniform\s+\([^)]*\)\s*;').search(s, f)
assert m and m.start() < s.index('}', f), 'farfield freestreamValue not found'
s = s[:m.start()] + block + s[m.end():]
open(dU, 'w').write(s)
# p: the steady farfield must match plunge_frame's (freestreamPressure, freestreamValue uniform 0)
p = open(dp).read(); fp = p.index('farfield'); print('p farfield:', ' '.join(p[fp:p.index('value', fp)].split())[:120])
PY
grep -q "plungeFreestream" $DST/0/U && echo "$DST: mesh $(basename $S), fields from t = $T, coded farfield inserted"
