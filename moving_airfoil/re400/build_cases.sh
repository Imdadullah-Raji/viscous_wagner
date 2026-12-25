#!/bin/bash
# build_cases.sh <Re> <steady 0-deg case>   (2026-12-24, Re 200/300/400 campaign; RE200_DESIGN.md)
# Builds, in the current re<Re>/ folder, the kernel run set from the converged 0-deg steady case:
#   frame_base (nu = 1/Re), HR0.05 HR0.1 HR0.2 HR0.5 HR1 (plunge ramps), HS0.005 HS0.01 HS0.02 (plunge rate steps),
#   PS0.01-x50 (pitch rate step), PR1-x50 PR0.5-x50 (pitch ramps).  Pitch cases = frame_base + the Re 100 edits
#   (inertial farfield (1 0 0), plates movingWallVelocity, no fvModels, controlDict/fvSolution/dynamicMeshDict of Re 100).
set -e
cd "$(dirname "$(readlink -f "$0")")"
RE=$1; S=$2; R100=../re100
NU=$(python3 -c "print('%.9e' % (1.0/$RE))")
../make_frame_base.sh $S frame_base
sed -i "s/^nu .*/nu  $NU [m^2\/s];/" frame_base/constant/physicalProperties
grep -q "^nu  $NU" frame_base/constant/physicalProperties || { echo "nu reset FAILED"; exit 1; }
echo "frame_base: $(grep '^nu' frame_base/constant/physicalProperties)"
for T in 0.05 0.1 0.2 0.5 1; do SRC=$PWD/frame_base ../make_plunge.sh HR$T 0.5 $T > /dev/null; done
for T in 0.005 0.01 0.02; do SRC=$PWD/frame_base ../make_ratestep.sh HS$T 0.5 $T 0.5 > /dev/null; done
for C in PS0.01-x50 PR1-x50 PR0.5-x50; do
  mkdir $C; cp -r frame_base/0 frame_base/constant frame_base/system $C/
  rm $C/constant/fvModels
  cp $R100/$C/system/controlDict $R100/$C/system/fvSolution $C/system/
  cp $R100/$C/constant/dynamicMeshDict $C/constant/
  python3 - $C/0/U <<'PY'
import sys, re
f = sys.argv[1]; s = open(f).read()
i = s.index('farfield'); j = s.index('freestreamValue', i); k = s.index('{', j); d = 0
for m in range(k, len(s)):
    d += (s[m] == '{') - (s[m] == '}')
    if d == 0: break
s = s[:j] + 'freestreamValue uniform (1 0 0);   // INERTIAL frame (pitch by mesh rotation, PITCH_DESIGN.md)' + s[m+1:]
n = s.count('type            noSlip;')
assert n == 2, n
s = s.replace('type            noSlip;', 'type            movingWallVelocity;\n        value           uniform (0 0 0);')
open(f, 'w').write(s)
PY
done
echo "built: $(ls -d HR* HS* PS* PR* | tr '\n' ' ')"
