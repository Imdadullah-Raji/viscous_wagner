#!/bin/bash
# decompose_coded.sh <case> <np>   (2026-10-25)
# decomposePar (v14) SEGFAULTS in the destructor of a coded Function1 inside a boundary condition, right after
# writing that field, so every field after it (phi among them) is never decomposed.  Work-around:
#   1. stash the coded freestreamValue block of 0/U and replace it by its t = 0 value (uniform (1 0 0));
#   2. decompose normally (U, p, phi, ...);
#   3. write the coded block back into 0/U and into every processor*/0/U (foamDictionary -set).
# Valid because the coded freestream equals (1 0 0) until the ramp starts at t0 > 0.
set -e
cd "$1"; NP=$2
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
E=boundaryField/farfield/freestreamValue
foamDictionary -entry $E 0/U > freestreamValue.coded       # the coded block, as text
python3 - <<'PY'
s=open('0/U').read(); i=s.index('farfield'); j=s.index('freestreamValue',i)
depth=0; k=s.index('{',j)
for m in range(k,len(s)):
    depth += (s[m]=='{') - (s[m]=='}')
    if depth==0: break
open('U.coded.stash','w').write(s)
open('0/U','w').write(s[:j]+'freestreamValue uniform (1 0 0);'+s[m+1:])
PY
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains  $NP;/" system/decomposeParDict
rm -rf processor*
decomposePar -force > log.decomposePar 2>&1
mv U.coded.stash 0/U        # stash kept OUTSIDE 0/: decomposePar decomposes every file in 0/
VAL=$(sed '1s/^freestreamValue//' freestreamValue.coded)
for p in processor*; do foamDictionary -entry $E -set "$VAL" $p/0/U > /dev/null; done
for p in processor0 processor$((NP-1)); do echo "$p: $(ls $p/0 | tr '\n' ' ')  freestream type: $(foamDictionary -entry $E/type $p/0/U)"; done
