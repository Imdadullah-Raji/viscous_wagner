#!/bin/bash
# prep_warm.sh <aoa> <srcCase> <srcTime> <np> [<blendCase> <blendTime> <eps>]
# With the blend arguments: U and p = src + eps*(blend - src), both mapped first (marg_a11.5, 2026-10-21:
# src = converged 11 deg, blend = 12 deg at t = 80.1 carrying the growing f = 0.647 mode, eps 0.5: roughly the
# 11.5 deg base flow plus half the mode, so its decay or growth at 11.5 is measured from a known amplitude).
# Re 500 zero-thickness plate, 2026-10-21: a "does it shed, and at what f" run ABOVE the angles where a
# converged steady state exists (15 deg first).  Builds a transient case at <aoa> with make_case.sh (BAFFLES,
# E800) and seeds it with mapFields -consistent from a converged state at a lower angle -- a 1:1 copy, since
# the angle is the freestream direction and the mesh is the same (warm_start.sh).  The case keeps its OWN 0/
# boundary conditions, so the far field is at <aoa>; phi is not mapped (the first pressure solve rebuilds it,
# the dt 4e-5 startup in run_fields.sh absorbs the jolt).  A decomposed srcCase is reconstructed at srcTime
# first: mapFields -parallelSource onto a serial target searches cells instead of copying (12+ min, killed).
set -e
cd "$(dirname "$0")/.." || exit 1          # zero_thickness_plate/
A=$1; S=$2; TS=$3; NP=$4; BS=$5; BT=$6; EPS=$7
C=onset/marg_a$A
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
rm -rf $C
( cd .. && BAFFLES=$PWD/zero_thickness_plate/createBafflesDict ./make_case.sh zero_thickness_plate/$C 500 $A \
      zero_thickness_plate/meshes/ell_nnu800_nmu210_re500.msh > zero_thickness_plate/$C.build.log 2>&1 )
grep -q "Mesh OK" $C/log.checkMesh || { echo "ABORT: checkMesh"; exit 1; }
[ -d $S/$TS ] || ( cd $S && reconstructPar -time $TS -fields '(U p)' > log.reconstruct_$TS 2>&1 )
if [ -n "$BS" ]; then     # blend_fields.py reads ASCII: map both states in ASCII, blend, then back to binary
  [ -d $BS/$BT ] || ( cd $BS && reconstructPar -time $BT -fields '(U p)' > log.reconstruct_$BT 2>&1 )
  sed -i -e "s/^writeFormat .*/writeFormat     ascii;/" -e "s/^writePrecision .*/writePrecision  12;/" $C/system/controlDict
  mkdir -p $C/blend_src $C/0.orig && cp $C/0/U $C/0/p $C/0.orig/      # mapFields keeps the TARGET's BCs
  ( cd $C && mapFields ../../$BS -consistent -sourceTime $BT > log.mapFields_blend 2>&1 )
  grep -q "^End" $C/log.mapFields_blend || { echo "mapFields (blend) FAILED"; exit 1; }
  mv $C/0/U $C/0/p $C/blend_src/ && mv $C/0.orig/U $C/0.orig/p $C/0/ && rmdir $C/0.orig
fi
( cd $C && mapFields ../../$S -consistent -sourceTime $TS > log.mapFields 2>&1 )
grep -q "^End" $C/log.mapFields || { echo "mapFields FAILED"; tail -20 $C/log.mapFields; exit 1; }
if [ -n "$BS" ]; then
  for F in U p; do
    /home/raji/miniconda3/envs/research/bin/python ../analysis/blend_fields.py $C/0/$F $C/blend_src/$F $EPS $C/0/$F.new
    mv $C/0/$F.new $C/0/$F
  done
  rm -rf $C/blend_src; sed -i "s/^writeFormat .*/writeFormat     binary;/" $C/system/controlDict
  echo "blend $BS @ $BT eps $EPS" >> $C/SEED.blend
fi
sed -i -e "s/^writePrecision .*/writePrecision  12;/" $C/system/controlDict
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains  $NP;/" $C/system/decomposeParDict
( cd $C && decomposePar -force > log.decomposePar 2>&1 )
echo "$S @ $TS" > $C/SEED
echo "$C: seeded from $S @ $TS, $NP ranks"
