#!/bin/bash
# prep_onset.sh <aoa> <baseSteadyCase> <seedSteadyCase> <eps> <np>
# Shedding onset of the zero-thickness plate, Re 500 (2026-10-21), by perturbation decay rates (the NACA0012
# method: run_marginal.sh + eigenvalue.py).  Builds a TRANSIENT case on E800 with make_case.sh, starts it AT
# the converged steady fixed point (U, p, phi), and seeds it by blending U and p toward a neighbouring
# steady state: x = x_base + eps*(x_seed - x_base).  phi is the base flow's own flux (kept, as in
# run_marginal.sh: it reduces the startup jolt, the low-dt startup in run_onset_chunks.sh absorbs the rest).
# (marg_a10, 2026-10-21: base = AVERAGE of the ascending and descending SIMPLE states, eps 0.5 on U, p
# and phi; CL_STEADY set by hand to their mean C_L, 0.6666615.)
# Decomposes for <np> ranks, so the case can be pushed to another machine and run there as is.
set -e
cd "$(dirname "$0")/.." || exit 1          # zero_thickness_plate/
A=$1; B=$2; S=$3; EPS=$4; NP=$5
C=onset/marg_a$A
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
TB=$(ls -d $B/[0-9]* | xargs -n1 basename | sort -g | tail -1)
TS=$(ls -d $S/[0-9]* | xargs -n1 basename | sort -g | tail -1)
CLS=$(awk 'END{print $4}' $(ls -d $B/postProcessing/forceCoeffs/*/ | sort -t/ -k4 -g | tail -1)/forceCoeffs.dat)
rm -rf $C
( cd .. && BAFFLES=$PWD/zero_thickness_plate/createBafflesDict ./make_case.sh zero_thickness_plate/$C 500 $A \
      zero_thickness_plate/meshes/ell_nnu800_nmu210_re500.msh > zero_thickness_plate/$C.build.log 2>&1 )
grep -q "Mesh OK" $C/log.checkMesh || { echo "ABORT: checkMesh"; exit 1; }
for F in U p phi; do cp $B/$TB/$F $C/0/$F; done
for F in U p; do
  /home/raji/miniconda3/envs/research/bin/python ../analysis/blend_fields.py $C/0/$F $S/$TS/$F $EPS $C/0/$F.new
  mv $C/0/$F.new $C/0/$F
done
sed -i -e "s/^writePrecision .*/writePrecision  12;/" $C/system/controlDict
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains  $NP;/" $C/system/decomposeParDict
( cd $C && decomposePar -force > log.decomposePar 2>&1 )
echo "$CLS" > $C/CL_STEADY
echo "$C: base $B @ $TB (C_L_steady $CLS), seed $S @ $TS, eps $EPS, $NP ranks"
