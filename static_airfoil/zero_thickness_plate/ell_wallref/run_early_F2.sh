#!/bin/bash
# run_early_local.sh (2026-12-07): EARLY_RESOLVE_DESIGN.md on LOCAL, one case at a time, 6 ranks.
# For F1 then F2: map the E800 alpha=0 steady state (U, p only) -> SIMPLE 10000 + 3000 tight -> plate-frame base ->
# rate step (dA 0.5, tau 2e-4, Tr 0.5, T0 1e-4, writePrecision 12) -> decompose -> BENCHMARK copy run to t = 5e-4
# (500 steps at dt 1e-6: through the whole rise; reports s/step and max Co).  Production runs are NOT started here.
set -e
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
HERE=$(cd "$(dirname "$0")" && pwd); MA=/home/raji/Research/Thesis/moving_airfoil
SRC=$HERE/../ell_re500/steady_aoa0; TMP=$HERE/_mapsrc_F1   # F2 maps from converged F1 (E800 source segfaulted)
if false; then
  mkdir -p $TMP/10000; ln -sfn $SRC/constant $TMP/constant; ln -sfn $SRC/system $TMP/system
  cp $SRC/10000/U $SRC/10000/p $TMP/10000/
fi
for M in F2; do
  C=$HERE/steady_aoa0_$M
  echo "$(date '+%F %T')  $M: mapFields"
  [ -f $C/log.mapFields ] || mapFields $TMP -case $C -consistent -sourceTime 10000 > $C/log.mapFields 2>&1
  grep -q '^End' $C/log.mapFields || { echo "$(date '+%F %T')  $M mapFields FAILED"; exit 1; }
  echo "$(date '+%F %T')  $M: steady"
  $HERE/run_steady_bases.sh steady_aoa0_$M 6
  FB=$MA/plunge_frame_$M; RS=$MA/ratestep/rs_da0.5_tau2e-4_$M
  [ -d $FB ] || $MA/make_frame_base.sh $C $FB
  [ -d $RS ] || T0=1e-4 SRC=$FB $MA/make_ratestep.sh $RS 0.5 2e-4
  foamDictionary -entry writePrecision -set 12 $RS/system/controlDict > /dev/null
  [ -d $RS/processor0 ] || $MA/decompose_coded.sh $RS 6
  for p in $RS/processor*; do grep -aq 'tau = 2e-4' $p/0/U || { echo "coded block missing in $p"; exit 1; }; done
  B=${RS}_bench; rm -rf $B; cp -r $RS $B
  echo "$(date '+%F %T')  $M: benchmark"
  ( cd $MA && PHASES="1e-6:0.0005:0.0005" ./run_plunge.sh /opt/openfoam14/etc/bashrc 6 $B 0.0005 ) || { echo "$M benchmark FAILED"; exit 1; }
  L=$B/log.run_0.0005
  echo "$(date '+%F %T')  $M bench: $(grep -a '^ExecutionTime' $L | tail -1)  steps $(grep -ac '^Time = ' $L)  max Co $(grep -a '^Courant' $L | awk '{print $NF}' | sort -g | tail -1)"
done
echo "$(date '+%F %T')  EARLY F2 CHAIN COMPLETE"
