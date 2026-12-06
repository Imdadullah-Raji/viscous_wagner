#!/bin/bash
# run_plunge.sh <bashrc> <np> <case> [TEND=20] [COMAX=50]
# Env PHASES="dt:end:wi:begin ..." (optional): explicit phase list, see the bottom.
# Env: MPIRUN (default "mpirun"; on colab "mpirun --allow-run-as-root --oversubscribe" for 2 ranks/core),
#      DT3 (dt of the last phase, default 2.5e-3 (measured stable to t = 20); 2026-10-25: 5e-3 is UNSTABLE at small incidence -- an odd-even
#      sawtooth from the first step, identical on moving and static meshes),
#      WI (write interval in the last phase, default = one write at TEND; colab: 2, so the Drive sync always
#      has a recent restart point),
#      DT1 (ramp-phase dt, default 5e-4: 1e-3 BLEW UP across the T_p = 0.1 ramp in the plate frame),
#      WI1 (ramp-phase write interval, default one write at its end; 0.05 gives starting-vortex snapshots).
# The ramp phase ends 0.5 c/U after the ramp: t0 + T_p + 0.5, both READ from constant/fvModels, so the runner
# can never disagree with the case it runs.
# Plunge-ramp run (PITCHUP_DESIGN.md).  dt is FIXED within each phase and changes only between phases
# (each change costs one Euler step: backward needs two old levels, a restart has one):
#     5e-4 to 0.7  (ramp t0 = 0.1, T_p = 0.1: 200 steps across the ramp, then 1 c/U of settling)
#     1e-3 to 2
#     5e-3 to TEND
# Each phase writes once, at its end (purgeWrite 0: every write kept).  Resumes from the latest time.
# Built-in Courant watchdog: max Co > COMAX in the running log kills that phase's mpirun and stops the run
# (lesson of the 15 deg run, where the tip went to Co 7000 and nobody noticed for hours).
cd "$3" || exit 1
source "$1" >/dev/null 2>&1; NP=$2; TEND=${4:-20}; COMAX=${5:-50}
latest() { ls -d processor0/[0-9]* | xargs -n1 basename | sort -g | tail -1; }
phase() {  # phase <dt> <endTime> [writeInterval] [beginTime]
  local T=$(latest)
  awk -v t=$T -v e=$2 'BEGIN{exit !(t < e - 1e-9)}' || return 0
  # beginTime sets the origin of the runTime write grid (writes where (t - beginTime)/writeInterval crosses an
  # integer; v14 Time.C).  Phase ends MUST lie on that grid: a phase restarts from the latest write.
  if [ -n "$4" ]; then
    sed -i '/^beginTime /d' system/controlDict
    sed -i "/^startFrom /a beginTime       $4;" system/controlDict
    [ "$(foamDictionary -entry beginTime -value system/controlDict 2>/dev/null)" = "$4" ] ||
      { echo "$(date '+%F %T')  cannot set beginTime $4"; exit 1; }
  fi
  # startFrom latestTime is set HERE, not trusted from the case: make_case.sh writes startTime 0, and
  # plunge_frame's phase 2 (2026-10-25) silently restarted the ramp from t = 0 because of it.
  sed -i -e 's/^startFrom .*/startFrom       latestTime;/' \
         -e "s/^deltaT .*/deltaT          $1;/" -e "s/^endTime .*/endTime         $2;/" \
         -e "s/^writeInterval .*/writeInterval   ${3:-$2};/" system/controlDict
  # v14 OVERWRITES postProcessing/<fo>/<startTime>/ when a run starts at a time whose directory exists (an
  # aborted attempt at the same restart time).  Move any such directory aside first, keeping its data.
  for fo in postProcessing/*/$T; do
    [ -d "$fo" ] && mv "$fo" "$(dirname $fo)_attempt_${T}_$(date +%H%M%S)"
  done
  local L=log.run_$2
  [ -f $L ] && mv $L $L.attempt_$(date +%H%M%S)
  ${MPIRUN:-mpirun} -np $NP foamRun -parallel > $L 2>&1 &
  local M=$!
  while kill -0 $M 2>/dev/null; do
    sleep 20
    co=$(tail -c 100000 $L | grep -a "^Courant" | tail -1 | awk '{print $NF}')
    if [ -n "$co" ] && awk -v c=$co -v l=$COMAX 'BEGIN{exit !(c > l)}'; then
      kill $M; echo "$(date '+%F %T')  COURANT ABORT: max Co $co > $COMAX ($(grep -a '^Time = ' $L | tail -1))"; exit 1
    fi
  done
  grep -qa "^End" $L || { echo "$(date '+%F %T')  FAILED in phase to t=$2 (dt $1)"; exit 1; }
  echo "$(date '+%F %T')  t=$2 done (dt $1)  max Co $(grep -a '^Courant' $L | awk '{print $NF}' | sort -g | tail -1)"
}
# Explicit phase list (2026-12-06, field-sampled domain run): PHASES="dt:end:wi:begin ..." replaces the built-in
# schedule below.  Unset -> unchanged behaviour.
if [ -n "$PHASES" ]; then
  for p in $PHASES; do IFS=: read -r a b c d <<< "$p"; phase $a $b $c $d; done
  echo "$(date '+%F %T')  PLUNGE RUN COMPLETE (PHASES): $3"; exit 0
fi
T1=$(sed -n 's/.*const scalar Tp = \([0-9.e+-]*\), t0 = \([0-9.e+-]*\);.*/\1 \2/p' constant/fvModels |
    awk '{printf "%.10g", $1 + $2 + 0.5}')
[ -n "$T1" ] || { echo "cannot read Tp, t0 from constant/fvModels"; exit 1; }
phase ${DT1:-5e-4} $T1 $WI1
# Single-phase mode (rate-step runs, 2026-12-05): TEND <= T1 means the fine-dt phase is the whole run.
awk -v e=$TEND -v t=$T1 'BEGIN{exit !(e <= t + 1e-9)}' && { echo "$(date '+%F %T')  PLUNGE RUN COMPLETE (single phase): $3"; exit 0; }
awk -v t=$T1 'BEGIN{exit !(t < 2)}' && phase 1e-3 2
phase ${DT3:-2.5e-3} $TEND $WI
echo "$(date '+%F %T')  PLUNGE RUN COMPLETE: $3"
