#!/bin/bash
# run_fields.sh <bashrc> <np> <case> [TMAX=200] [DT=5e-3] [WI=5]
# Like run_onset_chunks.sh, but for a long run that must survive a reboot: after the dt 4e-5 startup to
# t = 0.1, ONE foamRun to TMAX at fixed DT, writing fields every WI time units with purgeWrite 2 (the two
# newest writes kept, so a write cut by a reboot still leaves an intact one).  Rerun the same command to
# resume from the latest write; delete a half-written newest time directory first if the restart fails.
# A restart opens a new postProcessing/forceCoeffs/<t>/ -- loaders sort and keep the last sample per time.
cd "$3" || exit 1
source "$1" >/dev/null 2>&1; NP=$2; TMAX=${4:-200}; DT=${5:-5e-3}; WI=${6:-5}
run() {  # run <dt> <endTime> <writeInterval>
  sed -i -e 's/^startFrom .*/startFrom       latestTime;/' -e "s/^deltaT .*/deltaT          $1;/" \
         -e "s/^endTime .*/endTime         $2;/" -e "s/^writeInterval .*/writeInterval   $3;/" \
         -e 's/^purgeWrite .*/purgeWrite      2;/' \
         -e 's/^writeControl .*/writeControl    runTime;/' -e 's/^adjustTimeStep .*/adjustTimeStep  no;/' system/controlDict
  mpirun -np $NP foamRun -parallel > log.run_$(date +%s) 2>&1
  T=$(ls -d processor0/[0-9]* | xargs -n1 basename | sort -g | tail -1)
  awk -v t=$T -v e=$2 'BEGIN{exit !(t > e - 1e-9)}' || { echo "$(date '+%F %T')  FAILED, latest write t=$T"; exit 1; }
  echo "$(date '+%F %T')  t=$2 done (dt $1)"
}
T=$(ls -d processor0/[0-9]* | xargs -n1 basename | sort -g | tail -1)
awk -v t=$T 'BEGIN{exit !(t < 0.1 - 1e-9)}' && run 4e-5 0.1 0.1
run $DT $TMAX $WI
echo "$(date '+%F %T')  FIELD RUN COMPLETE: $3"
