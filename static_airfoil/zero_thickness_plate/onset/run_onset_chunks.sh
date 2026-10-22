#!/bin/bash
# run_onset_chunks.sh <bashrc> <np> <case> [TMAX] [DT]
# Portable runner for a case made by prep_onset.sh (no Python needed on the machine).  Startup at
# dt = 4e-5 to t = 0.1 (the blended seed breaks U-phi consistency), then fixed DT (default 5e-3: stable on
# E800, max Courant ~15 in the tip cells only) in chunks of 20 time units to TMAX (default 100.1).  dt is
# FIXED within and across chunks: the scheme's numerical damping depends on dt, so decay rates compare
# only at one dt.  Each chunk writes once (its restart point).  Resumes from the latest time.
cd "$3" || exit 1
source "$1" >/dev/null 2>&1; NP=$2; TMAX=${4:-100.1}; DT=${5:-5e-3}
run() {  # run <dt> <endTime>
  sed -i -e 's/^startFrom .*/startFrom       latestTime;/' -e "s/^deltaT .*/deltaT          $1;/" \
         -e "s/^endTime .*/endTime         $2;/" -e "s/^writeInterval .*/writeInterval   $2;/" \
         -e 's/^writeControl .*/writeControl    runTime;/' -e 's/^adjustTimeStep .*/adjustTimeStep  no;/' system/controlDict
  mpirun -np $NP foamRun -parallel > log.run_$2 2>&1
  grep -qa "^End" log.run_$2 || { echo "$(date '+%F %T')  FAILED at t=$2"; exit 1; }
  echo "$(date '+%F %T')  t=$2 done (dt $1)  C_L $(awk 'END{print $4}' $(ls -d postProcessing/forceCoeffs/*/ | sort -t/ -k3 -g | tail -1)forceCoeffs.dat)"
}
T=$(ls -d processor0/[0-9]* | xargs -n1 basename | sort -g | tail -1)
awk -v t=$T 'BEGIN{exit !(t < 0.1 - 1e-9)}' && { run 4e-5 0.1; T=0.1; }
while awk -v t=$T -v m=$TMAX 'BEGIN{exit !(t < m - 1e-9)}'; do
  T=$(awk -v t=$T -v m=$TMAX 'BEGIN{n=t+20; if (n>m) n=m; printf "%.10g", n}')
  run $DT $T
done
echo "$(date '+%F %T')  ONSET RUN COMPLETE: $3"
