#!/bin/bash
# local series (2026-12-05): wait for R20 (already running), then R10.  6 ranks, one case at a time.
cd $(dirname $(readlink -f $0))/..
until grep -q "COMPLETE\|FAILED\|ABORT" ratestep/rs_da0.5_tau0.02.run.log; do sleep 30; done
grep -q "COMPLETE" ratestep/rs_da0.5_tau0.02.run.log || { echo "$(date '+%F %T')  R20 did not complete; R10 NOT started"; exit 1; }
touch ratestep/rs_da0.5_tau0.02/DONE
echo "$(date '+%F %T')  START R10"
DT1=5e-5 WI1=0.05 ./run_plunge.sh /opt/openfoam14/etc/bashrc 6 ratestep/rs_da0.5_tau0.01 1.11 > ratestep/rs_da0.5_tau0.01.run.log 2>&1 \
  && touch ratestep/rs_da0.5_tau0.01/DONE
echo "$(date '+%F %T')  local series done"
