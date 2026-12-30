#!/bin/bash
# recon_dense.sh <case> <coded:0|1>   (2026-12-26)  reconstruct the dense early window t = 0.1..0.6 of a dense run.
# coded=1 (plunge rate steps): coded farfield block stripped from processor*/t/U (originals moved to .reconbak/,
# md5 recorded), reconstructPar, originals moved back (md5 re-checked), coded block inserted in the root t/U.
# Processor dirs are left in place.
set -e
cd "$1"; CODED=$2
source /opt/openfoam14/etc/bashrc >/dev/null 2>&1
T=$(ls processor0 | awk '$1>=0.1 && $1<=0.6' | grep -E '^[0-9.]+$' | sort -g)
NT=$(echo "$T" | wc -l); echo "$(date +%T) $PWD: $NT times $(echo "$T" | head -1)..$(echo "$T" | tail -1)"
if [ "$CODED" = 1 ]; then
  F=$(for t in $T; do ls -d processor*/$t/U; done)
  md5sum $F > .recon_U.md5
  python3 /home/raji/Research/Thesis/moving_airfoil/recon_swap.py strip .reconbak $F
fi
reconstructPar -time 0.1:0.6 > log.reconstructPar_dense 2>&1 || { echo "reconstructPar FAILED"; tail -5 log.reconstructPar_dense; }
if [ "$CODED" = 1 ]; then
  (cd .reconbak && find . -name U -type f) | while read f; do mv ".reconbak/$f" "$f"; done
  md5sum -c --quiet .recon_U.md5 && echo "processor U restored bitwise ($(wc -l < .recon_U.md5) files)"
  find .reconbak -depth -type d -empty -delete
  python3 /home/raji/Research/Thesis/moving_airfoil/recon_swap.py insert processor0/$(echo "$T" | head -1)/U $(for t in $T; do echo $t/U; done)
  echo "coded block inserted into $NT root U files"
fi
echo "$(date +%T) done: $(ls | awk '$1>=0.1 && $1<=0.6' | grep -cE '^[0-9.]+$') root times; $(grep -ac '^Time = ' log.reconstructPar_dense) in log"
