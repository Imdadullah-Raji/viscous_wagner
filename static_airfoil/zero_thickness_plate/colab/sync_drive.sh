#!/bin/bash
# !! BROKEN for growing files (2026-10-26): rsync onto the Drive mount left forceCoeffs.dat/logs frozen at their
# !! FIRST upload (T_p = 1 forces lost past t = 2.7).  Fields (written once) were fine.  Use moving_airfoil/sync_hub.sh
# !! on the local machine, which pulls colab over ssh and uploads with rclone from a staging copy.
# sync_drive.sh [INTERVAL_s=900]   (colab, 2026-10-25)
# Colab is ephemeral: runs write ONLY to local disk (/content/runs), and this loop mirrors them to Drive
# periodically.  No run ever writes to the Drive mount directly (a FUSE mount: slow, and a disconnect mid-write
# would leave half files on Drive).  Every case directory holding a file SYNC is mirrored to
# /content/drive/MyDrive/Research/viscous_wagner_runs/<case>/.
# - Time directories (root or processor*) modified in the last 2 minutes are skipped: they may be mid-write.
#   They go next round.
# - No --delete: Drive is a superset of local, so a lost VM never takes Drive files with it.
# - --backup: a file that CHANGES on Drive is first moved to <case>/.sync_versions/<round stamp>/.  Added
#   2026-10-25, after a restart from t = 0 overwrote forceCoeffs/0/forceCoeffs.dat on colab and the next round
#   copied the truncated file over the good Drive copy.  Only changed files are kept (force histories, logs,
#   controlDict), not the time directories, which never change after they are written.
# - Each round is logged to /content/runs/sync.log; a round that fails is retried next interval.
SRC=/content/runs; DST=/content/drive/MyDrive/Research/viscous_wagner_runs; IV=${1:-900}
while true; do
  if [ -d "$DST" ]; then
    for c in $SRC/*/SYNC; do
      [ -e "$c" ] || continue
      d=$(dirname "$c"); n=$(basename "$d")
      ex=$(cd "$d" && find . -maxdepth 2 -type d -regex '\./\(processor[0-9]+/\)?[0-9][0-9.e+-]*' -mmin -2 \
              | sed 's|^\./|--exclude=/|')
      st=$(date +%Y%m%d_%H%M%S)
      if rsync -rt --no-perms --no-owner --no-group --backup --backup-dir="$DST/$n/.sync_versions/$st" \
               --exclude=/.sync_versions $ex "$d/" "$DST/$n/" 2>>$SRC/sync.err; then
        echo "$(date '+%F %T')  synced $n ($(du -sh "$d" | cut -f1))$( [ -n "$ex" ] && echo ", skipped $(echo $ex | wc -w) fresh dirs")" >> $SRC/sync.log
      else
        echo "$(date '+%F %T')  FAILED $n (see sync.err)" >> $SRC/sync.log
      fi
    done
  else
    echo "$(date '+%F %T')  Drive not mounted: nothing synced" >> $SRC/sync.log
  fi
  sleep $IV
done
