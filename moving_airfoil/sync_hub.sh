#!/bin/bash
# REPO COPY (redacted): the rclone remote is $DRIVE_REMOTE, the cfd-test login is $CFD_USER, the second machine is $HOST_B with work dir $REMOTE_B_DIR,
# and its local mirror folder is matrix_B; set them before use.
# sync_hub.sh [period_s=1800]   (2026-10-25)  LOCAL machine = the hub for Drive copies of runs NOT on colab.
#   1. pull machine B's, cfd-test's (and, if alive, colab's) plunge cases (rsync, read-only there) into matrix_B/, matrix_cfdtest/
#   2. rclone COPY every plunge case under moving_airfoil/matrix*/ to $DRIVE_REMOTE:Research/viscous_wagner_runs/<case>/
# Rules carried over from colab/sync_drive.sh: copy never deletes; a file overwritten on Drive is first moved to
# viscous_wagner_runs/.sync_versions/<stamp>/<case>/ (the forceCoeffs.dat loss of 2026-10-25); time directories
# modified in the last 2 min are skipped (may be half-written).  colab syncs ITS case itself, not from here.
# Growing files (logs, forceCoeffs.dat) make rclone fail mid-upload ("source file is being updated", then an md5
# mismatch), so each case is first rsync'd into a STAGING mirror (moving_airfoil/sync_stage/<case>) and rclone uploads
# that frozen copy.  flock: one instance only -- two overlapping instances created duplicate folders on Drive.
# Run:  nohup ./sync_hub.sh > /dev/null 2>&1 &   (pid in moving_airfoil/matrix/sync_hub.pid, log in sync_hub.log)
P=$(dirname $(readlink -f $0)); PER=${1:-1800}
DST=$DRIVE_REMOTE:Research/viscous_wagner_runs; LOG=$P/matrix/sync_hub.log
NAB=$HOST_B:$REMOTE_B_DIR/ztp_plunge
exec 9> $P/matrix/sync_hub.lock; flock -n 9 || { echo "sync_hub already running"; exit 1; }
echo $$ > $P/matrix/sync_hub.pid; ST=$P/sync_stage
while true; do
  mkdir -p $P/matrix_B
  rsync -a --exclude dynamicCode --include 'plunge_da*/***' --exclude '*' $NAB/ $P/matrix_B/ 2>>$LOG \
    || echo "$(date '+%F %T')  machine-B pull FAILED" >> $LOG
  mkdir -p $P/matrix_colab     # colab's own Drive-mount sync left GROWING files frozen at their first upload
  timeout 1200 rsync -a -e "ssh -o ConnectTimeout=20" --exclude dynamicCode --include 'plunge_*/***' --exclude '*' \
        colab:/content/runs/ $P/matrix_colab/ 2>/dev/null || true   # ephemeral: unreachable is normal
  mkdir -p $P/matrix_cfdtest   # OS Login: log in as the sudo account, read raji's files with sudo
  rsync -a --rsync-path="sudo rsync" -e "ssh -l $CFD_USER" --exclude dynamicCode \
        --include 'plunge_da*/***' --exclude '*' cfd-test:/home/raji/cases/ztp_plunge/ $P/matrix_cfdtest/ 2>>$LOG \
    || echo "$(date '+%F %T')  cfd-test pull FAILED" >> $LOG
  stamp=$(date +%Y%m%d_%H%M%S)
  for c in $P/matrix/plunge_* $P/matrix_B/plunge_* $P/matrix_cfdtest/plunge_* $P/matrix_colab/plunge_*; do
    [ -d "$c" ] || continue; n=$(basename $c)
    (cd $c && find processor* -mindepth 1 -maxdepth 1 -type d -newermt '-2 min' 2>/dev/null | sed 's|^|/|') > /tmp/sync_hub_$n.excl
    mkdir -p $ST/$n
    rsync -a --exclude dynamicCode --exclude-from /tmp/sync_hub_$n.excl $c/ $ST/$n/
    rclone copy $ST/$n $DST/$n --backup-dir $DST/.sync_versions/$stamp/$n 2>>$LOG \
      && echo "$(date '+%F %T')  synced $n ($(du -sh $c | cut -f1))" >> $LOG \
      || echo "$(date '+%F %T')  sync FAILED $n" >> $LOG
  done
  sleep $PER
done
