#!/bin/bash
# setup_session.sh   (run as root on a fresh colab session; idempotent; 2026-10-25)
# 1. Solver user: OpenFOAM refuses coded functions (dynamicCode) as root ("should not be executed by someone
#    with administrator rights"), and colab's ssh login is root.  Runs therefore go as user 'raji'.
# 2. Run area /content/runs owned by raji (local disk; never the Drive mount).
# 3. Drive sync loop as ROOT (the Drive mount is root-only, drwx------), started once, tracked by a pidfile.
#    (Not pgrep -f: that matches the ssh command line that launches it.)
set -e
id raji >/dev/null 2>&1 || useradd -m -s /bin/bash raji
mkdir -p /content/runs && chown -R raji:raji /content/runs
P=/root/sync_drive.pid
if [ -f $P ] && kill -0 $(cat $P) 2>/dev/null; then
  echo "sync loop already running (pid $(cat $P))"
else
  cp /content/runs/sync_drive.sh /root/sync_drive.sh
  setsid nohup /root/sync_drive.sh 900 > /dev/null 2>&1 < /dev/null &
  echo $! > $P; echo "sync loop started (pid $!)"
fi
mountpoint -q /content/drive && echo "Drive mounted" || echo "WARNING: Drive NOT mounted (mount it from a notebook cell)"
