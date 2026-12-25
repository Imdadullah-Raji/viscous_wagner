#!/bin/bash
# 2026-12-25: pull the Re 300 $HOST_B data (all cases incl. processor dirs) and md5-compare every file.
cd "$(dirname "$(readlink -f "$0")")" || exit 1
say() { echo "$(date '+%F %T')  $*"; }
say "rsync start"
rsync -a --exclude dynamicCode $HOST_B:$REMOTE_B_DIR/ztp_re300/ results_B/ || { say "RSYNC FAILED"; exit 1; }
say "rsync done; md5"
ssh $HOST_B 'cd $REMOTE_B_DIR/ztp_re300 && find . -type f -not -path "*/dynamicCode/*" -print0 | xargs -0 md5sum' | LC_ALL=C sort -k2 > pull_B.md5.remote
(cd results_B && find . -type f -not -path "*/dynamicCode/*" -print0 | xargs -0 md5sum) | LC_ALL=C sort -k2 > pull_B.md5.local
if cmp -s pull_B.md5.remote pull_B.md5.local; then say "MD5 MATCH $(wc -l < pull_B.md5.local) files"
else say "MD5 MISMATCH remote $(wc -l < pull_B.md5.remote) local $(wc -l < pull_B.md5.local)"; exit 1; fi
