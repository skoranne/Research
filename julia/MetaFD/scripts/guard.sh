#!/bin/bash
# guard.sh MIN_AVAIL_GB command [args...]
# Runs the command in its own process group (setsid) and kills ONLY that group
# if /proc/meminfo MemAvailable drops below MIN_AVAIL_GB (GPU memory on the
# GB10 is unified, so it is drawn from the same pool).  Exit 99 = killed by guard.
MIN=${1:-25}; shift
setsid "$@" &
PID=$!
trap 'kill -TERM -- -$PID 2>/dev/null' INT TERM
while kill -0 $PID 2>/dev/null; do
  avail=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)
  if [ "$avail" -lt "$MIN" ]; then
    echo "GUARD: MemAvailable ${avail} GiB < ${MIN} GiB -- killing process group $PID" >&2
    kill -TERM -- -$PID 2>/dev/null; sleep 5; kill -KILL -- -$PID 2>/dev/null
    exit 99
  fi
  sleep 2
done
wait $PID
