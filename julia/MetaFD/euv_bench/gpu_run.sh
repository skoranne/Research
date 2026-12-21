#!/bin/bash
# gpu_run.sh LOG cmd...  -- run a GPU job on spark the agreed way (flock + guard 25 GiB + timeout 1500),
# waiting first until MemAvailable >= 33 GiB, and retrying (up to 6x) when the guard kills it (exit 99).
LOG=$1; shift
G=/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD/scripts/guard.sh
for try in 1 2 3 4 5 6; do
  while [ "$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)" -lt 33 ]; do sleep 20; done
  flock /tmp/metafd_gpu.lock $G 25 timeout 1500 "$@" >> "$LOG" 2>&1
  rc=$?
  echo "[gpu_run try $try exit $rc $(date +%T)]" >> "$LOG"
  [ $rc -ne 99 ] && exit $rc
  sleep 60
done
