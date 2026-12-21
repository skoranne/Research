#!/bin/bash
# Sequential job queue for the FlashMD water reproduction on spark (GB10).
# Each line of QUEUEFILE: RUNDIR <run_md.py args...>.  Every job runs through gpujob.sh
# (shared GPU flock + 25 GiB memory guard + 1500 s timeout); run_md.py is restartable,
# so a job is resubmitted until its log reports "done" (guard kills -> wait and retry).
# usage: nohup queue.sh QUEUEFILE LOG &
Q=$1; LOG=$2
J=/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD/flashmd_repro
cd /scratch1/skoranne/flashmd_runs
while read -r rd args; do
  [[ -z "$rd" || "$rd" == \#* ]] && continue
  for try in $(seq 1 40); do
    $J/gpujob.sh "$LOG" python -W ignore $J/run_md.py "$rd" $args
    rc=$?
    last=$(grep "\[run_md\]" "$LOG" | tail -n 1)
    if [[ "$last" == *"done"* ]]; then echo "QUEUE: $rd finished $(date)" >> "$LOG"; break; fi
    if [[ $rc -ne 0 && $rc -ne 124 ]]; then echo "QUEUE: $rd rc=$rc, retry in 120 s" >> "$LOG"; sleep 120; fi
  done
done < "$Q"
echo "QUEUE: all done $(date)" >> "$LOG"
