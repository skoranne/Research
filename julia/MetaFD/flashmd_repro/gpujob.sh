#!/bin/bash
# Run one GPU job under the shared lock + memory guard, <= 25 min.
# usage: gpujob.sh LOGFILE cmd...
log=$1; shift
export PATH=$HOME/venvs/flashmd/bin:$PATH HF_HOME=/scratch1/skoranne/flashmd_runs/hf PYTHONUNBUFFERED=1
R=/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD
echo "=== $(date) $*" >> "$log"
flock /tmp/metafd_gpu.lock $R/scripts/guard.sh 25 timeout 1500 "$@" >> "$log" 2>&1
rc=$?; echo "=== rc=$rc $(date)" >> "$log"; exit $rc
