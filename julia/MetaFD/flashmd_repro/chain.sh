#!/bin/bash
# wait for the equilibration queue, then run the production queue
cd /scratch1/skoranne/flashmd_runs
until grep -q "QUEUE: all done" log_equil.log; do sleep 60; done
/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD/flashmd_repro/queue.sh q_prod.txt log_prod.log
