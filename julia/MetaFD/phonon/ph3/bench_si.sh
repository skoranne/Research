#!/bin/bash
# Si smoke test: phono3py (CPU) vs phono3py-gpu (GB10) on MACE-MP-0 FC2/FC3, mesh 19^3 (the plugin README benchmark mesh), 300 K.
# usage: bench_si.sh RESULTDIR   (run from julia/MetaFD/phonon/ph3; GPU runs take the MetaFD GPU lock, CPU runs do not)
D=$1; PY=~/venvs/phono3py/bin/python; W=~/ph3work
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16} RAYON_NUM_THREADS=${OMP_NUM_THREADS:-16}
echo "# bench_si $(date) host load: $(cat /proc/loadavg)" >> $D/log.txt
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt GPU --T 300 --tag gpu_rta
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt WTE-GPU --T 300 --tag gpu_wte
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt GPU --lbte --T 300 --tag gpu_lbte
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt GPU --T 300 --iso --tag gpu_rta_iso
echo "# CPU runs, OMP_NUM_THREADS=$OMP_NUM_THREADS, load: $(cat /proc/loadavg)" >> $D/log.txt
$W/cpurun.sh 7200 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt cpu --T 300 --tag cpu_rta
$W/cpurun.sh 7200 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt wte --T 300 --tag cpu_wte
$W/cpurun.sh 7200 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt cpu --lbte --T 300 --tag cpu_lbte
echo "# bench_si done $(date)" >> $D/log.txt
