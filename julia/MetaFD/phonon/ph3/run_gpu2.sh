#!/bin/bash
# Reduced GPU queue (shared GPU lock was congested): LN NAC sensitivity at 300 K, LN GPU BTE-RTA for timing vs the CPU run
# cpu_rta12_iso, and GPU WTE / RTA for the Matbench subset (FCs from bench_mb_cpu.sh).  usage: run_gpu2.sh RESULTROOT
R=$1; PY=~/venvs/phono3py/bin/python; W=~/ph3work
export OMP_NUM_THREADS=8 RAYON_NUM_THREADS=8
$W/gpurun.sh 3600 $R/ln_mp0/run.log $PY ph3tools.py kappa $R/ln_mp0 --mesh 12 12 12 --tt GPU --T 50 100 200 300 400 --iso --tag gpu_rta12_iso
for f in MgO NaCl LiF KCl GaAs; do
  D=$R/matbench/$f
  $W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt GPU --T 300 --iso --tag gpu_rta_iso
  $W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt WTE-GPU --T 300 --iso --tag gpu_wte_iso
done
$W/gpurun.sh 3600 $R/ln_mp0/run.log $PY ph3tools.py kappa $R/ln_mp0 --mesh 12 12 12 --tt WTE-GPU --T 300 --nac $R/ln_mp0/nac.json --tag wte12_nac
echo "# run_gpu2 done $(date)" >> $R/ln_mp0/log.txt
