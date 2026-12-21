#!/bin/bash
# CPU-only Matbench subset (used while the shared GPU lock is busy): MACE-MP-0 forces on the CPU (PH3_DEVICE=cpu),
# phono3py BTE-RTA + isotopes, 300 K, 19^3.  GPU WTE runs for the same FCs follow in bench_mb.sh when the GPU is free.
R=$1/matbench; mkdir -p $R; PY=~/venvs/phono3py/bin/python; W=~/ph3work
export OMP_NUM_THREADS=12 RAYON_NUM_THREADS=12 PH3_DEVICE=cpu
for spec in MgO:rocksalt:4.212 NaCl:rocksalt:5.640 LiF:rocksalt:4.027 KCl:rocksalt:6.293 GaAs:zincblende:5.653; do
  f=${spec%%:*}; D=$R/$f; mkdir -p $D
  [ -f $D/fc3.hdf5 ] || $W/cpurun.sh 3600 $D/run.log $PY ph3tools.py fc bulk:$spec $D
  $W/cpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt cpu --T 300 --iso --tag cpu_rta_iso
done
echo "# bench_mb_cpu done $(date)" >> $R/log.txt
