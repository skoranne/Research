#!/bin/bash
# Matbench-Discovery kSRME subset with MACE-MP-0 medium, 300 K, mesh 19^3, isotopes:
#   GPU WTE-RTA (phono3py-gpu; the leaderboard quantity), GPU BTE-RTA and CPU BTE-RTA (phono3py 4.13) for parity / timing.
# The CPU Wigner plugin phono3py-wte 0.1.0 does not run with phono3py 4.13 (needs phono3py.phonon.grid) nor with 4.14 / dev
# (API changes), so the GPU-vs-CPU comparison is made on the BTE-RTA part.  Structures: ase.build.bulk at experimental a;
# fc3 2x2x2 / fc2 4x4x4 conventional (NOT the phononDB supercells of the benchmark).
# usage: bench_mb.sh RESULTROOT
R=$1/matbench; mkdir -p $R; PY=~/venvs/phono3py/bin/python; W=~/ph3work
export OMP_NUM_THREADS=16 RAYON_NUM_THREADS=16
$W/gpurun.sh 3600 $1/ln_mp0/run.log $PY ph3tools.py kappa $1/ln_mp0 --mesh 12 12 12 --tt GPU --T 300 --iso --tag gpu_rta12_300
$W/cpurun.sh 7200 $1/ln_mp0/run.log $PY ph3tools.py kappa $1/ln_mp0 --mesh 12 12 12 --tt cpu --T 300 --iso --tag cpu_rta12_300
for spec in MgO:rocksalt:4.212 NaCl:rocksalt:5.640 LiF:rocksalt:4.027 KCl:rocksalt:6.293 GaAs:zincblende:5.653; do
  f=${spec%%:*}; D=$R/$f; mkdir -p $D
  [ -f $D/fc3.hdf5 ] || $W/gpurun.sh 3600 $D/run.log $PY ph3tools.py fc bulk:$spec $D
  $W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt WTE-GPU --T 300 --iso --tag gpu_wte_iso
  $W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt GPU --T 300 --iso --tag gpu_rta_iso
  $W/cpurun.sh 7200 $D/run.log $PY ph3tools.py kappa $D --mesh 19 19 19 --tt cpu --T 300 --iso --tag cpu_rta_iso
done
echo "# bench_mb done $(date)" >> $R/log.txt
