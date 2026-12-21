#!/bin/bash
# LiNbO3 kappa(T) and G4CMP parameters (run from julia/MetaFD/phonon/ph3).  usage: run_ln.sh RESULTROOT
R=$1; PY=~/venvs/phono3py/bin/python; W=~/ph3work
export OMP_NUM_THREADS=8 RAYON_NUM_THREADS=8
TS="10 20 30 50 75 100 150 200 250 300 400 500 600"
D=$R/ln_mp0
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 12 12 12 --tt WTE-GPU --T $TS --tag wte12
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 12 12 12 --tt WTE-GPU --T $TS --iso --tag wte12_iso
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 8 8 8 --tt WTE-GPU --T 50 300 --tag wte8
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 16 16 16 --tt WTE-GPU --T 50 300 --tag wte16
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 12 12 12 --tt GPU --lbte --T 50 300 --tag lbte12
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 12 12 12 --tt WTE-GPU --T 300 --nac $D/nac.json --tag wte12_nac
$W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh 12 12 12 --tt WTE-GPU --T 4 10 50 300 --iso --bmfp 0.3 --tag wte12_film
$W/gpurun.sh 3600 $D/run.log $PY g4params.py isotope $D --mesh 16 16 16
$W/gpurun.sh 7200 $D/run.log $PY g4params.py decay $D --mesh 24 24 24 --dirs 100,001,110 --nmax 4 --la 2
D=$R/si
$W/gpurun.sh 3600 $D/run.log $PY g4params.py isotope $D --mesh 32 32 32
$W/gpurun.sh 7200 $D/run.log $PY g4params.py decay $D --mesh 48 48 48 --dirs 110,100,111 --nmax 6 --la 2
for M in ln_mpa0 quartz; do
  D=$R/$M; [ -f $D/fc3.hdf5 ] || continue
  MS="12 12 12"; [ $M = quartz ] && MS="12 12 10"
  $W/gpurun.sh 3600 $D/run.log $PY ph3tools.py kappa $D --mesh $MS --tt WTE-GPU --T 50 100 200 300 400 --iso --tag wte_iso
done
echo "# run_ln done $(date)" >> $R/ln_mp0/log.txt
