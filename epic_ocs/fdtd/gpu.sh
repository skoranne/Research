#!/bin/bash
# gpu.sh SCRIPT ARGS...   run a script of this folder on the shared GPU host: waits for its GPU lock, stops itself below 20 GB of free memory; results come back into ../out/fdtd
# The solver sources (julia/MetaFD/src) are sent along each time, so an edit of the solver here is what runs there.
R=/scratch1/skoranne/epic_ocs_sim; H=spark-bc08.local; cd "$(dirname "$0")"; mkdir -p ../out/fdtd
rsync -a -e "ssh -4" *.jl $H:$R/fdtd/ && rsync -a -e "ssh -4" ../../julia/MetaFD/src/ $H:$R/metafd/src/ && ssh -4 -o BatchMode=yes $H "cd $R/fdtd; mkdir -p out; export PATH=\$HOME/.juliaup/bin:\$PATH EPIC_GPU=1; flock -w 7000 /tmp/metafd_gpu.lock $R/metafd/scripts/guard.sh 20 julia -t 4 --project=$R/metafd $*" ; rc=$?
rsync -a -e "ssh -4" $H:$R/fdtd/out/ ../out/fdtd/; exit $rc
