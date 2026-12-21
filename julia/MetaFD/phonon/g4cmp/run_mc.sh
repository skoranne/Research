#!/bin/bash
# G4CMP LNOI phonon Monte Carlo production runs (CPU; run on the GB10 host from julia/MetaFD/phonon/g4cmp).
# usage: run_mc.sh OUTDIR   -- 4 seeds per case in parallel, guard 25 GB, 1 h timeout per run
O=$1; mkdir -p $O; source ~/opt/geant4-g4cmp/env.sh; export G4LATTICEDATA=$PWD/maps
G=/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD/scripts/guard.sh
run() { tag=$1; shift; for s in 1 2 3 4; do
          $G 25 timeout 3600 ./build/lnoi_phonon n=${N:-200000} seed=$s out=$O/${tag}_s$s.csv "$@" > $O/${tag}_s$s.log 2>&1 &
        done; wait; }
run E15_box2    E0=15 tBOX=2
run T20_box2    E0=-1 Thot=20 tBOX=2
run E15_box4p7  E0=15 tBOX=4.7
run E15_R50     E0=15 tBOX=2 R_LN_SiO2=0.5 R_SiO2_Si=0.5
run E15_spec1   E0=15 tBOX=2 spec=1.0
# sensitivity: LA decay constant / 3 (Si calibration of the MLIP B, see g4cmp_params.txt)
rm -rf maps_b3; mkdir -p maps_b3/LiNbO3; for l in Si SiO2_iso SiO2_amorph SiO2_alpha; do ln -s $(readlink -f maps/$l) maps_b3/$l; done
awk '/^decay /{printf "decay %.4g s4\n", $2/3; next} {print}' maps/LiNbO3/config.txt > maps_b3/LiNbO3/config.txt
G4LATTICEDATA=$PWD/maps_b3 run E15_B3 E0=15 tBOX=2
echo done > $O/DONE
