#!/bin/bash
# compile.sh [DRIVER...] -- NESL -> VCODE for the rcwa_euv drivers with CMU NESL (subiso/nesl/run_nesl.sh:
# stock library + neslopt overlays).  Each driver nesl/drv_X.nesl becomes vc/X.vc (the second recorded
# program).  NESL also runs the program once while recording, on vx-cpp CPU at the smallest size
# (2N = 162, batch 2), so the transcript doubles as a smoke test.
set -e
HERE=$(cd "$(dirname "$0")" && pwd); R=$(cd "$HERE/../.." && pwd)
export VX_RUNTIME=${VX_RUNTIME:-"$R/build/$(uname -m)/vx-cpp --backend=cpu --threads=8"}
D=$HERE/data
echo "( 162 2 )" > $D/cur_i.txt
for x in m p q psi f; do ln -sf slab_162_$x.txt $D/cur_$x.txt; done
cd "$HERE"
for drv in ${@:-stack rmm zmulf zmul4 bmm bzmul4 star slab slabfile}; do
  rec=$R/build/rcwa_rec_$drv
  [ $drv = slab ] && ln -sf syn_450_f.txt $D/cur_f.txt   # any h works for the smoke run
  [ $drv = slabfile ] && ln -sf slab_162_f.txt $D/cur_f.txt
  echo "== $drv"
  "$R/subiso/nesl/run_nesl.sh" nesl/drv_$drv.nesl $rec | tail -4
  cp $rec/prog_00001.vc vc/$drv.vc
  echo "   vc/$drv.vc: $(wc -l < vc/$drv.vc) lines"
done
