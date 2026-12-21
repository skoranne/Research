#!/bin/bash
# FMMAX timing runs (cold = first call incl. JIT, warm = median of 3) -> timing/fmmax_<host>_<platform>.csv
#   GPU on spark (under the shared lock):
#     flock /tmp/metafd_gpu.lock ../scripts/guard.sh 25 timeout 1500 ./run_fmmax_timing.sh small
#   CPU anywhere:   JAX_PLATFORMS=cpu ./run_fmmax_timing.sh small
# Groups: small (1D + 2D up to R11), big (2D R15 / clip R14, 4 incidences), pupil (32 incidences).
cd "$(dirname "$0")"
PY=${PY:-$HOME/venvs/fmmax/bin/python}
export XLA_PYTHON_CLIENT_PREALLOCATE=false     # GB10 memory is unified with the host: no 75% preallocation
G=${1:-small}
case $G in
  small)
    $PY fmmax_ref.py time --cases ls64_13,ls128_11 --forms fft,pol --trunc 1d --sel 20,40,80 --inc acc --stack both
    $PY fmmax_ref.py time --cases pl128 --forms fft,jones_direct --trunc 2d_rect --sel 7,11 --inc acc2d --stack opt
    $PY fmmax_ref.py time --cases ch128 --forms fft,jones_direct --trunc 2d_rect --sel 7 --inc acc2d --stack opt ;;
  big)
    $PY fmmax_ref.py time --cases pl128 --forms fft,jones_direct --trunc 2d_rect --sel 15 --inc acc2d --stack opt --reps 2
    $PY fmmax_ref.py time --cases clip400 --forms fft,jones_direct --trunc clip_rect --sel 11,14 --inc acc_clip --stack opt --reps 2 ;;
  pupil)
    $PY fmmax_ref.py time --cases ls64_13 --forms fft,pol --trunc 1d --sel 40 --inc pupil32 --stack opt
    $PY fmmax_ref.py time --cases pl128 --forms fft,jones_direct --trunc 2d_rect --sel 7 --inc pupil32 --stack opt ;;
  std2d)
    $PY fmmax_ref.py time --cases pl128 --forms fft --trunc 2d_rect --sel 7,11 --inc acc2d --stack std --reps 2 ;;
esac
