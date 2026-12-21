#!/bin/bash
# gate.sh BASE_VX NEW_VX [OUTDIR] -- corpus gate for a vx-cpp change on the shared GB10.
#  1. golden: tools/vcdiff.py --golden tests/golden (known divergences: tests/known_divergences.txt)
#     on tests/corpus/*.vc + tests/corpus_nesl/*/*.vc, for BASE and NEW, x cpu / gpu /
#     gpu --gpu-threshold=0.  NEW must not fail a file that BASE passes.
#  2. base vs new: every tests/**/*.vc + subiso k1 + pot3d small x cpu / gpu / gpu-threshold-0, and
#     the kbench GEMM programs x --fp=fast --gemm=int8|fp64.  Output compared with timing lines removed.
# GPU work runs in chunks, each one flock /tmp/metafd_gpu.lock + guard.sh 25 + timeout 1500 (every
# single program inside also has its own timeout), so a chunk waits for the shared lock once.
BASE=$1; NEW=$2; O=${3:-/tmp/rcwa_gate.$USER}
PARTS=${PARTS:-12}   # PARTS=1: golden only, PARTS=2: base vs new only
unset VX_POOL_STATS VX_PROF VX_OPSTATS VX_GEMMDBG  # diagnostics on stderr would fail every comparison
R=$(cd "$(dirname "$0")/../.." && pwd); cd "$R"
G=/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD/scripts/guard.sh
LOCK="flock /tmp/metafd_gpu.lock $G 25 timeout 1500"
mkdir -p "$O"
GOLD="$(ls tests/corpus/*.vc tests/corpus_nesl/*/*.vc)"
if [[ $PARTS == *1* ]]; then
echo "== 1. golden"
for B in base new; do
  X=$([ $B = base ] && echo "$BASE" || echo "$NEW")
  for cfg in "--backend=cpu" "--backend=gpu" "--backend=gpu --gpu-threshold=0"; do
    tag=$(echo "$B $cfg" | tr ' =-' '___')
    case "$cfg" in *gpu*) W="$LOCK"; J=2;; *) W="$G 25 timeout 1500"; J=4;; esac
    $W python3 tools/vcdiff.py --golden tests/golden --known tests/known_divergences.txt --float-rtol 1e-6 -j $J \
      "timeout 300 $X $cfg -m 2000000000" -- $GOLD > "$O/golden_$tag.txt" 2>&1
    echo "$B $cfg: $(grep -E -i "pass|fail|mismatch" "$O/golden_$tag.txt" | tail -2 | tr '\n' ' ')"
  done
done
fi
[[ $PARTS == *2* ]] || exit 0
echo "== 2. base vs new"
FILES="$(find tests -name '*.vc' | sort) subiso/nesl/subiso_k1.vc subiso/nesl/subiso_nc_k1.vc workloads/pot3d/vc/pot3d_small.vc"
GEMM="kbench/vc/gemm.vc kbench/vc/gemm1024.vc kbench/vc/srn.vc kbench/vc/llm.vc kbench/vc/kaporin.vc kbench/vc/ccd.vc"
# job list: file|cfg
J="$O/jobs.txt"; : > "$J"
for f in $FILES; do for cfg in "--backend=cpu" "--backend=gpu" "--backend=gpu --gpu-threshold=0"; do echo "$f|$cfg" >> "$J"; done; done
for f in $GEMM; do for cfg in "--backend=gpu --fp=fast --gemm=int8" "--backend=gpu --fp=fast --gemm=fp64"; do echo "$f|$cfg" >> "$J"; done; done
cat > "$O/run1.sh" <<'EOS'
#!/bin/bash
# run1.sh BASE NEW O file|cfg ...
BASE=$1; NEW=$2; O=$3; shift 3
for job in "$@"; do
  f=${job%%|*}; cfg=${job#*|}; tag=$(echo "$f $cfg" | tr '/ =' '___')
  for B in base new; do
    X=$([ $B = base ] && echo "$BASE" || echo "$NEW")
    (cd "$(dirname "$f")" && timeout 600 $X $cfg -m 2000000000 "$(basename "$f")" 2>&1) | grep -v -i "time\|seconds\|PROF\|GUARD\|vx: pool" > "$O/$tag.$B"
  done
done
EOS
chmod +x "$O/run1.sh"
grep -v "gpu" "$J" | tr '\n' '\0' | xargs -0 $G 25 timeout 3000 "$O/run1.sh" "$BASE" "$NEW" "$O"
mapfile -t GJ < <(grep "gpu" "$J")
for ((i = 0; i < ${#GJ[@]}; i += 24)); do
  $LOCK "$O/run1.sh" "$BASE" "$NEW" "$O" "${GJ[@]:i:24}"
done
nd=0; nt=0
while IFS= read -r job; do
  f=${job%%|*}; cfg=${job#*|}; tag=$(echo "$f $cfg" | tr '/ =' '___'); nt=$((nt+1))
  if ! cmp -s "$O/$tag.base" "$O/$tag.new"; then nd=$((nd+1)); echo "DIFF $f $cfg"; diff "$O/$tag.base" "$O/$tag.new" | head -6; fi
done < "$J"
echo "runs $nt differing $nd"
