#!/usr/bin/env bash
# Run an OpenQASM 2.0 program on MINSPM and on the PRAMATRA photonic processor model, and compare the readouts.
#   tools/pramatra.sh FILE.qasm [more files] [options]
#     --shots N       runs (default 1000)              --seed N     first random seed (default 1)
#     --tiles T       ideal (default) or fdtd: optical tiles from the 2D field simulation
#     --grid M        phases on the grid 2 pi / M (default 65536, the 16-bit DAC; 0 = exact)
#     --spare N       spare photons per link (default: enough that about 1 run in 100 or fewer runs out)
#     --boosted       use Grice 75%-success boosted fusion + guarded leaves (PRAMATRA v2)
#     --opt           run qasm_optimize transpiler before simulation
#     --out DIR       write the control signals of one run: DIR/NAME.qpue (for the studio page "QPU timeline") and DIR/NAME.tsv
#     --top N         readouts to print (default 8)
# Exit code: 0 the readouts agree, 1 they differ, 2 wrong use or a program that cannot run. MINSPM is found by scripts/98_oneway.jl or through MINSPM_QCS=/path/to/qspm.jl.
set -u
[ $# -gt 0 ] && [ "$1" != "-h" ] && [ "$1" != "--help" ] || { sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
ROOT=$(cd "$(dirname "$0")/.." && pwd); ARGS=(); prev=""
for a in "$@"; do     # paths are relative to where you are
  case "$a" in *.qasm) [ -f "$a" ] || { echo "no such file: $a" >&2; exit 2; }; a=$(cd "$(dirname "$a")" && pwd)/$(basename "$a");; esac
  [ "$prev" = "--out" ] && case "$a" in /*) ;; *) a=$PWD/$a;; esac
  prev=$a; ARGS+=("$a")
done
cd "$ROOT/julia/MetaFD" && exec julia --startup-file=no -t auto --project=. scripts/101_pramatra.jl "${ARGS[@]}"
