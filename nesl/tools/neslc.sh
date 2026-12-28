#!/bin/sh
# neslc.sh DRIVER.nesl OUTDIR [RUN] -- compile a NESL driver with CMU NESL (sbcl + nesl.image from
# $NESL_HOME/cmu-nesl, read-only; NESL_HOME defaults to ~/GITHUB/nesl, else ~/nesl-mtp) using this directory's tests/nesl/run.lisp + neslopt overlays, and
# archive every generated VCODE program in OUTDIR (prog_00000.vc ...). Transcript to stdout.
#   RUN=1 : execute with $VX_RUNTIME (default: vx-cpp CPU); otherwise /bin/true (compile only)
set -e
HERE=$(cd "$(dirname "$0")" && pwd); R=$(cd "$HERE/.." && pwd)
if [ -z "${NESL_HOME:-}" ]; then
  if [ -d "$HOME/GITHUB/nesl" ]; then NESL_HOME=$HOME/GITHUB/nesl; else NESL_HOME=$HOME/nesl-mtp; fi
fi
NESL=${NESL:-$NESL_HOME/cmu-nesl}; SBCL=${SBCL:-/usr/bin/sbcl}
OUT=$(mkdir -p "$2" && cd "$2" && pwd); rm -f "$OUT"/prog_*.vc
mkdir -p "$R/build"; T=$(mktemp -d "$R/build/neslc.XXXXXX")
printf 'defconfig vxc, interp_file := "%s", memory_size := 400000000, temp_dir := "%s/";\nset config vxc;\n' \
  "$R/tests/nesl/backend.sh" "$T" > "$T/d.nesl"
cat "$1" >> "$T/d.nesl"
if [ "$3" = 1 ]; then RT=${VX_RUNTIME:-"$NESL_HOME/build/aarch64/vx-cpp --backend=cpu --threads=2"}; else RT=/bin/true; fi
cd "$NESL" && VX_RUNTIME="$RT" VX_RECORD="$OUT" VX_NESL_DRIVER=$T/d.nesl "$SBCL" --core nesl.image --noinform \
  --non-interactive --load "$R/tests/nesl/run.lisp" < /dev/null 2>&1 | sed -n '/Configuration Name/,$p' | grep -av '^[a-z_]*:  '
rm -rf "$T"
