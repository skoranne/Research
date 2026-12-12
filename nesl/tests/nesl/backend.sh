#!/bin/sh
# NESL interp_file shim.  NESL calls:  backend.sh -m <mem> <codefile>
#   VX_RUNTIME : command line of the VCODE runtime to use (default: reference vinterp.serial, $VX_VINTERP)
#   VX_RECORD  : if set, a directory where every generated VCODE program is archived
f="$(eval echo \${$#})"
# NESL library code instantiated for floats can print a Lisp single-float constant ("CONST FLOAT 0.0f0"),
# which VCODE readers reject: write it as a plain float literal ("0.0", "1.5e-3")
if grep -q '^CONST FLOAT [-+0-9.]*f[-+]*[0-9]*$' "$f" 2>/dev/null; then
  sed -E 's/^(CONST FLOAT [-+0-9.]+)f0$/\1/; s/^(CONST FLOAT [-+0-9.]+)f([-+]?[0-9]+)$/\1e\2/' "$f" > "$f.fx" && mv "$f.fx" "$f"
fi
if [ -n "$VX_RECORD" ]; then
  mkdir -p "$VX_RECORD"
  n=$(ls "$VX_RECORD" | wc -l | tr -d ' ')
  cp "$f" "$VX_RECORD/prog_$(printf %05d $n).vc"
fi
if [ -z "$VX_RUNTIME" ]; then
  # reference interpreter: $VX_VINTERP, else the one cmu-nesl/build_vinterp.sh builds in this checkout
  v=${VX_VINTERP:-$(cd "$(dirname "$0")/../.." && pwd)/cmu-nesl/bin/vinterp.serial}
  [ -x "$v" ] || v=/scratch1/skoranne/OSS_EDA_TOOLS/nesl/bin/vinterp.serial
  exec "$v" "$@"
fi
exec $VX_RUNTIME "$f"
