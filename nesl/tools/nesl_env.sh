# nesl_env.sh -- source me.  Locates the CMU NESL compiler pieces for this checkout on any host
# (macOS, Linux x86_64, the aarch64 Spark), so no script needs a hard-coded /scratch1 path.
#   R          this repository (vcode-reimpl)
#   NESL       CMU NESL tree holding nesl.image, neslsrc/, examples/, bin/   (default $R/cmu-nesl)
#   SBCL       the sbcl binary (PATH, then ~/.local/sbcl/bin, /usr/local/bin, /opt/homebrew/bin)
#   VX_VINTERP reference VCODE interpreter (default $NESL/bin/vinterp.serial, built by
#              cmu-nesl/build_vinterp.sh)
# Override any of them in the environment.  Set up a host with: cmu-nesl/setup.sh
R=${R:-$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")/.." && pwd)}
NESL=${NESL:-$R/cmu-nesl}
if [ -z "${SBCL:-}" ]; then
  for c in "$(command -v sbcl 2>/dev/null)" "$HOME/.local/sbcl/bin/sbcl" /usr/local/bin/sbcl \
           /opt/homebrew/bin/sbcl /usr/bin/sbcl; do
    if [ -n "$c" ] && [ -x "$c" ]; then SBCL=$c; break; fi
  done
fi
# an SBCL installed under a prefix (make.sh --prefix) finds its contribs through SBCL_HOME
case "${SBCL:-}" in "$HOME"/.local/sbcl/*) export SBCL_HOME=${SBCL_HOME:-$HOME/.local/sbcl/lib/sbcl};; esac
VX_VINTERP=${VX_VINTERP:-$NESL/bin/vinterp.serial}
export R NESL SBCL VX_VINTERP
