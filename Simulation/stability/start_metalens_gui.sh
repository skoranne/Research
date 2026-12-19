#!/usr/bin/env bash
set -euo pipefail

# Start MetaLens / Nonlinear Optics web GUI (JuliaXLS-inspired).
# Serves SHG geometric-phase metalens design + Kerr nano-pillar (compact4) sims.
#
# Usage:
#   ./start_metalens_gui.sh
#   PORT=8799 ./start_metalens_gui.sh
#
# Env:
#   PORT           HTTP port (default: 8799)
#   HOST           Bind host (default: 127.0.0.1, server binds localhost)
#   JULIA_PROJECT  Julia project for MetaFD (default: ../../julia/MetaFD)

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PORT="${PORT:-8799}"
export JULIA_PROJECT="${JULIA_PROJECT:-$ROOT/../../julia/MetaFD}"

cd "$ROOT"
echo "MetaLens GUI: http://127.0.0.1:${PORT}/"
echo "Julia project: ${JULIA_PROJECT}"
exec python3 "$ROOT/metalens_gui_server.py"
