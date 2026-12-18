#!/usr/bin/env bash
# Keeps MetaFD Studio running (restarts after a crash). Options are those of gui/serve.jl.
#   gui/run.sh [--port 8790] [--host 127.0.0.1] [--open]
cd "$(dirname "$0")/.." || exit 1
JULIA="${JULIA:-julia}"
fails=0
while true; do
  start=$(date +%s)
  "$JULIA" -t "${MS_GUI_THREADS:-auto,1}" --project=gui gui/serve.jl "$@"
  code=$?
  [ "$code" -eq 0 ] && exit 0
  if [ $(( $(date +%s) - start )) -lt 30 ]; then fails=$((fails + 1)); else fails=0; fi
  [ "$fails" -ge 5 ] && { echo "[run.sh] failed 5 times in a row; giving up" >&2; exit 1; }
  echo "[run.sh] server exited ($code); restarting in 2 s"; sleep 2
done
