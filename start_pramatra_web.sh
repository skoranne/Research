#!/usr/bin/env bash
# PRAMATRA 4x4 Photonic QPU Interactive Webserver launcher (JuliaXLS-style HTTP.jl server).
#
#   ./start_pramatra_web.sh                         start on http://127.0.0.1:8795/
#   ./start_pramatra_web.sh --open                  start and open in default browser
#   ./start_pramatra_web.sh stop|restart|status|log
#   PORT=8796 HOST=0.0.0.0 ./start_pramatra_web.sh  custom port / expose on LAN machine
set -u
PORT=${PORT:-8795}
HOST=${HOST:-127.0.0.1}
ROOT="$(cd "$(dirname "$0")" && pwd)"
MF="$ROOT/julia/MetaFD"
RUNS="$MF/pramatra_web/runs"
PIDF="$RUNS/pramatra_web.pid"
LOG="$RUNS/pramatra_web.log"
JULIA=${JULIA:-julia}
REAL=$("$JULIA" --startup-file=no -e 'print(joinpath(Sys.BINDIR, Base.julia_exename()))' 2>/dev/null) && JULIA=$REAL
export JULIA
mkdir -p "$RUNS"

PROBE_HOST="$HOST"
[ "$PROBE_HOST" = "0.0.0.0" ] && PROBE_HOST="127.0.0.1"

alive() { [ -f "$PIDF" ] && kill -0 "$(cat "$PIDF")" 2>/dev/null; }
up()    { curl -s -o /dev/null -m 2 -w '%{http_code}' "http://$PROBE_HOST:$PORT/" | grep -q 200; }

stop() {
  if alive; then
    local p; p=$(cat "$PIDF")
    kill -TERM "$p" 2>/dev/null
    for _ in $(seq 1 20); do up || break; sleep 0.3; done
    echo "stopped PRAMATRA web server (pid $p)"
    rm -f "$PIDF"
  else
    echo "not running"
  fi
}

start() {
  if up; then
    alive && echo "PRAMATRA 4x4 QPU Webserver already running: http://$PROBE_HOST:$PORT/" && return 0
    echo "port $PORT is already in use; set PORT=... to use another port" >&2; return 1
  fi
  alive && stop >/dev/null
  command -v "$JULIA" >/dev/null || { echo "julia not found (set JULIA=/path/to/julia)" >&2; return 1; }
  if [ ! -d "$MF/gui/.instantiated" ]; then
    echo "first start: instantiating Julia HTTP/JSON environment (once) ..."
    (cd "$MF" && "$JULIA" --project=gui -e 'using Pkg; Pkg.instantiate()') && mkdir -p "$MF/gui/.instantiated"
  fi
  echo "starting PRAMATRA 4x4 QPU Webserver on http://$PROBE_HOST:$PORT/ (bind $HOST:$PORT, log: $LOG) ..."
  (cd "$MF" && exec nohup "$JULIA" -t auto,1 --project=gui pramatra_web/serve.jl --host "$HOST" --port "$PORT" >>"$LOG" 2>&1) &
  echo $! >"$PIDF"
  for _ in $(seq 1 120); do
    up && { echo "PRAMATRA 4x4 QPU Webserver is UP: http://$PROBE_HOST:$PORT/   (stop: $0 stop)"; return 0; }
    alive || { echo "server failed to start; last log lines:" >&2; tail -25 "$LOG" >&2; return 1; }
    sleep 1
  done
  echo "still starting after 120s (pid $(cat "$PIDF")); watch: tail -f $LOG" >&2
}

case "${1:-start}" in
  start)   start ;;
  --open)  start || exit 1; if command -v open >/dev/null; then open "http://$PROBE_HOST:$PORT/"; else xdg-open "http://$PROBE_HOST:$PORT/"; fi ;;
  stop)    stop ;;
  restart) stop; start ;;
  status)  if up; then echo "up: http://$PROBE_HOST:$PORT/ (pid $(cat "$PIDF" 2>/dev/null || echo ?))"; else echo "down"; fi ;;
  log)     tail -50 "$LOG" ;;
  *)       sed -n 2,7p "$0"; exit 2 ;;
esac
