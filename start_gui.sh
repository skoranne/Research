#!/usr/bin/env bash
# MetaFD Studio: start / stop / check the web GUI (julia/MetaFD/gui). Safe to run again at any time: if the
# server is already up it only prints the URL; if it died, it starts it again.
#
#   ./start_gui.sh                 start (or confirm running) on port 8790 and print the URL
#   ./start_gui.sh --open          same, and open the browser
#   ./start_gui.sh stop|restart|status|log
#   PORT=8791 ./start_gui.sh       another port;  MS_GUI_THREADS=8,1 for fewer threads;  JULIA=/path/to/julia
#
# The server is Julia HTTP.jl (gui/serve.jl) bound to 127.0.0.1 only, supervised by gui/run.sh, which restarts it
# after a crash (gives up after 5 fast failures in a row). PID file and log: julia/MetaFD/gui/runs/server.{pid,log}.
# From another machine use an ssh tunnel:  ssh -L 8790:127.0.0.1:8790 <this host>
set -u
PORT=${PORT:-8790}
ROOT="$(cd "$(dirname "$0")" && pwd)"
MF="$ROOT/julia/MetaFD"; RUNS="$MF/gui/runs"; PIDF="$RUNS/server.pid"; LOG="$RUNS/server.log"
JULIA=${JULIA:-julia}
# resolve the real julia binary (juliaup's `julia` is a launcher; signals to it do not reach the server)
REAL=$("$JULIA" --startup-file=no -e 'print(joinpath(Sys.BINDIR, Base.julia_exename()))' 2>/dev/null) && JULIA=$REAL
export JULIA
mkdir -p "$RUNS"

alive() { [ -f "$PIDF" ] && kill -0 "$(cat "$PIDF")" 2>/dev/null; }
up()    { curl -s -o /dev/null -m 2 -w '%{http_code}' "http://127.0.0.1:$PORT/" | grep -q 200; }

stop() {
  if alive; then
    local p; p=$(cat "$PIDF")
    local kids; kids=$(pgrep -P "$p")                 # the julia server(s) under the supervisor
    kill -TERM "$p" 2>/dev/null                       # supervisor first, so it does not restart the server
    [ -n "$kids" ] && kill -TERM $kids 2>/dev/null
    for _ in $(seq 1 20); do up || break; sleep 0.5; done
    echo "stopped (supervisor pid $p)"
  else echo "not running"; fi
  rm -f "$PIDF"
}

start() {
  if up; then
    alive && echo "MetaFD Studio already running: http://127.0.0.1:$PORT/" && return 0
    echo "port $PORT is in use by another process (not started by this script); use PORT=... or stop it" >&2; return 1
  fi
  alive && stop >/dev/null                    # supervisor alive but server not answering: restart cleanly
  command -v "$JULIA" >/dev/null || { echo "julia not found (set JULIA=/path/to/julia)" >&2; return 1; }
  if [ ! -d "$MF/gui/.instantiated" ]; then
    echo "first start: installing Julia packages for the GUI (once) ..."
    (cd "$MF" && "$JULIA" --project=gui -e 'using Pkg; Pkg.instantiate()') && mkdir -p "$MF/gui/.instantiated"
  fi
  echo "starting MetaFD Studio on port $PORT (log: $LOG) ..."
  (cd "$MF" && exec nohup gui/run.sh --port "$PORT" >>"$LOG" 2>&1) &
  echo $! >"$PIDF"
  for i in $(seq 1 180); do                   # first start compiles: up to ~3 min
    up && { echo "MetaFD Studio is up: http://127.0.0.1:$PORT/   (stop: $0 stop)"; return 0; }
    alive || { echo "server failed to start; last log lines:" >&2; tail -20 "$LOG" >&2; return 1; }
    sleep 1
  done
  echo "still starting after 3 min (supervisor pid $(cat "$PIDF")); watch: tail -f $LOG" >&2
}

case "${1:-start}" in
  start) start ;;
  --open) start || exit 1; if command -v open >/dev/null; then open "http://127.0.0.1:$PORT/"; else xdg-open "http://127.0.0.1:$PORT/"; fi ;;
  stop) stop ;;
  restart) stop; start ;;
  status) if up; then echo "up: http://127.0.0.1:$PORT/ (supervisor pid $(cat "$PIDF" 2>/dev/null || echo ?))"; else echo "down"; fi ;;
  log) tail -50 "$LOG" ;;
  *) sed -n 2,13p "$0"; exit 2 ;;
esac
