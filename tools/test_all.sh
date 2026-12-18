#!/usr/bin/env bash
# Run the MetaFD core and MetaFD Studio regression suites (fast tier by default) and fail on any failure.
#   tools/test_all.sh            # fast tiers (before every commit)
#   tools/test_all.sh full       # full tiers
#   tools/test_all.sh fast core  # only the core suite (core | studio)
# Strategy and rules: julia/MetaFD/test/TESTING.md
set -u
TIER=${1:-fast}; WHICH=${2:-all}
cd "$(dirname "$0")/../julia/MetaFD" || exit 2
LOG=$(mktemp -d)/test_all; mkdir -p "$LOG"; rc=0
run() {   # name, env, command...
  local name=$1; shift; local t0=$SECONDS
  echo "== $name ($TIER) =="
  if env "$@" >"$LOG/$name.log" 2>&1; then echo "   PASS  $((SECONDS - t0)) s"
  else echo "   FAIL  $((SECONDS - t0)) s   (log: $LOG/$name.log)"; grep -E "Test Summary|Fail|Error" -A3 "$LOG/$name.log" | tail -25; rc=1; fi
}
studio_tier=$TIER; [ "$TIER" = gpu ] && studio_tier=remote
[ "$WHICH" != studio ] && run core MF_TEST_TIER=$TIER julia -t auto --project=. test/runtests.jl
[ "$WHICH" != core ] && run studio MS_TEST_TIER=$studio_tier julia -t auto --project=gui gui/test/runtests.jl
echo "logs: $LOG"; exit $rc
