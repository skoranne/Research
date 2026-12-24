#!/bin/bash
# DRC (virtual kit) and wiring trace of the photonic interposer, with a planted short and a planted open
cd "$(dirname "$0")"; K=${KLAYOUT:-/Applications/KLayout/klayout.app/Contents/MacOS/klayout}; T=$(mktemp -d); N=${1:-epic}      # epic or tpu4
$K -b -r sp90v/sp90v.drc -rd input=$PWD/out/${N}_pic.gds -rd output=$PWD/out/${N}_pic.lyrdb > /dev/null 2>&1 &
for p in none short open; do $K -b -r epic_connect.rb -rd input=out/${N}_pic.gds -rd probes=out/${N}_probes.json -rd plant=$p > $T/$p 2>&1 & done; wait
echo "sp90v (virtual) DRC violations: $(python3 -c "print(open('out/$N'+'_pic.lyrdb').read().count('<item>'))")"; grep -o "<category>.*</category>" out/${N}_pic.lyrdb | sort | uniq -c
for p in none short open; do echo "trace, planted $p: $(cut -c1-600 $T/$p | tr '\n' ' ')"; done; rm -rf $T
