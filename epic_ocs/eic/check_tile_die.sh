#!/bin/bash
# Connectivity trace of a tile die with a planted bridge, then the SKY130 KLayout DRC deck on the whole die:  ./check_tile_die.sh NAME [threads]
cd "$(dirname "$0")"; N=$1; O=$PWD/../out; K=${KLAYOUT:-/Applications/KLayout/klayout.app/Contents/MacOS/klayout}; P=${PDK:-$HOME/.volare/sky130A}/libs.tech/klayout; T=$(mktemp -d); M=$2; TH=$2
$K -b -r tile_die_connect.rb -rd input=$O/die_$N.gds -rd info=$O/die_$N.json > $T/a 2>&1 & $K -b -r tile_die_connect.rb -rd input=$O/die_$N.gds -rd info=$O/die_$N.json -rd plant=1 > $T/b 2>&1 & 
if [ "$M" != trace ]; then for part in "feol 1 0 0" "beol 0 1 0" "offgrid 0 0 1"; do set -- $part; $K -b -r $P/drc/sky130A_mr.drc -rd input=$O/die_$N.gds -rd top_cell=epic_die_$N -rd report=$O/die_${N}_drc_$1.lyrdb -rd feol=$2 -rd beol=$3 -rd offgrid=$4 -rd thr=${TH:-4} > $T/$1 2>&1 & done; fi; wait
echo "trace: $(tail -1 $T/a)"; echo "trace, planted bridge: $(tail -1 $T/b)"
[ "$M" = trace ] || { echo "SKY130 KLayout DRC deck, whole die: $(python3 -c "print(sum(open('$O/die_${N}_drc_'+p+'.lyrdb').read().count('<item>') for p in ('feol','beol','offgrid')))") violations"; grep -o "<category>'.*" -h $O/die_${N}_drc_*.lyrdb | sort | uniq -c; }
