#!/bin/bash
# DRC and LVS of one slot cell with the SKY130 KLayout decks:  ./check_cell.sh CELL 'sed expression that miswires the schematic'
cd "$(dirname "$0")"; C=$1; O=$PWD/../out; K=${KLAYOUT:-/Applications/KLayout/klayout.app/Contents/MacOS/klayout}; P=${PDK:-$HOME/.volare/sky130A}/libs.tech/klayout
T=$(mktemp -d); printf '#!/bin/sh\necho " total                 0K"\n' > $T/pmap; chmod +x $T/pmap
$K -b -r $P/drc/sky130A_mr.drc -rd input=$O/$C.gds -rd report=$O/${C}_drc.lyrdb -rd feol=1 -rd beol=1 -rd offgrid=1 > $T/drc.log 2>&1 &
lvs() { PATH=$T:$PATH $K -b -r $P/lvs/sky130.lvs -rd input=$O/$C.gds -rd report=$T/$2.lvsdb -rd schematic=$1 -rd target_netlist=$T/$2.cir -rd lvs_sub=vss > $T/$2.log 2>&1 && echo match > $T/$2.r || echo mismatch > $T/$2.r; }
sed "$2" ${C}_lvs.spice > $T/bad.spice; lvs $PWD/${C}_lvs.spice good & lvs $T/bad.spice bad & wait
cp $T/good.cir $O/${C}_extracted.cir; cp $T/good.lvsdb $O/$C.lvsdb
echo "$C: SKY130 KLayout DRC deck violations: $(grep -c '<item>' $O/${C}_drc.lyrdb); LVS: $(cat $T/good.r); LVS with a miswired netlist: $(cat $T/bad.r)"
grep -o "<category>[^<]*" $O/${C}_drc.lyrdb | sort | uniq -c | head -20
