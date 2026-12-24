#!/bin/bash
# Assemble the driver die and check it:  ./assemble_die.sh FLOW_DIR
#   1 output stage layout (gen_hv_stage.py), SKY130 KLayout DRC deck and LVS deck on it
#   2 die (gen_driver_die.py) and the KLayout width/spacing check of met2-met5 over the whole die (driver_die_metal.drc)
#     and the SKY130 KLayout DRC deck over the whole die, all layers
#   3 connectivity trace of the whole die through the drawn metal (driver_die_connect.rb), with its planted-bridge control
set -e
cd "$(dirname "$0")"; FLOW=${1:?flow directory}; O=$PWD/../out
K=${KLAYOUT:-/Applications/KLayout/klayout.app/Contents/MacOS/klayout}; P=${PDK:-$HOME/.volare/sky130A}/libs.tech/klayout
T=$(mktemp -d); printf '#!/bin/sh\necho " total                 0K"\n' > $T/pmap; chmod +x $T/pmap      # the LVS deck calls the Linux tool pmap for its log
cnt() { python3 -c "import re,sys; print(len(re.findall('<item>', open(sys.argv[1]).read())))" "$1"; }
python3 gen_hv_stage.py
$K -b -r $P/drc/sky130A_mr.drc -rd input=$O/hv_stage.gds -rd report=$O/hv_stage_drc.lyrdb -rd feol=1 -rd beol=1 -rd offgrid=1 > $T/drc.log 2>&1
echo "stage: SKY130 KLayout DRC deck violations: $(cnt $O/hv_stage_drc.lyrdb)"
if PATH=$T:$PATH $K -b -r $P/lvs/sky130.lvs -rd input=$O/hv_stage.gds -rd report=$O/hv_stage.lvsdb -rd schematic=$PWD/hv_stage_lvs.spice -rd target_netlist=$O/hv_stage_extracted.cir -rd lvs_sub=vss > $T/lvs.log 2>&1
then echo "stage: LVS netlists match"; else echo "stage: LVS MISMATCH"; fi
sed 's/^MPO y1 a /MPO y1 b /' hv_stage_lvs.spice > $T/bad.spice
if PATH=$T:$PATH $K -b -r $P/lvs/sky130.lvs -rd input=$O/hv_stage.gds -rd report=$T/bad.lvsdb -rd schematic=$T/bad.spice -rd lvs_sub=vss > $T/lvs2.log 2>&1
then echo "stage: LVS control (one gate miswired in the netlist) NOT caught"; else echo "stage: LVS control (one gate miswired in the netlist) caught"; fi
python3 gen_driver_die.py $FLOW > $T/die.log
$K -b -r driver_die_metal.drc -rd input=$O/driver_die.gds -rd output=$O/driver_die.lyrdb > $T/metal.log 2>&1
echo "die: KLayout metal width/spacing violations, met2-met5, whole die: $(cnt $O/driver_die.lyrdb)"
$K -b -r $P/drc/sky130A_mr.drc -rd input=$O/driver_die.gds -rd top_cell=ocs_driver_die -rd report=$O/driver_die_full_drc.lyrdb -rd feol=1 -rd beol=1 -rd offgrid=1 -rd thr=8 > $T/full.log 2>&1
echo "die: SKY130 KLayout DRC deck (all layers, core and stages included) violations: $(cnt $O/driver_die_full_drc.lyrdb)"
python3 -c "import json; d=json.load(open('$O/driver_die.json')); print('die: own checker', d['violations'], 'pin exits', d['core_pin_escapes'])"
echo "die: connectivity trace $($K -b -r driver_die_connect.rb -rd input=$O/driver_die.gds -rd probes=$O/driver_die_probes.json 2>&1 | grep stages)"
echo "die: trace control (planted bridge) $($K -b -r driver_die_connect.rb -rd input=$O/driver_die.gds -rd probes=$O/driver_die_probes.json -rd plant=1 2>&1 | grep stages)"
rm -rf $T
