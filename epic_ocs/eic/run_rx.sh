#!/bin/bash
# Receiver: corners x photocurrent x input capacitance x supply/temperature. Inside hpretl/iic-osic-tools with this directory at /work.
cd /work; T=$(mktemp -d)
one() { read c ipd cin vt <<< "$1"; IFS=, read vdd temp iref <<< "$vt"; f=$T/$(echo "$1" | tr ' ,' '__')
  sed -e "s|PDKLIB|$PDK_ROOT/sky130A/libs.tech/ngspice/sky130.lib.spice|" -e "s|CORNER|$c|;s|TEMPC|$temp|;s|VDDV|$vdd|g;s|IREF\$|$iref|;s|IPD\*|$ipd*|;s| CIN\$| $cin|" pd_rx_tb.spice > $f.spice
  ngspice -b $f.spice > $f.out 2>&1; echo "RX $c $ipd $cin $vdd $temp $iref $(grep -E '^(r1|f1|r2|f2|vin_max) ' $f.out | awk '{print $1"="$3}' | tr '\n' ' ') $(grep -ciE 'error|fatal' $f.out)"; }
export -f one; export T
for c in tt ss ff sf fs; do for ic in 90u,1.5p 200u,1.5p 400u,1.5p 400u,0.7p; do for vt in 1.8,27,40u 1.62,125,36u 1.95,-40,44u; do echo "$c ${ic/,/ } $vt"; done; done; done | xargs -P 14 -I{} bash -c 'one "{}"'
