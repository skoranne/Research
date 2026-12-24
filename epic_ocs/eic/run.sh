#!/bin/bash
# run inside hpretl/iic-osic-tools: corners x loads for hv_driver.spice
cd /work
for c in tt ss ff; do for cl in 1p 2p 5p; do
  sed -e "s|PDKLIB|$PDK_ROOT/sky130A/libs.tech/ngspice/sky130.lib.spice|" -e "s|CORNER|$c|" -e "s|CLOAD|$cl|" hv_driver.spice > /tmp/d.spice
  echo "== corner $c load $cl"; ngspice -b /tmp/d.spice 2>&1 | grep -E "^(tr|tf|vout_hi|vout_lo|va_min|vb_min|ihv_hi|ihv_lo|q) |rror|fatal" | cut -c1-70
done; done
