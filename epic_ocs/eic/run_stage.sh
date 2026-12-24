#!/bin/bash
# Stacked 10 V output stage: corners x loads, one ngspice per corner in parallel.
# Run inside hpretl/iic-osic-tools with this directory mounted at /work:
#   docker run --rm --cpus=5 -v $PWD:/work --entrypoint /bin/bash hpretl/iic-osic-tools:latest \
#     -c 'export PDK_ROOT=/foss/pdks PATH=/foss/tools/ngspice/bin:$PATH; bash /work/run_stage.sh'
# Optional: TB=<testbench file> (default hv_stage_tb.spice), TEMP=<deg C> (default 27).
cd /work
TB=${TB:-hv_stage_tb.spice}; TEMP=${TEMP:-27}
KEYS="tr|tf|vout_hi|vout_lo|va_min|vb_min|vx1_max|vy2_max|vy1_min|vds_nc1_max|vds_nc2_max|vsd_pc1_max|vsd_pc2_max|vds_noc_max|vsd_poc_max|vgd_nc_max|vgd_pc_max|vsg_pa_max|vsg_pb_max|vgs_nc_max|ihv_hi|ihv_lo|ihv_cyc"
T=$(mktemp -d)
for c in tt ss ff sf fs; do (
  for cl in 1p 2p 5p; do
    sed -e "s|PDKLIB|$PDK_ROOT/sky130A/libs.tech/ngspice/sky130.lib.spice|" -e "s|CORNER|$c|" -e "s|CLOAD|$cl|" -e "s|TEMPC|$TEMP|" $TB > $T/$c$cl.spice
    ngspice -b $T/$c$cl.spice > $T/$c$cl.out 2>&1
  done ) &
done; wait
for c in tt ss ff sf fs; do for cl in 1p 2p 5p; do
  echo "== corner $c load $cl temp $TEMP"
  grep -E "^($KEYS) |rror|fatal" $T/$c$cl.out | cut -c1-70
done; done
