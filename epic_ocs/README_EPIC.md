> The TPU chip (`tpu4`), its optical clone and every command are in [REPRODUCE.txt](REPRODUCE.txt); one script runs all of it: `julia run_capstone.jl`.

# EPIC chip: two KAPORIN and two GDN_HLS tiles joined by the projective-plane optical switch

A photonic chip (32.2 x 16.5 mm) carries six SKY130 dies face down: the driver die (238 outputs of 10 V), two KAPORIN tiles, two GDN_HLS
tiles and a host interface. All traffic between tiles goes as light through the protected PG(2,2) switch (two planes, 7 ports, 2 spare).

**The photonic process `sp90v` is invented** (virtual rules, assumed photodiode and metals); it is not SkyWater's SP90 kit. The dies use the public SKY130 kit.

## Rebuild
| step | command |
|---|---|
| tile RTL, check | `julia --project=$HOME/GITHUB/bsc_julia system/run_tiles.jl rtl`, `system/tile_check.jl kaporin RTLDIR` (also `gdn`), `system/tile_mutations.jl RTLDIR` |
| place and route, timing | `system/run_tiles.jl flow kaporin`, copy the layout to `epic_chip/final_kaporin`, `system/run_tiles.jl sta kaporin` (also `gdn`) |
| laid-out netlist, simulated | `system/gate_check.jl kaporin [controls]` |
| receiver | `eic/gen_pd_rx.py`, `eic/check_cell.sh pd_rx 's/^MM2 pdin iref /MM2 pdin rx /'`, `eic/run_rx.sh` (ngspice) |
| dies | `eic/gen_tile_die.py FLOW_DIR epic_tile_gdn out/die_gdn.gds` (`- phy out/die_phy.gds` for the host), `eic/check_tile_die.sh gdn` |
| photonic chip | `gen_epic.py`, `check_pic.sh`, `system/light_check.jl` |
| everything together | `klayout -b -r epic_assembly.rb -rd chip=out/epic_chip.json`, `system/system_check.jl`, `draw_epic.py` |

Python only where gdstk reads or writes layout; Ruby is KLayout's script language; the rest is Julia. Simulations run on spark-bc08.
Results are in `out/*checks*.txt`, `out/tile_timing.txt`, `out/epic_summary.txt`, `eic/pd_rx_results.txt`.

## Open
- GDN_HLS die: rule check now 0 (one metal patch, `final_gdn/patches.json`).
- Antenna rule: 323 nets (KAPORIN) and 2,304 nets (GDN_HLS) are over the flow's estimate of the limit. Must be fixed before any tape-out.
- No ESD protection on any pad. The 10 V stage puts 5.75 V on 5.5 V gates when the supply is 10 % high.
- Loss: 43 to 93 waveguide crossings per path. The couplers first drawn were wrong (FDTD: 33 % and 46 % passed) and were redesigned (99.6 %, 99.2 %);
  a designed crossing (0.012 dB, 2D FDTD, up to 0.035 dB in corners) replaces the plain one (0.416 dB). Path loss: see `out/light_checks.txt`. All 2D, no 3D check.
- No bias trim for the passive phase error of the 245 interferometers; the simulation takes them as ideal switches.
- Gate-level simulation is a test, not a proof of equivalence. Dynamic power, supply drop over the photonic chip and heat were not analysed.
- Link: one bit = 200 ns (5 Mbit/s per port), set by the 20 MHz clock and the receiver; no flow control, the host paces and repeats.
