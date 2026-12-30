# Billiard device key: photonic chip, control chip, driver, simulation of all three

Companion of `LaTeX/billiards_pic.tex`. No chip exists and there is no process for it: layers and rules are assumed.

```sh
cd julia/MetaFD && julia --project=. scripts/98_billiard_pic.jl spec     # part sizes -> billiard_pic/spec.json
cd ../../billiard_pic && python3 gen_quad.py                             # four cavities -> out/quad.gds, .json, .toml; gen_billiard.py: one cavity
python3 check_layout.py out/quad --plant                                 # connections, wiring, heaters, rules; then 13 planted faults (1 min)
python3 draw_layout.py out/quad ../LaTeX/billiards_quad                  # picture for the paper; out/billiard ../LaTeX/billiards_layout for the close-up of a cavity
```

Use the device: command line on the simulated chip (needs `iverilog` and `cc`), with every call and every register by name. `help` lists the commands.

```sh
julia billiard_pic/bk_sim.jl                                             # from the repository root; `quick` reads one cavity instead of four
julia billiard_pic/bk_sim.jl billiard_pic/tool/session.txt               # commands from a file, some minutes
julia billiard_pic/bk_sim.jl -build build && build/bk -spi /dev/spidev0.0 # the same tool on a Linux SPI port; compiled there, never used with a chip
```

In your own program: copy `asic/billiard_key.c`, `asic/billiard_key.h`, `asic/billiard_key_regs.h`, write the two callbacks of `bk_dev` (`tool/bk_spidev.c` is an example). Pins, commands, registers and frames: `LaTeX/billiard_key_datasheet.pdf`.

The whole device, from C to light (needs `iverilog` and `cc`):

```sh
cd julia/MetaFD
julia --project=. scripts/98_billiard_pic.jl roms                        # tables of the control chip and the simulated chips A and B
julia --project=. scripts/98_billiard_pic.jl chip                        # enrol, key again at 85 and -40 C, false helper data, other chip; 6 to 10 min
julia -t 2 --project=. test/runtests.jl billiard_device                  # the same with one cavity, 2 min
```

The program that runs on the host is `sim/demo.c`; copy it to write your own. On hardware only the two callbacks of `bk_dev` change.

Needs `gdstk`, `numpy`, `matplotlib`, and KLayout for the rules (`KLAYOUT` = path of the program). Python only because gdstk has no Julia version.

| File | Content |
|---|---|
| `spec.json` | sizes, written by the simulation script; do not edit |
| `layout_lib.py` | drawing: every guide is a pen with straights and 20 um bends; cavities, splitters, hybrids, heaters, pads |
| `gen_quad.py`, `gen_billiard.py` | floor plan and routing with four cavities and with one |
| `check_layout.py` | netlist from the GDS alone, compared with the intended one |
| `rules.drc` | assumed rules for KLayout |
| `rtl/bk_top.v`, `bk_spi.v`, `bk_lock.v`, `bk_regs.v` | control chip: sequencer, SPI, laser lock, registers. Size: `results/billiard/pic_chip.txt`. Converters and heater drivers are not designed. The largest accepted misfit is fixed in the chip (`BK_MISFIT_MAX`, 0.05), the register can only lower it. After `LOCKDOWN.CFG`, KEYGEN reports a reading that does not fit as a failed check, shows no misfit and takes the same steps either way: the misfit of chosen helper data tells the offsets (`98_billiard_pic.jl oracle`) |
| `rtl/bk_burst.v`, `bk_fit.v`, `bk_math.v` | seven settings of the phase heaters and their calibration; phases of rows and columns, grid numbers, misfit; divider, root, CORDIC |
| `rtl/bk_crypt.v`, `bk_sha256.v` | key, helper data, HMAC, random numbers |
| `rtl/bk_params.vh`, `rtl/rom/` | tables, written by `98_billiard_pic.jl roms`; do not edit |
| `sim/photonics.v`, `chip_sim.v`, `chip_A.txt`, `chip_B.txt` | photonic chip in real numbers (cavity fields from the wave solver; what is assumed is marked A) and the wrapper with two named pipes |
| `sim/demo.c`, `pipe_spi.c` | example host program and its bus |
| `asic/regs.toml` | register map, the only source; `julia asic/gen_regs.jl` writes `rtl/bk_regs.v`, `asic/billiard_key_regs.h`, `asic/billiard_key_map.c` (names for tools) and the register tables of data sheet and paper |
| `asic/billiard_key.h`, `.c` | programming interface in C99 for a host processor (C because firmware is written in it) |
| `bk_sim.jl`, `tool/bk.c`, `tool/bk_spidev.c`, `tool/session.txt` | launcher of the simulated device, command line, Linux SPI port, example session |
| `asic/model.jl` | model of the chip at SPI level with a simulated cavity; the C driver runs against it in `test/t_billiard_asic.jl` |
| `rtl/billiard_channel.v`, `rtl/tb.v` | symbol decision and SP 800-90B health tests of one reading; checked by `98_billiard_pic.jl rtl` and `test/t_billiard_pic.jl` |
