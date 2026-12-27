# Implementation plan: Sinai-billiard photonic device key

Paper: `LaTeX/billiards_pic.tex`. Source of the idea: the poster "Pseudo-Random Number Generator using Sinai Billiards" by Advay Koranne.

## Design decisions already fixed by stage 1

| Decision | Value | Why |
|---|---|---|
| Outer wall | regular hexagon, side 30 µm | of the three regular polygons that tile the plane, only the hexagon can be closed by a disc (triangle and square always keep free orbits) |
| Disc radius | 0.76 of the side (22.8 µm) | free orbits exist below 3/4; far above it the six corners hardly exchange light (corner memory 5 collisions at 0.76, 38 at 0.84). The poster's 0.4 leaves free orbits. |
| Walls | copper side walls | an oxide wall loses 73 % of the light per hit; Cu loses 7 % of the film mode at 940 nm on average over the angles (bulk optical constants, stage 3g) |
| Platform | 0.50 µm silicon nitride (0.30 µm until stage 3f), 940 nm, silicon photodiodes | silicon diodes detect 940 nm (in silicon on oxide, not in a bulk image sensor), 1550 nm needs germanium; a thinner film loses too much light at the metal, a thicker one gains nothing |
| Reading | balanced (coherent), 2 rings x 8 phases | a CCD alone sees intensity only |
| Role | device key first (user, 2026-12-26), entropy source second, seeded generator third | a passive linear cavity repeats its output for a repeated input; the key stays inside the chip because twelve raw pairs reveal the matrix |

Authors (settled 2026-12-26): Advay Koranne (student at Catlin Gabel School when the work was done, 2018) and Sandeep Koranne (Technical Fellow, Siemens). "First" is claimed for the PIC only.

**Confirmed by the user (2026-12-26):** 940 nm nitride platform with coherent reading; the device key, not the entropy source, is the main claim.

## Stages

| Stage | Work | Files | Done when |
|---|---|---|---|
| **1. Paper, ray side** (this delivery) | mathematics, design rules, ray simulation, scales, plan | `src/billiard.jl`, `scripts/96_billiard.jl`, `results/billiard/`, `test/t_billiard.jl`, `test/mutations_billiard.jl`, `julia/BilliardRef/`, `LaTeX/billiards_pic.{tex,bib,pdf}` | PDF builds; citations checked; numbers come from the script; mutations killed |
| **2a. Wave solver** (done) | scalar solver with walls that cut the grid, copper as surface impedance, matched ports, Kerr term, gain with saturation | `src/billiard_wave.jl`, script `97_billiard_wave.jl exact` | met: hexagon k = 2.674946 at 160 cells per side; order 3.4; reflectance within 0.005 of Fresnel; energy constant to 3e-14 |
| **2b. Rays against waves** (done) | pulses against DynamicalBilliards.jl orbits, our rays, and bundles of rays; also `fdtd2d.jl` | sections `raywave`, `ports` | see `results/billiard/raywave.txt`, `ports.txt` |
| **2c. Wave chaos** (done) | level spacings in one symmetry class; speckle of the open cavity | sections `levels`, `ports` | met: Wigner accepted with disc, rejected without; exponential intensity and uniform phase in 60 of 60 port pairs |
| **2d. Nonlinear and pumped medium** (done) | Kerr decorrelation; laser pumping below saturation and with local saturation | sections `kerr`, `gain` | energy drift below 1e-12; nitride needs far more light than a CMOS laser gives; pumping keeps the phases of every path |
| **2e. Randomness** (done) | five of the ten SP 800-90B estimators, conditional min-entropy, the whole SP 800-22 suite on 1000 x 10^6 bits, key flip as in Charif 2017 | `src/billiard_nist.jl`, sections `entropy`, `nist`, `keyflip` | NIST examples reproduced; control without noise gives zero |
| 2f. Left open | other five SP 800-90B estimators (prediction, compression); dispersion, third dimension, rough walls | | before submission |
| **3a. Layout** (done) | cavity, six feeds, ten readouts, hybrids, diodes, heaters, pads, 2.1 x 1.5 mm | `billiard_pic/` | met: 71 optical and 94 electrical connections traced from the GDS, no rule violation (assumed rules), eight planted faults caught |
| **3b. Parts** (done) | splitters, tap, hybrid, bend, crossing, opening, heater | `src/billiard_pic.jl`, `scripts/98_billiard_pic.jl parts hybrid fine tolerance heater` | met: two grids; bends agree with `pic2d.jl` to 1 %. Loss out of the plane: see 3f |
| **3c. Corners** (done) | -40 to 125 C, laser free or fixed, film thickness, size, copies with displaced walls | sections `corners`, `devices` | met: entropy mode passes, device-key mode fails without a lock that follows the cavity |
| **3d. Bill of materials, power, threat table** (done) | every row marked simulated, literature or assumed; noise budget; digital part in Verilog | paper, sections `budget`, `layer`, `rtl` | met; no vendor quotation, electrical figures assumed |
| **3f. Parts and walls in three dimensions** (done) | all parts with the full Maxwell equations; film mode at a copper wall at all angles | `src/billiard_pic3d.jl`, `scripts/99_billiard_pic3d.jl`, `98_billiard_pic.jl walls`, `meep/billiard3d_meep.py` | met: guide index and copper wall agree with independent methods. Found: the wall reflects 0.88 of the film mode on average, not 0.967, so light lasts about 6 collisions, not 12, less than the 7 needed for full mixing |
| **3g. Redesign for a film of 0.5 um** (done) | new guide (0.38 um), splitters, coupler, hybrid and crossing; cavity waves, layout, budget, corners and copies repeated | same files; `bp3_guided`, second mode in `bp3_wall_exact` | met: walls reflect 0.93, light lasts about 8 collisions (7.5 needed), 1.2 % per hit goes into the second mode of the film and is counted as lost |
| **3h. Device key** (done) | copies with displaced corners and with rough walls, rereading with an error of the laser lock, secret bits against an attacker who knows the design | `98_billiard_pic.jl copies sense key`; `bp_align`, `bp_secret`, `bp_rough`, `bp_sense`, `bp_channel_bits`; `results/billiard/copies/`, `pic_key.txt` | met: response by reciprocity agrees with direct runs (ratio 1.00, 9 % of the change missed). Found: at most 77 bits from 5 nm in shape; 184 with walls rough by 1 nm and a lock within 3 GHz, 127 of them from roughness; a 256-bit key needs two or more cavities |
| 3e. Left open | laser lock to the cavity; layout with two or more cavities; error-correcting code and key format; measured roughness; whole cavity in three dimensions, with the second mode; correlation between frames; hash and generator; real process rules; design of a pumped cavity | | before submission or tape-out |

## Regression value for the FDTD code (stage 2, done)

`test/t_billiard_wave.jl` and `test/t_billiard_nist.jl` with golden files `billiard_wave.toml`, `billiard_nist.toml`; mutations in `test/mutations_billiard_wave.jl`.
`FDTD2D` (yee2 and compact4, staircase walls) runs the same beam as the new solver and is pinned by golden values too.

## Risks

| Risk | Evidence so far | Answer |
|---|---|---|
| Staircase walls spoil the fourth-order operator | solved: with cut walls k of the hexagon is off by 6e-6 at 40 cells per side (staircase: 0.8 %) | none needed |
| The light carries no entropy by itself | `entropy.txt`: 4 bits per symbol without signal, 0.08 at 1000 photons per reading, zero without noise | run the entropy mode dark or weak; strong light only for the device key |
| Ten readings of six phases are linearly dependent | four readings follow from the other six; twelve known pairs give the transfer matrix | challenge stays on chip; more feeds, or a nonlinear step after detection |
| Few collisions before the light is gone | about 8 collisions, spreading takes 7.5: hardly any margin | better mirror, fewer ports |
| Corners unevenly lit | from one feed, 45 % ends in the same corner and 4 % in the opposite one | six feeds, one per corner |
| Real copper with barrier metal is worse than bulk | not modelled | sweep the reflectance from 0.90 to 0.98 |
| Kerr effect in nitride too weak | confirmed, `kerr.txt` | the claim stays linear; other material or saturable gain for a nonlinear mode |
| Gain at 940 nm | nitride has none; about 100 /cm brings the cavity to lasing; a bonded 100 nm membrane gives about half of that but changes the index | pumped cavity as a design of its own |
| Polarisation | the cavity needs the field normal to the chip; common 940 nm dies emit in the plane | tensile wells, die on its side, or a rotator |
| Photodiode on bulk silicon | light leaves the guide downwards, 6 % absorbed near the surface | diode in silicon on oxide |
| Challenge light in the entropy mode | the tap leaves -47 dB, -42 dB with 20 nm width error, that is 29 to 80 photons per reading | subtract the running mean of each quadrature; show that the offset stays below 0.1 photon |
| Too few secret bits in one cavity | upper limits 62 to 310 bits for walls rough by 0.5 to 3 nm at a lock of 3 GHz; real codes give less; mask errors repeat between chips | two or more cavities per chip; measure real walls |
| Temperature | one line width per 73 K for the cavity but per about 12 K for a free-running laser (0.07 nm/K assumed) | a laser that follows the cavity within about 3 GHz (then 96 to 98 % equal symbols from -40 to 125 C); not designed yet |
| Ergodicity proof | the published local theorem covers the table class but not this table by name; our argument is a sketch | review by a specialist before submission |
| Novelty | billiard-based generators (Charif 2017) and chaotic silicon cavities as device keys (Grubel 2017) exist | claim the horizon rule, the equiprobable keying, and the combined design |
| Scope for TVLSI | no silicon yet | layout and corners are done; a test chip is the next step |

## Rules

Julia for all code (Python only for gdstk). Tests and killed mutations with each stage; `tools/test_all.sh` before any commit; no commit or push without the user's word.
Long runs in the background or on the GB10 under its guard and lock.
