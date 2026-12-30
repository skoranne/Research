# A Sinai billiard on a chip: the film

A narrated Manim film of about one hour in eight parts on the paper `LaTeX/billiards_pic.tex`: the Sinai billiard, what it gives and does not give as a generator of random numbers, and the photonic chip and control
chip that take a device key from it. Everything it shows is theory and simulation; no chip has been made. The film says so, and it keeps to the paper: `facts.md` is the fact sheet the parts were written from.

| Part | File | Content |
|---|---|---|
| 1 | `talk/s01.py` | A key from chaos: the idea, the device, its limits, a map of the film |
| 2 | `talk/s02.py` | Billiards, the mathematics: Birkhoff coordinates, the empty hexagon, Sinai's disc, Lyapunov exponent |
| 3 | `talk/s03.py` | The three-quarter theorem with its proof, and the choice of the disc |
| 4 | `talk/s04.py` | Random numbers from a billiard: what holds and what does not |
| 5 | `talk/s05.py` | From rays to light: the cavity, the wave solver, speckle, pumping |
| 6 | `talk/s06.py` | The photonic chip: feeds, coherent detection, four cavities, layout, package (proposed) |
| 7 | `talk/s07.py` | The key: secret bits, temperature, oven and laser lock, helper data, the count |
| 8 | `talk/s08.py` | Control chip, security, comparison with electronic keys, what remains |

Why Python: Manim is a Python library, and the film was asked for in Manim. The data it shows come from the Julia code of the paper.

## What is drawn from what
- Ray orbits: `trace()` in `talk/common.py`, the same rule as the paper's ray code. `python check_orbit.py` compares it with orbits written by that code (`data/billiards_orbit_*.dat`): the first 29 to 41 collisions agree to 1e-6.
- Wave pictures: `data/field_movie.bin`, 150 frames of the paper's own solver, written by `julia -t 4 --project=julia/MetaFD julia/MetaFD/scripts/99_billiard_video.jl` (25 MB, not tracked: run the script first).
- Plots: `data/billiards_*.dat` are copies of `LaTeX/data/`; `data/pNN_*` are small extracts of `julia/MetaFD/results/billiard/` made for part NN (`data/p04_make.jl` writes those of part 4 with the paper's ray code).
- Pictures: layout, cavity and package are the figures of the paper. The package is a proposal.
- Sketches (arrows of a matrix, response curves, clouds of points) are labelled as sketches on screen.

## Build
The film is rendered on a machine with Manim Community 0.22, ffmpeg, LaTeX and the Kokoro voice model (on spark-bc08: the environment of `video/pramatra`).
```sh
export PATH=/path/to/env/bin:$PATH KOKORO=/path/to/tts      # kokoro-v1.0.onnx and voices-v1.0.bin
(cd talk && python tts.py)                                   # one voice clip per beat, into talk/voice
./run.sh 03 draft && python sheet.py 03                      # one part at 480p, and a contact sheet of the last frame of every beat in sheets/
printf "%02d\n" $(seq 1 8) | xargs -P 3 -I{} ./run.sh {} full   # 1080p30, 15 to 25 minutes for each part
python build.py                                              # final/part_NN_*.mp4 with subtitles, final/billiards_full.mp4 with chapters, final/narration_script.md
```
`run.sh` switches Manim's cache off: after a cached animation the next voice clip is dropped. The framework (`Talk`, `beat`, the audit of overlapping text) is that of `video/pramatra`.
Videos, voice clips, sheets and the cache are not tracked.
