# PRAMATRA video: brief for scene writers

Goal: a 2.5-hour narrated Manim explainer in 16 parts (~9 min each, ~1300-1500 spoken words per part), from physics to assembling the machine. Truth first: every number comes from facts.md (with its source); never stronger than the evidence (everything is SIMULATION; nothing has been built; say so where it matters). Explain like a good lecture: build intuition, then the number.

Files (local worktree: /Users/skoranne/GITHUB/Research/.claude/worktrees/cv-qpu-66c517/video/pramatra; remote copy: spark-bc08.local:/scratch1/skoranne/RESEARCH_MM/pramatra_video):
- talk/common.py: framework. Read it fully. Scene = `class SNN(Talk)` in talk/sNN.py with num/title/sub; `self.opening(text)`, `self.sec("Section title")`, `self.beat("narration | next part", anim0, anim1, ...)` (each "|" starts the next animation; a bare Mobject fades in), `self.wipe()`, `self.closing(text, *points)`. Helpers: T (Tex), M (MathTex), card, box, col, row, Net, chip(rows, cols), waveguides, bars, fieldmap("file.bin") (FDTD |H| images from data/; stretch vertically with .stretch_to_fit_height if thin).
- talk/s00.py: a minimal example.
- facts.md: the facts by part, with real data files you may load (copy into data/ with prefix pNN_ and load with os.path.join(DATA, ...)). Repo root for data: /Users/skoranne/GITHUB/Research/.claude/worktrees/cv-qpu-66c517.
- Live studio site http://localhost:8795/ (needs its pw-token for API; read-only).

Style: dark background, palette in common.py; at most ~3 text blocks on screen; animate the idea (photons moving along guides, gates as matrices, grids growing, bars rising, timelines); use real data plots wherever facts.md names a file. Tex only (no unicode outside math); escape %, &, _ in Tex. Keep within the 14x8 frame (the audit prints OUT/OVER lines: fix them all).

Render a draft (from the local folder):
  rsync -a talk/sNN.py data/pNN_* spark-bc08.local:/scratch1/skoranne/RESEARCH_MM/pramatra_video/ --relative   (or rsync each file into talk/ and data/)
  ssh spark-bc08.local 'cd /scratch1/skoranne/RESEARCH_MM/pramatra_video; export PATH=$PWD/env/bin:$PATH; (cd talk && python tts.py NN) && ./run.sh NN draft && python sheet.py NN'
  rsync -a spark-bc08.local:/scratch1/skoranne/RESEARCH_MM/pramatra_video/sheets/sNN_* sheets/   then Read the PNGs and fix layout.
The AUDIT line prints the part's length: aim for 480-660 s. Only touch your own sNN.py and data/pNN_* files; never edit common.py (ask the lead in your final report if a helper is missing). Do not commit. Do not render "full" quality.

Parts:
 1 What PRAMATRA is — map of the whole film
 2 Light as qubits: dual rail, couplers, phases, HOM, the photon-pair source (SPDC, squeezing)
 3 Entanglement: GHZ tile, fusion links, Mermin/CHSH/PPT, distinguishability
 4 The PIC ASIC: materials, PDK, tiles, GDSII, 4x4 floorplan
 5 FDTD of the PIC (CRUCIAL, may run to 12 min): compact 4th-order scheme vs Yee, convergence, field maps of link/GHZ/CNOT tiles, tolerance corners, stress test, V&V
 6 Design and optimisation: tunable tile, trim calibration, loss budget
 7 Compiler and transpiler: QASM front end, lowering, passes, routing on the 4x4 grid, MINSPM regression
 8 Control theory and the clock: controller, events (.qpue), guarded leaves, delay loops, feed-forward, bitstream/pipeline
 9 The QASM IDE / web studio
10 Shor's algorithm: 15, 21, 33, 35, honest limits, kept fraction vs loss
11 Debug and verification: tests, mutations, audits, bugs found
12 Quantum error correction: surface codes, BP+OSD, sign errors, thresholds, BCH, decoder
13 Optical circuit switches: OCS, Palomar-class, torus/Dhillon-Karmarkar, BF16
14 Scale-out (CRUCIAL, may run to 12 min): from 4x4 to 64Q, 256, PG(n,q)/algebraic codes, seams, logical qubit tables
15 Limits and open problems (blunt)
16 Assembling a PRAMATRA QPU component by component (animated build in assembly order from facts.md part 15 BOM), then closing of the whole film
