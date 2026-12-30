# Sinai billiard video: brief for scene writers

Goal: a one-hour narrated Manim film in 8 parts of 7.5 minutes each (430 to 480 s by the AUDIT line, about 1150 to 1300 spoken words per part) on the paper
`LaTeX/billiards_pic.tex`: the Sinai billiard, what it gives and does not give as a generator of random numbers, and the design of the photonic chip (PIC) and its control chip that take a device key from it.
Truth first: every number comes from `facts.md` or from the paper itself (the paper wins); never stronger than the evidence. Read the "Read this first" block of facts.md and obey it in every sentence of narration.
Explain like a good lecture for engineers and students: build the picture, then give the number. One idea per beat.

Files (local: /Users/skoranne/GITHUB/Research/video/billiards; remote copy on spark-bc08.local: /scratch1/skoranne/RESEARCH_MM/billiard3d/video):
- talk/common.py: framework. Read it fully before writing. A part is `class SNN(Talk)` in talk/sNN.py with `num, title, sub`; it calls `self.opening(text)`, `self.sec("Section title")`,
  `self.beat("narration | next piece", anim0, anim1, ...)` (each "|" starts the next animation; a bare Mobject fades in; a list plays together; `RT(seconds, anim, ...)` sets a run time, also inside a list; `None` skips),
  `self.wipe()` (or `self.wipe(keep1, keep2)`), `self.closing(text, *points)` with one "|" piece per point.
- Helpers: T (Tex), M (MathTex), card, box, col, row, side, pill, arrow, grid (table), listing/tx (monospace, Tex-safe), graph/curve (plots; log axes; ranges in data units), dat("billiards_x.dat") (columns of the paper's data),
  image("file.png", h), Table(a, r, c) (hexagon with disc; `.orbit(x, y, th, n)`, `.path(pts)`, `.dots(pts)`, `.p(x, y)`), trace(x, y, th, n, r) (ray tracing, table coordinates, side 1; hexagon corners at (1,0), (1/2, S3/2), ...; bottom side y = -S3/2),
  birkhoff(pts) ((u, p) of wall hits), movie() and fieldimg(F[k], F[0], h) (150 frames of the paper's wave solver; animate with a ValueTracker and always_redraw).
- talk/s00.py: a small working example of rays, the wave movie, a plot and a table. Start from it.
- facts.md: the facts by part, with the data files in data/ you may load. More data: copy from the repo (LaTeX/data, LaTeX/*.txt, julia/MetaFD/results/billiard) into data/ with the prefix pNN_ (your part number).

Style: dark background, palette of common.py (GOLD walls, BLUE_ rays, CORAL warnings, TEAL good, MUTED secondary); at most three text blocks on screen; animate the idea: rays that grow (Create with rate_func=linear and RT of 5 to 15 s),
discs that grow, dots that fill the (u, p) square, bars that rise, frames that travel, timelines. Real data plots wherever facts.md names a file. Long ray or wave animations are welcome: they carry the film. Tex only (no unicode outside
math); escape %, & and _ in Tex; no raw < or > in Tex text. Keep everything inside the 14 x 8 frame, clear of the header line at the top left (the AUDIT prints OUT and OVER lines: fix them all). Narration: plain spoken English, short sentences,
numbers as words ("zero point seven six", "nine hundred and forty nanometres", "two to the power b"), no symbols, no "as you can see". Each part begins with self.opening(...) (two or three sentences that say what this part answers) and
ends with self.closing(...) with three or four take-home points. Do not repeat the film's introduction in parts 2 to 8; refer back in one clause where needed.

Render a draft (never "full"; that is the lead's job):
  cd /Users/skoranne/GITHUB/Research/video/billiards
  rsync -a talk/sNN.py spark-bc08.local:/scratch1/skoranne/RESEARCH_MM/billiard3d/video/talk/ ; rsync -a data/pNN_* spark-bc08.local:/scratch1/skoranne/RESEARCH_MM/billiard3d/video/data/   (if you added data)
  ssh spark-bc08.local 'cd /scratch1/skoranne/RESEARCH_MM/billiard3d/video; export PATH=/scratch1/skoranne/RESEARCH_MM/pramatra_video/env/bin:$PATH KOKORO=/scratch1/skoranne/RESEARCH_MM/pramatra_video/.cache/tts; (cd talk && python tts.py NN) && ./run.sh NN draft 60 && python sheet.py NN && python sheet.py NN draft mid'
  rsync -a spark-bc08.local:/scratch1/skoranne/RESEARCH_MM/billiard3d/video/sheets/sNN_* sheets/     then Read the PNGs (last frame and middle frame of every beat) and fix the layout.
Run tts.py before the render, or the timing is only estimated (2.7 words a second). Iterate until the AUDIT shows no OUT or OVER line, the sheets look right and the length is 430 to 480 s. A draft render of a full part takes
some minutes; spark is busy and shared: run one render at a time, give ssh commands a timeout of 15 to 20 minutes, never start GPU jobs, stop only your own processes, and touch nothing outside
/scratch1/skoranne/RESEARCH_MM/billiard3d/video (the folder pramatra_video is used read-only for its Manim environment and voice model).
Only write your own talk/sNN.py and data/pNN_* files; never edit common.py, facts.md or another part (if a helper is missing or wrong, define what you need in your own file and say so in your report). Do not commit, do not
touch other files of the repository. Final report: length in seconds, word count, anything in facts.md you found doubtful or contradicted by the paper, helpers you had to define, and what you could not verify.

Parts:
 1 A key from chaos — the idea, the 2018 poster, what a device key is, how the device works, headline numbers, the three strict limits, map of the film
 2 Billiards: the mathematics — reflection law, Birkhoff coordinates and the invariant measure, mean free path, the empty hexagon (unfolding, aperiodic is not random), Sinai's disc, Lyapunov exponent and entropy
 3 The three-quarter theorem — free orbits, the theorem and its proof (animate it), square and triangle, runs and memory, the price of a large disc, why r = 0.76 a and six feeds
 4 Random numbers from a billiard — bits from positions, SP 800-22 results, uniformity, Monte Carlo pi, finite precision and the period, prediction, sensitivity; the honest conclusion (good mixer, poor secret keeper)
 5 From rays to light — linear waves have no Lyapunov exponent, three traces of chaos, the cavity (nitride, copper walls, 8 reflections), the wave solver and its checks, rays against waves (use the wave movie), resonances and speckle, pumping
 6 The photonic chip — feeds and phase shifters, coherent detection, equiprobable keying, the three modes, four cavities on one chip, parts in three dimensions, layout and its checks, crosstalk, entropy budget, the package (PROPOSED)
 7 The key — the matrix H, shape and roughness, upper limits, temperature, oven and laser lock, helper data and the grid, the misfit, the check against simulated chips (61 becomes 53), four cavities (212 against 192), reading one cavity among four
 8 Control chip, security and what remains — sequencer, registers and SPI frames, driver and command line, the whole device in simulation, the five rules, what the review found (known key, oracle) and the repair, what may be claimed, comparison with electronic keys, what is not done; closing of the whole film
