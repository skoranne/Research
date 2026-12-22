# Running the NESL / VCODE FDTD correctly

The [NESL FDTD](#/neslfdtd) page runs the 3D Yee kernel of `nesl/src/yee3d.nesl`: sixty lines of NESL, compiled to
VCODE by `nesljl` and executed by `vx-cpp` on the `spark` GPU node. This chapter walks through the checks the page
makes and what each one protects you from. Every number below is replayed by `gui/test/t_guide_nesl.jl`.

The kernel is a **periodic box**. It has no absorbing boundary, no source and no monitor, so it is the place to
measure throughput and to check the time stepping, not the place to simulate a waveguide. For the photonics studies
of the Kronos gallery see [Gallery & comparison](#/gallery).

## 1. Verify the build before anything else

Choose **Verify the build** and press *Start on spark*. The job compares every field value after 20 steps with a
Julia reference, on three grids (12×10×8, 24×20×16, 48×40×36), in both precisions, for both kernel variants, in
vacuum and in a random dielectric: 24 rows. The second and third grids are above the runtime's threshold of 4096
elements, below which `vx-cpp` never uses the GPU.

This step exists because one runtime build passed on small grids and computed wrong fields from 64³ upwards, while
reporting plausible speeds. The build list on the page marks each build *validated*, *unverified* or *defective*,
with the evidence. A defective build cannot be started; an unverified one gives a warning until you have verified it.

## 2. Read the preflight

The right-hand side is recomputed on every edit. With the defaults (128³ cells, Courant number S = 0.5, a planned
grid of h = 50 nm for λ = 1.55 µm in vacuum) it reports:

| Quantity | Value |
|---|---|
| Stability limit of S on a 3D grid | 0.577 |
| Points per wavelength | 31 |
| Phase-velocity error along an axis | −0.128 % |
| Phase-velocity error along the diagonal | −0.0143 % |
| Points per wavelength for 0.1 % | 36 |

Three edits show the errors and warnings it gives.

**An unstable time step.** Set S = 0.6. The run is *blocked*: 0.6 is above the limit 1/√3 = 0.577, the shortest
waves grow at every step and the fields overflow. The check offers S = 0.548, which is 5 % below the limit. The
server refuses the start request as well, so a script cannot bypass the page.

**A grid that is too coarse in silicon.** Set the highest index to 3.5. The same 50 nm cells now give 8.86 points
per wavelength and a phase-velocity error of −2.04 %: a warning. The check offers h = 22.1 nm (20 points). For 0.1 %
you need 41 points; h = 10 nm gives 44.3 points and −0.082 %. The cost is the reason this matters: halving h
multiplies the cell-steps of a 3D run by 16 and divides the error by 4.

**A run the node cannot hold.** Press *Probe node* to read the free memory of spark. With 40 GB free, a 512³ run
in double precision is estimated at 36.8 GB and is blocked, because the node's guard stops any job that leaves less
than 25 GB free; the check offers single precision. A 256³ run needs 5.91 GB and passes.

Two more warnings concern numbers that are easy to misquote. A 64³ grid fits in the GPU's cache, so its rate is not
representative: quote rates from 128³ up. And a run that is too short to time is marked *unresolved*, because the
rate is the wall-clock difference between two run lengths.

## 3. Measure the dispersion on the kernel itself

Choose **Plane-wave test**, set the grid to 64 × 8 × 8, 4 periods in x (16 points per wavelength), ε = 2.25,
200 steps. *Try on the Julia reference* runs it in the studio; *Start on spark* runs it on NESL/VCODE.

| Points per wavelength | Phase-velocity error, measured | Yee dispersion relation | Phase lag after 200 steps |
|---|---|---|---|
| 16 | −0.5712 % | −0.5712 % | 0.150 rad |
| 32 | −0.1428 % | −0.1428 % | 0.0187 rad |

The measured value is the phase of the Fourier mode after the run; the predicted one is
sin(ω Δt / 2) = (S / n) sin(k h / 2). They agree to rounding, and doubling the resolution divides the error by 4.
If the two columns differ, the kernel or the build is wrong, whatever its speed.

## 4. Take a throughput number

Choose **Throughput run** on a grid of at least 128³. The result page shows the rate with its verdict:

- *ok*: the final state agrees with the reference (energy and six projections) and the timing is resolved;
- *WRONG*: the state differs; the job fails and the rate means nothing;
- *UNRESOLVED*: correct state, but start-up dominated the time;
- *UNVALIDATED*: you switched the reference off; do not quote the number.

The *Measured rates* tab sets the result against the hand-fused kernel, MetaFD, Khronos.jl and MEEP on the same
machine, and against the rates Kronos published, scaled by memory bandwidth.
