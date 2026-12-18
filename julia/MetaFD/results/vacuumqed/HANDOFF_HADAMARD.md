# HANDOFF: HADAMARD session → NONLINEAR

From: the HADAMARD side session (Claude Code, transcript 988fa9b0-a6e1-488d-bc8b-c4b05b3895f1). It was started by
parent session local_bb8cfec2-bf81-43ff-a13c-be00dade8ae6 in the DMRG repo.
Date: 2026-12-16. Status: **finished and committed. Nothing is running and there is no open work.**

## 1. Goals and the user's instructions

The task came from the parent session and the user approved it with "Yes, build it solo".

Build a clean-room solver in Julia only (no Python, no third-party physics packages) for the
**point-split (Hadamard) Green's function** in the vacuum region next to dispersive, anisotropic,
nonlinear-optical metamaterials such as LNOI and X-cut LiNbO₃. It is the macroscopic-QED / Lifshitz
generalisation of Brown–Maclay. The scope had five parts:

1. a planar multilayer Lifshitz solver with anisotropic Drude–Lorentz or Sellmeier ε(iξ);
2. Hadamard subtraction, giving the renormalised ⟨T_μν⟩: ρ(z), P(z) and the Poynting flux;
3. a periodic RCWA unit cell, giving the cell averages ρ̄(z) and P̄(z);
4. diagnostics: T(k,k) ≥ 0, 3ρ̄ ≥ P̄, Kramers–Kronig and passivity;
5. Casimir force and torque, including LiNbO₃ torque.

Validation targets:
- ideal plates;
- the Lifshitz force for real dielectrics;
- Brown–Maclay diag(−1,1,1,−3);
- quadrature convergence.

Constraints:
- use MINSPM/VCODE where it fits;
- commit only my own files, on a branch of my own;
- never stash, reset or switch branches.

## 2. Decisions and conclusions

- **The user's ideal-plate targets are 10³ too small.** π²ħc/(720a⁴) = **4.3338 J/m³ at 100 nm** and
  **4.3338e-4 J/m³ at 1 µm**, not 4.3e-3 and 4.3e-7. Check: P = 3ρ = 13.0 Pa at 100 nm, the textbook value.
  The tests use the corrected numbers.
- **"Hadamard subtraction = vacuum subtraction" holds in a vacuum region.** In a source-free vacuum region the
  Hadamard parametrix depends only on the local flat geometry, so it is exactly the Minkowski two-point function,
  and G − H = G_scattered. This was checked explicitly with
  H^{EE}_ij = [2δ_ij τ² + 2Δ_iΔ_j − δ_ij σ]/(π²σ³), σ = τ² + Δ², split in Euclidean time τ or in the plane by Δρ.
  The difference converges to the coincidence value as O(τ²). This agrees with NONLINEAR's `hadamard.txt` audit,
  which uses a normal split.
- **T(k,k) ≥ 0 (pointwise NEC) is NOT an exact invariant.** Brown–Maclay itself violates it for a null k
  **along the plate normal**: ρ + T^zz = −4·π²/(720a⁴), which is **−17.33 J/m³ at 100 nm**.
  For tangential null k, PEC gives exactly 0 (saturated).
  - **Possible conflict:** NONLINEAR's `claims.txt` reports min T(k,k) ≈ 0 using *tangential* null k only.
    Both results are correct. The normal direction is where the PEC violation lives, so any verdict of the
    form "NEC holds" must say which k it scanned.
  - Pointwise violations like this are allowed by quantum energy inequalities (QEIs): they only bound
    *averaged* T(k,k). I did not do a QEI averaging analysis; that is NONLINEAR's `qei.txt`.
- **3ρ ≥ P is saturated (3ρ = P exactly) for PEC.** For real media it holds with a wide margin, because ρ near a
  real surface is large and **positive**. For example, Au|Au at 100 nm gives ρ(mid-gap) = +30.0 J/m³ against
  −4.33 J/m³ for PEC, and ρ ~ z^{-3} near the surface. For a single Au half-space ρ > 0 at every z.
- **Helfer–Lang (Hadamard-renormalised, scale-free z^{-4} ρ near a non-dispersive boundary).** I confirmed only
  that a non-dispersive / PEC boundary gives an exact z^{-4} profile. With dispersion the near field crosses over
  to z^{-3} (Drude/Lorentz). I gave no separate verdict on the Helfer–Lang paper's claims; NONLINEAR's
  `claims.txt` and `hadamard.txt` cover them in more detail and my numbers agree with them.
- **MINSPM/VCODE is not used.** The per-node work is dense *complex* linear algebra (4N×4N eigen-solves and
  solves), and GEMM_SB is real-only. A complex batched GEMM opcode would be the place to add it.

## 3. Files created (all in one commit; nothing outside the DMRG worktree was changed)

Repo: `/Users/skoranne/GITHUB/DMRG`. Worktree: `/Users/skoranne/GITHUB/DMRG/.claude/worktrees/hadamard-lifshitz`.
Branch: `hadamard-lifshitz`, **commit `9b3bdbe`**, on top of `a9065b5`. Not pushed or merged.

Files, with paths relative to the worktree root above:

- `src/casimir/Casimir.jl` — the `module Casimir` and its exports.
- `src/casimir/quadrature.jl` — Gauss–Legendre, log-trapezoid, periodic midpoint, adaptive G7K15.
- `src/casimir/materials.jl`:
  - models: DrudeLorentz, Sellmeier, ConstantEps, ScalarFunction;
  - tensor types: Isotropic, Anisotropic, Uniaxial, Biaxial, PEC, Vacuum;
  - library: gold_drude (9.0 eV / 35 meV), gold_plasma, silicon, silica (Malitson), and linbo3 (Zelmon 1997 o/e, UV Sellmeier only, **no phonons**).
- `src/casimir/structure.jl`:
  - lattices: Lattice1D, Lattice2D;
  - patterned layers: Patterned(Strip, Rect, Disk);
  - geometry types: Layer, Stack, Cavity, Interface;
  - Toeplitz ε blocks (Li's inverse rule for 1D εxx).
- `src/casimir/optics.jl`:
  - 4N×4N Berreman/RCWA;
  - stable reflection recursion;
  - vacuum TE/TM basis;
  - dipole source jumps;
  - scattered χ_EE, χ_BB and χ_EB averaged over the cell.
- `src/casimir/stress.jl`:
  - `Quad`, `stress_tensor`;
  - `casimir_energy`, `casimir_pressure` (TGTG log-det with an analytic ∂_a), `casimir_torque` (4th-order FD), `casimir_energy_angles`;
  - `lifshitz_pressure_fresnel`, `brown_maclay`;
  - partition-of-unity Bloch integration.
- `src/casimir/hadamard.jl` — `hadamard_parametrix` and `pointsplit_EE`.
- `src/casimir/diagnostics.jl` — `check_material` (passivity, Kramers–Kronig, signs), `null_energy_check`, `trace_bound_check`, `report`.
- `test/test_casimir.jl` — **106 tests, all passing**, 4m40s with `julia -t 8 test/test_casimir.jl`.
- `scripts/casimir_validation.jl` — writes the seven validation tables.
- `README.md` — a "Casimir / Hadamard solver" section is appended (174 lines).

Hand-over note: `/Users/skoranne/Library/Application Support/Claude/side-session-notes/local_bb8cfec2-bf81-43ff-a13c-be00dade8ae6/hadamard-lifshitz.md`.
This file: `/Users/skoranne/GITHUB/Research/julia/MetaFD/results/vacuumqed/HANDOFF_HADAMARD.md`. It is the only file I wrote in MetaFD.

## 4. Results

Units: ħ = c = 1 inside the code; SI below.

**Ideal plates:** ρ = −4.333753 J/m³ at 100 nm and −4.333753e-4 J/m³ at 1 µm (relative error 3e-9). The tensor
is diag(−1, 1, 1, −3) to 1e-6.

**Lifshitz pressure, η = P/P_PEC.** The stress-tensor (Green T^zz), TGTG log-det and Fresnel routes agree to ≤ 4e-5:

| material | 100 nm | 1 µm | P at 100 nm |
|---|---|---|---|
| Au Drude 9.0/0.035 eV | 0.436577 | 0.877758 | −5.676 Pa |
| Au plasma 9.0 eV | 0.442448 | 0.893738 | −5.752 Pa |
| Si | 0.269823 | 0.303960 | −3.508 Pa |
| SiO₂ | 0.046883 | 0.067615 | −0.6095 Pa |

Z-cut LiNbO₃ matches the closed-form uniaxial Fresnel result to 1e-5.

**ρ(z) across a 100 nm Au gap (J/m³).** P = −5.676 Pa is flat in z, and 3ρ − P > 0 everywhere:

| z/a | 0.02 | 0.05 | 0.1 | 0.2 | 0.35 | 0.5 |
|---|---|---|---|---|---|---|
| ρ (J/m³) | 1.139e6 | 6.30e4 | 6.33e3 | 548 | 69.4 | 30.0 |

**Single Au half-space** (z in units of 100 nm):

| z | 0.1 | 0.3 | 1 | 3 |
|---|---|---|---|---|
| ρ (J/m³) | 6.33e3 | 118.7 | 0.799 | 5.15e-3 |

**Casimir torque, X-cut LiNbO₃ | X-cut LiNbO₃** (optic axes in-plane, relative angle θ). The torque follows
sin 2θ and its minimum is at the aligned orientation:

| gap | E(0) | E(π/2) − E(0) | τ(π/4) | τ(π/4) for 1 µm² |
|---|---|---|---|---|
| 100 nm | −7.189e-8 J/m² | 2.393e-11 J/m² | −2.393e-11 N·m/m² | 2.4e-23 N·m |
| 1 µm | −1.034e-10 J/m² | 7.647e-14 J/m² | −7.647e-14 N·m/m² | — |

**Gratings.**
- A 50% Si 1D grating converges to the effective-medium limit: 0.58% off at Λ = a/10 and 0.30% off at Λ = a/20.
- Si grating (60 nm period, 25 nm deep, on Si) facing Au, 100 nm gap:
  - ρ̄(0.3a) is 91.46, 90.69, 90.50 and 90.43 J/m³ for ±2, ±4, ±6 and ±8 orders;
  - P̄ = −3.352 Pa.

**Quadrature (Au, 100 nm).** The relative error in P is 1e-3, 1.3e-4, 5.7e-6 and 2.1e-6 for (h, nθ) =
(0.32, 8), (0.16, 16), (0.08, 32) and (0.04, 48).

**Material checks.**
- Au, Si, SiO₂ and LiNbO₃ pass: passive, with Kramers–Kronig error ≤ 2e-14.
- Deliberately bad fits are flagged:
  - f < 0: gain, and ε(iξ) is not monotone;
  - γ < 0: acausal, with Kramers–Kronig mismatch 2.0.

## 5. Overlap and conflicts with NONLINEAR (`julia/MetaFD`)

I did **not modify** `src/vacuumqed.jl`, `src/spdc.jl`, `scripts/80_vacuum_spdc.jl`, `scripts/80_spdc_sections.jl`
or `results/vacuumqed` / `results/spdc`, apart from adding this file.

- **Heavy functional overlap** between `DMRG/src/casimir/` and `MetaFD/src/vacuumqed.jl`. Both have:
  - planar Berreman reflection, the scattered-correlator ⟨T^μν⟩ and Brown–Maclay validation;
  - Lifshitz pressure and energy, and LiNbO₃ torque.
  **Recommendation: keep VacuumQED as the planar engine in MetaFD.** Port only what it lacks from Casimir:
  1. the periodic RCWA unit cell with partition-of-unity Bloch integration (ρ̄, P̄ for gratings and metasurfaces);
  2. the explicit Hadamard parametrix point-split (`hadamard.jl`, about 40 lines);
  3. biaxial / arbitrary-Q tensors (VacuumQED handles isotropic and uniaxial only, and needs ε_xz = ε_yz = 0);
  4. the `check_material` Kramers–Kronig / passivity diagnostics;
  5. TGTG energy with an analytic pressure.
  VacuumQED has things Casimir lacks: finite temperature (Matsubara and blackbody), PMC, the Boyer PEC/PMC case,
  `qei_check`, and a LiNbO₃ phonon (TO/LO) model.
- **Name clashes** if both are loaded: `PEC`, `Uniaxial`, `berreman`, `vacuum_basis`, `reflection`,
  `medium_modes`, `stress_tensor`, `casimir_pressure`, `casimir_torque`, `Quad`. Each lives in its own module
  (`Casimir` vs `VacuumQED`), so use qualified names and never `using` both. `Layer` also clashes with `SPDC.Layer`.
- **Unit conventions differ.** Casimir works in units of L (a `Cavity` field, in metres) and gives ħc/L⁴.
  VacuumQED works in µm and gives µm⁻⁴, times HBARC_J_UM4.
- **The numbers agree.** Au Drude η is 0.4366 and 0.8777–0.8778, and P = −5.676 Pa in both; Brown–Maclay to
  ~1e-9; Z-cut Fresnel to ≤ 1e-5.
- **LiNbO₃ model difference.** Casimir's `linbo3` is Zelmon UV Sellmeier with **no IR phonons**, so its torque
  underestimates the large-gap value. VacuumQED's `LN_medium(phonons=true)` should be preferred for torque.
  Expect NONLINEAR's torque to be larger, especially at 1 µm.
- **NEC verdict.** See §2: the PEC violation is along the normal null direction (−17.3 J/m³ at 100 nm). If
  `claims.txt` scans only tangential k, its "min T(k,k) ≈ 0" must not be read as "NEC holds".

## 6. Running jobs and agents

**None.** No Julia processes belong to this session; the `t4.jl` grating run finished. Two leftover `pgrep`
waiter shells were stopped. I have no remote hosts, subagents or side sessions.

## 7. Open tasks (none are in progress; for NONLINEAR to pick up if wanted)

1. Finite-temperature Matsubara sums in Casimir. VacuumQED already has them.
2. Real-frequency Green's function / LDOS for SPDC emission rates near patterned LNOI. This would connect
   Casimir's RCWA reflection to `SPDC`.
3. A LiNbO₃ phonon model in Casimir (or use VacuumQED's) before quoting µm-scale torques.
4. Speed up the grating runs (~100 s per pressure at ±5 orders), e.g. by caching modes across θ/φ or offloading
   to GPU/VCODE (which needs a complex GEMM).
5. Decide whether to merge branch `hadamard-lifshitz` into DMRG `main`, or move `src/casimir/` into MetaFD.
   That is the user's call.
