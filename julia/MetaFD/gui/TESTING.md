# MetaFD Studio: how it is tested

`julia/MetaFD/gui/test/` holds the regression suite. It is checked in, and every change must keep it green.

```sh
cd julia/MetaFD
julia -t auto --project=gui gui/test/runtests.jl                  # fast tier (every change)
MS_TEST_TIER=full   julia -t auto --project=gui gui/test/runtests.jl   # + local solver jobs, HTTP server, browser pages
MS_TEST_TIER=remote julia -t auto --project=gui gui/test/runtests.jl   # + spark (GPU FDTD/RCWA, FMMAX, MEEP, Palace, NESL)
julia --project=gui gui/test/runtests.jl qc vacuum                     # only t_qc*.jl and t_vacuum*.jl
MS_UPDATE_GOLDEN=1 julia --project=gui gui/test/runtests.jl spdc       # rewrite golden files, then review `git diff`
```

## Layers

1. **Contract tests** (`t_contract.jl`). These call every registered route with empty, missing and garbage input. A route
   may answer 200 or a 4xx `ApiError`, never a 500 (an uncaught exception). New routes are covered automatically.
2. **Core / infrastructure** (`t_core.jl`, `t_jobs.jl`):
   - JSON sanitising (NaN and Inf become null), auth token, path traversal, routing.
   - The view registry: every rail entry has a module and every module has a rail entry.
   - The job pipeline through the physics-free `selftest` solver: run, fail, cancel, groups, and remote ssh in the remote tier.
3. **Physics against analytic results.** Each comparison is exact or uses a tight tolerance:
   - Brown–Maclay and Boyer vacuum stress.
   - Fresnel and thin-film TMM.
   - The undepleted χ2 film.
   - Clements reconstruction.
   - Linear-optics CZ (p = 1/9).
   - Statevector Bell / GHZ.
   - Permanents against brute force.
4. **Cross-solver agreement.** Independent methods must agree on the same structure:
   - RCWA against TMM against the 1D χ2 FDTD for an unpatterned film.
   - RCWA against FMMAX for linear R/T.
   - RCWA against the 3D χ2 FDTD for the suspended twin grating.
   - Fock-space photonic simulation against the statevector.
   Agreement between independent codes is the strongest evidence the GUI shows correct numbers.
5. **Golden values** (`test/golden/*.json`). These pin the numbers of the validated design study (`results/ln_design`,
   `results/vacuumqed`) so that refactors cannot silently move them. Change a golden file only together with an
   explanation in the commit message.
6. **Invariant and property tests.** These use randomised inputs with a fixed seed:
   - Unitarity and reciprocity of S-matrices.
   - Energy conservation (R + T + A = 1).
   - Tangential NEC, 3ρ̄ ≥ P̄ and QEI on random passive stacks.
   - The peephole optimiser preserves the circuit unitary.
   - Support-preserving rounding never maps a nonzero phase to zero.
   - The MiniJSON round trip agrees with JSON.jl.
7. **Negative tests (the checks must fire).** Deliberately broken inputs:
   - A gain pole.
   - A non-interlaced TO/LO model (LN_PH_LEGACY).
   - A sign-flipped χ2.
   - A non-unitary "unitary".
   Each must be flagged. A diagnostic that never fails proves nothing.
8. **HTTP and browser** (full tier):
   - A real server process.
   - Every page rendered by headless Chrome.
   - No console errors, and each page's expected elements present.
   - A screenshot per page in the run directory.
9. **Mutation smoke test** (`test/mutation.jl`, run manually). Applies small, known-bad edits to a scratch copy of the
   code: a wrong sign, a dropped factor of 2, a wrong unit. It then checks that the fast tier fails for each one. It
   measures whether the suite can catch real bugs.

Test jobs and saved structures go to a temporary directory (`MS_RUNS_ROOT`), never to `gui/runs`.
