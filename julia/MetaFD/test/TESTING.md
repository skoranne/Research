# Testing strategy for MetaFD and MetaFD Studio

The aim: **no change may silently move a validated number or break a feature.** Every solver result that the paper,
the README or the studio relies on is pinned by a test, and every test is known to catch the bugs it is meant to catch.

## The three suites

| Suite | Where | What it guards | Command (from `julia/MetaFD`) |
|---|---|---|---|
| Core | `test/` | accuracy of the solvers in `src/`: compact operators, 1D/2D/3D FDTD, ADE dispersion, χ2/χ3, NLSE, Au, RCWA, SPDC, vacuum QED, EUV, force-free | `julia -t auto --project=. test/runtests.jl` |
| Studio | `gui/test/` | the web GUI: every route, the physics shown on each page, solver jobs, QC compiler, browser pages | `julia -t auto --project=gui gui/test/runtests.jl` |
| NESL / VCODE | `nesl/scripts/check.jl` | the NESL kernels against MetaFD on each VCODE runtime | see `nesl/` (needs spark) |

`tools/test_all.sh` (at the repo root) runs the core and studio fast tiers in one go and exits non-zero on any failure.

## Tiers

| Tier | Env | Budget | Run when |
|---|---|---|---|
| fast | default | core ≲ 15 min, studio ≲ 10 min on this Mac | before every commit |
| full | `MF_TEST_TIER=full` / `MS_TEST_TIER=full` | ≲ 1 h | before merging a branch, after touching a solver |
| gpu / remote | `MF_TEST_TIER=gpu` / `MS_TEST_TIER=remote` | spark, under `flock /tmp/metafd_gpu.lock` + `scripts/guard.sh` | after touching CUDA / KA kernels or remote runners |

## Kinds of test (both suites use all of them)

1. **Analytic accuracy.** Exact or manufactured solutions with tight tolerances: Fresnel/Airy, polynomial exactness
   of compact stencils, Brown–Maclay, undepleted-pump SHG, sech soliton, quasi-static Mie.
2. **Convergence order.** Observed order from 3–4 resolutions (≥ 3.8 for compact-4, ≈ 2 for Yee). An accuracy
   regression usually shows up here first.
3. **Conservation, invariants, symmetry.** Discrete energy, R + T + A = 1, reciprocity, Manley–Rowe, passivity,
   tangential NEC and 3ρ̄ ≥ P̄, unitarity, threaded == serial (determinism).
4. **Cross-solver agreement.** Independent methods on the same structure: RCWA vs TMM vs 1D χ2 FDTD vs MEEP vs
   FMMAX vs Palace; Fock simulation vs statevector.
5. **Golden values.** Validated numbers from `results/*/summary.txt` (core: `test/golden/*.toml`, studio:
   `gui/test/golden/*.json`). Each golden value names its reference in a comment.
6. **Negative tests.** Every diagnostic must be shown to fire: gain pole, acausal fit, unstable CFL, missing vacuum
   subtraction, post-selection that does not compose, bad requests (4xx, never 500).
7. **Mutation testing.** `test/mutation.jl` and `gui/test/mutation.jl` apply realistic bugs (wrong stencil
   coefficient, dropped factor 2, flipped sign, off-by-one) to a scratch copy and require the tests to fail. A mutation
   that survives means a missing test. Mutations live in `mutations_<area>.jl` next to the tests.

## Rules

- **Green before commit.** Run the fast tiers (`tools/test_all.sh`). A red test is fixed or, for a known and reported
  bug, marked `@test_broken` with a comment; it is never deleted or loosened to pass.
- **Goldens change only on purpose.** `MF_UPDATE_GOLDEN=1` / `MS_UPDATE_GOLDEN=1` rewrites them. Review `git diff`
  of the golden files and say in the commit message why each number moved (bug fix, better resolution, model change).
- **Tolerances are physics, not convenience.** State why a tolerance is what it is (discretisation error at that
  grid, Monte Carlo error, published-value precision).
- **New code comes with tests** of at least kinds 1–3 and 6, and a mutation that the tests kill.
- **New studio routes** are covered by the contract test automatically; add a physics test for what they compute.
- **Tests never write to `results/`** (validated data) or `gui/runs/`; they use temp directories.
- After a change to a solver, also run the mutation tests for that area:
  `julia --project=. test/mutation.jl <name>`.
