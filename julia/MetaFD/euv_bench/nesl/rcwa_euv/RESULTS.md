# rcwa_euv results (GB10, 2026-12-16)

## Summary

The NESL EUV-RCWA kernels did not reach cuBLAS-emulated ZGEMM speed. Six separate problems in the
NESL → VCODE → vx-cpp path caused this. All six are fixed on branch `rcwa-gemm`.

| # | symptom (before) | root cause | fix (commit) |
|---|---|---|---|
| 1 | RCWA sizes never use INT8 emulation (`GEMM %lld x` tile fallback). n = 1056 and 1060 emulate, 1058 does not | cuBLASLt has no INT8 IMMA algorithm when an output dimension is not ≡ 0 mod 4. Heuristic status 15, 0 results. Every RCWA size 2N ≡ 2 mod 4 | pad the slice GEMM to mr4 × nc4 in `ozaki.cuh` (`4808ad6`) |
| 2 | batched GEMMs 2× slower at `--gemm=int8` than at `fp64` (`GEMM reject at verify`) | the emulation's phase-2 verify assumes one B matrix. On failure, `try_gemm` returned 0 instead of trying the JIT tile, which handles batches | on verify failure under emu, run the JIT tile and remember the key (`18e42d5`) |
| 3 | every product with n³ ≥ 2³¹ dies: `length mismatch between args 2(7100029448) and 4(-1489905144) in BPERMUTE` (1922, 2048, slab 1058) | NESL forms the flattened-nest descriptor with `LENGTHS; +_REDUCE INT; MAKE_SEGDES`. The INT sum wraps at 32 bits, and MAKE_SEGDES used the wrapped value | exact int64 `wide` value on the reduced scalar, used by `make_seg` (`20c3d0c`) |
| 4 | complex GEMM written as one complex dot product (`zmulf`) never recognised (`GEMM reject at match`) | `gemm_match` accepts only one MUL of two affine gathers. A complex multiply-add is ADD/SUB of two MULs | under `--fp=fast`, split `sum(p ± q)` into two lazy GEMMs plus a fused elementwise combine (`c7c24d3`) |
| 5 | no way to see per-line time or *why* a GEMM was rejected | — | `--profile=FILE.json` + `tools/vx_profile.py` (`7f06420`) |
| 6 | device footprint = sum of per-size-class peaks (star 1922: 13.3 GB pool for 1.1 GB live) | freed buffers parked per power-of-two class, never returned | return the parked cache to the CUDA pool when it outgrows the live set (`7246278`) |

The default `--fp=strict` never emulates. It runs the native-FP64 JIT tile, at most about 0.2 TF/s
here. Emulation needs `--fp=fast --gemm=int8`, which is the default `--gemm` on the GPU.

Where NESL now stands against cuBLAS emulated FP64 (CUDA.jl, `CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH`):

| kernel | NESL int8 after | cuBLAS emulated | ratio |
|---|---|---|---|
| rmm 1922 / 2048 | 6.15 / 6.29 ms | 5.86 / 4.77 ms | 0.95 / 0.76 |
| zmulf 2048 (fused complex form) | 24.3 ms | 15.7 ms (4 real GEMMs) | 0.65 |
| zmul4 1922 / 2048 | 24.2 / 24.3 ms | 15.1 / 15.7 ms | 0.62 / 0.65 |
| star 1058 / 1922 | 82.8 / 314 ms | 41.8 / 140 ms | 0.50 / 0.45 |
| slab 1058 / 1922 | 353 ms / 1.51 s | 212 / 808 ms | 0.60 / 0.54 |
| bzmul4 1058×4 | 89.3 ms | 18.4 ms | 0.21 (batched products still use the FP64 tile) |

What remains, from the `--profile` output below:
- Batched products are not emulated (they fall back to the FP64 JIT tile).
- star's `R + T R Xs` uses the GEMM-with-epilogue form (JIT, not emulated).
- The `mm` helper transposes B elementwise before every product: TRANSPOSE is 44 % of star's profiled time.
- The checksums, inside the timed region, take 15 %.

## All kernels

Times in ms, best of the driver's two timed calls (the first includes JIT); GFLOP/s / 1000 (TF/s) in
parentheses. "before" = `nesl-slowdown-opt` (779d34b), "after" = `rcwa-gemm` (7246278).
- CPU = vx-cpp `--backend=cpu`. CPU and strict rows at n ≥ 1922 exist only after fix 3.
- "int8 path after" is the GEMM path counted from `VX_GEMMDBG`.
- relerr = max |Δchecksum| / Σ|z| against the Julia reference (`gen_ref.jl`, `src/rcwa.jl`).

The host is shared, and some single rows are slowed by other GPU users. A controlled A/B for star 450
(3 × base / after / after `VX_RECLAIM=0`) gives 16.4 ms for every variant. The star 162 and 450 "after"
cells (25–31 ms) are such outliers.

| kernel | 2N | batch | CPU | GPU strict | GPU fp64 before | GPU int8 before | GPU fp64 after | GPU int8 after | int8 path after | cuBLAS native | cuBLAS emulated | relerr (int8 after) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stack | 30752 | 1 | 311 | 156 | 253 | 169 | 175 | 160 |  | — | — | 9.4e-15 |
| rmm | 162 | 1 | 0.792 (0.01) | 2.17 (0.00) | 87.4 (0.00) | 0.726 (0.01) | 0.9 (0.01) | 0.782 (0.01) | 2 jit | 0.0543 (0.16) | 0.0538 (0.16) | 5.4e-18 |
| rmm | 450 | 1 | 10.8 (0.02) | 1.66 (0.11) | 1.48 (0.12) | 0.513 (0.36) | 0.511 (0.36) | 0.64 (0.28) | 2 jit | 0.705 (0.26) | 0.458 (0.40) | 9.9e-18 |
| rmm | 1058 | 1 | 106 (0.02) | 16.2 (0.15) | 5.44 (0.44) | 5.75 (0.41) | 5.33 (0.44) | 3.99 (0.59) | 2 emu | 6.45 (0.37) | 1.79 (1.32) | 3.5e-18 |
| rmm | 1922 | 1 | 593 (0.02) | 147 (0.10) | **fails** | **fails** | 31.8 (0.45) | 6.15 (2.31) | 2 emu | 39.5 (0.36) | 5.86 (2.42) | 5.9e-19 |
| rmm | 2048 | 1 | 732 (0.02) | 96 (0.18) | **fails** | **fails** | 37.5 (0.46) | 6.29 (2.73) | 2 emu | 41.5 (0.41) | 4.77 (3.60) | 1.7e-18 |
| zmulf | 162 | 1 | 4.03 (0.01) | 1.86 (0.02) | 2.57 (0.01) | 2.51 (0.01) | 2.38 (0.01) | 79.5 (0.00) | 8 jit, rej match:4 | — | — | 1.0e-17 |
| zmulf | 450 | 1 | 22.1 (0.03) | 4.85 (0.15) | 3.87 (0.19) | 3.87 (0.19) | 1.88 (0.39) | 2.07 (0.35) | 8 jit, rej match:4 | — | — | 1.7e-17 |
| zmulf | 1058 | 1 | 354 (0.03) | 58.9 (0.16) | 43.2 (0.22) | 43.1 (0.22) | 21.4 (0.44) | 6.71 (1.41) | 8 emu, rej match:4 | — | — | 3.9e-18 |
| zmulf | 1922 | 1 | 2.03e+03 (0.03) | 337 (0.17) | **fails** | **fails** | 126 (0.45) | 24.5 (2.32) | 8 emu, rej match:4 | — | — | 5.9e-18 |
| zmulf | 2048 | 1 | 2.7e+03 (0.03) | 424 (0.16) | **fails** | **fails** | 148 (0.46) | 24.3 (2.83) | 8 emu, rej match:4 | — | — | 5.2e-18 |
| zmul4 | 162 | 1 | 4.13 (0.01) | 1.54 (0.02) | 1.29 (0.03) | 3.08 (0.01) | 2 (0.02) | 2.33 (0.01) | 8 jit | 0.179 (0.19) | 0.177 (0.19) | 1.0e-17 |
| zmul4 | 450 | 1 | 21.7 (0.03) | 4.94 (0.15) | 1.88 (0.39) | 1.92 (0.38) | 2.03 (0.36) | 2.86 (0.26) | 8 jit | 1.81 (0.40) | 1.06 (0.69) | 1.7e-17 |
| zmul4 | 1058 | 1 | 366 (0.03) | 53.2 (0.18) | 21.9 (0.43) | 23.6 (0.40) | 21.4 (0.44) | 6.69 (1.42) | 8 emu | 23.7 (0.40) | 4.58 (2.07) | 3.9e-18 |
| zmul4 | 1922 | 1 | 2.51e+03 (0.02) | 303 (0.19) | **fails** | **fails** | 125 (0.46) | 24.2 (2.35) | 8 emu | 138 (0.41) | 15.1 (3.76) | 5.9e-18 |
| zmul4 | 2048 | 1 | 2.77e+03 (0.02) | 371 (0.19) | **fails** | **fails** | 148 (0.46) | 24.3 (2.83) | 8 emu | 163 (0.42) | 15.7 (4.38) | 5.2e-18 |
| bmm | 162 | 32 | 14.6 (0.02) | 3.93 (0.07) | 1.33 (0.20) | 2.19 (0.12) | 1.44 (0.19) | 1.76 (0.15) | 2 jit | 0.998 (0.27) | 0.998 (0.27) | 2.2e-18 |
| bmm | 450 | 8 | 84 (0.02) | 12.7 (0.12) | 4.92 (0.30) | 10.4 (0.14) | 4.24 (0.34) | 4.4 (0.33) | 1 emu, 2 jit | 4.36 (0.33) | 3.23 (0.45) | 5.5e-19 |
| bmm | 1058 | 4 | 326 (0.03) | 68.1 (0.14) | 26.1 (0.36) | 57 (0.17) | 22.7 (0.42) | 25.7 (0.37) | 1 emu, 2 jit | 24.7 (0.38) | 7.03 (1.35) | 7.6e-19 |
| bzmul4 | 162 | 32 | 64.7 (0.02) | 12.2 (0.09) | 4.69 (0.23) | 4.51 (0.24) | 4.45 (0.24) | 4.15 (0.26) | 8 jit | 3.68 (0.30) | 3.68 (0.30) | 2.5e-18 |
| bzmul4 | 450 | 8 | 196 (0.03) | 38.5 (0.15) | 17.4 (0.34) | 34.2 (0.17) | 15.1 (0.39) | 16.1 (0.36) | 1 emu, 8 jit | 15.9 (0.37) | 8.61 (0.68) | 1.5e-18 |
| bzmul4 | 1058 | 4 | 793 (0.05) | 216 (0.18) | 93.4 (0.41) | 192 (0.20) | 86.5 (0.44) | 89.3 (0.42) | 1 emu, 8 jit | 94.3 (0.40) | 18.4 (2.06) | 2.6e-18 |
| star | 162 | 1 | 17.7 (0.02) | 16.9 (0.02) | 9.89 (0.03) | 16 (0.02) | 25.5 (0.01) | 26 (0.01) | 72 jit | 1.66 (0.18) | 1.96 (0.16) | 5.3e-17 |
| star | 450 | 1 | 277 (0.02) | 39 (0.17) | 16.5 (0.40) | 16.5 (0.40) | 25 (0.26) | 30.9 (0.21) | 72 jit | 16.1 (0.41) | 9.87 (0.66) | 6.8e-18 |
| star | 1058 | 1 | 1.86e+03 (0.05) | 453 (0.19) | 192 (0.44) | 205 (0.42) | 191 (0.45) | 82.8 (1.03) | 64 emu, 8 jit, rej match:2 | 215 (0.40) | 41.8 (2.04) | 2.0e-18 |
| star | 1922 | 1 | — | 2.62e+03 (0.20) | **fails** | **fails** | 1.11e+03 (0.46) | 314 (1.63) | 64 emu, 8 jit, rej match:2 | 1.24e+03 (0.41) | 140 (3.64) | 4.2e-18 |
| slabfile | 162 | 1 | 70 (0.01) | 38.7 (0.03) | 39.5 (0.03) | 35.8 (0.03) | 37 (0.03) | 37.8 (0.03) | 208 jit | 5.41 (0.19) | 5.79 (0.18) | 2.6e-15 |
| slabfile | 450 | 1 | 470 (0.05) | 142 (0.18) | 64.8 (0.39) | 63.9 (0.40) | 64.4 (0.40) | 64.7 (0.39) | 240 jit | 65.5 (0.39) | 42.9 (0.60) | 6.7e-16 |
| slab | 450 | 1 | 545 (0.05) | 148 (0.18) | 67.9 (0.39) | 68 (0.39) | 71.8 (0.37) | 68.3 (0.38) | 240 jit | 67.5 (0.39) | 39.8 (0.66) | 2.3e-16 |
| slab | 1058 | 1 | 1.55e+04 (0.02) | 1.79e+03 (0.19) | **fails** | **fails** | 764 (0.45) | 353 (0.97) | 184 emu, 56 jit, rej match:6 | 868 (0.39) | 212 (1.61) | 2.0e-15 |
| slab | 1922 | 1 | 8.01e+04 (0.02) | 9.81e+03 (0.20) | **fails** | **fails** | 4.2e+03 (0.46) | 1.51e+03 (1.28) | 172 emu, 52 jit, rej match:6 | 4.73e+03 (0.41) | 808 (2.39) | 7.9e-16 |

`stack` (the multilayer admittance recursion) has no GEMM. It is elementwise and sequential over
81 layers, and vx-cpp runs it on the host (36,978 host kernels) on every runtime.

## Evidence

**Fix 1:**
- Before, `VX_GEMMDBG=1` at n = 1058 printed `GEMM 1058 x 1058 x 1058 fast=1` (the tile), while n = 1056
  printed `GEMM-EMU`.
- A debug build of `ozk::igemm` showed `cublasLtMatmulAlgoGetHeuristic` status 15, 0 results, for
  mr = nc = 1058.
- After the fix: `GEMM-EMU 1058 x 1058 x 1058 (INT8 Ozaki II)`.

**Fix 2:** before, `GEMM reject at verify m=202500 nc=450`. After, `GEMM-EMU verify failed m= nc=: JIT tile`.

**Fix 3:** before, `vinterp: line 397: length mismatch between args 2(7100029448) and 4(-1489905144) in BPERMUTE`
(called from MMT). Also, kbench `gemm2048.vc`: `8589934592 vs 0`. After: rmm 1922 CPU and GPU both match the
reference (`40.684276086318` vs Julia `40.684276086308`).

**Fix 4:** before, `GEMM reject at match m=1119364 K=1058` ×8. After, 8 × `GEMM-EMU` per zmulf call pair,
plus the `complex split: two GEMMs` profile event.

## Profiling

```sh
vx-cpp --backend=gpu --fp=fast --gemm=int8 --profile=prof.json vc/zmulf.vc
tools/vx_profile.py prof.json [--by line --vc vc/zmulf.vc]
```
zmulf at 2048 (`results/skr_prof_zmulf_2048.json`):
```
by func              count  time s     %   ...
ZCHK_48                142  0.0702  87.9      <- the GEMMs materialise here (lazy), in the checksum
ZMULF_T_47             662  0.0026   3.2
GEMM path:
  line 328 ZCHK_48     4 x run:FP64 emulated, INT8 Ozaki II
  line 599 ZMULF_T_47  2 x complex split: two GEMMs
  line 599 ZMULF_T_47  2 x reject:match (element is not one product of two affine gathers)
```
star at 1058 (`results/skr_prof_star_1058.json`):
- MMT: 64 × emulated, 8 × `JIT tile + epilogue`.
- TRANSPOSE: 44 % of profiled time.
- ZCHK: 15 %.
- STAR line 821: 2 × reject:match.

The strict profile of the same run shows 56 native JIT tiles and 1.21 s profiled, against 0.18 s for the fast run.

## Memory (fix 6)

`VX_POOL_STATS=1`, cold runs, reclaim on vs `VX_RECLAIM=0`:

| program | pool reserved | parked in size-class cache | live high water |
|---|---|---|---|
| subiso_k1 (gpu) | 7680 → 4352 MB | 7628 → 2277 MB | 3641 MB |
| zmul4 2048 int8 | 2496 → 768 MB | 2490 → 725 MB | 740 MB |
| star 1922 int8 | 13280 → 4352 MB | 13272 → 851 MB | 1090 MB |
| pot3d_small (gpu) | 256 → 256 MB | 74 → 46 MB | 100 MB |

Timing is unchanged (star 1922: 314.4 vs 314.5 ms; slab 1922: 1.51 vs 1.52 s). One caveat: a run that starts
from an allocation manifest recorded by a non-reclaiming run pre-grows the pool to that run's old high-water mark.

## Gate

`gate.sh` (base 779d34b vs rcwa-gemm):
- **tests/golden vcdiff.** cpu, gpu and gpu `--gpu-threshold=0`: 99 pass + 4 rtol-equal, and the same
  5 FAILs for base and new (`corpus_prog_00001`, `nesltest`, `testall/prog_0000{1,3,5}`). These fail
  identically on the base build.
- **Base vs new.** 363 runs (every `tests/**/*.vc`, subiso k1 / nc_k1, pot3d small × 3 backends, kbench
  gemm / gemm1024 / srn / llm / kaporin / ccd × `--gemm=int8|fp64`). The only differences are printed
  timings: timer values, NAS-CG mflops, and the replay wait count.
