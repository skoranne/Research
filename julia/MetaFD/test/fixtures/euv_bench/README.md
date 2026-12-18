Subset of julia/MetaFD/euv_bench (not tracked: 62 MB) needed by test/t_rcwa.jl and test/t_euv.jl, so the core
suite runs from a clean clone and inside mutation copies: spec.json (the EUV benchmark spec), the FMMAX 0.11
reference outputs for ls64_11 M20 and ch128 R3, and the converged Li M320 reference. Copied unmodified
(2026-12-18). Regenerate with euv_bench/fmmax_ref.py on spark if the spec changes.
