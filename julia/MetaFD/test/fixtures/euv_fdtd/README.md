Reflected orders of the EUV benchmark cases (test/fixtures/euv_bench/spec.json) from src/euv_fdtd.jl, with the RCWA reference (Li's
factorization, largest order set available) in the same row.  Written 2026-12-31 with the cubic material average; settings in each header.
Read by test/t_euv.jl: the fast tier checks the stored errors, the gpu tier recomputes some of them.  Errors: results/euv_fdtd/accuracy.txt.
Values are rounded to 1e-9; the 3D cases are Float32, converged to 1e-4 or 5e-5.
A change here must come with an explanation of why the orders moved.
