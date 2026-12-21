# Convergence of the Si-grating | Au unit cell (results/vacuumqed/port_grating.txt) in diffraction orders and in
# the (θ, φ, Bloch) quadrature; prints a table (results/vacuumqed/port_grating_convergence.txt holds the run of 2026-12-18 with its analysis).  ~45 min on 12 threads.
#   julia -t 12 --project=. scripts/80b_grating_convergence.jl
using LinearAlgebra, Printf
const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "vacuumcell.jl")); const VC = VacuumCell
BLAS.set_num_threads(1)
SI(x) = x * VC.HBARC_J_UM4
a = 0.1; g = VC.Patterned(VC.Vacuum(), [VC.Strip(0.0, 0.03) => VC.silicon()])
cav(n) = VC.Cavity(VC.Stack([VC.Layer(g, 0.025)], VC.silicon()), VC.Stack(VC.gold_drude()), a; lattice = VC.Lattice1D(0.06, n))
function run(n, q, tag)
    t = @elapsed r = VC.stress_tensor(cav(n), [0.3a]; quad = q)[1]
    @printf("%-10s ±%-2d  rho(0.3a)=%.5f  P=%.5f  (%.0f s)\n", tag, n, r.T[1,1]*r.SI, r.T[4,4]*r.SI, t); flush(stdout)
end
q0 = VC.Quad(nθ = 24, nφ = 24, h = 0.12)
println("## orders, source quadrature"); for n in (6, 8, 10, 12, 14); run(n, q0, "q24/24/.12"); end
println("## quadrature, ±6 orders")
for (nθ, nφ, h) in ((32, 32, 0.10), (32, 48, 0.08), (48, 64, 0.06))
    run(6, VC.Quad(nθ = nθ, nφ = nφ, h = h), "q$nθ/$nφ/$h")
end
