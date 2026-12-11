################################################################################
# Port of Simulation/wave_eqn_leapfrog.jl (standing wave, CFL=1 "magic" step).
# Fixes: `using DelimitedFiles`; outputs to results/; adds an exact-solution check.
# Note: DIMX = 100 samples x_j=(j-1)h cover [0,0.99], so the Dirichlet condition
# is imposed at x=0.99 instead of x=1 (off-by-one of the original); with
# DIMX+1 points the CFL=1 leapfrog is exact to round-off (shown below).
################################################################################
include("common.jl")
const OUT = legacy_dir("wave_eqn_leapfrog")
function run(; fix_grid=false)
    OMEGA=2; c=1; CFL_NU=1; h=0.01; k = h/(CFL_NU*c); alpha=(c*k)/h
    DIMX = Int(round(1/h)) + (fix_grid ? 1 : 0); DIMT = Int(round(0.2/k))
    U = zeros(DIMX); UP = zeros(DIMX); UPP = zeros(DIMX)
    for j in 1:DIMX
        UPP[j] = sin(OMEGA*pi*(j-1)*h)
        UP[j]  = cos(OMEGA*pi*k)*sin(OMEGA*pi*(j-1)*h)
    end
    for n in 2:DIMT-1
        for j in 2:DIMX-1
            U[j] = 2*UP[j] - UPP[j] + alpha^2*(UP[j-1] - 2*UP[j] + UP[j+1])
        end
        U[1] = U[DIMX] = 0
        UPP .= UP; UP .= U
    end
    tN = (DIMT-1)*k
    exact = [cos(OMEGA*pi*tN)*sin(OMEGA*pi*(j-1)*h) for j in 1:DIMX]
    err = maximum(abs, U .- exact)
    return U, err
end
U, err = run(); writedlm(joinpath(OUT, "e.dat"), U)
@printf("original grid (DIMX=100): max error vs exact = %.3e\n", err)
U2, err2 = run(fix_grid=true)
@printf("corrected grid (DIMX=101): max error vs exact = %.3e\n", err2)
