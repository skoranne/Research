################################################################################
# Port of Simulation/nlcv.jl: explicit leapfrog (dense UPDATE_MATRIX) + Newton
# projection of each E_j onto the conservation law  law(E_j, E_{j-1}+E_{j+1}) = 0.
# Fixes: diagm(v,k) -> diagm(k=>v); eye(M,M) -> I; wrapped in main() (global
#        soft scope made `E = UPDATE_MATRIX*EP - EPP` a loop-local, so the
#        written e.dat was all zeros); removed `E3 = E2; E2 = E1` (E2/E1 never
#        defined -> UndefVarError even in Julia 0.6 unless fdtd.jl had been run in
#        the same REPL); the unused dense inv(4/S2*ones+K) is skipped (singular-ish
#        and unused); dense matvec replaced by the identical tridiagonal stencil.
################################################################################
include("common.jl")
const OUT = legacy_dir("nlcv")
function main(; L=1, h=0.001, v=0.2, CFL=0.01, nsteps=400)
    eps_infty = 2.25; alpha_a = 0.15; alpha_b = 1-alpha_a; beta = 0.15; gamma = 0.015
    omega_a = 3.65; omega_b = 4.65; chi_d = 5.5
    X1 = -(v*v)*eps_infty + (alpha_a*chi_d)/(1-(v/omega_a)^2) + (alpha_b*chi_d)/(1-(v/omega_b)^2)
    c1 = -2-2*h^2*X1; c2 = 8*beta*h^2*v^2; c3 = 18*gamma*h^2*v^2
    law(x,K) = c3*x^3 + c2*x^2 + c1*x - K
    nonconv = 0
    function newton(x,K)
        for i in 1:40
            abs(law(x,K)) < 0.01 && return x
            x -= law(x,K)/(3*c3*x^2 + 2*c2*x + c1)
        end
        nonconv += 1
        return x
    end
    dt = CFL*h/v; S2 = (v^2*dt^2/h^2); M = Int(round(L/h))+1
    println("S2 = $S2  computed_value = $c1  M = $M  steps = $nsteps")
    E = zeros(M); EP = zeros(M); EPP = zeros(M)
    EPP[6] = EP[7] = 0.5
    for j in 1:M-1
        EP[j+Int(round(v*dt))] = EPP[j] = 0.5*exp(-0.5*(abs(j-10)/2)^2)
    end
    writedlm(joinpath(OUT, "ep.dat"), EP)
    U = SymTridiagonal(fill(2 - 2S2, M), fill(S2, M-1))   # = 2I - S2*K
    for i in 1:nsteps
        E = U*EP - EPP
        for j in 3:M-1
            E[j] = newton(E[j], E[j-1]+E[j+1])
        end
        E[1] = E[M] = 0
        EPP .= EP; EP .= E
    end
    println("Newton non-convergences: $nonconv;  max|E| = ", maximum(abs,E), " at ", argmax(abs.(E)))
    writedlm(joinpath(OUT, "h.dat"), [E[j]-E[j+1] for j in 1:M-1])
    writedlm(joinpath(OUT, "e.dat"), E)
    return E
end
main()
