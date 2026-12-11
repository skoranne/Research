################################################################################
# Port of Simulation/kozul_time.jl: explicit leapfrog + per-point Newton solve of
# the "nonlinear conservation law" c3 x^3 + c2 x^2 + c1 x = K (paper eq.
# rhv-conservation), blended 1.5%/98.5% with the plain Laplacian.
# Fixes: whole script wrapped in main() (Julia >=1.0 soft-scope: top-level loop
#        assignments to max_field/sum_field/cmax/cid created new locals and
#        raised UndefVarError); writedlm import; outputs to results/legacy/.
################################################################################
include("common.jl")
const OUT = legacy_dir("kozul_time")
function main(; L=10, h=0.01, v=2, T=10)
    eps_infty = 2.25; alpha_a = 0.15; alpha_b = 1-alpha_a; beta = 0.15; gamma = 0.05
    omega_a = 3.65; omega_b = 4.65; chi_d = 5.5
    X1 = -(v*v)*eps_infty + (alpha_a*chi_d)/(1-(v/omega_a)^2) + (alpha_b*chi_d)/(1-(v/omega_b)^2)
    c1 = -2-2*h^2*X1; c2 = 8*beta*h^2*v^2; c3 = 18*gamma*h^2*v^2
    law(x,K) = c3*x^3 + c2*x^2 + c1*x - K
    function newton(x,K)
        for i in 1:100
            abs(law(x,K)) < 0.001 && return x
            x -= law(x,K)/(3*c3*x^2 + 2*c2*x + c1)
        end
        return x
    end
    dt = h/v; S2 = (v*dt/h)^2; M = Int(round(L/h))+1
    E = zeros(M); EP = zeros(M); EPP = zeros(M)
    EPP[1] = EP[2] = 0.5
    steps = Int(round(T/dt)); println("M = $M steps = $steps S2 = $S2 c1 = $c1")
    for i in 1:steps
        for j in 3:M-2
            EJNEW  = EP[j-1] - 2*EP[j] + EP[j+1]
            EJNEXT = 2*EP[j+1] - EPP[j+1] + S2*(EP[j] - 2*EP[j+1] + EP[j+2])
            sol = newton(EJNEW, -EJNEXT - EP[j-1])
            EJ = 0.015*EJNEW + 0.985*sol
            E[j] = 2*EP[j] - EPP[j] + S2*EJ
        end
        EPP .= EP; EP .= E
        if i == 1; EP[1] = EPP[1] = 0; end
        if !all(isfinite, E); println("non-finite field at step $i"); break; end
    end
    cmax, cid = findmax(E)
    println("Max Value = ", cmax, " at id = ", cid, "  max|E| = ", maximum(abs, E))
    writedlm(joinpath(OUT, "e.dat"), E)
    writedlm(joinpath(OUT, "h.dat"), [1/v*(dt/h)*(E[j]-E[j+1]) for j in 1:M-1])
    return E
end
main()
