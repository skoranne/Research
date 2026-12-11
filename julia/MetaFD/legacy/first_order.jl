################################################################################
# Port of Simulation/first_order.jl to Julia 1.x.
# Fixes: `using DelimitedFiles`; outputs to results/legacy/first_order/.
# Observation (not changed, documented in README): the Lorentz ADE variables
# F,G,JF,JG are advanced but never fed back into the E update, so the run is a
# plain (dispersion-free) leapfrog Yee scheme with v=1; HZ/E use DT/DX only.
################################################################################
include("common.jl")
const OUT = legacy_dir("first_order")
eps_infty = 2.25; alpha_a = 0.15; alpha_b = 1-alpha_a; beta = 0.15; gamma = 0.05
omega_a = 3.65; omega_b = 4.65; chi_d = 5.5
function RESULTANT_ENTRY(h,vc_ratio)
    X1_OMEGA = -(vc_ratio*vc_ratio)*eps_infty +
        (alpha_a*chi_d)/(1-(vc_ratio/omega_a)^2) + (alpha_b*chi_d)/(1-(vc_ratio/omega_b)^2)
    return -2-2*h^2*X1_OMEGA
end
function NLWAVE(L, DX, v, T, delta)
    CFL=0.1; DT = CFL*DX/(v); M = Int(round(L/DX))+1
    E = zeros(M); EP = zeros(M); HZ = zeros(M); F = zeros(M); FP = zeros(M)
    G = zeros(M); GP = zeros(M); JF = zeros(M); JFP = zeros(M); JG = zeros(M); JGP = zeros(M)
    TOTAL_TIME_STEPS = Int(round(T/DT))
    println("computed_value = ", RESULTANT_ENTRY(DX, v), "  steps = ", TOTAL_TIME_STEPS)
    INITIAL_VALUE = 0.5
    for j in 1:M-1
        E[j+Int(round(v*DT))] = EP[j] = INITIAL_VALUE*exp(-0.5*(abs(j-10)/2)^2)
    end
    writedlm(joinpath(OUT, "ep.dat"), E)
    r = DT/DX
    for n in 1:TOTAL_TIME_STEPS
        for i=2:M-1
            HZ[i] = HZ[i] - r*(E[i+1]-E[i])
            E[i]  = E[i]  - r*(HZ[i]-HZ[i-1])
            JF[i] = omega_a^2*chi_d*0.5*(E[i]+EP[i]) - omega_a^2*0.5*(F[i]+FP[i])
            JG[i] = omega_b^2*chi_d*0.5*(E[i]+EP[i]) - omega_b^2*0.5*(G[i]+GP[i])
            G[i] = G[i] + DT*(JG[i]+JGP[i])/2
            F[i] = F[i] + DT*(JF[i]+JFP[i])/2
        end
        GP .= G; FP .= F; JGP .= JG; JFP .= JF; EP .= E
    end
    writedlm(joinpath(OUT, "e.dat"), E); writedlm(joinpath(OUT, "h.dat"), HZ)
    @printf("max|E| = %.4f at j=%d, max|F| = %.4e\n", maximum(abs,E), argmax(abs.(E)), maximum(abs,F))
    return E, HZ
end
NLWAVE(10, 0.01, 0.2, 2, 0.01)
