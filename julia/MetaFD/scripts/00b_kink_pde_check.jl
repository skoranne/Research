# Numerical verification of the travelling-wave reduction: initialise the full 1D nonlinear
# Maxwell + Lorentz PDE solver (NLMaxwell1D, compact4) with one spatial period of a closed orbit of
# the reduced (E,W) ODE and check that the PDE solution translates rigidly at speed v.
#   (A) single Lorentz pole, reduced ODE = paper eq. (mykink)            -> error -> 0 with h
#   (B) paper's two-pole model with the merged w0, eps_s (Sellmeier)      -> error stays O(1)
#   julia --project=. scripts/00b_kink_pde_check.jl
ENV["GKSwstype"] = "100"
using MetaFD, OrdinaryDiffEq, Printf, Plots
const OUT = joinpath(@__DIR__, "..", "results", "derivation"); mkpath(OUT)
log = open(joinpath(OUT, "kink_pde_check.txt"), "w")
say(a...) = (s = string(a...); println(s); println(log, s); flush(log))

function orbit(kp::KinkParams, v, W0)
    cb = ContinuousCallback((u, t, i) -> u[1], terminate!; affect_neg! = nothing)   # E crosses 0 upward
    prob = ODEProblem((du, u, p, t) -> kink_dim_rhs!(du, u, v, t, kp), [0.0, W0], (0.0, 1000.0))
    sol = solve(prob, Vern9(); reltol = 1e-13, abstol = 1e-13, callback = cb)
    Λ = sol.t[end]
    sol, Λ
end
β, γ, εinf = 0.15, 0.05, 2.25
Φ(E, v) = E / v^2 - εinf * E - β * E^2 - γ * E^3
dΦ(E, v) = 1 / v^2 - εinf - 2β * E - 3γ * E^2

function pde_error(mat::Material, sol, Λ, v, N; scheme = :compact4, split = [1.0], courant = 0.3)
    h = Λ / N
    st = NLMaxwell1D(N, h, [mat], ones(Int, N); scheme = scheme, periodic = true, courant = courant)
    Ef(ξ) = sol(mod(ξ, Λ))[1]; Wf(ξ) = sol(mod(ξ, Λ))[2]
    z = (0:N-1) .* h
    E0 = Ef.(z)
    H0 = [-Ef(zi + h / 2 + v * st.dt / 2) / v for zi in z]          # H(z+h/2, -dt/2)
    np = length(mat.poles)
    P = zeros(np, N); Jp = zeros(np, N)
    for i in 1:N, p in 1:np
        e = E0[i]
        P[p, i] = split[p] * Φ(e, v)
        Jp[p, i] = -v * split[p] * dΦ(e, v) * Wf(z[i])
    end
    set_state!(st, E0, H0; P = P, Jp = Jp)
    T = Λ / v
    nst = round(Int, T / st.dt); st.dt = T / nst          # land exactly on T (ADE coeffs built with old dt:
    st2 = NLMaxwell1D(N, h, [mat], ones(Int, N); scheme = scheme, periodic = true, dt = st.dt)
    H0 = [-Ef(zi + h / 2 + v * st2.dt / 2) / v for zi in z]
    set_state!(st2, E0, H0; P = P, Jp = Jp)
    for _ in 1:nst; MetaFD.step!(st2); end
    maximum(abs.(st2.E .- E0)) / maximum(abs.(E0)), st2, E0
end

# ---------------- (A) single pole
v = 0.40
kpA = KinkParams(eps_inf = εinf, eps_s = 5.25, beta = β, gamma = γ, omega_a = 1.0, omega_b = 0.0, c = 1.0)
solA, ΛA = orbit(kpA, v, 0.6)
Eamp = maximum(abs, [solA(t)[1] for t in range(0, ΛA; length = 1000)])
say(@sprintf("(A) single Lorentz pole: eps_inf=%.2f chi=3 (eps_s=5.25) w0=1 beta=%.2f gamma=%.2f, v=%.2f", εinf, β, γ, v))
say(@sprintf("    closed orbit from (E,W)=(0,0.6): period Lambda=%.6f, max|E|=%.4f (strongly nonlinear: beta E=%.2f, gamma E^2=%.2f)",
             ΛA, Eamp, β * Eamp, γ * Eamp^2))
matA = Material(name = "kinkA", eps_inf = εinf, poles = [lorentz(3.0, 1.0)], chi2 = β, chi3 = γ)
errsA = Float64[]
for N in (32, 64, 128, 256)
    e, st, E0 = pde_error(matA, solA, ΛA, v, N)
    push!(errsA, e)
    say(@sprintf("    N=%4d  rel. max error after translating one period (t=Lambda/v) = %.3e", N, e))
end
say("    observed orders: ", join([@sprintf("%.2f", log2(errsA[i] / errsA[i+1])) for i in 1:3], " "),
    "   (2nd order: leapfrog/CN time stepping limits; space is O(h^4))")

# ---------------- (B) two poles with the paper's merged parameters
αa, αb, ωa, ωb = 0.15, 0.85, 3.65, 4.65
ω0 = sqrt(ωa^2 + ωb^2)
χd = 3.0 / ((αa * ωa^2 + αb * ωb^2) / ω0^2)
kpB = KinkParams(eps_inf = εinf, eps_s = 5.25, beta = β, gamma = γ, omega_a = ωa, omega_b = ωb, c = 1.0)
solB, ΛB = orbit(kpB, v, 0.6 * ω0)
matB = Material(name = "kinkB", eps_inf = εinf, poles = [lorentz(αa * χd, ωa), lorentz(αb * χd, ωb)], chi2 = β, chi3 = γ)
say(@sprintf("\n(B) paper two-pole model: alpha=(%.2f,%.2f) w=(%.2f,%.2f) chi_d=%.4f, merged w0=%.4f eps_s=5.25, v=%.2f, Lambda=%.5f",
             αa, αb, ωa, ωb, χd, ω0, v, ΛB))
errsB = Float64[]
for N in (32, 64, 128, 256)
    e, st, E0 = pde_error(matB, solB, ΛB, v, N; split = [1.0, 1.0])
    push!(errsB, e)
    say(@sprintf("    N=%4d  rel. max error = %.3e", N, e))
end
say("    -> does not converge: the merged planar ODE is not a travelling wave of the two-pole PDE.")
# plot
_, stA, E0A = pde_error(matA, solA, ΛA, v, 128)
_, stB, E0B = pde_error(matB, solB, ΛB, v, 128; split = [1.0, 1.0])
zA = (0:127) .* (ΛA / 128); zB = (0:127) .* (ΛB / 128)
p1 = plot(zA, E0A; lw = 2, label = "reduced ODE (t=0 and t=Lambda/v)", title = "(A) single pole: PDE vs kink ODE", xlabel = "z", ylabel = "E")
plot!(p1, zA, stA.E; ls = :dash, lw = 2, label = "PDE at t=Lambda/v")
p2 = plot(zB, E0B; lw = 2, label = "paper merged ODE", title = "(B) two poles, paper reduction", xlabel = "z")
plot!(p2, zB, stB.E; ls = :dash, lw = 2, label = "PDE at t=Lambda/v")
savefig(plot(p1, p2; size = (1300, 450)), joinpath(OUT, "kink_pde_check.png"))
close(log)
