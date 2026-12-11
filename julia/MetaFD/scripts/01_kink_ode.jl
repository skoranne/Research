# Travelling-wave (kink) ODE: Julia/OrdinaryDiffEq vs XPPAUT 8.0 (container on 10.0.0.102),
# phase portraits, Lyapunov r = E^2 + W^2, paper Case I-III eigenvalue plots (port of
# case*.gnu) and BifurcationKit continuation of the equilibria in v (AUTO-style BP/LP).
#
#   julia --project=. scripts/01_kink_ode.jl
ENV["GKSwstype"] = "100"
using MetaFD, OrdinaryDiffEq, Plots, DelimitedFiles, Printf, LinearAlgebra
using BifurcationKit, Accessors
const OUT = joinpath(@__DIR__, "..", "results", "kink"); mkpath(OUT)
const XPP = joinpath(@__DIR__, "..", "xpp", "out")
log = open(joinpath(OUT, "summary.txt"), "w")
say(args...) = (s = string(args...); println(s); println(log, s); flush(log))

kode = RescaledKink(:ode); kcor = RescaledKink(:corrected); kpap = RescaledKink(:paper)
say("variants: ", kode, "\n          ", kcor, "\n          ", kpap)

# ---------------------------------------------------------------- 1. XPPAUT cross-check
cases = [("orig", 0.5659, 0.0, 0.01, 20.0), ("v040", 0.4, 0.0, 0.01, 20.0), ("v050", 0.5, 0.0, 0.01, 20.0),
         ("v060", 0.6, 0.0, 0.01, 20.0), ("v0665a", 0.665, 0.0, 0.001, 40.0), ("v0665c", 0.665, 0.0, 0.007232, 40.0),
         ("v050e", 0.5, 2.18, 0.0, 20.0), ("v070e", 0.7, 1.5, 0.0, 20.0)]
say("\n== XPPAUT (RK4, dt=1e-3) vs OrdinaryDiffEq Vern9 (reltol 1e-12) on aut_optics.ode ==")
say(@sprintf("%-8s %6s %8s %8s | %9s %9s | %10s %s", "case", "v", "E0", "W0", "xpp_tend", "jl_tend", "max|dE|", "note"))
xppplots = []
for (name, v, E0, W0, T) in cases
    f = joinpath(XPP, name * ".dat"); isfile(f) || continue
    X = readdlm(f)
    prob = ODEProblem(kink_rhs(kode), [E0, W0], (0.0, T), v)
    # stop when the denominator approaches its singular line (XPP stops on blow-up)
    cb = ContinuousCallback((u, t, i) -> abs(MetaFD.denom(kode, u[1], v)) - 1e-6, terminate!)
    sol = solve(prob, Vern9(); reltol = 1e-12, abstol = 1e-12, callback = cb, maxiters = 10^7)
    tend = sol.t[end]
    # compare where both exist and |W| moderate (before the singular blow-up)
    mask = (X[:, 1] .<= tend - 0.05) .& (abs.(X[:, 3]) .< 50)
    err = maximum(abs.(X[mask, 2] .- [sol(t)[1] for t in X[mask, 1]]); init = 0.0)
    note = X[end, 1] < T - 1e-6 ? "singular (D->0) at xi~" * @sprintf("%.3f", X[end, 1]) : "full range"
    say(@sprintf("%-8s %6.4f %8.4f %8.4f | %9.3f %9.3f | %10.2e %s", name, v, E0, W0, X[end, 1], tend, err, note))
    p = plot(X[:, 2], X[:, 3]; lw = 2, label = "XPPAUT", xlabel = "E", ylabel = "W", title = "$name v=$v", legend = :best)
    ts = range(0, tend; length = 4000)
    plot!(p, [sol(t)[1] for t in ts], [sol(t)[2] for t in ts]; ls = :dash, lw = 1.5, label = "Julia Vern9")
    if !occursin("singular", note) || true
        lim = 3 * max(maximum(abs, X[mask, 2]; init = 1e-3), 1e-3)
    end
    push!(xppplots, p)
end
savefig(plot(xppplots...; layout = (2, 4), size = (1800, 800), titlefontsize = 9), joinpath(OUT, "xpp_vs_julia.png"))

# ---------------------------------------------------------------- 2. equilibria / BP / LP
say("\n== analytic bifurcation points (rescaled, W=0 equilibria) ==")
for k in (kode, kpap, kcor)
    say(@sprintf("%-10s s=%.4f cq=%.4f : BP (E=0 transcritical) v=%.6f   LP (fold) v=%.6f", k.name, k.s, k.cq, kink_bp(k), kink_lp(k)))
end
say("paper figure V6937587.png corresponds to the :ode LP (", @sprintf("%.7f", kink_lp(kode)), ")")
say("kink.mac uses v=0.6545 ~ :ode BP (", @sprintf("%.6f", kink_bp(kode)), ")")

# ---------------------------------------------------------------- 3. BifurcationKit continuation
function bk_branch(k::RescaledKink, E0, v0, pmin, pmax; ds = 0.002)
    F(u, p) = [u[2], MetaFD.numer(k, u[1], u[2], p.v) / MetaFD.denom(k, u[1], p.v)]
    prob = BifurcationProblem(F, [E0, 0.0], (v = v0,), (@optic _.v);
                              record_from_solution = (x, p; k...) -> (E = x[1],))
    opts = ContinuationPar(p_min = pmin, p_max = pmax, ds = ds, dsmax = 0.01, dsmin = 1e-6, n_inversion = 10, max_bisection_steps = 40,
                           detect_bifurcation = 3, max_steps = 2000, nev = 2, tol_stability = 1e-10)
    continuation(prob, PALC(), opts; verbosity = 0)
end
bkplots = []
for k in (kode, kcor)
    say("\n== BifurcationKit ($(k.name)) ==")
    vA = 0.45
    Enz = maximum(kink_equilibria(k, vA))            # upper non-trivial branch at v=0.45
    br0 = bk_branch(k, 0.0, vA, 0.3, 0.95)
    br1 = bk_branch(k, Enz, vA, 0.3, 0.95)
    for (lab, br) in (("trivial E=0", br0), ("nontrivial", br1))
        for sp in br.specialpoint
            sp.type in (:endpoint,) && continue
            D = MetaFD.denom(k, sp.x[1], sp.param)
            Ka = 1 / sp.param^2 - k.s
            kind = abs(D) < 2e-2 ? "eigenvalue through infinity: equilibrium crosses singular line D=0" :
                   abs(sp.x[1]) < 1e-2 ? @sprintf("transcritical BP (analytic %.6f)", kink_bp(k)) :
                   abs(k.cq^2 + 4Ka / 3) < 1e-3 ? @sprintf("fold LP (analytic %.6f)", kink_lp(k)) : "other"
            say(@sprintf("  %-12s %-4s v=%.6f E=%8.5f  D=%9.2e  -> %s", lab, string(sp.type), sp.param, sp.x[1], D, kind))
        end
    end
    p = plot(; xlabel = "v", ylabel = "E (W=0)", title = "equilibria of $(k.name) kink ODE", legend = :bottomleft)
    for (br, c) in ((br0, :black), (br1, :blue))
        vs = br.branch.param; Es = br.branch.E
        st = br.branch.stable
        scatter!(p, vs[st], Es[st]; ms = 1.5, mc = c, msw = 0, label = "")
        scatter!(p, vs[.!st], Es[.!st]; ms = 1.5, mc = :red, msw = 0, label = "")
        for sp in br.specialpoint
            sp.type === :endpoint && continue
            scatter!(p, [sp.param], [sp.x[1]]; ms = 6, marker = :star5, label = "$(sp.type) v=$(round(sp.param, digits = 4))")
        end
    end
    # analytic overlay
    vv = range(0.3, 0.95; length = 600)
    for sgn in (1, -1)
        Ea = [begin K = 1 / v^2 - k.s; d = k.cq^2 + 4K / 3; d >= 0 ? (-k.cq + sgn * sqrt(d)) * 1.5 : NaN end for v in vv]
        plot!(p, vv, Ea; lw = 0.8, lc = :gray, ls = :dash, label = sgn == 1 ? "analytic roots" : "")
    end
    vline!(p, [kink_bp(k), kink_lp(k)]; lc = :green, ls = :dot, label = "analytic BP/LP")
    ylims!(p, (-8, 4))
    push!(bkplots, p)
end
savefig(plot(bkplots...; layout = (1, 2), size = (1400, 550)), joinpath(OUT, "bifurcation_bk.png"))
say("(BifurcationKit 'stable' = no eigenvalue with Re>0: reversible system -> centres are 'stable', saddles red)")

# ---------------------------------------------------------------- 4. phase portraits vs v (paper Fig. numerical_phase_plot)
vs = [0.5, 0.51, 0.52, 0.53, 0.54, 0.55, 0.56, 0.57, 0.58, 0.59, 0.60, 0.61, 0.616, 0.6161, 0.6162, 0.61625, 0.62, 0.63]
pp = []
for v in vs
    p = plot(; title = "v=$v", xlabel = "E", ylabel = "W", legend = false, titlefontsize = 8)
    for (E0, W0) in ((0.0, 0.01), (0.0, 0.05), (0.0, 0.1), (0.3, 0.0), (-0.3, 0.0))
        cb = ContinuousCallback((u, t, i) -> abs(MetaFD.denom(kode, u[1], v)) - 1e-3, terminate!)
        sol = solve(ODEProblem(kink_rhs(kode), [E0, W0], (0.0, 40.0), v), Vern9(); reltol = 1e-10, abstol = 1e-10,
                    callback = cb, maxiters = 10^6)
        ts = range(0, sol.t[end]; length = 3000)
        plot!(p, [sol(t)[1] for t in ts], [sol(t)[2] for t in ts]; lw = 1)
    end
    for E in kink_equilibria(kode, v); scatter!(p, [E], [0.0]; mc = :red, ms = 3); end
    xlims!(p, (-3, 3)); ylims!(p, (-2, 2))
    push!(pp, p)
end
savefig(plot(pp...; layout = (3, 6), size = (2100, 1050)), joinpath(OUT, "phase_vs_v.png"))

# ---------------------------------------------------------------- 5. Lyapunov r = E^2+W^2 (Fig. CY1/CY2)
lp = plot(; xlabel = "xi", ylabel = "E^2+W^2", title = "Lyapunov candidate, aut_optics.ode, v=0.5659", yscale = :log10)
for (E0, W0) in ((0.0, 0.01), (0.0, 0.1), (-0.6, 0.0), (0.5, 0.0))
    v = 0.5659
    cb = ContinuousCallback((u, t, i) -> abs(MetaFD.denom(kode, u[1], v)) - 1e-3, terminate!)
    sol = solve(ODEProblem(kink_rhs(kode), [E0, W0], (0.0, 30.0), v), Vern9(); reltol = 1e-12, abstol = 1e-12, callback = cb)
    sol.t[end] < 30 && say(@sprintf("  IC (%.2f,%.2f) reaches the singular line D=0 at xi=%.4f", E0, W0, sol.t[end]))
    ts = range(0, sol.t[end]; length = 3000)
    r = [sum(abs2, sol(t)) for t in ts]
    plot!(lp, ts, r .+ 1e-300; label = "(E,W)=($E0,$W0)")
    say(@sprintf("Lyapunov r: IC (%.2f,%.2f): r(0)=%.3e  r range over xi in [0,30]: [%.3e, %.3e]", E0, W0, r[1], minimum(r), maximum(r)))
end
savefig(lp, joinpath(OUT, "lyapunov.png"))
# conserved quantity check: the system is reversible (W -> -W, xi -> -xi): no asymptotic decay
say("NOTE: the kink ODE is reversible (only W^2 appears) -> equilibria are centres/saddles; r(xi) oscillates,\n",
    "      it does not decay, so 'asymptotically stable / inward spiral' in the paper is a numerical artefact\n",
    "      of low-order integration (RK4/Euler with large dt); Vern9 at 1e-12 shows closed orbits.")

# ---------------------------------------------------------------- 6. Case I-III (port of case1/2/3.gnu)
p = KinkParams()
v1 = range(0.1, 0.9; length = 4000)
# gnuplot used w0=1, c=1 and "-1" instead of "-2c^2" in the Case II/III denominator
c1g = [caseI(v, p; w0 = 1.0) for v in v1]
pl1 = plot(v1, c1g; ylims = (-50, 50), xlabel = "v", ylabel = "lambda^2", title = "Case I (case1.gnu, w0=1)", label = "f(v)")
v2 = range(0.428, 0.444; length = 4000)
c2g = [caseII_III(v, -1, p; w0 = 1.0, twoc2 = 1.0) for v in v2]
c2p = [caseII_III(v, -1, p; w0 = 1.0, twoc2 = 2.0) for v in v2]
pl2 = plot(v2, real.(c2g); lc = :red, label = "Re (gnuplot: -1)", ylims = (-0.1, 0.1), xlabel = "v", title = "Case II")
plot!(pl2, v2, imag.(c2g); lc = :blue, label = "Im (gnuplot)"); plot!(pl2, v2, real.(c2p); lc = :red, ls = :dash, label = "Re (paper: -2c^2)")
v3 = range(0.2, 0.9; length = 4000)
c3g = [caseII_III(v, +1, p; w0 = 1.0, twoc2 = 1.0) for v in v3]
pl3 = plot(v3, real.(c3g); lc = :red, label = "Re", ylims = (-1, 1), xlabel = "v", title = "Case III (case3.gnu)")
plot!(pl3, v3, imag.(c3g); lc = :blue, label = "Im")
savefig(plot(pl1, pl2, pl3; layout = (1, 3), size = (1600, 450)), joinpath(OUT, "cases_I_II_III.png"))
# where does Case II denominator vanish (gnuplot form) -> pole location
vz = v2[argmin(abs.(real.(c2g)) .+ 0 .* v2)]
say(@sprintf("\nCase I: c/sqrt(eps_s) = %.5f (lambda^2 sign change), c/sqrt(eps_inf) = %.5f (pole)", 1 / sqrt(5.25), 1 / sqrt(2.25)))
say("Case II (gnuplot form, -1): sign change of Re lambda^2 near v=", @sprintf("%.6f", v2[findfirst(x -> real(x) < 0, c2g)]),
    "  (paper quotes 0.4318335 / 0.437)")

# ---------------------------------------------------------------- 7. kink.mac port (dimensional, its own parameter set)
pm = KinkParams(eps_inf = 2.25, eps_s = 5.25, beta = 0.0, gamma = 0.06, omega_a = 0.15, omega_b = 0.45)
# kink.mac a_term/b_term use alpha*chi_d - c^2/v^2 - eps_inf (sign of eps_inf differs from the paper);
# we integrate the paper form (kink_dim_rhs!) with kink.mac's parameters and IC (5.0, 0.01), xi in [0,10].
Dm(E, v) = pm.c^2 - v^2 * (pm.eps_inf + 2pm.beta * E + 3pm.gamma * E^2)
say(@sprintf("kink.mac: D(E=5, v=0.6545) = %.4f  (D(0)=%.4f): the IC already lies beyond the singular line", Dm(5.0, 0.6545), Dm(0.0, 0.6545)))
cbm = ContinuousCallback((u, t, i) -> abs(Dm(u[1], 0.6545)) - 1e-3, terminate!)
sol = solve(ODEProblem((du, u, v, t) -> kink_dim_rhs!(du, u, v, t, pm), [5.0, 0.01], (0.0, 10.0), 0.6545), Vern9();
            reltol = 1e-10, abstol = 1e-10, callback = cbm)
ts = range(0, sol.t[end]; length = 2000)
savefig(plot(plot(ts, [sol(t)[1] for t in ts]; xlabel = "xi", ylabel = "E", label = "", title = "kink.mac port: E(xi)"),
             plot(ts, [sol(t)[2] for t in ts]; xlabel = "xi", ylabel = "W", label = "", title = "W(xi)"); size = (1100, 400)),
        joinpath(OUT, "kinkmac_ME19_MW19.png"))
say(@sprintf("kink.mac port (beta=0, v=0.6545, IC (5,0.01)): integrated to xi=%.4f, E=%.5f W=%.5f (stops at D=0 / blow-up)", sol.t[end], sol.u[end]...))
close(log)

# ---------------------------------------------------------------- 8. corrected ODE: XPPAUT vs Julia + first integral
log = open(joinpath(OUT, "summary.txt"), "a")
say("\n== corrected kink ODE (xpp/kink_corrected.ode) XPPAUT vs Julia, and first integral I = D^2 W^2 - 2 int_0^E D N0 ==")
simpson(f, a, b; n = 2000) = (hh = (b - a) / n; hh / 3 * (f(a) + f(b) + 4sum(f(a + (2i - 1) * hh) for i in 1:n÷2) + 2sum(f(a + 2i * hh) for i in 1:n÷2-1)))
function first_integral(k::RescaledKink, E, W, v)
    D(e) = MetaFD.denom(k, e, v); N0(e) = MetaFD.numer(k, e, 0.0, v)
    D(E)^2 * W^2 - 2 * (E == 0 ? 0.0 : simpson(e -> D(e) * N0(e), 0.0, E))
end
for (name, v, E0, W0) in (("c_v040", 0.4, 0.0, 0.05), ("c_v05659", 0.5659, 0.0, 0.01), ("c_v060", 0.6, 0.0, 0.1), ("c_v065", 0.65, 0.3, 0.0))
    f = joinpath(XPP, name * ".dat"); isfile(f) || continue
    X = readdlm(f)
    cb = ContinuousCallback((u, t, i) -> abs(MetaFD.denom(kcor, u[1], v)) - 1e-6, terminate!)
    sol = solve(ODEProblem(kink_rhs(kcor), [E0, W0], (0.0, 20.0), v), Vern9(); reltol = 1e-12, abstol = 1e-12, callback = cb)
    mask = (X[:, 1] .<= sol.t[end] - 0.05) .& (abs.(X[:, 3]) .< 50)
    err = maximum(abs.(X[mask, 2] .- [sol(t)[1] for t in X[mask, 1]]); init = 0.0)
    Is = [first_integral(kcor, sol(t)[1], sol(t)[2], v) for t in range(0, min(sol.t[end], 20.0) - 0.01; length = 200)]
    say(@sprintf("  %-9s v=%.4f IC=(%.2f,%.2f): XPP t_end=%.3f Julia t_end=%.3f max|dE|=%.2e ; first integral rel. drift %.2e",
                 name, v, E0, W0, X[end, 1], sol.t[end], err, (maximum(Is) - minimum(Is)) / max(abs(Is[1]), 1e-30)))
end
close(log)
