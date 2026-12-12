# Energy-conserving space-time subgridding (local time stepping) in 1D -- experiments.
#   julia --project=. scripts/50_subgrid.jl            (≈ minutes, 1 thread)
# Outputs results/subgrid/{summary.txt, energy.png, reflection.png, convergence.png, cfl.png}
ENV["GKSwstype"] = "100"
using MetaFD, Printf, Plots, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "subgrid1d.jl"))
using .SubGrid1D

const OUT = joinpath(@__DIR__, "..", "results", "subgrid"); mkpath(OUT)
const LOG = open(joinpath(OUT, "summary.txt"), "w")
say(a...) = (s = string(a...); println(s); println(LOG, s); flush(LOG))

# layout: coarse [0,20] (PEC at 0) | fine [20,40] | coarse [40,60] (PEC at 60)
function make_problem(s, hc, r, ν; nexp = 0, epsF = 1.0, Lc = 20.0, Lf = 20.0)
    Nc = round(Int, Lc / hc); Nf = round(Int, Lf / hc) * r
    dt = ν * hc
    L = SGBlock(Nc, hc, 0.0; scheme = s, pecL = true, nexp = nexp)
    F = SGBlock(Nf, hc / r, Lc; scheme = s, nexp = nexp, eps = epsF)
    R = SGBlock(Nc, hc, Lc + Lf; scheme = s, pecR = true, nexp = nexp)
    SGProblem(L, F, R, r, dt)
end
make_uniform(s, hc, ν; Ltot = 60.0) = SGUniform(SGBlock(round(Int, Ltot / hc), hc, 0.0; scheme = s, pecL = true, pecR = true), ν * hc, 0.0)

gauss(x0, w) = (x, t) -> exp(-((x - t - x0) / w)^2)          # right-moving E (eps = 1)
hgauss(x0, w) = (x, t) -> -exp(-((x - t - x0) / w)^2)        # H = -E

say("== 0. CFL factor of the closed SBP blocks  rho_eff = (h/2)||M_H^{1/2} D_f M_E^{-1/2}||  (interior rho: yee2 1, compact4 1.2)")
for s in (:yee2, :compact4), N in (50, 200, 800)
    say(@sprintf("   %-9s N=%4d  interface/interface %.6f   PEC/PEC %.6f   nexp=2: %.6f", s, N, rho_eff(s, N),
                 rho_eff(s, N; pecL = true, pecR = true), rho_eff(s, N; nexp = 2)))
end
ρ = Dict(:yee2 => 1.0, :compact4 => 1.2)

say("\n== 1. r = 1 sanity check: yee2 conforming split vs the uniform grid")
let P = make_problem(:yee2, 0.1, 1, 0.9), U = make_uniform(:yee2, 0.1, 0.9)
    set_pulse!(P, x -> gauss(10, 1)(x, 0), hgauss(10, 1))
    U.B.E .= gauss(10, 1).(xE(U.B), 0); U.B.H .= hgauss(10, 1).(xH(U.B), -U.dt / 2)
    for n in 1:400; sg_step!(P); sg_step!(U); end
    Eall = vcat(P.L.E[1:end-1], P.F.E[1:end-1], P.R.E)
    say(@sprintf("   max |E_split - E_uniform| after 400 steps = %.2e  (identical scheme, round-off only)", maximum(abs.(Eall .- U.B.E))))
end

say("\n== 2. Long-time discrete energy W = W_c + W_f (lossless, PEC box, pulse bouncing), nu = 0.99/rho")
energy_traces = Dict{String, Tuple{Vector{Float64}, Vector{Float64}}}()
for s in (:yee2, :compact4), r in (2, 3, 4), epsF in (1.0, 4.0)
    P = make_problem(s, 0.1, r, 0.99 / ρ[s]; epsF = epsF)
    set_pulse!(P, x -> gauss(10, 1)(x, 0), hgauss(10, 1))
    nsteps = 100_000
    W0 = sg_step!(P); ts = Float64[]; dW = Float64[]; mx = 0.0
    for n in 1:nsteps
        W = sg_step!(P); d = (W - W0) / W0; mx = max(mx, abs(d))
        n % 100 == 0 && (push!(ts, P.t); push!(dW, d))
    end
    energy_traces["$(s) r=$(r) epsF=$(epsF)"] = (ts, dW)
    say(@sprintf("   %-9s r=%d eps_fine=%.0f : %6d coarse steps (t=%.0f), max|W^n-W^0|/W^0 = %.2e", s, r, epsF, nsteps, P.t, mx))
end
plt = plot(; xlabel = "t", ylabel = "(W^n - W^0)/W^0", title = "subgrid energy (lossless), nu = 0.99/rho", legend = :outerright,
           size = (900, 450))
for (k, (ts, dW)) in sort(collect(energy_traces); by = first)
    occursin("epsF=1.0", k) && plot!(plt, ts, dW; label = replace(k, " epsF=1.0" => ""), lw = 1)
end
savefig(plt, joinpath(OUT, "energy.png"))

say("\n== 3. Stability at the coarse CFL: growth of max|E| over 20000 coarse steps")
cfl_rows = []
for s in (:yee2, :compact4), f in (0.98, 1.0 - 1e-3, 1.02)
    P = make_problem(s, 0.1, 4, f / ρ[s])
    set_pulse!(P, x -> gauss(10, 1)(x, 0), hgauss(10, 1))
    mx = 0.0; blown = 0
    for n in 1:20_000
        sg_step!(P); m = max(maximum(abs, P.L.E), maximum(abs, P.F.E), maximum(abs, P.R.E)); mx = max(mx, m)
        if !isfinite(m) || m > 1e6; blown = n; break; end
    end
    say(@sprintf("   %-9s r=4  nu*rho = %.4f : max|E| = %.3e %s", s, f, mx, blown > 0 ? "(BLOW-UP at step $blown)" : "(bounded)"))
end

say("\n== 4. Interface reflection |R(k)| (Gaussian w=0.4 at x=6 moving right, probe x=10, interface at x=20)")
function dft_amp(sig, dt, ks)
    [abs(sum(sig[n] * cis(k * (n - 1) * dt) for n in eachindex(sig))) * dt for k in ks]
end
refl = Dict{String, Tuple{Vector{Float64}, Vector{Float64}}}()
slopes = Dict{String, Float64}()
for νρ in (0.9, 0.6), s in (:yee2, :compact4), hc in (0.1, 0.05), r in (2, 3, 4), nexp in (s == :compact4 ? (0, 2) : (0,))
    ν = νρ / ρ[s]
    P = make_problem(s, hc, r, ν; nexp = nexp); U = make_uniform(s, hc, ν)
    set_pulse!(P, x -> gauss(6, 0.4)(x, 0), hgauss(6, 0.4))
    U.B.E .= gauss(6, 0.4).(xE(U.B), 0); U.B.H .= hgauss(6, 0.4).(xH(U.B), -U.dt / 2)
    ip = round(Int, 10 / hc) + 1
    T = 38.0; nst = round(Int, T / P.dt)
    sp = zeros(nst); su = zeros(nst); tt = zeros(nst)
    for n in 1:nst
        sg_step!(P); sg_step!(U); sp[n] = P.L.E[ip]; su[n] = U.B.E[ip]; tt[n] = P.t
    end
    inc = [t < 14 ? su[n] : 0.0 for (n, t) in enumerate(tt)]
    rf = [t >= 14 ? sp[n] - su[n] : 0.0 for (n, t) in enumerate(tt)]
    ks = exp.(range(log(0.02 / hc), log(1.6 / hc); length = 60))
    Ai = dft_amp(inc, P.dt, ks); Ar = dft_amp(rf, P.dt, ks)
    ok = Ai .> 1e-6 * maximum(Ai)
    R = Ar[ok] ./ Ai[ok]; kh = ks[ok] .* hc
    key = @sprintf("%s r=%d hc=%.2f%s nu*rho=%.1f", s, r, hc, nexp > 0 ? " nexp=$nexp" : "", νρ)
    refl[key] = (kh, R)
    sel = (kh .>= 0.1) .& (kh .<= 0.5)
    X = [ones(count(sel)) log.(kh[sel])]; c = X \ log.(R[sel]); slopes[key] = c[2]
    i1 = argmin(abs.(kh .- 0.1)); i5 = argmin(abs.(kh .- 0.5)); i10 = argmin(abs.(kh .- 1.0))
    say(@sprintf("   %-38s |R| at kh=0.1: %.2e  kh=0.5: %.2e  kh=1.0: %.2e   fitted slope p (kh in [0.1,0.5]) = %.2f",
                 key, R[i1], R[i5], R[i10], c[2]))
end
pl = []
for νρ in (0.9, 0.6)
    p = plot(; xscale = :log10, yscale = :log10, xlabel = "k h_c", ylabel = "|R|", legend = :bottomright, ylims = (1e-5, 1),
             title = @sprintf("reflection, nu*rho = %.1f", νρ), legendfontsize = 6)
    for (k, (kh, R)) in sort(collect(refl); by = first)
        (occursin("hc=0.05", k) && occursin(@sprintf("nu*rho=%.1f", νρ), k) && !occursin("nexp", k)) &&
            plot!(p, kh, R; label = replace(k, " hc=0.05" => "", @sprintf(" nu*rho=%.1f", νρ) => ""), lw = 1.5)
    end
    plot!(p, [0.05, 1.0], 0.04 .* [0.05, 1.0] .^ 2; ls = :dash, color = :black, label = "slope 2")
    push!(pl, p)
end
savefig(plot(pl...; layout = (1, 2), size = (1100, 450)), joinpath(OUT, "reflection.png"))

say("\n== 5. Convergence: Gaussian w=1 from x=10 through the fine patch [20,40] to x=50 (t=40), L2 error of E")
conv = Dict{String, Tuple{Vector{Float64}, Vector{Float64}}}()
for (s, νf) in ((:yee2, 0.9), (:compact4, 0.9), (:compact4, 0.1)), r in (0, 2, 4)
    hs = [0.2, 0.1, 0.05, 0.025]; errs = Float64[]
    for hc in hs
        ν = νf / ρ[s]; T = 40.0
        dt0 = ν * hc; nst = ceil(Int, T / dt0); ν = T / nst / hc
        Eex(x) = gauss(10, 1)(x, T)
        if r == 0
            U = make_uniform(s, hc, ν)
            U.B.E .= gauss(10, 1).(xE(U.B), 0); U.B.H .= hgauss(10, 1).(xH(U.B), -U.dt / 2)
            for n in 1:nst; sg_step!(U); end
            push!(errs, l2err(U, Eex))
        else
            P = make_problem(s, hc, r, ν)
            set_pulse!(P, x -> gauss(10, 1)(x, 0), hgauss(10, 1))
            for n in 1:nst; sg_step!(P); end
            push!(errs, l2err(P, Eex))
        end
    end
    rates = [log2(errs[i] / errs[i+1]) for i in 1:length(errs)-1]
    key = @sprintf("%s nu*rho=%.1f %s", s, νf, r == 0 ? "uniform" : "r=$r")
    conv[key] = (hs, errs)
    say(@sprintf("   %-28s errors %s  rates %s", key, join((@sprintf("%.2e", e) for e in errs), " "),
                 join((@sprintf("%.2f", q) for q in rates), " ")))
end
plt = plot(; xscale = :log10, yscale = :log10, xlabel = "h_c", ylabel = "L2 error of E at t=40", legend = :bottomright,
           size = (800, 520), title = "subgrid convergence")
for (k, (hs, e)) in sort(collect(conv); by = first)
    plot!(plt, hs, e; marker = :circle, label = k)
end
savefig(plt, joinpath(OUT, "convergence.png"))
say("\n== 6. Alias condition: holding lambda constant over a coarse step forces the fine block at w*tau = 2 pi m / r;")
say("   these aliases propagate in the fine grid iff nu*rho >= sin(pi m / r).  Predicted: O(h^2) iff nu*rho < sin(pi/r).")
for s in (:yee2, :compact4), (r, νρs) in ((3, (0.80, 0.95)), (4, (0.65, 0.75)))
    for νf in νρs
        hs = [0.2, 0.1, 0.05, 0.025]; errs = Float64[]
        for hc in hs
            T = 40.0; nst = ceil(Int, T / (νf / ρ[s] * hc)); ν = T / nst / hc
            P = make_problem(s, hc, r, ν); set_pulse!(P, x -> gauss(10, 1)(x, 0), hgauss(10, 1))
            for n in 1:nst; sg_step!(P); end
            push!(errs, l2err(P, x -> gauss(10, 1)(x, T)))
        end
        rates = [log2(errs[i] / errs[i+1]) for i in 1:3]
        say(@sprintf("   %-9s r=%d nu*rho=%.2f (sin(pi/r)=%.3f, %s) errors %s rates %s", s, r, νf, sin(π / r),
                     νf < sin(π / r) ? "evanescent alias " : "propagating alias",
                     join((@sprintf("%.2e", e) for e in errs), " "), join((@sprintf("%.2f", q) for q in rates), " ")))
    end
end
say("\nfigures: energy.png reflection.png convergence.png")
close(LOG)
