# Split-step Fourier NLSE / SHG solver (src/nlse.jl): validation, LiNbO3 dispersion, SHG, and a
# carrier-resolved FDTD (NLMaxwell1D) <-> NLSE multiscale cross-check; GPU vs CPU benchmark.
#   CPU part (a–g):   JULIA_NUM_THREADS=2 scripts/guard.sh 25 julia --project=. scripts/20_nlse.jl cpu
#   GPU part (h, bench): flock /tmp/metafd_gpu.lock scripts/guard.sh 25 julia --project=. scripts/20_nlse.jl gpu
# Results: results/nlse/*.png, results/nlse/summary.txt (cpu run rewrites it, gpu run appends).
ENV["GKSwstype"] = "100"
using MetaFD, Plots, Printf, FFTW, LinearAlgebra, Statistics
include(joinpath(@__DIR__, "..", "src", "nlse.jl"))
const MODE = isempty(ARGS) ? "cpu" : ARGS[1]
FFTW.set_num_threads(2)
const OUT = joinpath(@__DIR__, "..", "results", "nlse"); mkpath(OUT)
const LOG = open(joinpath(OUT, "summary.txt"), MODE == "cpu" ? "w" : "a")
say(a...) = (s = string(a...); println(s); println(LOG, s); flush(LOG))
const NPASS = Ref(0); const NFAIL = Ref(0)
function check(name, val, tol; cmp = "<")
    ok = cmp == "<" ? abs(val) < tol : val > tol
    ok ? (NPASS[] += 1) : (NFAIL[] += 1)
    say(@sprintf("  [%s] %-58s = %.3e  (tol %s %.1e)", ok ? "PASS" : "FAIL", name, val, cmp, tol))
    ok
end
png(p, name) = savefig(p, joinpath(OUT, name))

# ---- Er-fibre soliton parameters (SMF-28 @ 1550 nm), 100 fs sech² pulses
const β2F = -21.7e-3          # ps²/m
const γF = 1.3e-3             # 1/(W m)
const AEFF = 80e-12           # m²
const T0F = 0.100 / 1.7627    # ps (FWHM 100 fs)
const P0F = abs(β2F) / (γF * T0F^2)
const LDF = T0F^2 / abs(β2F)

soliton_problem(Nsol, g; scheme = :rk4ip, dz = LDF / 200, dev = identity, ctype = ComplexF64, kw...) =
    SplitStep(Nsol * sqrt(P0F) .* sech.(g.t ./ T0F), dispersion_beta(g.Ω, [β2F]), KerrModel(g, γF; dev = dev, ctype = ctype, kw...),
              dz; dt = g.dt, scheme = scheme, dev = dev, ctype = ctype)

if MODE == "cpu"
say("==== MetaFD NLSE / SHG split-step solver validation (src/nlse.jl) — CPU part ====")
say(@sprintf("Er fibre: beta2 = %.4f ps^2/m, gamma = %.2e /(W m), T0 = %.2f fs (FWHM 100 fs sech^2), L_D = %.4f m",
             β2F, γF, T0F * 1e3, LDF))
say(@sprintf("  N=1 soliton peak power P0 = %.3f kW  -> peak intensity %.2f GW/cm^2 (A_eff = 80 um^2)",
             P0F / 1e3, P0F / AEFF / 1e13))

# ================================================================ (a) fundamental soliton
say("\n== (a) N=1 soliton over 10 L_D ==")
let g = TimeGrid(2^12, 60T0F), A0 = sqrt(P0F) .* sech.(g.t ./ T0F), E0 = sum(abs2, A0) * g.dt
    pl = plot(; xlabel = "T (fs)", ylabel = "|A|² (kW)", title = "N=1 soliton, z = 10 L_D", xlims = (-600, 600))
    plot!(pl, g.t .* 1e3, abs2.(A0) ./ 1e3; lw = 3, label = "z = 0", color = :gray)
    for (sch, dzf, tol) in ((:ssfm, 200, 1e-4), (:rk4ip, 200, 1e-8))
        p = soliton_problem(1, g; scheme = sch, dz = LDF / dzf)
        zs, sn = propagate!(p, 10LDF; nsave = 50)
        e = maximum(abs.(abs.(field(p)) .- abs.(A0))) / sqrt(P0F)
        dE = energies(p)[1] / E0 - 1
        check("$(sch) dz=L_D/$dzf  max||A|-|A0||/sqrt(P0)", e, tol)
        check("$(sch) energy drift |E(10L_D)/E0 - 1|", dE, 1e-10)
        plot!(pl, g.t .* 1e3, abs2.(field(p)) ./ 1e3; ls = :dash, lw = 2, label = "$(sch) z = 10 L_D")
        if sch === :rk4ip
            hm = heatmap(g.t .* 1e3, zs ./ LDF, hcat([abs2.(vec(s)) for s in sn]...)' ./ 1e3; xlims = (-400, 400),
                         xlabel = "T (fs)", ylabel = "z / L_D", title = "|A|² (kW)")
            png(plot(pl, hm; layout = (1, 2), size = (1100, 420)), "a_soliton_N1.png")
        end
    end
end

# ================================================================ (b) higher-order solitons
say("\n== (b) N=2, N=3 solitons: recurrence at z0 = pi/2 L_D ==")
let g = TimeGrid(2^13, 60T0F), z0 = π / 2 * LDF
    plots = []
    for Ns in (2, 3)
        A0 = Ns * sqrt(P0F) .* sech.(g.t ./ T0F)
        for (sch, nst, tol) in ((:ssfm, 4000, 1e-3), (:rk4ip, 2000, 1e-6))
            p = soliton_problem(Ns, g; scheme = sch, dz = z0 / nst)
            zs, sn = propagate!(p, z0; nsave = 100)
            e = maximum(abs.(abs.(field(p)) .- abs.(A0))) / maximum(abs.(A0))
            check("N=$Ns $(sch) dz=z0/$nst  max||A(z0)|-|A0||/max|A0|", e, tol)
            if sch === :rk4ip
                I = hcat([abs2.(vec(s)) for s in sn]...)'
                Sp = hcat([fftshift(abs2.(fft(vec(s)))) for s in sn]...)'
                o = sortperm(fftshift(g.Ω)); νs = fftshift(g.Ω)[o] ./ 2π
                push!(plots, heatmap(g.t .* 1e3, zs ./ z0, I ./ maximum(I); xlims = (-300, 300), xlabel = "T (fs)",
                                     ylabel = "z / z0", title = "N=$Ns |A|²"))
                push!(plots, heatmap(νs, zs ./ z0, 10 .* log10.(Sp[:, o] ./ maximum(Sp) .+ 1e-12); clims = (-40, 0),
                                     xlims = (-40, 40), xlabel = "ν - ν0 (THz)", ylabel = "z / z0", title = "N=$Ns spectrum (dB)"))
            end
        end
    end
    png(plot(plots...; layout = (2, 2), size = (1100, 800)), "b_soliton_N2_N3.png")
end

# ================================================================ (c) pure SPM
say("\n== (c) pure SPM (beta = 0), Gaussian 100 fs pulse, P0 = 5 kW: phi_max = gamma P0 L, peak count M ~ phi/pi + 1/2 ==")
let g = TimeGrid(2^13, 40T0F), T0 = 0.100 / (2sqrt(log(2))), P0 = 5e3
    A0 = sqrt(P0) .* exp.(-g.t .^ 2 ./ (2T0^2))
    pl = plot(; xlabel = "ν - ν0 (THz)", ylabel = "S (norm.)", title = "SPM spectra (offset)", legend = :outerright)
    for (j, φ) in enumerate((0.5π, 1.5π, 2.5π, 3.5π, 4.5π))
        L = φ / (γF * P0)
        p = SplitStep(A0, zeros(g.N), KerrModel(g, γF), L / 100; dt = g.dt, scheme = :ssfm)
        propagate!(p, L)
        A = field(p); i0 = argmax(abs.(A0))
        φnum = angle(A[i0] / A0[i0]); φnum = φnum < 0 ? φnum + 2π : φnum
        φnum += 2π * floor((φ - φnum) / 2π + 0.5)          # unwrap to nearest branch
        Ω, S = spectrum(A, g); S ./= maximum(S)
        pk = count(i -> S[i] > S[i-1] && S[i] >= S[i+1] && S[i] > 0.02, 2:length(S)-1)
        Mth = φ / π + 0.5
        check(@sprintf("phi=%.1fpi: |phi_num - gamma P0 L|/phi", φ / π), abs(φnum - φ) / φ, 1e-10)
        check(@sprintf("phi=%.1fpi: |#peaks - (phi/pi+1/2)| (found %d, expect %.0f)", φ / π, pk, Mth), abs(pk - Mth), 0.5)
        plot!(pl, Ω ./ 2π, S .+ 1.1(j - 1); label = @sprintf("φ=%.1fπ", φ / π), xlims = (-25, 25))
    end
    png(plot(pl; size = (800, 600)), "c_spm_spectra.png")
end

# ================================================================ (d) convergence order
say("\n== (d) convergence order vs dz (N=2 soliton to z0; reference RK4IP dz = z0/8192) ==")
let g = TimeGrid(2^12, 60T0F), z0 = π / 2 * LDF
    ref(; kw...) = (p = soliton_problem(2, g; dz = z0 / 8192, kw...); propagate!(p, z0); field(p))
    cases = [("SSFM Kerr (exact NL substep)", :ssfm, ()), ("RK4IP Kerr", :rk4ip, ()),
             ("SSFM GNLSE ss+Raman (RK4 NL substep)", :ssfm, (s = 1 / omega_of_lambda(1.55), raman = true)),
             ("RK4IP GNLSE ss+Raman", :rk4ip, (s = 1 / omega_of_lambda(1.55), raman = true))]
    pl = plot(; xscale = :log10, yscale = :log10, xlabel = "dz / z0", ylabel = "rel. L2 error", legend = :bottomright,
              title = "convergence, N=2 soliton at z0")
    Ar = Dict()
    for (name, sch, kw) in cases
        key = isempty(kw) ? :kerr : :gnlse
        haskey(Ar, key) || (Ar[key] = ref(; kw...))
        ns = sch === :ssfm ? [64, 128, 256, 512, 1024] : [64, 128, 256, 512, 1024]
        errs = map(ns) do n
            p = soliton_problem(2, g; scheme = sch, dz = z0 / n, kw...); propagate!(p, z0)
            norm(field(p) .- Ar[key]) / norm(Ar[key])
        end
        slope = -(log(errs[end]) - log(errs[end-2])) / (log(ns[end]) - log(ns[end-2]))   # asymptotic (finest 3)
        say(@sprintf("  %-40s dz=z0/%s errs %s  local rates %s", name, join(ns, ","), join(map(x -> @sprintf("%.2e", x), errs), " "),
                    join([@sprintf("%.2f", log2(errs[i] / errs[i+1])) for i in 1:length(errs)-1], " ")))
        check("$name observed order (expect $(sch === :ssfm ? 2 : 4))", abs(slope - (sch === :ssfm ? 2 : 4)), 0.15)
        plot!(pl, 1 ./ ns, errs; marker = :o, label = @sprintf("%s (%.2f)", name, slope))
    end
    png(plot(pl; size = (800, 550)), "d_convergence.png")
end

# ================================================================ (e) LiNbO3 dispersion
say("\n== (e) congruent LiNbO3 extraordinary (Zelmon 1997 Sellmeier): group index, GVD, TOD ==")
let nLN = λ -> sellmeier_LN(λ, :e), mLN = lithium_niobate(:e)
    nmat = λ -> real(sqrt(epsilon(mLN, 2π / λ)))          # same Sellmeier via Material Lorentz poles
    say("  lambda(nm)   n_e      n_g      beta2(ps^2/m)  beta2(fs^2/mm)  beta3(ps^3/m)   D(ps/nm/km)")
    for λ in (1.064, 1.55, 2.0)
        b = beta_coeffs(nLN, λ; order = 3); ng = b[2] * C_M_PS
        Dp = -2π * C_M_PS * 1e3 / (λ * 1e3)^2 * b[3] * 1e3    # ps/(nm km): D = -2πc/λ² β2
        say(@sprintf("  %7.0f    %.5f  %.5f  %+.5f       %+8.2f       %+.3e     %+.1f", λ * 1e3, nLN(λ), ng, b[3], b[3] * 1e3, b[4], Dp))
        bm = beta_coeffs(nmat, λ; order = 2)
        check(@sprintf("beta2 Sellmeier vs Material Lorentz-pole form @%.0f nm (rel)", λ * 1e3), abs(bm[3] / b[3] - 1), 1e-8)
    end
    z = zdw(nLN, 1.5, 2.5)
    say(@sprintf("  zero-dispersion wavelength (beta2 = 0): %.4f um", z))
    say("  literature (bulk congruent LN, e-pol., same Zelmon data): n_g(1550) ~ 2.18, beta2(1064) ~ 0.24 ps^2/m,")
    say("  beta2(1550) ~ 0.10 ps^2/m (~100 fs^2/mm), ZDW ~ 1.9 um (anomalous beyond); the ~0.24-0.35 guess in the task")
    say("  brief is the 1064-nm value, not 1550 nm.")
    check("ZDW within 1.85-1.95 um: |ZDW - 1.90|", abs(z - 1.90), 0.05)
    check("beta2(1550) within 0.08-0.12 ps^2/m: |b2 - 0.10|", abs(beta_coeffs(nLN, 1.55; order = 2)[3] - 0.10), 0.02)
    check("n_g(1550) within 2.16-2.20: |ng - 2.18|", abs(group_index(nLN, 1.55) - 2.18), 0.02)
    λs = range(0.5, 3.5; length = 300)
    b2 = [beta_coeffs(nLN, λ; order = 2)[3] for λ in λs]; ngs = [group_index(nLN, λ) for λ in λs]
    p1 = plot(λs, b2 .* 1e3; xlabel = "λ (µm)", ylabel = "β2 (fs²/mm)", label = "LN e", ylims = (-400, 1200),
              title = "LiNbO3 (e) GVD")
    hline!(p1, [0]; color = :black, label = ""); vline!(p1, [z]; ls = :dash, label = @sprintf("ZDW %.3f µm", z))
    scatter!(p1, [1.064, 1.55, 2.0], [beta_coeffs(nLN, λ; order = 2)[3] * 1e3 for λ in (1.064, 1.55, 2.0)]; label = "laser lines")
    p2 = plot(λs, ngs; xlabel = "λ (µm)", ylabel = "n_g", label = "group index", title = "LiNbO3 (e)")
    plot!(p2, λs, nLN.(λs); label = "phase index n")
    png(plot(p1, p2; layout = (1, 2), size = (1100, 420)), "e_LN_dispersion.png")
end

# ================================================================ (f) SHG
say("\n== (f) SHG in LiNbO3 (e-e-e, d33 = 25 pm/V), coupled-envelope model (RK4IP) ==")
const D33 = 25e-12
nLN = λ -> sellmeier_LN(λ, :e)
"CW (plane-wave) run: constant field on a tiny grid; returns z, I1(z), I2(z)"
function shg_cw(λ, I0; L, dz, kw...)
    g = TimeGrid(8, 1.0)
    D, m, info = shg_setup(nLN, λ, g; d_eff = D33, kw...)
    p = SplitStep(hcat(fill(sqrt(I0), g.N), zeros(g.N)), D, m, dz; dt = g.dt, scheme = :rk4ip)
    zs, sn = propagate!(p, L; nsave = round(Int, L / dz))
    zs, [abs2(s[1, 1]) for s in sn], [abs2(s[1, 2]) for s in sn], info
end
let
    say("  lambda   n(w)     n(2w)    dk(1/um)   Lc=lambda/(4|dn|) (um)  QPM period 2Lc (um)  Gamma (W^-1/2)  L_NL@1GW/cm2 (mm)")
    plots = []
    for λ in (1.064, 1.55)
        Δk, Lc = shg_mismatch(nLN, λ); n1 = nLN(λ); n2 = nLN(λ / 2)
        Lc2 = λ * 1e-6 / (4abs(n2 - n1))
        I0 = 1e13                                 # 1 GW/cm²
        Γ = shg_gamma(λ, n1, n2, D33); LNL = 1 / (Γ * sqrt(I0))
        say(@sprintf("  %5.0f  %.5f  %.5f  %.5f      %.4f                  %.4f             %.4e      %.4f",
                     λ * 1e3, n1, n2, Δk * 1e-6, Lc * 1e6, 2Lc * 1e6, Γ, LNL * 1e3))
        check(@sprintf("%.0f nm: Lc = pi/dk vs lambda/(4|dn|) (rel)", λ * 1e3), abs(Lc / Lc2 - 1), 1e-12)
        # perfect phase matching: undepleted and depleted (tanh²)
        zs, I1, I2, _ = shg_cw(λ, I0; L = 0.01LNL, dz = 0.01LNL / 100, phase_matched = true)
        check(@sprintf("%.0f nm PM undepleted: I2/(Gamma² I0² L²) - 1 at L=0.01 L_NL", λ * 1e3), I2[end] / (Γ^2 * I0^2 * zs[end]^2) - 1, 2e-4)
        zs, I1, I2, _ = shg_cw(λ, I0; L = 3LNL, dz = LNL / 200, phase_matched = true)
        th = I0 .* tanh.(Γ * sqrt(I0) .* zs) .^ 2
        check(@sprintf("%.0f nm PM depleted: max|I2/I0 - tanh²(z/L_NL)|", λ * 1e3), maximum(abs.(I2 .- th)) / I0, 1e-8)
        check(@sprintf("%.0f nm PM: max|I1+I2-I0|/I0 (Manley-Rowe)", λ * 1e3), maximum(abs.(I1 .+ I2 .- I0)) / I0, 1e-10)
        pa = plot(zs .* 1e3, I2 ./ I0; lw = 3, label = "I2/I0 numeric", xlabel = "z (mm)", title = @sprintf("%.0f→%.0f nm, PM, 1 GW/cm²", λ * 1e3, λ * 500))
        plot!(pa, zs .* 1e3, th ./ I0; ls = :dash, color = :black, label = "tanh²")
        plot!(pa, zs .* 1e3, min.(Γ^2 * I0 .* zs .^ 2, 1.2); ls = :dot, label = "undepleted Γ²I0z²")
        # phase mismatched: sinc² law
        zs, I1, I2, _ = shg_cw(λ, 1e8; L = 6Lc, dz = Lc / 400)
        an = Γ^2 * 1e8^2 .* (sin.(Δk .* zs ./ 2) ./ (Δk / 2)) .^ 2
        check(@sprintf("%.0f nm mismatched 10 kW/cm²: max|I2 - sinc² law|/max(I2)", λ * 1e3), maximum(abs.(I2 .- an)) / maximum(an), 1e-5)
        zs, I1, I2, _ = shg_cw(λ, I0; L = 6Lc, dz = Lc / 400)
        an = Γ^2 * I0^2 .* (sin.(Δk .* zs ./ 2) ./ (Δk / 2)) .^ 2
        say(@sprintf("    %.0f nm mismatched at 1 GW/cm²: max|I2 - sinc² law|/max(I2) = %.2e (undepleted-pump approximation error), max I2/I0 = %.2e",
                     λ * 1e3, maximum(abs.(I2 .- an)) / maximum(an), maximum(I2) / I0))
        zmax = zs[argmax(I2[1:round(Int, 1.5Lc / (zs[2] - zs[1]))])]
        check(@sprintf("%.0f nm mismatched: first maximum at Lc (rel)", λ * 1e3), abs(zmax / Lc - 1), 5e-3)
        # QPM (resolved domains) vs perfect PM, undepleted (I0 = 10 MW/cm²), L = 200 Lc
        Ilow = 1e8                                  # 10 kW/cm²: undepleted to ~1e-4
        zq, _, I2q, _ = shg_cw(λ, Ilow; L = 200Lc, dz = Lc / 100, qpm = :domains, Λ = 2Lc)
        zp, _, I2p, _ = shg_cw(λ, Ilow; L = 200Lc, dz = Lc / 100, phase_matched = true)
        za, _, I2a, _ = shg_cw(λ, Ilow; L = 200Lc, dz = Lc / 10, qpm = :averaged, Λ = 2Lc)
        r = I2q[end] / I2p[end]
        check(@sprintf("%.0f nm QPM(domains, 2Lc)/PM efficiency ratio vs (2/pi)²=%.5f (rel)", λ * 1e3, (2 / π)^2), r / (2 / π)^2 - 1, 1e-3)
        check(@sprintf("%.0f nm QPM averaged d=2d/pi vs domains (rel)", λ * 1e3), I2a[end] / I2q[end] - 1, 1e-2)
        say(@sprintf("    ratio QPM/PM = %.5f", r))
        pb = plot(zq ./ Lc, I2q ./ Ilow; label = "QPM domains Λ=2Lc", xlabel = "z / Lc", ylabel = "I2/I0", title = @sprintf("%.0f nm, 10 MW/cm²", λ * 1e3), legend = :topleft)
        plot!(pb, zp ./ Lc, I2p ./ Ilow; label = "perfect PM")
        plot!(pb, za ./ Lc, I2a ./ Ilow; ls = :dash, label = "QPM averaged")
        zm, _, I2m, _ = shg_cw(λ, Ilow; L = 200Lc, dz = Lc / 100)
        plot!(pb, zm ./ Lc, I2m ./ Ilow; label = "no QPM (Δk≠0)")
        pc = plot(zs ./ Lc, I2 ./ maximum(an); lw = 3, label = "numeric", xlabel = "z / Lc", ylabel = "I2 / max", title = "Δk ≠ 0: sinc² law")
        plot!(pc, zs ./ Lc, an ./ maximum(an); ls = :dash, color = :black, label = "Γ²I0² sin²(Δkz/2)/(Δk/2)²")
        append!(plots, [pa, pc, pb])
    end
    png(plot(plots...; layout = (2, 3), size = (1400, 800), left_margin = 4Plots.mm), "f_shg_cw.png")

    # ---- pulsed SHG with GVM + GVD of both waves (full Sellmeier dispersion)
    say("  -- pulsed SHG, PPLN (first-order QPM), 1 GW/cm² peak --")
    pls = []
    for (λ, fwhm, L, Tw, N, name) in ((1.064, 10.0, 10e-3, 200.0, 2^11, "Nd:YAG 10 ps"),
                                      (1.55, 0.100, 1e-3, 8.0, 2^12, "Er 100 fs"))
        g = TimeGrid(N, Tw); T0 = fwhm / 1.7627; I0 = 1e13
        _, Lc = shg_mismatch(nLN, λ)
        A0 = hcat(sqrt(I0) .* sech.(g.t ./ T0), zeros(g.N))
        res = Dict()
        for (mode, dz) in ((:averaged, L / 2000), (:domains, Lc / 20))
            (mode === :domains && L / dz > 3e4) && continue
            D, m, info = shg_setup(nLN, λ, g; d_eff = D33, qpm = mode, Λ = 2Lc)
            p = SplitStep(A0, D, m, dz; dt = g.dt, scheme = :rk4ip)
            E0 = sum(energies(p))
            t = @elapsed propagate!(p, L)
            e = energies(p)
            check(@sprintf("%s %s: energy conservation |E1+E2-E0|/E0", name, mode), (sum(e) - E0) / E0, 1e-8)
            res[mode] = (e[2] / E0, field(p, 1), field(p, 2), info, t)
        end
        η, a1, a2, info, t = res[:averaged]
        LW = T0 / abs(info.gvm)
        # quasi-CW reference: local tanh² conversion of each time slice, no walk-off
        Γe = info.Γ * 2 / π
        ηcw = sum(abs2.(A0[:, 1]) .* tanh.(Γe .* abs.(A0[:, 1]) .* L) .^ 2) / sum(abs2, A0[:, 1])
        say(@sprintf("    %-12s L=%.1f mm  GVM=%.4f ps/mm  walk-off length L_W=T0/|GVM|=%.3f mm  energy efficiency %.4f  (quasi-CW no-walk-off %.4f), %.1f s",
                     name, L * 1e3, info.gvm * 1e-3, LW * 1e3, η, ηcw, t))
        haskey(res, :domains) && check(@sprintf("%s: efficiency averaged vs resolved domains (rel)", name), res[:domains][1] / η - 1, 2e-2)
        haskey(res, :domains) && say(@sprintf("    %-12s resolved-domain efficiency %.4f", name, res[:domains][1]))
        τ = fwhm < 1 ? 1e3 : 1.0; un = fwhm < 1 ? "fs" : "ps"
        pp = plot(g.t .* τ, abs2.(A0[:, 1]) ./ I0; label = "FH in", xlabel = "T ($un, FH frame)", ylabel = "I / I0", title = "$name, L=$(L*1e3) mm")
        plot!(pp, g.t .* τ, abs2.(a1) ./ I0; label = "FH out"); plot!(pp, g.t .* τ, abs2.(a2) ./ I0; label = "SH out (averaged QPM)")
        haskey(res, :domains) && plot!(pp, g.t .* τ, abs2.(res[:domains][3]) ./ I0; ls = :dash, label = "SH out (domains)")
        push!(pls, pp)
    end
    png(plot(pls...; layout = (1, 2), size = (1200, 450), bottom_margin = 4Plots.mm), "f_shg_pulsed.png")
end

# ================================================================ (g) FDTD <-> NLSE
say("\n== (g) multiscale cross-check: carrier-resolved 1D FDTD (NLMaxwell1D, compact4) vs NLSE (RK4IP) ==")
"complex envelope A(t) (E = Re[A e^{-i w0 t}]) of a real signal; keeps 0 < w < wmax"
function cenvelope(E, dt, t, ω0; wmax = 2ω0)
    S = fft(E); ωk = 2π .* fftfreq(length(E), 1 / dt)
    S .*= 2 .* ((ωk .< 0) .& (-ωk .< wmax))
    ifft(S) .* cis.(ω0 .* t)
end
function fdtd_vs_nlse(; dispersive = true, χ3target = true, E0 = 0.1, Lp = 1000.0, h = 0.045, fwhm_fs = 50.0, φtarget = 2.5π)
    u = Units(); f0 = 1 / 1.55; ω0 = 2π * f0
    poles = dispersive ? [lorentz(1.1, 2π / 0.15)] : Pole2[]
    eps∞ = dispersive ? 1.0 : 1.45^2
    lin = Material(name = "lin", eps_inf = eps∞, poles = poles)
    nω = ω -> real(sqrt(epsilon(lin, ω))); kf = ω -> nω(ω) * ω
    n0 = nω(ω0)
    χ3 = χ3target ? 8n0 * (φtarget / (ω0 * Lp)) / (3 * E0^2) : 0.0
    kerr = Material(name = "kerr", eps_inf = eps∞, poles = poles, chi3 = χ3)
    isrc = 60; iin = 260; iout = iin + round(Int, Lp / h); N = iout + 300
    st = MetaFD.NLMaxwell1D(N, h, [lin, kerr], [i < iin ? 1 : 2 for i in 1:N]; scheme = :compact4, npml = 40, courant = 0.5)
    tu = time_unit(u) * 1e15; T0 = fwhm_fs / 1.7627 / tu; t0 = 10T0
    amp = 2n0 * E0 / h
    k1 = kderivs(kf, ω0; order = 2)
    nsteps = ceil(Int, (t0 + 12T0 + (iout - isrc) * h * k1[2]) / st.dt)
    Ein = zeros(nsteps); Eout = zeros(nsteps)
    tel = @elapsed for n in 1:nsteps
        tn = (n - 1) * st.dt
        MetaFD.step!(st; src = (isrc, amp * sech((tn - t0) / T0) * sin(ω0 * (tn - t0))))
        Ein[n] = st.E[iin-1]; Eout[n] = st.E[iout]
    end
    dt = st.dt; tt = (1:nsteps) .* dt
    Nw = 2^13; c = argmax(abs.(Ein)); s0 = c - Nw ÷ 2
    Lz = (iout - (iin - 1)) * h
    nsh = round(Int, k1[2] * Lz / dt)
    win_in = s0:s0+Nw-1; win_out = (s0+nsh):(s0+nsh+Nw-1)
    Ain = cenvelope(Ein[win_in], dt, tt[win_in], ω0)
    Aout = cenvelope(Eout[win_out], dt, tt[win_out], ω0)
    # THG content at the output
    Sk = abs2.(fft(Eout[win_out])); ωk = abs.(2π .* fftfreq(Nw, 1 / dt))
    thg = sum(Sk[(ωk .> 2.5ω0) .& (ωk .< 3.5ω0)]) / sum(Sk[(ωk .> 0.3ω0) .& (ωk .< 1.7ω0)])
    # NLSE in the same frame (k1ref chosen so that the NLSE frame equals the window shift)
    g = TimeGrid(Nw, Nw * dt)
    D = dispersion_k(g.Ω, ω0, kf; k1ref = nsh * dt / Lz, band = (0.05ω0, 3ω0), absorb = 1.0)
    γ = ω0 * 3χ3 / (8n0)
    res = Dict{Symbol, Any}()
    sfull = (2n0 - k1[2]) / (n0 * ω0)      # γ(ω) ∝ ω/n(ω): s = 1/ω0 - n'(ω0)/n0
    for (key, s) in ((:spm, 0.0), (:spm_ss, 1 / ω0), (:spm_ssn, sfull))
        p = SplitStep(Ain, D, KerrModel(g, γ; s = s), Lz / 4000; dt = dt, scheme = :rk4ip)
        propagate!(p, Lz); An = field(p)
        # remove a global phase and a global group delay τ (FDTD numerical phase/group-velocity error:
        # leapfrog O((ω dt)²) + compact4 O((kh)^4) + CN-ADE pole warping)
        Sf = fft(Aout); Sn = fft(An)
        cc(τ) = abs(sum(conj.(Sn .* cis.(g.Ω .* τ)) .* Sf))
        τs = range(-3, 3; length = 1201); τ = τs[argmax(cc.(τs))]
        a, b = τ - 0.01, τ + 0.01
        for _ in 1:60; m1 = a + 0.382(b - a); m2 = a + 0.618(b - a); cc(m1) > cc(m2) ? (b = m2) : (a = m1); end
        τ = (a + b) / 2
        An = ifft(Sn .* cis.(g.Ω .* τ))
        θ = angle(sum(conj.(An) .* Aout)); An .*= cis(θ)
        et = norm(Aout .- An) / norm(Aout)
        es = norm(abs.(fft(Aout)) .- abs.(fft(An))) / norm(abs.(fft(Aout)))
        res[key] = (et, es, An, τ)
    end
    φmax = γ * maximum(abs2.(Ain)) * Lz
    (; res, Ain, Aout, g, dt, φmax, ng = k1[2], thg, tel, nsteps, N, n0, χ3, LD = (T0^2) / abs(k1[3]), ω0, Lz, tu)
end
let
    pls = []
    for (disp, label) in ((true, "weakly dispersive (UV Lorentz pole, n=1.45)"), (false, "non-dispersive (eps=n², n=1.45)"))
        r = fdtd_vs_nlse(; dispersive = disp)
        say(@sprintf("  %s: FDTD N=%d, %d steps, %.1f s; L=%.1f um, chi3=%.4f (norm), E0=0.1 (1e8 V/m, %.2f GW/cm²)",
                     label, r.N, r.nsteps, r.tel, r.Lz, r.χ3, 1.45 * (1e8)^2 / (2 * 376.73) / 1e13))
        say(@sprintf("    phi_max = gamma |A_in|²_max L = %.3f pi;  L_D(beta2) = %.3g um (L/L_D = %.3g);  THG/FH energy at output = %.2e",
                     r.φmax / π, r.LD, r.Lz / r.LD, r.thg))
        for (k, nm) in ((:spm, "NLSE Kerr only"), (:spm_ss, "NLSE Kerr + ss (s=1/w0)"), (:spm_ssn, "NLSE Kerr + ss (s=1/w0-n'/n)"))
            et, es, _, τ = r.res[k]
            say(@sprintf("    %-30s rel. field diff %.3e   rel. spectral-amplitude diff %.3e   (fitted delay %.3f fs = %.2e of L n_g/c)",
                         nm, et, es, τ * r.tu, τ / (r.Lz * r.ng)))
        end
        if disp
            check("FDTD vs NLSE(+ss) relative spectral difference (dispersive)", r.res[:spm_ssn][2], 0.05)
            check("FDTD vs NLSE(+ss) relative complex-field difference (dispersive)", r.res[:spm_ssn][1], 0.10)
        else
            say("    (non-dispersive: THG is phase matched and cascades back onto the fundamental, so the NLSE")
            say("     fundamental-band comparison is reported but not used as pass/fail)")
        end
        Ω = fftshift(r.g.Ω); o = sortperm(Ω)
        Sf = fftshift(abs2.(fft(r.Aout)))[o]; Sn = fftshift(abs2.(fft(r.res[:spm_ssn][3])))[o]; Si = fftshift(abs2.(fft(r.Ain)))[o]
        mx = maximum(Sf); fTHz = Ω[o] ./ 2π ./ (r.tu * 1e-3)   # normalised -> THz
        ps = plot(fTHz, Si ./ maximum(Si); label = "input", color = :gray, xlims = (-40, 40), xlabel = "ν - ν0 (THz)",
                  title = (disp ? "dispersive" : "non-dispersive") * @sprintf(", φmax=%.2fπ", r.φmax / π), ylabel = "S (norm.)")
        plot!(ps, fTHz, Sf ./ mx; lw = 3, label = "FDTD (carrier-resolved)")
        plot!(ps, fTHz, Sn ./ mx; ls = :dash, lw = 2, color = :black, label = "NLSE + ss")
        T = (r.g.t) .* r.tu
        pt = plot(T, abs2.(r.Aout) ./ maximum(abs2.(r.Ain)); lw = 3, label = "FDTD |A|²", xlims = (-200, 200), xlabel = "T (fs)")
        plot!(pt, T, abs2.(r.res[:spm_ssn][3]) ./ maximum(abs2.(r.Ain)); ls = :dash, color = :black, label = "NLSE |A|²")
        msk = abs2.(r.Aout) .> 0.02maximum(abs2.(r.Aout))
        ph = angle.(r.Aout .* conj.(r.res[:spm_ssn][3]))
        plot!(twinx(pt), T[msk], ph[msk]; color = :red, label = "phase diff (rad)", legend = :bottomright, ylims = (-0.5, 0.5))
        append!(pls, [ps, pt])
    end
    png(plot(pls...; layout = (2, 2), size = (1200, 800)), "g_fdtd_vs_nlse.png")
    # FDTD refinement (h/2, dt/2): the residual should be FDTD discretisation error, not NLSE model error
    r2 = fdtd_vs_nlse(; dispersive = true, h = 0.0225)
    say(@sprintf("  refinement h=0.0225 um (48 ppw in medium), dt/2: %d steps, %.1f s, phi_max = %.3f pi", r2.nsteps, r2.tel, r2.φmax / π))
    for (k, nm) in ((:spm_ss, "NLSE Kerr + ss (s=1/w0)"), (:spm_ssn, "NLSE Kerr + ss (s=1/w0-n'/n)"))
        et, es, _, τ = r2.res[k]
        say(@sprintf("    %-30s rel. field diff %.3e   rel. spectral-amplitude diff %.3e   (fitted delay %.3f fs)", nm, et, es, τ * r2.tu))
    end
end
say(@sprintf("\nCPU part: %d PASS, %d FAIL", NPASS[], NFAIL[]))
end   # cpu

# ================================================================ GPU part
if MODE == "gpu"
using CUDA
say("\n==== GPU part (CUDA.jl $(pkgversion(CUDA)), $(CUDA.name(CUDA.device()))) ====")
let g = TimeGrid(2^13, 60T0F), z0 = π / 2 * LDF
    say("== (h) GPU vs CPU same code path ==")
    for Ns in (1, 3)
        L = Ns == 1 ? 10LDF : z0
        pc = soliton_problem(Ns, g; dz = L / 2000); propagate!(pc, L)
        pg = soliton_problem(Ns, g; dz = L / 2000, dev = CuArray); propagate!(pg, L)
        A0 = Ns * sqrt(P0F) .* sech.(g.t ./ T0F)
        check("N=$Ns soliton: max|A_gpu - A_cpu|/max|A0| (Float64)", maximum(abs.(field(pg) .- field(pc))) / maximum(abs.(A0)), 1e-10)
        check("N=$Ns GPU recurrence/invariance error", maximum(abs.(abs.(field(pg)) .- abs.(A0))) / maximum(abs.(A0)), 1e-6)
    end
    pc = soliton_problem(3, g; dz = z0 / 2000, s = 1 / omega_of_lambda(1.55), raman = true); propagate!(pc, z0)
    pg = soliton_problem(3, g; dz = z0 / 2000, s = 1 / omega_of_lambda(1.55), raman = true, dev = CuArray); propagate!(pg, z0)
    check("N=3 GNLSE (ss+Raman) GPU vs CPU max rel diff", maximum(abs.(field(pg) .- field(pc))) / maximum(abs.(field(pc))), 1e-10)
end
say("\n== benchmark: 2^20 points x 1000 steps (N=1 soliton grid 2^20, window 4000 T0) ==")
let g = TimeGrid(2^20, 4000T0F), nst = 1000
    rows = []
    function bench(label, sch, dev, ctype, nst; kw...)
        p = soliton_problem(1, g; scheme = sch, dz = LDF / 1000, dev = dev, ctype = ctype, kw...)
        for _ in 1:3; nlse_step!(p); end
        dev === identity || CUDA.synchronize()
        t = @elapsed begin
            for _ in 1:nst; nlse_step!(p); end
            dev === identity || CUDA.synchronize()
        end
        t1000 = t * 1000 / nst
        say(@sprintf("  %-46s %5d steps  %8.3f s  -> %8.3f s / 1000 steps  (%.2f ms/step)", label, nst, t, t1000, 1e3t / nst))
        push!(rows, (label, t1000)); p = nothing; GC.gc(); dev === identity || CUDA.reclaim()
        t1000
    end
    c1 = bench("CPU FFTW(2 thr) SSFM Kerr ComplexF64", :ssfm, identity, ComplexF64, 1000)
    g1 = bench("GPU CUFFT       SSFM Kerr ComplexF64", :ssfm, CuArray, ComplexF64, 1000)
    g1s = bench("GPU CUFFT       SSFM Kerr ComplexF32", :ssfm, CuArray, ComplexF32, 1000)
    c2 = bench("CPU FFTW(2 thr) RK4IP GNLSE ss+Raman F64", :rk4ip, identity, ComplexF64, 200; s = 1 / omega_of_lambda(1.55), raman = true)
    g2 = bench("GPU CUFFT       RK4IP GNLSE ss+Raman F64", :rk4ip, CuArray, ComplexF64, 1000; s = 1 / omega_of_lambda(1.55), raman = true)
    g2s = bench("GPU CUFFT       RK4IP GNLSE ss+Raman F32", :rk4ip, CuArray, ComplexF32, 1000; s = 1 / omega_of_lambda(1.55), raman = true)
    say(@sprintf("  speed-up GPU/CPU: SSFM F64 %.1fx (F32 %.1fx), RK4IP GNLSE F64 %.1fx (F32 %.1fx)", c1 / g1, c1 / g1s, c2 / g2, c2 / g2s))
    say(@sprintf("  GPU memory in use by this process at end: %.0f MiB", CUDA.used_memory() / 2^20))
    png(bar(first.(rows), last.(rows); xrotation = 20, ylabel = "s / 1000 steps", label = "", yscale = :log10,
            title = "SSFM 2^20 points, CPU (2 threads) vs GB10 GPU", size = (1100, 550), bottom_margin = 18Plots.mm), "bench_gpu_cpu.png")
end
say(@sprintf("\nGPU part: %d PASS, %d FAIL", NPASS[], NFAIL[]))
end
close(LOG)
