# LiNbO3 nonlinear-optics design study with the merged toolchain (SPDC RCWA + reciprocity, chi2 FDTD, VacuumQED /
# VacuumCell vacuum audit).  Writes results/ln_design/.
#   julia -t 16 --project=. scripts/81_ln_design.jl SECTION
# SECTION:
#   shg_valid     1D chi2 FDTD (nlmaxwell1d, compact4) SHG from an X-cut LN film on SiO2 vs the RCWA/reciprocity SHG formula
#   shg_design    (a) SHG 1550 -> 775 nm: dimerised quasi-BIC gratings (on SiO2 and suspended), Q scan with a loss-Q cap,
#                 pillars; efficiency per W/cm^2 and enhancement over the same-thickness film
#   shg_fdtd      (a) confirm the chosen grating with the 3D chi2 FDTD (fdtd3d.jl, quasi-2D cell, suspended twin)
#   spdc_map      (b) full 2D (sinθx, sinθy) map of the λ-integrated pair rate for the best quasi-BIC (no separable estimate)
#   spdc_pyramid  (b) Santiago-Cruz et al. 2021 truncated-pyramid pillars via staircased layers
#   spdc_pillars  (b) square-pillar scan extended beyond Λ = 1.0 um
#   joint         (c) SHG <-> SPDC reciprocity constant, joint design trade-offs vs asymmetry α
#   tolerance     (e) ±10 nm fabrication sensitivity of the final designs
#   audit         (d) vacuum gates: check_material, vacuum_invariants, cell-averaged rho/P, Casimir pull-in (suspended / tunable)
#   summary       results/ln_design/summary.txt + design_table.txt
# Conventions (as src/spdc.jl): X-cut LN, lab y = c-axis, lab z = depth (+z from the superstrate into the substrate),
# pump/FF polarised along y (d33), normal incidence from air unless stated.  d33 = 25.2 pm/V (designs/lnoi_metalens_1550.json),
# d31 = 4.4, d22 = 2.1; rates are also given for d33 = 19.5 pm/V.
ENV["GKSwstype"] = "100"
using LinearAlgebra, Printf, DelimitedFiles
import MetaFD
using KernelAbstractions
const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "vacuumqed.jl")); using .VacuumQED
include(joinpath(SRC, "spdc.jl")); using .SPDC
include(joinpath(SRC, "vacuumcell.jl"))
const VQ = VacuumQED
const VC = VacuumCell
const RC = SPDC.RCWA
const OUT = joinpath(@__DIR__, "..", "results", "ln_design"); mkpath(OUT)
const SECTION = isempty(ARGS) ? "shg_valid" : ARGS[1]
BLAS.set_num_threads(1)

function logger(path; append = false)
    io = open(path, append ? "a" : "w")
    say(a...) = (s = string(a...); println(s); println(io, s); flush(io))
    io, say
end
tmap(f, xs) = (out = Vector{Any}(undef, length(xs)); Threads.@threads :dynamic for i in eachindex(xs); out[i] = f(xs[i]); end; out)
trapz(x, y) = sum((x[k+1] - x[k]) * (y[k+1] + y[k]) / 2 for k in 1:length(x)-1)

const χ252 = chi2_ln_lab()                         # d33 = 25.2 pm/V
const χ195 = chi2_ln_lab(d33 = 19.5)
const POLY = (0.0im, 1.0 + 0im, 0.0im)
const CEPS = 299_792_458.0 * 8.8541878128e-12      # c eps0 (S)

# ---------------------------------------------------------------- structures (same parametrisation as scripts/80_spdc_sections.jl)
film_structure(t; sub = eps_sio2, sup = eps_air) = Structure(1.0, 1.0, 1, sup, sub, [Layer(t, eps_ln_xcut, true)])
"Dimerised 1D grating (lines along y), bars f Λ/2 and f(1-α) Λ/2 centred at Λ/4, 3Λ/4, etched e into an LN film t; substrate `sub`."
function dimer_structure(Λ, t, e, f, α; sub = eps_sio2, dw = 0.0, dt = 0.0)
    w1 = f * Λ / 2 + dw; w2 = f * (1 - α) * Λ / 2 + dw
    bl = [Block(Λ / 4 - w1 / 2, Λ / 4 + w1 / 2, 0.0, 1.0, eps_ln_xcut, true),
          Block(3Λ / 4 - w2 / 2, 3Λ / 4 + w2 / 2, 0.0, 1.0, eps_ln_xcut, true)]
    e2 = e + (e ≈ t ? dt : 0.0)                  # thickness error goes into the etched part if fully etched
    layers = [Layer(e2, eps_air, false, bl)]
    t + dt > e2 + 1e-9 && push!(layers, Layer(t + dt - e2, eps_ln_xcut, true))
    Structure(Λ, 1.0, 1, eps_air, sub, layers)
end
pillar_structure(Λ, w, h; r = 0.0, sub = eps_sio2) = Structure(Λ, Λ, 2, eps_air, sub,
    vcat([Layer(h, eps_air, false, [Block((Λ - w) / 2, (Λ + w) / 2, (Λ - w) / 2, (Λ + w) / 2, eps_ln_xcut, true)])],
         r > 0 ? [Layer(r, eps_ln_xcut, true)] : Layer[]))
orders_for(S, M) = S.dim == 1 ? RC.orders_1d(M) : RC.orders_rect(M)
grid_for(S, M) = M == 0 ? (1, 1) : S.dim == 1 ? (max(8(2M + 1), 64), 1) : (max(4(2M + 1), 48), max(4(2M + 1), 48))
"LN with an extra uniform loss Im eps = Re eps / Qm (a proxy for scattering / absorption / finite-array loss)."
eps_ln_lossy(Qm) = λ -> (e = eps_ln_xcut(λ); ntuple(i -> e[i] * (1 + im / Qm), 3))
function with_ln(S::Structure, epsfun)
    sw(f) = f === eps_ln_xcut ? epsfun : f
    Structure(S.Lx, S.Ly, S.dim, S.sup, S.sub,
              [Layer(L.d, sw(L.bg), L.bg_nl, [Block(b.x1, b.x2, b.y1, b.y2, sw(b.mat), b.nl) for b in L.blocks]) for L in S.layers])
end

# ---------------------------------------------------------------- SHG by reciprocity
# FF plane wave E_inc (V/m) at λf, normal from `side_in`, y-polarised.  P(2ω) = ε0 (χ_ijk/2) E_j E_k (χ = 2d), and the
# amplitude radiated into an out-channel (side, order G, pol e) is E_out = i k0²/(2 kz A) ∫ (P/ε0)·F_rev dV with F_rev the
# unit reverse field (src/spdc.jl).  So E_out = C E_inc² with C = k0²|γ|/(4 kz A) x 1e-12 (m/V), γ = overlap_gamma (um^3 pm/V).
# Normalised efficiency  η/I = Σ_channels n_out |C|² cosθ_out / (½ c ε0 n_in²)  (m²/W; x 1e4 -> cm²/W), I = FF intensity.
"""shg_eff(S, o, λf, χ; M, side_in, nz) -> (ηI_total, per-channel list (side, Gx, Gy, pol, ηI)), ηI in cm^2/W."""
function shg_eff(S, o, λf, χ; M = 0, side_in = :top, nz = 20, les_f = nothing, les_h = nothing, sides = (:top, :bottom),
                 only0 = false)
    nx, ny = grid_for(S, M)
    sp = pump_solution(S, o, λf, side_in, POLY; les = les_f)
    λh = λf / 2; k0 = 2π / λh; A = S.Lx * S.Ly
    nin = sqrt(real((side_in === :top ? S.sup : S.sub)(λf)[1]))
    les_h === nothing && (les_h = [SPDC.layer_eps(L, S, o, λh) for L in S.layers])
    tot = 0.0; ch = []
    for side in sides
        n = sqrt(real((side === :top ? S.sup : S.sub)(λh)[1])); k = n * k0
        for i in 1:length(o)
            only0 && (o.G[i, 1] != 0 || o.G[i, 2] != 0) && continue
            kx = 2sp.inc.kx + 2π * o.G[i, 1] / S.Lx; ky = 2sp.inc.ky + (S.dim == 1 ? 0.0 : 2π * o.G[i, 2] / S.Ly)
            kx^2 + ky^2 < k^2 * (1 - 1e-9) || continue
            for which in 1:2
                rs, _, _, cosθ = reverse_solution(S, o, λh, side, kx, ky, which; les = les_h)
                γ = overlap_gamma(rs, sp, sp, χ; nx, ny, nz)
                C = k0^2 * abs(γ) / (4 * k * cosθ * A) * 1e-12
                ηI = n * C^2 * cosθ / (0.5 * CEPS * nin^2) * 1e4
                tot += ηI
                push!(ch, (side, o.G[i, 1], S.dim == 1 ? 0 : o.G[i, 2], which, ηI))
            end
        end
    end
    tot, ch
end
"SPDC degenerate rate density (pairs/s/sr/nm/mW) at normal, signal & idler into `side`, pump λp normal from air (y-pol)."
function spdc_rate(S, o, λs, χ; M = 0, λp = 0.775, side = :top, ks = (0.0, 0.0), sp = nothing, nz = 20, pump_side = :top)
    sp === nothing && (sp = pump_solution(S, o, λp, pump_side, POLY))
    λi = 1 / (1 / sp.λ - 1 / λs)
    nx, ny = grid_for(S, M)
    r, _ = spdc_point(S, o, sp, λs, λi, side, side, ks, χ; nx, ny, nz)
    sum(r)
end

# ---------------------------------------------------------------- spectra / resonance location
function fwhm_of(λ, r)
    i = argmax(r); h = r[i] / 2
    lo = i; while lo > 1 && r[lo] >= h; lo -= 1; end
    hi = i; while hi < length(r) && r[hi] >= h; hi += 1; end
    (λ[hi] - λ[lo]) * 1e3
end
"Peak-refined spectrum of fr on [a, b] (coarse nc points, then zooms until the FWHM has >= 8 points)."
function refined_spectrum(fr, a, b; nc = 101, nf = 41, levels = 7)
    λ = collect(range(a, b, length = nc)); r = Float64.(tmap(fr, λ))
    w = 2 * (λ[2] - λ[1])
    for _ in 1:levels
        c = λ[argmax(r)]
        λf = collect(range(c - w, c + w, length = nf)); rf = Float64.(tmap(fr, λf))
        λ = vcat(λ, λf); r = vcat(r, rf); p = sortperm(λ); λ = λ[p]; r = r[p]
        st = 2w / (nf - 1); fw = fwhm_of(λ, r) * 1e-3
        fw >= 8st && break
        w = max(2fw, 3st)
    end
    λ, r
end
"Quasi-BIC location for structure family mk(Λ): secant on Λ so that the SHG (top, normal) peak sits at λt. Returns (Λ, λpk, FWHM_nm)."
function tune_period(mk, Λ0, M; λt = 1.55, win = (1.40, 1.70), χ = χ252, tol = 0.02)
    o = orders_for(mk(Λ0), M)
    function pk(Λ)
        S = mk(Λ); lf = nothing
        λ, r = refined_spectrum(x -> shg_eff(S, o, x, χ; M, only0 = true, sides = (:top,))[1], win...)
        λ[argmax(r)], fwhm_of(λ, r)
    end
    Λa = Λ0; la, fa = pk(Λa); Λb = Λ0 * (1 + 0.01 * sign(λt - la + eps())); lb, fb = pk(Λb)
    for it in 1:12
        abs(lb - λt) * 1e3 < tol * max(fb, 0.01) && break
        Λc = Λb + (λt - lb) * (Λb - Λa) / (lb - la)
        Λc = clamp(Λc, 0.7Λ0, 1.4Λ0)
        Λa, la, fa = Λb, lb, fb
        Λb = Λc; lb, fb = pk(Λb)
    end
    Λb, lb, fb
end
"SHG spectrum (all channels) around λ0 resolved to the line: (λ, η_total, η_top0) and the Lorentzian Q from the |E|^4 width."
function shg_line(S, M, λ0, fw0; χ = χ252, span = 12)
    o = orders_for(S, M)
    w = max(span * fw0 * 1e-3, 2e-4)
    λ, r = refined_spectrum(x -> shg_eff(S, o, x, χ; M)[1], λ0 - w, λ0 + w; nc = 61, nf = 41, levels = 4)
    i = argmax(r)
    fw = fwhm_of(λ, r)
    Q = λ[i] / (fw * 1e-3 / sqrt(sqrt(2) - 1))      # η ∝ |L|^2 with Lorentzian L: FWHM_η = FWHM_L sqrt(sqrt2 - 1)
    λ, r, i, fw, Q
end
"Pump-bandwidth average of a CW spectrum (Gaussian pump spectrum of intensity FWHM dλ nm, centred on the peak)."
function band_avg(λ, r, dλnm)
    i = argmax(r); s = dλnm * 1e-3 / (2sqrt(2log(2)))
    g = exp.(-((λ .- λ[i]) .^ 2) ./ (2s^2))
    lo, hi = λ[1], λ[end]
    # outside the computed window assume the far-tail value (end points)
    num = trapz(λ, r .* g); den = sqrt(2π) * s
    num / den
end

# ================================================================ (a) SHG validation: 1D chi2 FDTD vs reciprocity formula
"Malitson SiO2 as MetaFD Lorentz poles (exact Sellmeier)."
sio2_material() = MetaFD.Material(name = "SiO2", eps_inf = 1.0,
    poles = [MetaFD.lorentz(B, 2π / l) for (B, l) in ((0.6961663, 0.0684043), (0.4079426, 0.1162414), (0.8974794, 9.896161))])
function shg_valid()
    io, say = logger(joinpath(OUT, "shg_validation.txt"))
    say("# SHG by reciprocity (RCWA reverse fields, P(2w) = eps0 (chi/2) E E) vs the 1D chi2 FDTD (src/nlmaxwell1d.jl, compact4,")
    say("# CW FF from air, undepleted).  X-cut LN film (c-axis = E) on SiO2, Zelmon + Malitson as exact Lorentz poles, d33 = 25.2 pm/V.")
    u = MetaFD.Units()
    m0 = MetaFD.lithium_niobate(:e; u = u, d_pmV = 25.2)
    mln = MetaFD.Material(name = m0.name, eps_inf = m0.eps_inf, poles = m0.poles, chi2 = m0.chi2, chi3 = 0.0)
    vac = MetaFD.Material(); sio = sio2_material()
    for (t, λf) in ((0.3, 1.55), (0.6, 1.55), (1.0, 1.50))
        h = 0.005; nt = round(Int, t / h); tt = nt * h
        N = 3200; npml = 80; z0 = 6.0; iz0 = round(Int, z0 / h) + 1
        mat = [i < iz0 ? 1 : (i < iz0 + nt ? 2 : 3) for i in 1:N]
        f = 1 / λf; ω = 2π * f
        isrc = npml + 40; ir = isrc + 200; it = iz0 + nt + 400
        function run(m2)
            st = MetaFD.NLMaxwell1D(N, h, [vac, m2, sio], mat; scheme = :compact4, npml = npml)
            ramp(t) = 0.5 * (1 + tanh((t - 40) / 10))
            ts = Float64[]; rec = [Float64[] for _ in 1:2]
            Tend = 420.0
            while st.t < Tend
                MetaFD.step!(st; src = (isrc, 1e-3 * ramp(st.t) * ω * sin(ω * st.t)))
                if st.t > Tend - 100
                    push!(ts, st.t); push!(rec[1], st.E[ir]); push!(rec[2], st.E[it])
                end
            end
            fr = [f, 2f]
            Mx = reduce(hcat, vcat([[cos.(2π * q .* ts), sin.(2π * q .* ts)] for q in fr]..., [ones(length(ts))]))
            [(c = Mx \ r; [c[2k-1] + im * c[2k] for k in 1:length(fr)]) for r in rec]
        end
        e0 = run(vac)                     # no film (vacuum | SiO2): incident amplitude from the transmitted wave
        tsi = (2 / (1 + n_sio2(λf)))      # vacuum -> SiO2 Fresnel t at the FF
        Einc = abs(e0[2][1]) / tsi
        e1 = run(mln)
        ηr = abs2(e1[1][2]) / (0.5 * CEPS * Einc^4 * u.Eu^2) * 1e4
        ηt = sqrt(real(MetaFD.epsilon(sio, 2π * 2f))) * abs2(e1[2][2]) / (0.5 * CEPS * Einc^4 * u.Eu^2) * 1e4
        S = film_structure(tt); o = orders_for(S, 0)
        _, ch = shg_eff(S, o, λf, χ252)
        ρr = sum(c[5] for c in ch if c[1] === :top); ρt = sum(c[5] for c in ch if c[1] === :bottom)
        say(@sprintf("  t=%.3f um λ=%.2f: η/I reflected  FDTD %.5e  RCWA %.5e cm^2/W  ratio %.4f", tt, λf, ηr, ρr, ηr / ρr))
        say(@sprintf("                    η/I transmitted FDTD %.5e  RCWA %.5e cm^2/W  ratio %.4f", ηt, ρt, ηt / ρt))
    end
    say("  (FDTD: amplitude 1e-3 V/nm, h = 5 nm, last 100 time units demodulated; the residual is the O(h^4) / staircase error)")
    close(io)
end

# ================================================================ (a) SHG design
const QCAPS = (Inf, 1e4, 2e3, 5e2)
"""Twin grid-aligned suspended dimer for the FDTD confirmation: h = Λ/40, every FDTD node owns [x - h/2, x + h/2).
Bar 1 = nodes 3..16 (14h), bar 2 = nodes b0..b0+w2c-1 with b0 = 30 - w2c ÷ 2, membrane = 13 nodes (13h)."""
twin_nodes(w2c) = (3:16, (30 - w2c ÷ 2):(30 - w2c ÷ 2 + w2c - 1))
function susp_twin(Λ, w2c; tc = 13, nx = 40)
    h = Λ / nx; b1, b2 = twin_nodes(w2c)
    Structure(Λ, 1.0, 1, eps_air, eps_air, [Layer(tc * h, eps_air, false,
        [Block((first(b1) - 0.5) * h, (last(b1) + 0.5) * h, 0.0, 1.0, eps_ln_xcut, true),
         Block((first(b2) - 0.5) * h, (last(b2) + 0.5) * h, 0.0, 1.0, eps_ln_xcut, true)])])
end
function shg_design()
    io, say = logger(joinpath(OUT, "shg_design.txt"))
    say("# (a) SHG 1550 -> 775 nm in X-cut LNOI quasi-BIC metasurfaces (RCWA + reciprocity; FF y-pol normal from air, CW).")
    say("# η/I = P_SH/(P_FF I_FF) summed over every propagating SH channel (both sides, all orders, both pols), cm^2/W.")
    say("# Period Λ is tuned (secant) so the quasi-BIC sits at 1550.000 nm.  Q from the width of η(λ) (∝ |L|^2 of a Lorentzian).")
    say("# Loss cap: LN given Im eps = Re eps / Qm (proxy for absorption, roughness scattering and finite-array leakage); the")
    say("# lossless Q is radiative only and grows ~1/α^2; real devices saturate at Q ~ 1e3-1e4.")
    M = 15
    films = Dict{Float64,Float64}()
    for t in (0.3, 0.6)
        S = film_structure(t); films[t] = shg_eff(S, orders_for(S, 0), 1.55, χ252)[1]
        say(@sprintf("  film t=%.1f on SiO2: η/I = %.4e cm^2/W (both sides)", t, films[t]))
    end
    fams = [("dimer t0.3 full f0.7", t -> 0.3, (Λ, α) -> dimer_structure(Λ, 0.3, 0.3, 0.7, α), 0.912, (0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4)),
            ("dimer t0.3 e0.15 f0.5", t -> 0.3, (Λ, α) -> dimer_structure(Λ, 0.3, 0.15, 0.5, α), 0.924, (0.1, 0.2, 0.3)),
            ("dimer t0.6 e0.3 f0.7", t -> 0.6, (Λ, α) -> dimer_structure(Λ, 0.6, 0.3, 0.7, α), 0.801, (0.1, 0.2, 0.3))]
    rows = []
    for (name, tf, mk, Λ0, αs) in fams
        say("## $name on SiO2")
        Λg = Λ0
        for α in αs
            Λ, λpk, fw = tune_period(Λ -> mk(Λ, α), Λg, M)
            Λg = Λ
            S = mk(Λ, α)
            λ, r, i, fwη, Q = shg_line(S, M, λpk, fw)
            ηs = Float64[]
            for Qm in QCAPS
                if isinf(Qm)
                    push!(ηs, r[i])
                else
                    Sl = with_ln(S, eps_ln_lossy(Qm)); ol = orders_for(Sl, M)
                    λl, rl = refined_spectrum(x -> shg_eff(Sl, ol, x, χ252; M)[1], λ[i] - max(6fwη, 3.0 * 1.55e3 / Qm) * 1e-3,
                                              λ[i] + max(6fwη, 3.0 * 1.55e3 / Qm) * 1e-3; nc = 41, nf = 31, levels = 3)
                    push!(ηs, maximum(rl))
                end
            end
            η1 = band_avg(λ, r, 1.0)
            _, ch = shg_eff(S, orders_for(S, M), λ[i], χ252; M)
            f0 = sum(c[5] for c in ch if c[2] == 0) / r[i]
            ft = sum(c[5] for c in ch if c[1] === :top) / r[i]
            t = tf(0)
            say(@sprintf("  α=%.3f Λ=%.5f λr=%.5f Q=%.3g  η/I: lossless %.3e | Qm=1e4 %.3e | 2e3 %.3e | 5e2 %.3e cm^2/W  film-enh %.3g (Qm=2e3: %.3g)  1nm-pump avg %.3e  order0 %.2f top %.2f",
                         α, Λ, λ[i], Q, ηs..., r[i] / films[t], ηs[3] / films[t], η1, f0, ft))
            push!(rows, (name, α, Λ, λ[i], Q, ηs..., films[t], η1, f0, ft))
        end
    end
    say("## suspended twin (FDTD-grid aligned, air both sides; t = 13Λ/40, bars 14Λ/40 and w2c Λ/40)")
    Λg = 0.95
    for w2c in (12, 11, 10)
        Λ, λpk, fw = tune_period(Λ -> susp_twin(Λ, w2c), Λg, M)
        Λg = Λ
        S = susp_twin(Λ, w2c)
        λ, r, i, fwη, Q = shg_line(S, M, λpk, fw)
        Sf = Structure(1.0, 1.0, 1, eps_air, eps_air, [Layer(13Λ / 40, eps_ln_xcut, true)])
        ηf = shg_eff(Sf, orders_for(Sf, 0), 1.55, χ252)[1]
        say(@sprintf("  w2c=%d (α=%.3f) Λ=%.5f h=%.5f λr=%.5f Q=%.4g η/I=%.4e cm^2/W (suspended film %.3e -> %.3g x)", w2c, 1 - w2c / 14, Λ, Λ / 40, λ[i], Q, r[i], ηf, r[i] / ηf))
        push!(rows, ("suspended twin w2c=$w2c", 1 - w2c / 14, Λ, λ[i], Q, r[i], NaN, NaN, NaN, ηf, NaN, NaN, NaN))
        writedlm(joinpath(OUT, "shg_twin_w2c$(w2c)_spectrum.csv"), hcat(λ, r), ',')
    end
    writedlm(joinpath(OUT, "shg_design.csv"), reduce(vcat, [permutedims(collect(Any, r)) for r in rows]), ',')
    close(io)
end

# ================================================================ (a) chi2 FDTD confirmation (fdtd3d.jl, quasi-2D cell)
include(joinpath(SRC, "fdtd3d.jl"))
"""FDTD layout along FDTD axis 2 (= lab z, open, CPML): pml | src | probe_top | 0.8 um | membrane (13 nodes) | 0.8 um | probe_bot | pml.
FDTD axis 1 = lab x (periodic, 40 nodes per Λ), axis 3 = lab y = c-axis (periodic, invariant, 2 nodes): E_3 is the d33 field."""
function twin_fdtd(Λ, w2c; npml = 20, withmem = true, nl = true, E0 = 1e-3)
    nx = 40; h = Λ / nx; gap = round(Int, 0.8 / h)
    jsrc = npml + 4; jpt = jsrc + 8; jm = jpt + gap; jpb = jm + 13 + gap; ny = jpb + 8 + npml
    mask = zeros(nx, ny, 2)
    if withmem
        b1, b2 = twin_nodes(w2c)
        for n in vcat(collect(b1), collect(b2)), j in jm:jm+12
            mask[n+1, j, :] .= 1
        end
    end
    u = MetaFD.Units()
    c = nl ? (MetaFD.chi2_norm(u, 4.4), MetaFD.chi2_norm(u, 2.1), MetaFD.chi2_norm(u, 25.2)) : (0.0, 0.0, 0.0)
    st = FDTD3D(CPU(), Float64, (nx, ny, 2), h; scheme = :compact4, periodic = (true, false, true), npml = (0, npml, 0),
                mats = (MetaFD.lithium_niobate(:o), MetaFD.lithium_niobate(:o), MetaFD.lithium_niobate(:e)), chi2 = c, mask = mask)
    st, (jsrc = jsrc, jpt = jpt, jm = jm, jpb = jpb, h = h, Jamp = 2 * E0 / h, nx = nx)
end
"Least-squares demodulation of rows of X (time along dim 2) at frequencies fr: complex amplitudes a (E = Re a e^{-i2πft})."
function demod(ts, X, fr)
    Mx = reduce(hcat, vcat([[cos.(2π * q .* ts), sin.(2π * q .* ts)] for q in fr]..., [ones(length(ts))]))
    F = qr(Mx)
    C = F \ permutedims(X)
    [C[2k-1, :] .+ im .* C[2k, :] for k in 1:length(fr)]
end
"CW run at λ: returns (ts window), lines of E3 at the two probes over the last `nrec` periods, and the solver."
function run_cw(st, g, λ, T_end; nrec = 30, ramp_per = 25)
    f = 1 / λ; ω = 2π * f; prof = ones(g.nx, 2)
    Tr = ramp_per / f
    ts = Float64[]; Lt = Vector{Vector{Float64}}(); Lb = Vector{Vector{Float64}}()
    while st.t < T_end
        a = g.Jamp * 0.5 * (1 + tanh(2 * (st.t - 1.5Tr) / Tr)) * sin(ω * st.t)
        step!(st; src = (3, 2, g.jsrc, prof, a))
        if st.t > T_end - nrec / f
            push!(ts, st.t); push!(Lt, st.E[3][:, g.jpt, 1]); push!(Lb, st.E[3][:, g.jpb, 1])
        end
    end
    ts, reduce(hcat, Lt), reduce(hcat, Lb)
end
"SH power per area (normalised |e|^2 cosθ units) in the propagating orders of an x-line of complex amplitudes at frequency 2f."
function order_power(a, Λ, λh)
    nx = length(a); A = [sum(a[i] * cis(-2π * m * (i - 1) / nx) for i in 1:nx) / nx for m in -3:3]
    tot = 0.0; parts = Tuple{Int,Float64}[]
    for (q, m) in enumerate(-3:3)
        s = m * λh / Λ
        abs(s) < 1 || continue
        p = abs2(A[q]) * sqrt(1 - s^2); tot += p; push!(parts, (m, p))
    end
    tot, parts
end
function shg_fdtd()
    io, say = logger(joinpath(OUT, "shg_fdtd.txt"))
    say("# (a) confirmation of the SHG design with the nonlinear FDTD (src/fdtd3d.jl: compact4, Zelmon LN as 3 Lorentz poles per axis,")
    say("# 3m chi2 tensor d33/d31/d22 = 25.2/4.4/2.1 pm/V, node-based Jacobi-Newton constitutive solve) on the suspended, grid-aligned")
    say("# twin of the dimer quasi-BIC (air both sides; RCWA uses exactly the node-tiled geometry).  Quasi-2D: 40 x ny x 2 cells.")
    lines = filter(l -> occursin(r"^  w2c=", l), readlines(joinpath(OUT, "shg_design.txt")))
    cand = map(lines) do l
        m = match(r"w2c=(\d+) .*Λ=([\d.]+) h=([\d.]+) λr=([\d.]+) Q=([\d.e+]+) η/I=([\d.e+-]+)", l)
        (parse(Int, m[1]), parse(Float64, m[2]), parse(Float64, m[4]), parse(Float64, m[5]), parse(Float64, m[6]))
    end
    w2c = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : first(sort(cand; by = c -> abs(log(c[4] / 600))))[1]
    c = first(filter(x -> x[1] == w2c, cand))
    _, Λ, λr, Qr, ηr = c
    say(@sprintf("  twin w2c=%d: Λ=%.5f um, h=%.5f um; RCWA: λr=%.5f um, Q=%.4g, η/I=%.4e cm^2/W", w2c, Λ, Λ / 40, λr, Qr, ηr))
    u = MetaFD.Units()
    # (1) incident amplitude (empty cell, CW)
    st0, g = twin_fdtd(Λ, w2c; withmem = false, nl = false)
    ts, Lt, Lb = run_cw(st0, g, λr, 140.0; nrec = 20)
    Einc = sum(abs.(demod(ts, Lb, [1 / λr])[1])) / g.nx
    say(@sprintf("  (1) empty cell: incident FF amplitude %.6e V/nm (source sheet, dt = %.5f)", Einc, st0.dt))
    # (2) linear ringdown: Gaussian pulse centred at λr, then fit the complex frequency at the top probe
    st, g = twin_fdtd(Λ, w2c; nl = false)
    f0 = 1 / λr; ω0 = 2π * f0; Tp = 6 / f0 * 4; t0 = 3Tp
    prof = ones(g.nx, 2)
    τamp = 2Qr / ω0
    Tend = t0 + 3Tp + 3.5τamp
    ts = Float64[]; sig = Float64[]
    tk = @elapsed while st.t < Tend
        step!(st; src = (3, 2, g.jsrc, prof, g.Jamp * exp(-((st.t - t0) / Tp)^2) * sin(ω0 * (st.t - t0))))
        if st.t > t0 + 3Tp + 0.5τamp
            push!(ts, st.t); push!(sig, sum(@view st.E[3][:, g.jm - 4, 1]) / g.nx)
        end
    end
    # analytic signal via FFT (Hilbert), phase slope -> ω, log-amplitude slope -> 1/τ
    n = length(sig); F = SPDC.FFTW.fft(sig); F[2:(n+1)÷2] .*= 2; F[(n+1)÷2+1:end] .= 0
    z = SPDC.FFTW.ifft(F); keep = round(Int, 0.1n):round(Int, 0.9n)
    ph = unwrap_phase(angle.(z[keep])); la = log.(abs.(z[keep])); tt = ts[keep]
    A = hcat(ones(length(tt)), tt)
    ωf = abs((A \ ph)[2]); kf = -(A \ la)[2]
    λf = 2π / ωf; Qf = ωf / (2kf)
    say(@sprintf("  (2) linear ringdown (%d steps, %.0f s): FDTD λr = %.5f um (RCWA %.5f, Δ = %.2f nm), Q = %.4g (RCWA %.4g)",
                 round(Int, Tend / st.dt), tk, λf, λr, (λf - λr) * 1e3, Qf, Qr))
    # (3) nonlinear CW at the FDTD resonance (and at the RCWA one for reference)
    for (lab, λ) in (("at FDTD λr", λf),)
        st, g = twin_fdtd(Λ, w2c; nl = true)
        τ = 2Qf / (2π / λ)
        Tend = 25 * 1.5 * λ + 7τ + 30λ
        tk = @elapsed ts, Lt, Lb = run_cw(st, g, λ, Tend; nrec = 30)
        a1t, a2t = demod(ts, Lt, [1 / λ, 2 / λ]); a1b, a2b = demod(ts, Lb, [1 / λ, 2 / λ])
        Pt, pt = order_power(a2t, Λ, λ / 2); Pb, pb = order_power(a2b, Λ, λ / 2)
        # steady-state check: first half vs second half of the window
        half = length(ts) ÷ 2
        b2 = demod(ts[1:half], Lb[:, 1:half], [1 / λ, 2 / λ])[2]
        Pb1, _ = order_power(b2, Λ, λ / 2)
        η = (Pt + Pb) / (0.5 * CEPS * Einc^4 * u.Eu^2) * 1e4
        Tfd = sum(abs2, a1b) / g.nx / Einc^2
        say(@sprintf("  (3) nonlinear CW %s (λ = %.5f, %d steps, %.0f s, Jacobi iters/step %.2f, fails %d):", lab, λ, round(Int, Tend / st.dt), tk,
                     st.iters / max(st.solves, 1), st.fails))
        say(@sprintf("      η/I = %.4e cm^2/W  (top %.3e, bottom %.3e; orders top %s bottom %s)  FF |t|^2 = %.4f",
                     η, Pt / (0.5 * CEPS * Einc^4 * u.Eu^2) * 1e4, Pb / (0.5 * CEPS * Einc^4 * u.Eu^2) * 1e4,
                     join([@sprintf("%d:%.2e", m, p / (Pt + Pb)) for (m, p) in pt], " "), join([@sprintf("%d:%.2e", m, p / (Pt + Pb)) for (m, p) in pb], " "), Tfd))
        say(@sprintf("      steady state: bottom SH power, 1st vs 2nd half of the window: ratio %.4f", Pb1 / Pb))
        say(@sprintf("      FDTD / RCWA peak efficiency = %.3f ; Q ratio = %.3f ; expected η ∝ Q^2 -> Q-corrected ratio %.3f", η / ηr, Qf / Qr, η / ηr / (Qf / Qr)^2))
    end
    close(io)
end
function unwrap_phase(p)
    q = copy(p)
    for i in 2:length(q)
        d = q[i] - q[i-1]
        q[i] -= 2π * round(d / (2π))
    end
    q
end

# ================================================================ (b) SPDC
const BEST_DIMER = (t = 0.3, e = 0.3, f = 0.7, α = 0.1, Λ = 0.9124561076800916)      # results/spdc/design.txt
"Pair rate density at signal (λs, signal tangential k) for pump 0.775 normal from air, idler mirrored, both into `side`."
function spdc_pt(S, o, sp, λs, kt, M; χ = χ252, side = :top)
    λi = 1 / (1 / sp.λ - 1 / λs); nx, ny = grid_for(S, M)
    sum(spdc_point(S, o, sp, λs, λi, side, side, kt, χ; nx, ny, nz = 20)[1])
end
"Trapezoid weights on a nonuniform grid."
trapw(x) = (w = zeros(length(x)); for k in 1:length(x)-1; d = (x[k+1] - x[k]) / 2; w[k] += d; w[k+1] += d; end; w)
function spdc_map()
    io, say = logger(joinpath(OUT, "spdc_map.txt"))
    p = BEST_DIMER; M = 20
    say("# (b) full 2D angular map of the λ-integrated pair rate for the best quasi-BIC dimer $(p) (M = $M), pump 775 nm normal")
    say("# from air (y-pol), signal at (sinθx, sinθy) into air, idler at (-sinθx, -sinθy); each point: spectrum 1.50-1.60 um refined")
    say("# to the line.  Quadrant computed (mirror symmetry x -> -x about the bar centres, y -> -y), x4.  dΩ = dsx dsy / cosθ.")
    S = dimer_structure(p.Λ, p.t, p.e, p.f, p.α); o = orders_for(S, M); sp = pump_solution(S, o, 0.775, :top, POLY)
    Sf = film_structure(p.t); of = orders_for(Sf, 0); spf = pump_solution(Sf, of, 0.775, :top, POLY)
    s = [0.0, 0.0025, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3]
    n = length(s); Im = zeros(n, n); If = zeros(n, n); Pk = zeros(n, n); Lp = zeros(n, n)
    for (a, sx) in enumerate(s), (b, sy) in enumerate(s)
        k = 2π / 1.55
        fr(x) = spdc_pt(S, o, sp, x, (k * sx * 1.55 / x, k * sy * 1.55 / x), M)
        λ, r = refined_spectrum(fr, 1.50, 1.60; nc = 101, nf = 41, levels = 7)
        Im[a, b] = trapz(λ .* 1e3, r); Pk[a, b] = maximum(r); Lp[a, b] = λ[argmax(r)]
        λf = collect(range(1.50, 1.60, length = 21))
        If[a, b] = trapz(λf .* 1e3, Float64.(tmap(x -> spdc_pt(Sf, of, spf, x, (k * sx * 1.55 / x, k * sy * 1.55 / x), 0), λf)))
        say(@sprintf("  sx=%.4f sy=%.4f  peak %.3e at %.5f  ∫dλ meta %.4e  film %.4e  ratio %.1f", sx, sy, Pk[a, b], Lp[a, b], Im[a, b], If[a, b], Im[a, b] / If[a, b]))
    end
    writedlm(joinpath(OUT, "spdc_map.csv"), reduce(vcat, [[s[a] s[b] Im[a, b] If[a, b] Pk[a, b] Lp[a, b]] for a in 1:n for b in 1:n]), ',')
    w = trapw(s)
    cosθ(a, b) = sqrt(1 - s[a]^2 - s[b]^2)
    tot(A, NA) = 4 * sum(w[a] * w[b] * A[a, b] / cosθ(a, b) for a in 1:n, b in 1:n if s[a]^2 + s[b]^2 <= NA^2 + 1e-12)
    totsq(A) = 4 * sum(w[a] * w[b] * A[a, b] / cosθ(a, b) for a in 1:n, b in 1:n)
    say("## angle- and λ-integrated rates (pairs/s/mW; = 1/2 x the signal-photon-bin integral, both photons in 1.50-1.60 um, d33 = 25.2)")
    for NA in (0.01, 0.02, 0.03, 0.05, 0.1, 0.14, 0.2, 0.3)
        say(@sprintf("  NA %.2f (circle): metasurface %.4e  film(air side) %.4e  ratio %.1f", NA, tot(Im, NA) / 2, tot(If, NA) / 2, tot(Im, NA) / tot(If, NA)))
    end
    Ms = totsq(Im); Fs = totsq(If)
    say(@sprintf("  square |sinθx|,|sinθy| <= 0.3: metasurface %.4e  film(air) %.4e -> %.1fx (separable estimate in results/spdc: ~1.0e3x)", Ms / 2, Fs / 2, Ms / Fs))
    # forward (substrate-side) film over the same square in SiO2 (smooth: coarse grid)
    nsub = n_sio2(1.55); gx = [0.0, 0.1, 0.2, 0.3]; Ff = zeros(4, 4)
    for (a, sx) in enumerate(gx), (b, sy) in enumerate(gx)
        k = 2π / 1.55 * nsub; λf = collect(range(1.50, 1.60, length = 21))
        Ff[a, b] = trapz(λf .* 1e3, Float64.(tmap(x -> spdc_pt(Sf, of, spf, x, (k * sx * 1.55 / x, k * sy * 1.55 / x), 0; side = :bottom), λf)))
    end
    wg = trapw(gx); Fwd = 4 * sum(wg[a] * wg[b] * Ff[a, b] / sqrt(1 - (gx[a]^2 + gx[b]^2) / nsub^2) for a in 1:4, b in 1:4) / nsub^2
    say(@sprintf("  forward film (substrate side, same sinθ square in SiO2): %.4e pairs/s/mW -> metasurface(air)/film(forward) = %.1fx", Fwd / 2, Ms / Fwd))
    c50 = [NA for NA in 0.001:0.001:0.3 if tot(Im, NA) >= 0.5Ms]; c90 = [NA for NA in 0.001:0.001:0.3 if tot(Im, NA) >= 0.9Ms]
    say(@sprintf("  collection NA for 50%% / 90%% of the NA-0.3 rate: %.3f / %.3f", first(c50), first(c90)))
    r1 = spdc_pt(S, o, sp, 1.55, (0.0, 0.0), M); r2 = spdc_pt(S, o, sp, 1.55, (0.0, 0.0), M; χ = χ195)
    say(@sprintf("  d33 = 19.5 pm/V: normal peak density %.4e vs %.4e at 25.2 (ratio %.4f; (19.5/25.2)^2 = %.4f): all rates scale by this", r2, r1, r2 / r1, (19.5 / 25.2)^2))
    close(io)
end

"Square truncated pyramids, bottom side wb, height hp, sidewall angle θsw (deg, 90 = vertical), ns staircase layers, residual slab r."
function pyramid_structure(Λ, wb, hp, θsw; r = 0.0, ns = 8)
    wt = wb - 2hp / tan(deg2rad(θsw))
    layers = Layer[]
    for k in 1:ns
        w = wt + (wb - wt) * (k - 0.5) / ns
        push!(layers, Layer(hp / ns, eps_air, false, [Block((Λ - w) / 2, (Λ + w) / 2, (Λ - w) / 2, (Λ + w) / 2, eps_ln_xcut, true)]))
    end
    r > 0 && push!(layers, Layer(r, eps_ln_xcut, true))
    Structure(Λ, Λ, 2, eps_air, eps_sio2, layers), wt
end
function spdc_pyramid()
    io, say = logger(joinpath(OUT, "spdc_pyramid.txt"))
    say("# (b) Santiago-Cruz et al., Nano Lett. 21, 4423 (2021) / arXiv:2103.08524: 680 nm X-cut LNOI, period ~900 nm, truncated")
    say("# pyramids with side ~700 nm, cw pump 788 nm from the substrate along the optic axis, backward (substrate-side) collection,")
    say("# NA 0.14, 50 nm filter at 1575 nm; reported: 130x (QOM A, degenerate band, spectral), 20x / 77x (QOM A / B, 50 nm filter).")
    say("# Top/bottom widths, sidewall angle and residual layer are only in their SI (not available) -> scanned here.")
    say("# Pyramids staircased into 8 layers (M = 5, 121 orders); 18 shapes, signal 1.50-1.65 um (61 pts, 2.5 nm).  Film = unpatterned 680 nm (same total LN).  Normal direction.")
    M = 5; o = RC.orders_rect(M); λp = 0.788
    λs = collect(range(1.50, 1.65, length = 61))
    Sf = film_structure(0.68); of = orders_for(Sf, 0); spf = pump_solution(Sf, of, λp, :bottom, POLY)
    film = Float64.(tmap(x -> spdc_pt(Sf, of, spf, x, (0.0, 0.0), 0; side = :bottom), λs))
    band = findall(x -> 1.550 <= x <= 1.600, λs)
    best = []
    for θsw in (90.0, 75.0, 60.0), r in (0.0, 0.1), wb in (0.70, 0.76, 0.82)
        S, wt = pyramid_structure(0.9, wb, 0.68 - r, θsw; r)
        (wt < 0.15 || wb > 0.9) && continue
        sp = pump_solution(S, o, λp, :bottom, POLY)
        ms = Float64.(tmap(x -> spdc_pt(S, o, sp, x, (0.0, 0.0), M; side = :bottom), λs))
        enh = ms ./ film; i = argmax(enh)
        fa = sum(ms[band]) / sum(film[band])
        say(@sprintf("  θsw=%2.0f r=%.2f wb=%.2f wt=%.2f: peak enh %6.1f at %.4f um ; 50-nm (1550-1600) %5.1f ; at 1.576 %5.1f", θsw, r, wb, wt, enh[i], λs[i], fa,
                     enh[argmin(abs.(λs .- 1.576))]))
        push!(best, (enh[i], fa, θsw, r, wb, wt, λs[i]))
        writedlm(joinpath(OUT, @sprintf("pyr_t%02d_r%03d_wb%03d.csv", θsw, round(Int, 1000r), round(Int, 1000wb))), hcat(λs, ms, film, enh), ',')
    end
    sort!(best; by = x -> -x[1])
    say("## top 5 by spectral peak enhancement")
    for b in best[1:min(5, end)]
        say(@sprintf("  peak %.1fx (50-nm %.1fx) θsw=%.0f r=%.2f wb=%.2f wt=%.2f at %.4f um", b...))
    end
    sort!(best; by = x -> -x[2])
    say(@sprintf("## best 50-nm-filter enhancement: %.1fx (peak %.1fx) θsw=%.0f r=%.2f wb=%.2f", best[1][2], best[1][1], best[1][3:5]...))
    close(io)
end

function spdc_pillars()
    io, say = logger(joinpath(OUT, "spdc_pillars.txt"))
    say("# (b) square LN pillars on SiO2 (fully etched, M = 5), pump 775 normal from air; degenerate 1550 normal pair density")
    say("# (pairs/s/sr/nm/mW, d33 = 25.2).  Λ extended to 1.40 um (previous scan stopped at 1.00 = scan edge).")
    say("# Note Λ > 1.55/n_SiO2 = 1.07 um opens substrate diffraction at 1550; Λ > 0.775 opens it in air at the pump.")
    M = 5; o = RC.orders_rect(M)
    all = []
    for t in (0.3, 0.6, 0.9)
        Sf = film_structure(t); of = orders_for(Sf, 0); spf = pump_solution(Sf, of, 0.775, :top, POLY)
        fa = spdc_pt(Sf, of, spf, 1.55, (0.0, 0.0), 0); fb = spdc_pt(Sf, of, spf, 1.55, (0.0, 0.0), 0; side = :bottom)
        cands = [(Λ, wr) for Λ in 0.60:0.04:1.40 for wr in (0.4, 0.5, 0.6, 0.7, 0.8, 0.9)]
        res = tmap(cands) do (Λ, wr)
            S = pillar_structure(Λ, wr * Λ, t); sp = pump_solution(S, o, 0.775, :top, POLY)
            (spdc_pt(S, o, sp, 1.55, (0.0, 0.0), M), spdc_pt(S, o, sp, 1.55, (0.0, 0.0), M; side = :bottom))
        end
        ra = [x[1] for x in res]; rb = [x[2] for x in res]
        ia = argmax(ra); ib = argmax(rb)
        say(@sprintf("  t=%.1f film: air %.4e substrate %.4e", t, fa, fb))
        say(@sprintf("    best into air:       Λ=%.2f w=%.3f rate %.4e -> %.1fx air film, %.2fx forward film", cands[ia][1], cands[ia][1] * cands[ia][2], ra[ia], ra[ia] / fa, ra[ia] / fb))
        say(@sprintf("    best into substrate: Λ=%.2f w=%.3f rate %.4e -> %.1fx substrate film", cands[ib][1], cands[ib][1] * cands[ib][2], rb[ib], rb[ib] / fb))
        Λbest_old = [x for (x, c) in zip(ra, cands) if c[1] <= 1.0 + 1e-9]
        say(@sprintf("    (restricted to Λ <= 1.00 as before: best air %.4e -> %.1fx)", maximum(Λbest_old), maximum(Λbest_old) / fa))
        for (c, x, y) in zip(cands, ra, rb); push!(all, (t, c[1], c[2], x, y, fa, fb)); end
    end
    writedlm(joinpath(OUT, "spdc_pillars.csv"), reduce(vcat, [permutedims(collect(r)) for r in all]), ',')
    # spectrum + λ-integrated for the overall best (air side)
    b = all[argmax([x[4] / x[6] for x in all])]
    t, Λ, wr = b[1], b[2], b[3]
    S = pillar_structure(Λ, wr * Λ, t); sp = pump_solution(S, o, 0.775, :top, POLY)
    Sf = film_structure(t); of = orders_for(Sf, 0); spf = pump_solution(Sf, of, 0.775, :top, POLY)
    λ, r = refined_spectrum(x -> spdc_pt(S, o, sp, x, (0.0, 0.0), M), 1.50, 1.60; nc = 51, nf = 21, levels = 3)
    λf = collect(range(1.50, 1.60, length = 21)); rf = Float64.(tmap(x -> spdc_pt(Sf, of, spf, x, (0.0, 0.0), 0), λf))
    rfw = Float64.(tmap(x -> spdc_pt(Sf, of, spf, x, (0.0, 0.0), 0; side = :bottom), λf))
    say(@sprintf("## best pillar (air-side enhancement) t=%.1f Λ=%.2f w=%.3f: peak %.3e at %.4f (FWHM %.3g nm); ∫dλ meta %.4e, film air %.4e (%.1fx), film forward %.4e (%.2fx)",
                 t, Λ, wr * Λ, maximum(r), λ[argmax(r)], fwhm_of(λ, r), trapz(λ .* 1e3, r), trapz(λf .* 1e3, rf), trapz(λ .* 1e3, r) / trapz(λf .* 1e3, rf),
                 trapz(λf .* 1e3, rfw), trapz(λ .* 1e3, r) / trapz(λf .* 1e3, rfw)))
    r2 = spdc_pt(S, o, sp, 1.55, (0.0, 0.0), M; χ = χ195)
    say(@sprintf("  d33 = 19.5: %.4e vs %.4e at 25.2 (ratio %.4f)", r2, spdc_pt(S, o, sp, 1.55, (0.0, 0.0), M), r2 / spdc_pt(S, o, sp, 1.55, (0.0, 0.0), M)))
    close(io)
end

# ================================================================ (c) joint SHG / SPDC
"Family-A rows of shg_design.csv: (α, Λ, λr, Q, η_lossless, η_1e4, η_2e3, η_5e2, film, η_1nm)."
function famA()
    D = readdlm(joinpath(OUT, "shg_design.csv"), ',')
    [(α = D[i, 2], Λ = D[i, 3], λr = D[i, 4], Q = D[i, 5], η = D[i, 6], η1e4 = D[i, 7], η2e3 = D[i, 8], η5e2 = D[i, 9], film = D[i, 10], η1nm = D[i, 11])
     for i in 1:size(D, 1) if D[i, 1] == "dimer t0.3 full f0.7"]
end
"Recommended SHG/joint design: max η at the Qm = 2e3 loss cap (family A)."
recommended() = (F = famA(); F[argmax([f.η2e3 for f in F])])
function joint()
    io, say = logger(joinpath(OUT, "joint.txt"))
    say("# (c) one grating as SHG source and pair source.  Reciprocity (time reversal of the out-modes): the SPDC amplitude for a")
    say("# degenerate pair emitted normally into air from a 775 nm normal pump IS the SFG/SHG overlap for a 1550 nm FF incident")
    say("# normally from air with SH collected normally into air.  Exact relation (y-pol, air, normal, degenerate λF = 2 λP):")
    say("#   dN/(dt dλ dΩ P_p) [pairs/s/nm/sr/mW] = K η_SHG,0/I [cm^2/W],  K = c 1e-16 / λF^4  (λF in m)  = 5.1939e15 at 1550 nm")
    say("## (1) K evaluated numerically on very different structures (must be structure independent)")
    Kth = 299_792_458.0 * 1e-16 / 1.55e-6^4
    for (lab, S, M) in (("film 0.3", film_structure(0.3), 0), ("film 0.6 suspended", film_structure(0.6; sub = eps_air), 0),
                        ("dimer α=0.1", dimer_structure(BEST_DIMER.Λ, 0.3, 0.3, 0.7, 0.1), 20), ("dimer α=0.3, 1.5503 um", dimer_structure(0.93, 0.3, 0.3, 0.7, 0.3), 15),
                        ("pillars Λ=1.0 w=0.8 t=0.6", pillar_structure(1.0, 0.8, 0.6), 5))
        o = orders_for(S, M)
        η = shg_eff(S, o, 1.55, χ252; M, only0 = true, sides = (:top,))[1]
        r = spdc_rate(S, o, 1.55, χ252; M)
        say(@sprintf("  %-28s η0/I = %.5e cm^2/W  SPDC = %.5e  K = %.6e  K/K_th = %.8f", lab, η, r, r / η, r / η / Kth))
    end
    say("## (2) trade-offs along the asymmetry α (dimer t = 0.3 fully etched, f = 0.7, Λ retuned to 1550; SHG numbers from shg_design)")
    say("##     SPDC: pump 775 nm normal from air, both photons into air.  Integrated rates in pairs/s/mW (= 1/2 signal-bin integral).")
    M = 15
    for f in famA()
        S = dimer_structure(f.Λ, 0.3, 0.3, 0.7, f.α); o = orders_for(S, M); sp = pump_solution(S, o, 0.775, :top, POLY)
        k = 2π / 1.55
        hw = f.λr * 1e3 / f.Q                   # Lorentzian FWHM (nm)
        function lam(sx, sy)
            λ, r = refined_spectrum(x -> spdc_pt(S, o, sp, x, (k * sx * 1.55 / x, k * sy * 1.55 / x), M), 1.50, 1.60; nc = 61, nf = 41, levels = 7)
            trapz(λ .* 1e3, r)
        end
        ss = [0.0, 0.0025, 0.005, 0.01, 0.02, 0.04, 0.08]
        Ix = [lam(s, 0.0) for s in ss]; Iy = [lam(0.0, s) for s in ss]
        hwhm(I) = (j = findfirst(<(I[1] / 2), I); j === nothing ? ss[end] : ss[j-1] + (ss[j] - ss[j-1]) * (I[j-1] - I[1] / 2) / (I[j-1] - I[j]))
        hx, hy = hwhm(Ix), hwhm(Iy)
        Ang = π * hx * hy * Ix[1]              # 2D Lorentzian-like estimate of the resonant angle-integrated part
        Sl = with_ln(S, eps_ln_lossy(2e3)); ol = orders_for(Sl, M); spl = pump_solution(Sl, ol, 0.775, :top, POLY)
        λl, rl = refined_spectrum(x -> spdc_pt(Sl, ol, spl, x, (0.0, 0.0), M), 1.50, 1.60; nc = 61, nf = 41, levels = 5)
        say(@sprintf("  α=%.3f Q=%.3g FWHM=%.3g nm | SHG η/I %.2e (Qm 2e3: %.2e, 1-nm pump %.2e) | SPDC peak %.2e /s/sr/nm/mW, ∫dλ normal %.3e /s/sr/mW (Qm 2e3: %.3e) | HWHM sinθx %.4f sinθy %.4f -> resonant pairs ≈ %.3e /s/mW",
                     f.α, f.Q, hw, f.η, f.η2e3, f.η1nm, spdc_pt(S, o, sp, 1.55, (0.0, 0.0), M), Ix[1], trapz(λl .* 1e3, rl), hx, hy, Ang / 2))
    end
    say("## reading the table")
    say("  * CW SHG (lossless) grows ~Q^2 (field |E|^4 ~ Q^2); the peak pair density grows the same way (same overlap, K above).")
    say("  * What a detector integrates grows much more slowly: ∫dλ ~ Q, and the angular acceptance shrinks ~1/Q in each")
    say("    direction, so the angle- and λ-integrated pair rate is roughly Q-independent or falls; high Q mostly buys spectral")
    say("    and angular brightness (pairs per mode), not pairs per second.")
    say("  * With any realistic loss (Qm = 2e3 cap) both SHG and SPDC peak at critical coupling Q_rad ≈ Q_loss: very small α is")
    say("    counter-productive.  A pulsed (1 nm) FF averages η over the line: η_pulse ≈ η_CW x (linewidth / pump width).")
    say("  * One grating serves both roles; SHG measured into the normal reflected order calibrates the pair rate through K.")
    close(io)
end

# ================================================================ (e) fabrication tolerance
function tolerance()
    io, say = logger(joinpath(OUT, "tolerance.txt"))
    say("# (e) ±10 nm fabrication sensitivity.  Δλr = shift of the resonance; η(1550) = efficiency at the fixed design wavelength")
    say("# relative to nominal; peak = efficiency at the shifted resonance (laser retuned) relative to nominal.  SHG FOM for")
    say("# dimers (all channels), SPDC normal density for pillars.")
    M = 15
    rec = recommended()
    dims = [("recommended dimer α=$(rec.α)", (dw, dt, dΛ, d2) -> dimer_structure(rec.Λ + dΛ, 0.3, 0.3, 0.7, rec.α; dw = dw, dt = dt) |> S -> d2 == 0 ? S : bar2(S, d2), rec.Λ),
            ("SPDC-best dimer α=0.1", (dw, dt, dΛ, d2) -> dimer_structure(BEST_DIMER.Λ + dΛ, 0.3, 0.3, 0.7, 0.1; dw = dw, dt = dt) |> S -> d2 == 0 ? S : bar2(S, d2), BEST_DIMER.Λ)]
    for (lab, mk, Λ0) in dims
        S0 = mk(0, 0, 0, 0); o = orders_for(S0, M)
        fr(S) = x -> shg_eff(S, o, x, χ252; M)[1]
        λ0, r0 = refined_spectrum(fr(S0), 1.545, 1.555; nc = 41, nf = 41, levels = 6)
        η0 = maximum(r0); l0 = λ0[argmax(r0)]
        say(@sprintf("## %s (Λ=%.5f): nominal λr=%.5f η/I=%.3e, FWHM(η)=%.3g nm", lab, Λ0, l0, η0, fwhm_of(λ0, r0)))
        for (pl, args) in (("bar widths +10 nm", (0.01, 0, 0, 0)), ("bar widths -10 nm", (-0.01, 0, 0, 0)), ("thickness +10 nm", (0, 0.01, 0, 0)),
                           ("thickness -10 nm", (0, -0.01, 0, 0)), ("period +10 nm", (0, 0, 0.01, 0)), ("period -10 nm", (0, 0, -0.01, 0)),
                           ("bar 2 only +10 nm (α)", (0, 0, 0, 0.01)), ("bar 2 only -10 nm (α)", (0, 0, 0, -0.01)))
            S = mk(args...)
            λ, r = refined_spectrum(fr(S), 1.50, 1.60; nc = 101, nf = 41, levels = 7)
            e1550 = fr(S)(1.55)
            say(@sprintf("  %-24s Δλr = %+7.2f nm  η(1550)/η0 = %.2e  peak/η0 = %.2f", pl, (λ[argmax(r)] - l0) * 1e3, e1550 / η0, maximum(r) / η0))
        end
    end
    # best pillar (from spdc_pillars.csv, air-side enhancement)
    if isfile(joinpath(OUT, "spdc_pillars.csv"))
        D = readdlm(joinpath(OUT, "spdc_pillars.csv"), ','); i = argmax(D[:, 4] ./ D[:, 6])
        t, Λ, wr = D[i, 1], D[i, 2], D[i, 3]; Mp = 5; o = RC.orders_rect(Mp)
        rate(S, x) = (sp = pump_solution(S, o, x / 2, :top, POLY); spdc_pt(S, o, sp, x, (0.0, 0.0), Mp))
        S0 = pillar_structure(Λ, wr * Λ, t)
        λ0, r0 = refined_spectrum(x -> rate(S0, x), 1.50, 1.60; nc = 51, nf = 21, levels = 3); η0 = rate(S0, 1.55); l0 = λ0[argmax(r0)]
        say(@sprintf("## best pillar t=%.1f Λ=%.2f w=%.3f: degenerate SPDC (λp = λs/2) peak at %.4f, FWHM %.3g nm, rate(1550) %.3e", t, Λ, wr * Λ, l0, fwhm_of(λ0, r0), η0))
        for (pl, S) in (("width +10 nm", pillar_structure(Λ, wr * Λ + 0.01, t)), ("width -10 nm", pillar_structure(Λ, wr * Λ - 0.01, t)),
                        ("height +10 nm", pillar_structure(Λ, wr * Λ, t + 0.01)), ("height -10 nm", pillar_structure(Λ, wr * Λ, t - 0.01)))
            λ, r = refined_spectrum(x -> rate(S, x), 1.50, 1.60; nc = 51, nf = 21, levels = 3)
            say(@sprintf("  %-16s Δλr = %+7.2f nm  rate(1550)/nominal = %.2f  peak/nominal-peak = %.2f", pl, (λ[argmax(r)] - l0) * 1e3, rate(S, 1.55) / η0, maximum(r) / maximum(r0)))
        end
    end
    close(io)
end
"Widen only bar 2 (the second block of the first layer) by d."
function bar2(S, d)
    L = S.layers[1]; b = L.blocks[2]
    nb = [L.blocks[1], Block(b.x1 - d / 2, b.x2 + d / 2, b.y1, b.y2, b.mat, b.nl)]
    Structure(S.Lx, S.Ly, S.dim, S.sup, S.sub, vcat([Layer(L.d, L.bg, L.bg_nl, nb)], S.layers[2:end]))
end

# ================================================================ (d) vacuum audit gates
"VacuumCell stack of an SPDC Structure (layers from the air side outward = from the gap outward); X-cut LN c-axis = lab y."
function vc_stack(S::Structure; ln = VC.linbo3([0.0, 1, 0]))
    m(f) = f === eps_ln_xcut ? ln : f === eps_sio2 ? VC.silica() : f === eps_air ? VC.Vacuum() : error("unknown material")
    layers = map(S.layers) do L
        isempty(L.blocks) ? VC.Layer(m(L.bg), L.d) :
            VC.Layer(VC.Patterned(m(L.bg), [VC.Strip(b.x1, b.x2 - b.x1) => m(b.mat) for b in L.blocks]; grid = 1024), L.d)
    end
    VC.Stack(layers, m(S.sub))
end
function audit()
    io, say = logger(joinpath(OUT, "audit.txt"))
    say("# (d) vacuum-QED audit gates for the LN designs.  These are constraints / sanity checks, not part of the optics.")
    say("## (1) check_material on every model used in the optics and in the vacuum calculations")
    Qm = 2e3
    zel(ax) = ax === :o ? VC.linbo3_o() : VC.linbo3_e()
    lossy = VC.ScalarFunction(ξ -> VC.eps_scalar(VC.linbo3_e(), ξ), ω -> VC.eps_scalar_real(VC.linbo3_e(), ω) * (1 + im / Qm))
    for (lab, m) in (("LN Zelmon e/o (optics: SPDC eps_ln_xcut, RCWA)", VC.linbo3([0.0, 1, 0])), ("SiO2 Malitson (substrate)", VC.silica()),
                     ("MetaFD lithium_niobate e (FDTD)", VC.Isotropic(VC.Pole2Model(MetaFD.lithium_niobate(:e)))),
                     ("MetaFD lithium_niobate o (FDTD)", VC.Isotropic(VC.Pole2Model(MetaFD.lithium_niobate(:o)))),
                     ("Si single oscillator (pull-in substrate)", VC.silicon()), ("Au Drude (tuning mirror)", VC.gold_drude()),
                     ("VacuumQED LN e with phonons (legacy TO/LO product, replaced)", VC.Isotropic(VC.FactorizedTOLO([b for (b, _) in VQ.LN_UV[:e]], [c for (_, c) in VQ.LN_UV[:e]], VQ.LN_PH_LEGACY[:e]...))),
                     ("LN loss proxy eps_Z (1 + i/2000) (design only)", VC.Isotropic(lossy)))
        d = VC.check_material(m)
        say(@sprintf("  %-55s %s", lab, d.ok ? "PASS" : "FLAG: " * join(d.issues, "; ")))
    end
    say("  The constant-loss proxy fails KK by construction (constant Im/Re); it is used only at the two design wavelengths to")
    say("  cap Q and never in a vacuum calculation.  The VacuumQED phonon flags are explained in results/vacuumqed/materials_check.txt.")
    say("## (2) vacuum_invariants (VacuumQED planar engine) on the planar analogues of the designs (tangential NEC, 3rho >= P,")
    say("##     dP/dz = 0, rho >= 0 outside a single interface, T0i = 0)")
    lnx = LN_medium(:x; φc = π / 2); si = Iso(si_eps, "Si"); sio = Iso(sio2_eps, "SiO2")
    QAq = VQ.Quad(h = 0.07, tmax = 3.4, nθ = 32, nφ = 16)
    for (lab, g, zs) in (("LN 0.3 on SiO2, vacuum above", Planar(Side([(lnx, 0.3)], sio)), (0.05, 0.1, 0.2)),
                         ("suspended LN 0.29 over Si, g = 0.2", Planar(Side(si), Side([(lnx, 0.29)], nondispersive(1.0)), 0.2), (0.05, 0.1, 0.15)),
                         ("LN 0.3/SiO2 metasurface film over Au mirror g = 0.5", Planar(Side(au_drude()), Side([(lnx, 0.3)], sio), 0.5), (0.1, 0.25, 0.4)))
        for z in zs
            v = vacuum_invariants(g, z; quad = QAq)
            say(@sprintf("  %-50s z=%.2f rho=% .4e J/m^3 P=% .4e Pa flags: %s", lab, z, v.ρ * HBARC_J_UM4, v.P * HBARC_J_UM4,
                         join([string(k, "=", getfield(v.flags, k)) for k in keys(v.flags)], " ")))
        end
    end
    say("## (3) cell-averaged rho(z), P(z) above the final metasurfaces (VacuumCell, RCWA unit cell + partition-of-unity Bloch sum)")
    rec = recommended()
    q = VC.Quad(nθ = 20, nφ = 24, h = 0.12)
    ρs = Dict{String,Float64}()
    for (lab, S) in (("recommended dimer α=$(rec.α) on SiO2", dimer_structure(rec.Λ, 0.3, 0.3, 0.7, rec.α)),
                     ("SPDC-best dimer α=0.1 on SiO2", dimer_structure(BEST_DIMER.Λ, 0.3, 0.3, 0.7, 0.1)))
        st = vc_stack(S)
        for n in (4, 8)
            rs = VC.stress_tensor(VC.Interface(st; lattice = VC.Lattice1D(S.Lx, n)), [0.05, 0.1, 0.2]; quad = q)
            say(@sprintf("  %-38s ±%d orders: rhō(50/100/200 nm) = %.4e %.4e %.4e J/m^3  P̄ = %.1e %.1e %.1e Pa  3rho-P >= 0: %s", lab, n,
                         (r.T[1, 1] * r.SI for r in rs)..., (r.T[4, 4] * r.SI for r in rs)..., all(r -> 3r.T[1, 1] - r.T[4, 4] >= -1e-8 * abs(r.T[1, 1]), rs)))
            ρs[lab] = rs[2].T[1, 1] * rs[2].SI
        end
    end
    vf = vacuum_invariants(Planar(Side([(lnx, 0.3)], sio)), 0.1; quad = QAq)
    say(@sprintf("  unpatterned LN 0.3/SiO2 film (VacuumQED): rho(100 nm) = %.4e J/m^3", vf.ρ * HBARC_J_UM4))
    say("## (4) Casimir pull-in of the suspended / tunable variants (T = 0)")
    E = 170e9; ν = 0.25
    tw = susp_twin(0.95, 12)                                          # geometry family of the FDTD twin (Λ only scales it)
    D = readlines(joinpath(OUT, "shg_design.txt")); lt = first(filter(l -> occursin(r"^  w2c=12", l), D))
    Λt = parse(Float64, match(r"Λ=([\d.]+)", lt)[1]); tw = susp_twin(Λt, 12); ht = Λt / 40
    st = vc_stack(tw)                                                 # air substrate
    gs = [0.05, 0.1, 0.2, 0.5, 1.0]
    Pg = Float64[]; Pf = Float64[]
    for g in gs
        cav = VC.Cavity(VC.Stack(VC.silicon()), VC.Stack(reverse(st.layers), VC.Vacuum()), g; lattice = VC.Lattice1D(Λt, 4))
        push!(Pg, VC.casimir_pressure(cav; quad = VC.Quad(nθ = 20, nφ = 24, h = 0.12)))
        push!(Pf, casimir_pressure(Planar(Side(si), Side([(lnx, 13ht)], nondispersive(1.0)), g); quad = QAq))
        say(@sprintf("  suspended twin grating (Λ=%.3f, t=%.3f) over Si, g=%4.2f um: P̄ = % .4e Pa  (unpatterned membrane % .4e Pa, ratio %.3f)",
                     Λt, 13ht, g, Pg[end] * HBARC_J_UM4, Pf[end] * HBARC_J_UM4, Pg[end] / Pf[end]))
    end
    say("  Doubly clamped LN bars (width w, thickness t, span L) loaded by q = P̄ Λ w/(w1+w2) per unit length: linearised pull-in when")
    say("  |dq/dg| >= 384 E I / L^4 (I = w t^3/12, E = 170 GPa).  Critical span L_c(g) = (384 E I / |dq/dg|)^(1/4):")
    w1 = 14ht; w2 = 12ht; tt = 13ht
    for i in 1:length(gs)-1
        gm = sqrt(gs[i] * gs[i+1])
        dPdg = (Pg[i+1] - Pg[i]) * HBARC_J_UM4 / ((gs[i+1] - gs[i]) * 1e-6)            # Pa/m
        dqdg = abs(dPdg) * Λt * 1e-6 * w1 / (w1 + w2)
        I = w1 * 1e-6 * (tt * 1e-6)^3 / 12
        say(@sprintf("    g ≈ %.3f um: |dP̄/dg| = %.3e Pa/m -> bar L_c = %.1f um", gm, abs(dPdg), (384 * E * I / dqdg)^0.25 * 1e6))
    end
    say("  Continuous membrane variant (partially etched, clamped square plate): see results/vacuumqed/pullin.txt (rule: gaps > ~150 nm or spans")
    say("  < ~100 um).  Tunable variant (metasurface on a membrane over a Si/Au mirror with an electrostatic gap): the same P̄(g) table")
    say("  sets the minimum safe gap for a given span.")
    say("## (5) scale of the vacuum stress vs the optics")
    for (lab, I) in (("SHG pulsed 10 GW/cm^2", 1e14), ("SHG pulsed 1 GW/cm^2", 1e13), ("CW SPDC 10 mW in a 6 um spot", 0.01 / (π * 3e-6^2)),
                     ("CW SPDC 1 mW in a 100 um spot", 1e-3 / (π * 50e-6^2)))
        u = I / 299_792_458.0
        say(@sprintf("  %-32s pump u = I/c = %.3e J/m^3 (inside LN x n, at resonance x ~Q more) ; |rhō(100 nm)| = %.3e J/m^3 ; ratio %.1e", lab, u,
                     abs(ρs["recommended dimer α=$(rec.α) on SiO2"]), u / abs(ρs["recommended dimer α=$(rec.α) on SiO2"])))
    end
    say("  Plainly: at pulsed SHG intensities (1-10 GW/cm^2) the pump energy density exceeds |rhō(100 nm)| by 4.7-5.7 orders in")
    say("  vacuum and by >= 6 orders inside the LN resonator (x n x Q), so the vacuum stress plays no role in the optics; it enters")
    say("  only as an audit (material passivity /")
    say("  causality, conservation, positivity checks) and as a mechanical constraint (Casimir pull-in of suspended / tunable variants).")
    say("  For weak CW pumping (mW) u_pump can be comparable to |rhō| near the surface, but that comparison is not a coupling: the")
    say("  vacuum stress is the ground-state expectation already contained in the linear eps(ω) used by the optics; it does not")
    say("  modify the chi2 overlap at any order relevant here.  It remains audit/constraint only.")
    close(io)
end

include(joinpath(@__DIR__, "81_ln_summary.jl"))

"(c') polarisation-resolved reciprocity check: K is exact channel by channel (yy = d33 channel); the xx pair channel (d31)
has no counterpart in a y-polarised SHG experiment."
function kcheck()
    io, say = logger(joinpath(OUT, "joint_kcheck.txt"))
    say("# (c') SPDC pair-rate density split by photon polarisations (a,b) in (x,y) vs the y-pol SHG eta0/I into the normal")
    say("#      reflected order; K/K_th per channel.  Normal, degenerate 1550 nm, both photons into air, pump 775 y-pol.")
    Kth = 299_792_458.0 * 1e-16 / 1.55e-6^4
    for (lab, S, M) in (("film 0.3", film_structure(0.3), 0), ("dimer α=0.1", dimer_structure(BEST_DIMER.Λ, 0.3, 0.3, 0.7, 0.1), 20),
                        ("pillars Λ=1.0 w=0.8 t=0.6", pillar_structure(1.0, 0.8, 0.6), 5))
        o = orders_for(S, M); sp = pump_solution(S, o, 0.775, :top, POLY); nx, ny = grid_for(S, M)
        r, _ = spdc_point(S, o, sp, 1.55, 1.55, :top, :top, (0.0, 0.0), χ252; nx, ny, nz = 20)
        η = shg_eff(S, o, 1.55, χ252; M, only0 = true, sides = (:top,))[1]
        say(@sprintf("  %-26s rate xx %.4e xy %.4e yx %.4e yy %.4e | K_yy/K_th = %.6f ; total/(K_th η) = %.4f ; xx share %.3f",
                     lab, r[1, 1], r[1, 2], r[2, 1], r[2, 2], r[2, 2] / η / Kth, sum(r) / η / Kth, r[1, 1] / sum(r)))
    end
    say("  -> the reciprocity relation SPDC_yy = K eta_SHG,yy holds to the truncation level; the totals in joint.txt exceed")
    say("     K eta by the xx (d31 = 4.4 pm/V) channel: 2.9% for films ((4.4/25.2)^2 = 3.0%), x2.2 for Mie pillars (x-pol resonance).")
    close(io)
end

"Convergence of the best Santiago-Cruz-type shape of spdc_pyramid (θsw = 90, r = 0.10, wb = 0.82): truncation M = 5/7/9,
fine λ grid around 1.575, 50-nm band (1550-1600) and NA 0.14 substrate-side collection.  Writes pyr_conv.txt incrementally."
function pyr_conv()
    io, say = logger(joinpath(OUT, "pyr_conv.txt"))
    θsw, r, wb, Λ, λp = 90.0, 0.10, 0.82, 0.9, 0.788
    say("# convergence of the best shape of the (truncated, 7/18) spdc_pyramid scan: θsw=90 r=0.10 wb=0.82 (vertical square pillar")
    say("# 0.58 um on a 0.10 um LN residual layer, Λ = 0.9, on SiO2), pump 788 nm normal from the substrate, both photons into the")
    say("# substrate, normal; film = unpatterned 0.68 um.  θsw = 90 -> one layer (identical geometry to the 8-layer staircase).")
    S, _ = pyramid_structure(Λ, wb, 0.68 - r, θsw; r, ns = 1)
    Sf = film_structure(0.68); of = orders_for(Sf, 0); spf = pump_solution(Sf, of, λp, :bottom, POLY)
    λg = sort(unique(vcat(collect(1.550:0.0025:1.600), collect(1.565:0.0005:1.585))))
    film = Float64.(tmap(x -> spdc_pt(Sf, of, spf, x, (0.0, 0.0), 0; side = :bottom), λg))
    band = findall(x -> 1.550 <= x <= 1.600, λg)
    say(@sprintf("  λ grid: %d points (2.5 nm on 1.550-1.600, 0.5 nm on 1.565-1.585); film at 1.575 = %.4e pairs/s/sr/nm/mW", length(λg), film[argmin(abs.(λg .- 1.575))]))
    for M in (5, 7, 9)
        o = RC.orders_rect(M); sp = pump_solution(S, o, λp, :bottom, POLY)
        t = @elapsed ms = Float64.(tmap(x -> spdc_pt(S, o, sp, x, (0.0, 0.0), M; side = :bottom), λg))
        enh = ms ./ film; i = argmax(enh)
        say(@sprintf("  M=%d (%d orders, %.0f s): peak enh %.1f at %.4f um (FWHM %.2f nm); 50-nm band (1550-1600) %.1f ; at 1.5750 %.1f ; peak density %.4e",
                     M, (2M + 1)^2, t, enh[i], λg[i], fwhm_of(λg, ms), trapz(λg[band], ms[band]) / trapz(λg[band], film[band]),
                     enh[argmin(abs.(λg .- 1.575))], ms[i]))
        writedlm(joinpath(OUT, @sprintf("pyr_conv_M%d.csv", M)), hcat(λg, ms, film, enh), ',')
        if M == 5
            # NA 0.14 (substrate side, sinθ measured in air below the substrate), quadrant grid x4, band 1550-1600
            ss = collect(0.0:0.035:0.14); pts = [(a, b) for a in ss for b in ss if a^2 + b^2 <= 0.14^2 + 1e-12]
            w(a) = (a == 0 || a == 0.14 ? 0.5 : 1.0) * 0.035
            function band_int(Sx, ox, spx, Mx, a, b)
                fr = x -> spdc_pt(Sx, ox, spx, x, (2π * a / x, 2π * b / x), Mx; side = :bottom)
                λ, v = refined_spectrum(fr, 1.55, 1.60; nc = 21, nf = 15, levels = 3)
                trapz(λ, v)
            end
            t2 = @elapsed begin
                Im = [band_int(S, o, sp, M, a, b) for (a, b) in pts]
                If = [band_int(Sf, of, spf, 0, a, b) for (a, b) in pts]
            end
            ws = [w(a) * w(b) * (a == 0 ? 1 : 2) * (b == 0 ? 1 : 2) for (a, b) in pts]
            say(@sprintf("  NA 0.14 (M=5, %d angle points, %.0f s): band-integrated enhancement %.1f (normal-only band %.1f); 50%% of the NA-0.14 rate within sinθ ≈ %s",
                         length(pts), t2, sum(ws .* Im) / sum(ws .* If), Im[1] / If[1],
                         join([@sprintf("%.3f:%.2f", hypot(a, b), Im[k] / Im[1]) for (k, (a, b)) in enumerate(pts) if b == 0], " ")))
        end
    end
    say("  Reported (Santiago-Cruz et al. 2021): 130x spectral (QOM A, degenerate), 20x / 77x in the 50 nm filter (QOM A / B), NA 0.14.")
    close(io)
end
"Remaining shapes of the truncated spdc_pyramid scan (appends to spdc_pyramid.txt)."
function pyr_rest()
    io, say = logger(joinpath(OUT, "spdc_pyramid.txt"); append = true)
    M = 5; o = RC.orders_rect(M); λp = 0.788
    λs = collect(range(1.50, 1.65, length = 61))
    Sf = film_structure(0.68); of = orders_for(Sf, 0); spf = pump_solution(Sf, of, λp, :bottom, POLY)
    film = Float64.(tmap(x -> spdc_pt(Sf, of, spf, x, (0.0, 0.0), 0; side = :bottom), λs))
    band = findall(x -> 1.550 <= x <= 1.600, λs)
    say("# continuation (pyr_rest): remaining shapes of the truncated scan")
    for θsw in (75.0, 60.0), r in (0.0, 0.1), wb in (0.70, 0.76, 0.82)
        (θsw == 75.0 && r == 0.0 && wb == 0.70) && continue
        S, wt = pyramid_structure(0.9, wb, 0.68 - r, θsw; r)
        (wt < 0.15 || wb > 0.9) && (say(@sprintf("  θsw=%2.0f r=%.2f wb=%.2f: skipped (top width %.2f < 0.15)", θsw, r, wb, wt)); continue)
        sp = pump_solution(S, o, λp, :bottom, POLY)
        ms = Float64.(tmap(x -> spdc_pt(S, o, sp, x, (0.0, 0.0), M; side = :bottom), λs))
        enh = ms ./ film; i = argmax(enh); fa = sum(ms[band]) / sum(film[band])
        say(@sprintf("  θsw=%2.0f r=%.2f wb=%.2f wt=%.2f: peak enh %6.1f at %.4f um ; 50-nm (1550-1600) %5.1f ; at 1.576 %5.1f", θsw, r, wb, wt, enh[i], λs[i], fa,
                     enh[argmin(abs.(λs .- 1.576))]))
        writedlm(joinpath(OUT, @sprintf("pyr_t%02d_r%03d_wb%03d.csv", θsw, round(Int, 1000r), round(Int, 1000wb))), hcat(λs, ms, film, enh), ',')
    end
    close(io)
end

"Fair (forward) baseline for the Santiago-Cruz configuration: the same 0.68 um film, pump 788 from the substrate, both photons
emitted forward into air (the phase-matched direction), vs the metasurface into the substrate (their collection side)."
function pyr_fwd()
    io, say = logger(joinpath(OUT, "pyr_conv_fwd.txt"))
    λp = 0.788; M = 5
    S, _ = pyramid_structure(0.9, 0.82, 0.58, 90.0; r = 0.10, ns = 1); o = RC.orders_rect(M); sp = pump_solution(S, o, λp, :bottom, POLY)
    Sf = film_structure(0.68); of = orders_for(Sf, 0); spf = pump_solution(Sf, of, λp, :bottom, POLY)
    λg = collect(1.550:0.0025:1.600)
    ms = Float64.(tmap(x -> spdc_pt(S, o, sp, x, (0.0, 0.0), M; side = :bottom), λg))
    fb = Float64.(tmap(x -> spdc_pt(Sf, of, spf, x, (0.0, 0.0), 0; side = :bottom), λg))
    ft = Float64.(tmap(x -> spdc_pt(Sf, of, spf, x, (0.0, 0.0), 0; side = :top), λg))
    mt = Float64.(tmap(x -> spdc_pt(S, o, sp, x, (0.0, 0.0), M; side = :top), λg))
    say("# Santiago-Cruz-type best shape (θsw=90 r=0.10 wb=0.82, M=5), pump 788 nm from the substrate; normal emission, 50-nm band 1550-1600")
    say(@sprintf("  band-integrated density (pairs/s/sr/mW): meta->substrate %.4e ; meta->air %.4e ; film->substrate (backward) %.4e ; film->air (forward) %.4e",
                 trapz(1e3 .* λg, ms), trapz(1e3 .* λg, mt), trapz(1e3 .* λg, fb), trapz(1e3 .* λg, ft)))
    say(@sprintf("  enhancement vs backward film (paper's baseline) %.1f ; vs forward film (phase-matched) %.2f ; meta->air vs forward film %.2f",
                 trapz(λg, ms) / trapz(λg, fb), trapz(λg, ms) / trapz(λg, ft), trapz(λg, mt) / trapz(λg, ft)))
    close(io)
end

const SECTIONS = Dict("shg_valid" => shg_valid, "shg_design" => shg_design, "shg_fdtd" => shg_fdtd, "spdc_map" => spdc_map,
                      "spdc_pyramid" => spdc_pyramid, "spdc_pillars" => spdc_pillars, "joint" => joint, "kcheck" => kcheck, "pyr_conv" => pyr_conv, "pyr_rest" => pyr_rest, "pyr_fwd" => pyr_fwd, "tolerance" => tolerance,
                      "audit" => audit, "summary" => ln_summary)
if SECTION == "all"
    for s in ("shg_valid", "shg_design", "shg_fdtd", "spdc_map", "spdc_pyramid", "spdc_pillars", "joint", "kcheck", "tolerance", "audit", "summary")
        @time SECTIONS[s]()
    end
elseif haskey(SECTIONS, SECTION)
    @time SECTIONS[SECTION]()
end
