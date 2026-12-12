# Gold (Au) permittivity models + analytic Mie theory for an infinite circular cylinder.
# Included from scripts after `using MetaFD` (not part of the MetaFD module itself).
#
# Units (MetaFD convention): length 1 um, c = 1, angular frequency w = 2 pi / lambda[um],
# time convention e^{-i w t} (Im eps > 0 for loss).
#
#  * rakic_au()          Rakic et al., Appl. Opt. 37, 5271 (1998) Lorentz-Drude model, parameters as in
#                        MEEP 1.36 materials.py `Au` (plasma 9.03 eV, 1 Drude + 5 Lorentz, eps_inf = 1)
#  * meep_au_jc_visible() MEEP's Drude-Lorentz fit to Johnson & Christy (valid ~0.4-0.8 um)
#  * JC_AU_VISIBLE       Johnson & Christy 1972 tabulated (eV, n, k) points, 1.64 - 3.00 eV
#  * fit_drude_cp(ref)   eps_inf + Drude + 2 critical points (Etchegoin/Vial form) least-squares fit
#  * gold_drude_cp()     the fitted model (parameters below, produced by scripts/30_gold.jl)
#  * mie_cylinder_te/tm  Bohren & Huffman ch. 8 cylinder efficiencies (normal incidence)
using SpecialFunctions, LinearAlgebra, Printf

const HC_EVUM = 1.23984193                 # lambda[um] = HC_EVUM / E[eV]
const EV2W = 2π / HC_EVUM                   # normalised angular frequency per eV

"Rakic 1998 Lorentz-Drude Au (as in MEEP's materials library): eps_inf = 1, Drude + 5 Lorentz poles."
function rakic_au()
    wp = 9.03 * EV2W
    osc = [(0.760, 0.0, 0.053), (0.024, 0.415, 0.241), (0.010, 0.830, 0.345),
           (0.071, 2.969, 0.870), (0.601, 4.304, 2.494), (4.384, 13.32, 2.214)]
    poles = Pole2[]
    for (n, (f, w, g)) in enumerate(osc)
        if n == 1
            push!(poles, drude(wp * sqrt(f), g * EV2W))
        else
            wj = w * EV2W
            push!(poles, lorentz(f * wp^2 / wj^2, wj, g * EV2W))
        end
    end
    Material(name = "Au (Rakic LD)", eps_inf = 1.0, poles = poles)
end

"MEEP `Au_JC_visible`: Drude-Lorentz fit to Johnson & Christy (MEEP frequency units f = 1/lambda)."
function meep_au_jc_visible()
    fD = 1 / 0.139779231751333; gD = 1 / 26.1269913352870
    fL = 1 / 0.404064525036786; gL = 1 / 1.12834046202759; sL = 2.07118534879440
    # MEEP: chi = sigma f_n^2 / (f_n^2 - f^2 - i f gamma) (Drude: f_n^2 -> 0 in the denominator)
    Material(name = "Au (MEEP JC fit)", eps_inf = 6.1599,
             poles = [drude(2π * fD, 2π * gD), lorentz(sL, 2π * fL, 2π * gL)])
end

"Johnson & Christy, PRB 6, 4370 (1972), Au: (photon energy eV, n, k), visible part of the table."
const JC_AU_VISIBLE = [
    (1.64, 0.14, 4.542), (1.76, 0.13, 4.103), (1.88, 0.14, 3.697), (2.01, 0.21, 3.272),
    (2.13, 0.29, 2.863), (2.26, 0.43, 2.455), (2.38, 0.62, 2.081), (2.50, 1.04, 1.833),
    (2.63, 1.31, 1.849), (2.75, 1.38, 1.914), (2.88, 1.45, 1.948), (3.00, 1.46, 1.958)]
jc_lambda_eps() = [(HC_EVUM / e, complex(n, k)^2) for (e, n, k) in JC_AU_VISIBLE]

# ------------------------------------------------------------------ Drude + 2 CP model
# p = [eps_inf, wD, gD, A1, phi1, W1, G1, A2, phi2, W2, G2]   (normalised frequencies)
dcp_material(p; name = "Au (Drude+2CP fit)") =
    Material(name = name, eps_inf = p[1],
             poles = [drude(p[2], p[3]), critical_point(p[4], p[5], p[6], p[7]), critical_point(p[8], p[9], p[10], p[11])])
function dcp_eps(p, ω)
    cp(A, φ, W, G) = A * W * (cis(φ) / (W - ω - im * G) + cis(-φ) / (W + ω + im * G))
    p[1] - p[2]^2 / (ω^2 + im * p[3] * ω) + cp(p[4], p[5], p[6], p[7]) + cp(p[8], p[9], p[10], p[11])
end

"Small Levenberg-Marquardt (numerical Jacobian) for residual r(p)::Vector{Float64}."
function levmar(r, p0; iters = 400, tol = 1e-14)
    p = copy(p0); res = r(p); f = sum(abs2, res); μ = 1e-3
    for it in 1:iters
        J = zeros(length(res), length(p))
        for k in eachindex(p)
            δ = 1e-7 * max(abs(p[k]), 1e-3); pp = copy(p); pm = copy(p); pp[k] += δ; pm[k] -= δ
            J[:, k] = (r(pp) - r(pm)) / (2δ)
        end
        A = J' * J; g = J' * res
        improved = false
        for _ in 1:30
            dp = -(A + μ * Diagonal(diag(A) .+ 1e-12)) \ g
            pn = p + dp; rn = r(pn); fn = sum(abs2, rn)
            if isfinite(fn) && fn < f
                rel = (f - fn) / f
                p, res, f = pn, rn, fn; μ = max(μ / 3, 1e-12); improved = true
                rel < tol && return p, f
                break
            end
            μ *= 4
        end
        improved || break
    end
    p, f
end

"""
    fit_drude_cp(ref::Material; λmin=0.4, λmax=1.6, npts=241, p0=VIAL_AU)

Least-squares fit of eps_inf + Drude + 2 critical points to eps_ref(λ) on points uniform in photon
energy, residual (eps_fit - eps_ref)/|eps_ref| (real and imaginary parts). Positivity of
(wD, gD, A, W, G) via log-parametrisation; eps_inf >= 1 enforced (keeps the vacuum Courant limit).
Returns (p, rms_rel, max_rel).
"""
function fit_drude_cp(ref::Material; λmin = 0.4, λmax = 1.6, npts = 241, p0 = VIAL_AU)
    ωs = collect(range(2π / λmax, 2π / λmin; length = npts))
    er = [epsilon(ref, ω) for ω in ωs]
    pos = [2, 3, 4, 6, 7, 8, 10, 11]
    tox(p) = (x = copy(p); x[1] = Base.log(p[1] - 1 + 1e-9); x[pos] = Base.log.(p[pos]); x)
    top(x) = (p = copy(x); p[1] = 1 + exp(x[1]); p[pos] = exp.(x[pos]); p)
    function r(x)
        p = top(x)
        d = [(dcp_eps(p, ω) - e) / abs(e) for (ω, e) in zip(ωs, er)]
        vcat(real.(d), imag.(d))
    end
    best = nothing
    for s in (1.0, 0.8, 1.2)              # a few starts around the literature values
        x0 = tox(p0); x0[[4, 8]] .+= Base.log(s)
        x, f = levmar(r, x0)
        (best === nothing || f < best[2]) && (best = (x, f))
    end
    p = top(best[1])
    rel = [abs(dcp_eps(p, ω) - e) / abs(e) for (ω, e) in zip(ωs, er)]
    p, sqrt(sum(abs2, rel) / length(rel)), maximum(rel)
end

"Vial et al., PRB 71, 085416 (2005) Au Drude+2CP (rad/s) in normalised units: start values."
const VIAL_AU = let s = 1e-6 / 299_792_458.0
    [1.1431, 1.3202e16s, 1.0805e14s, 0.26698, -1.2371, 3.8711e15s, 4.4642e14s, 3.0834, -1.0968, 4.1684e15s, 2.3555e15s]
end

"Passivity check: minimum of Im eps(w) over w in (1e-3, 1e3) (normalised)."
min_im_eps(m::Material) = minimum(imag(epsilon(m, ω)) for ω in exp10.(range(-3, 3; length = 4001)))

# Fitted parameters (fit_drude_cp(rakic_au()), 400-1600 nm, 241 pts; regenerate with scripts/30_gold.jl).
# rms rel. error 0.397 %, max 1.77 % (results/gold/fit.txt); gold_drude_cp() refits if this is emptied.
const GOLD_DCP_PARAMS = [1.0, 40.8782526352, 0.431083793854, 0.218601889054, -0.338596503701, 14.5877900897,
                         1.97548162425, 3.14046576968, -1.14908985665, 14.6001277042, 10.1001520524]
const _GOLD_CACHE = Ref{Vector{Float64}}(Float64[])
"Fitted Au model (eps_inf + Drude + 2 critical-point poles), 400-1600 nm, reference Rakic LD."
function gold_drude_cp()
    p = !isempty(GOLD_DCP_PARAMS) ? GOLD_DCP_PARAMS :
        (isempty(_GOLD_CACHE[]) && (_GOLD_CACHE[] = fit_drude_cp(rakic_au())[1]); _GOLD_CACHE[])
    dcp_material(p)
end

# ------------------------------------------------------------------ Mie theory, infinite cylinder
dJ(n, z) = (besselj(n - 1, z) - besselj(n + 1, z)) / 2
dH(n, z) = (hankelh1(n - 1, z) - hankelh1(n + 1, z)) / 2

"""
    mie_cylinder_te(eps, nh, a, λ) -> (Qext, Qsca, Qabs)

Infinite cylinder of radius a (um), permittivity `eps` (complex) in a host of index nh, normal
incidence, E perpendicular to the axis (Bohren & Huffman case II, eq. 8.32/8.38, e^{-iwt}).
Efficiencies Q = C/(2a); cross sections per unit length C = 2a Q (um).
"""
function mie_cylinder_te(eps, nh, a, λ; nmax = nothing)
    x = 2π * nh * a / λ; m = sqrt(complex(eps)) / nh; mx = m * x
    N = nmax === nothing ? ceil(Int, x + 4x^(1 / 3) + 6) : nmax
    an(n) = (m * besselj(n, mx) * dJ(n, x) - besselj(n, x) * dJ(n, mx)) /
            (m * besselj(n, mx) * dH(n, x) - hankelh1(n, x) * dJ(n, mx))
    a0 = an(0); se = a0; ss = abs2(a0)
    for n in 1:N
        v = an(n); se += 2v; ss += 2abs2(v)
    end
    Qe = 2 / x * real(se); Qs = 2 / x * ss
    Qe, Qs, Qe - Qs
end
"Bohren & Huffman case I (E parallel to the axis)."
function mie_cylinder_tm(eps, nh, a, λ; nmax = nothing)
    x = 2π * nh * a / λ; m = sqrt(complex(eps)) / nh; mx = m * x
    N = nmax === nothing ? ceil(Int, x + 4x^(1 / 3) + 6) : nmax
    bn(n) = (besselj(n, mx) * dJ(n, x) - m * dJ(n, mx) * besselj(n, x)) /
            (besselj(n, mx) * dH(n, x) - m * dJ(n, mx) * hankelh1(n, x))
    b0 = bn(0); se = b0; ss = abs2(b0)
    for n in 1:N
        v = bn(n); se += 2v; ss += 2abs2(v)
    end
    Qe = 2 / x * real(se); Qs = 2 / x * ss
    Qe, Qs, Qe - Qs
end

"Peak (λ, value) of a sampled curve with parabolic refinement."
function peak_of(λs, y)
    k = argmax(y)
    (k == 1 || k == length(y)) && return λs[k], y[k]
    y0, y1, y2 = y[k-1], y[k], y[k+1]
    d = 0.5 * (y0 - y2) / (y0 - 2y1 + y2)
    λp = λs[k] + d * (λs[k+1] - λs[k-1]) / 2
    λp, y1 - 0.25 * (y0 - y2) * d
end
