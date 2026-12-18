# Wave & SHG page: fundamental (FF) field and second-harmonic (SH) field of the current structure, in-process RCWA.
#
#   POST /api/wave/compute  {structure, M?, nper?, nxp?, nz?}  -> metrics + complex x–z field maps (FF and SH)
#   POST /api/wave/spectrum {structure, lo, hi, n?, levels?, M?} -> R, T, η_SHG(λ) with adaptive refinement at the η peak
#
# FF: exact RCWA field (SPDC.solve_rcwa) in the layers (Fourier synthesis of the modal fields, Ez = Dz/εzz) and as plane-wave
#     sums in the superstrate / substrate, scaled to the incident amplitude |E0| = sqrt(2I/(c ε0 n_in)).
# SH efficiency: the validated reciprocity route (SR.shg_eff = scripts/81_ln_design.jl shg_eff, checked against the 1D χ2 FDTD).
# SH picture (approximate, stated on the page): outside the structure, the radiated SH far field = sum of the propagating
#     SH plane waves with the complex reciprocity amplitudes E_out = C E0² of every channel (exact for the propagating part;
#     the evanescent SH near field is NOT included); inside the χ2 layers, the nonlinear source P_NL(2ω)/ε0 = ½ χ E E
#     (V/m) is shown instead of the SH field (the inhomogeneous SH solve inside the layers is not done in-process).

const WAVE_CACHE = LRU(32)
const SPEC_CACHE = LRU(32)
const CEPS_W = 299_792_458.0 * 8.8541878128e-12

"Incident FF amplitude (V/m) for intensity I (W/cm²) in a medium of index n."
e0_amp(I_Wcm2, n) = sqrt(2 * I_Wcm2 * 1e4 / (CEPS_W * n))

"Point value of εzz of layer L at (x, y) (periodic)."
function eps_zz_at(L, S, λ, x, y)
    xm = mod(x, S.Lx); ym = mod(y, S.Ly)
    for b in L.blocks
        (b.x1 <= xm < b.x2 && (S.dim == 1 || b.y1 <= ym < b.y2)) && return b.mat(λ)[3]
    end
    L.bg(λ)[3]
end
nl_at(L, S, x, y) = (xm = mod(x, S.Lx); ym = mod(y, S.Ly);
    for b in L.blocks; (b.x1 <= xm < b.x2 && (S.dim == 1 || b.y1 <= ym < b.y2)) && return b.nl; end; L.bg_nl)

"""Region coefficient vectors (e (2N), h (2N)) of the RCWA solution at depth z (z < 0 superstrate, z > zL substrate)."""
function region_eh(sol, z, zb)
    k0 = sol.k0; S = sol.S
    if z < 0
        m = sol.m0
        a = cis.(m.q .* (k0 * z)) .* sol.a0; b = cis.(-m.q .* (k0 * z)) .* sol.b0
        return m.W * (a .+ b), m.V * (a .- b), 0, 0.0
    elseif z > zb[end]
        m = sol.ms; s = z - zb[end]
        a = cis.(m.q .* (k0 * s)) .* sol.ft; b = cis.(-m.q .* (k0 * s)) .* sol.as
        return m.W * (a .+ b), m.V * (a .- b), length(S.layers) + 1, s
    end
    l = clamp(searchsortedlast(zb, z), 1, length(S.layers))
    s = clamp(z - zb[l], 0.0, S.layers[l].d)
    e, h = SP.layer_eh(sol, l, s)
    e, h, l, s
end

"""FF field (Ex, Ey, Ez) on xs × zs at y = y0 for a solution, in units of the incident amplitude."""
function ff_maps(sol, xs, zs, y0, zb)
    S = sol.S; N = length(sol.o); λ = sol.λ; k0 = sol.k0
    nx, nz = length(xs), length(zs)
    Ex = zeros(ComplexF64, nz, nx); Ey = zeros(ComplexF64, nz, nx); Ez = zeros(ComplexF64, nz, nx)
    Φ = [cis(k0 * (sol.kx[i] * x + sol.ky[i] * y0)) for x in xs, i in 1:N]     # nx × N
    esup = S.sup(λ)[3]; esub = S.sub(λ)[3]
    for (j, z) in enumerate(zs)
        e, h, l, _ = region_eh(sol, z, zb)
        dz = -(sol.kx .* h[N+1:2N] .- sol.ky .* h[1:N])
        ex = Φ * e[1:N]; ey = Φ * e[N+1:2N]; d = Φ * dz
        for i in 1:nx
            ε = l == 0 ? esup : l > length(S.layers) ? esub : eps_zz_at(S.layers[l], S, λ, xs[i], y0)
            Ex[j, i] = ex[i]; Ey[j, i] = ey[i]; Ez[j, i] = d[i] / ε
        end
    end
    Ex, Ey, Ez
end

"Compact JSON of a complex map: 4 significant digits, values below 1e-7 of the map maximum flushed to 0
(round(x, sigdigits) overflows for near-denormal x)."
function pack(A)
    # threshold from the finite entries only (one NaN must not disable the flush), and never round sub-1e-30 values
    # (round(x, sigdigits) overflows its 10^k scale for near-denormal x and returns NaN / huge values)
    mx = maximum(x -> isfinite(x) ? abs(x) : 0.0, A; init = 0.0)
    thr = max(1e-7 * mx, 1e-30)
    r4(x) = !isfinite(x) || abs(x) <= thr ? 0.0f0 : (y = Float32(round(x, sigdigits = 4)); isfinite(y) ? y : 0.0f0)
    Dict("re" => r4.(vec(permutedims(real.(A)))), "im" => r4.(vec(permutedims(imag.(A)))), "nonfinite" => count(!isfinite, A))
end

"Layer boundaries zb[l] = top of layer l, zb[end] = bottom of the stack."
layer_bounds(S) = cumsum(vcat(0.0, [L.d for L in S.layers]))

"Structure outline in the x–z section y = y0 over xs range: [{x1, x2, z1, z2, nl}] for blocks and layer slabs."
function outline(S, λ, x0, x1, y0)
    zb = layer_bounds(S); out = Any[]
    for (l, L) in enumerate(S.layers)
        push!(out, Dict("kind" => "layer", "z1" => zb[l], "z2" => zb[l+1], "x1" => x0, "x2" => x1, "nl" => L.bg_nl,
                        "n" => real(sqrt(L.bg(λ)[2])), "blocks" => length(L.blocks)))
        for b in L.blocks
            (S.dim == 1 || (b.y1 <= mod(y0, S.Ly) < b.y2)) || continue
            for k in floor(Int, x0 / S.Lx)-1:ceil(Int, x1 / S.Lx)
                a = b.x1 + k * S.Lx; c = b.x2 + k * S.Lx
                (c <= x0 || a >= x1) && continue
                push!(out, Dict("kind" => "block", "z1" => zb[l], "z2" => zb[l+1], "x1" => max(a, x0), "x2" => min(c, x1), "nl" => b.nl,
                                "n" => real(sqrt(b.mat(λ)[2]))))
            end
        end
    end
    out
end

function wave_compute(s; M = nothing, nper = 2, nxp = 64, nz = 200)
    t0 = time()
    m = SR.rcwa_model(s; M)
    S, o = m.S, m.o
    λ = m.λ
    src = get(s, "source", Dict())
    I = Float64(something(get(src, "intensity_W_cm2", nothing), 1e6))
    nin = sqrt(real((m.side === :top ? S.sup : S.sub)(λ)[1]))
    E0 = e0_amp(I, nin)
    sp = SP.pump_solution(S, o, λ, m.side, m.pol; θ = m.θ, φ = m.φ)
    R, T, rl, tl = SR.order_flux(sp)
    η, ch = SR.shg_eff(S, o, λ, m.χ; M = m.M, side_in = m.side, pol = m.pol, θ = m.θ, φ = m.φ, sp = sp)
    # film reference (same stack, unpatterned), same source
    mf = SR.rcwa_model(SR.film_twin(s))
    ηf = mf.nl_t > 0 ? SR.shg_eff(mf.S, mf.o, λ, mf.χ; M = 0, side_in = mf.side, pol = mf.pol, θ = mf.θ, φ = mf.φ)[1] : 0.0
    # ---- maps
    zb = layer_bounds(S); zL = zb[end]
    mar = max(0.6λ, 0.6)
    nx = nper * nxp
    xs = [(i - 0.5) * nper * S.Lx / nx for i in 1:nx]
    zs = collect(range(-mar, zL + mar, length = nz))
    y0 = S.dim == 2 ? S.Ly / 2 : 0.0
    Ex, Ey, Ez = ff_maps(sp, xs, zs, y0, zb)
    Ex .*= E0; Ey .*= E0; Ez .*= E0
    # SH: radiated propagating channels outside, P_NL/ε0 inside the χ2 regions
    Sx = zeros(ComplexF64, nz, nx); Sy = zeros(ComplexF64, nz, nx); Sz = zeros(ComplexF64, nz, nx)   # zeros: += below (similar() is uninitialised)
    region = zeros(Int8, nz, nx)                 # 0 radiated SH field, 1 χ2 source region, 2 inside structure (no χ2)
    χ = m.χ
    for (j, z) in enumerate(zs)
        if z < 0 || z > zL
            side = z < 0 ? :top : :bottom
            for c in ch
                c.side === side || continue
                kz = 2π * c.n / (λ / 2) * c.cosθ
                for i in 1:nx
                    ph = cis(c.kx * xs[i] + c.ky * y0 + (side === :top ? -kz * z : kz * (z - zL)))
                    a = c.C * E0^2 * ph
                    Sx[j, i] += a * c.pol[1]; Sy[j, i] += a * c.pol[2]; Sz[j, i] += a * c.pol[3]
                end
            end
        else
            l = clamp(searchsortedlast(zb, z), 1, length(S.layers))
            L = S.layers[l]
            for i in 1:nx
                if nl_at(L, S, xs[i], y0)
                    region[j, i] = 1
                    E = (Ex[j, i], Ey[j, i], Ez[j, i])
                    P = zeros(ComplexF64, 3)
                    for a in 1:3, b in 1:3, c in 1:3
                        χ[a, b, c] == 0 && continue
                        P[a] += 0.5 * χ[a, b, c] * 1e-12 * E[b] * E[c]
                    end
                    Sx[j, i], Sy[j, i], Sz[j, i] = P
                else
                    region[j, i] = 2
                end
            end
        end
    end
    tot(side) = sum((c.ηI for c in ch if c.side === side); init = 0.0)
    chans = [Dict("side" => string(c.side), "G" => [c.Gx, c.Gy], "pol" => abs(c.cosθ - 1) < 1e-9 ? (abs(c.pol[1]) > 0.5 ? "x" : "y") : (c.which == 1 ? "s" : "p"), "eta_cm2_W" => c.ηI,
                  "conv" => c.ηI * I, "angle_deg" => rad2deg(acos(clamp(c.cosθ, -1.0, 1.0))),
                  "amp_m_V" => abs(c.C), "phase_rad" => angle(c.C)) for c in ch if c.ηI > 0]
    sort!(chans; by = c -> -c["eta_cm2_W"])
    Dict("metrics" => Dict("R" => R, "T" => T, "A" => 1 - R - T, "eta_shg_cm2_W" => η, "eta_shg_top_cm2_W" => tot(:top),
                           "eta_shg_bottom_cm2_W" => tot(:bottom), "eta_film_cm2_W" => ηf, "enhancement" => ηf > 0 ? η / ηf : nothing,
                           "conversion" => η * I, "E0_V_m" => E0, "I_W_cm2" => I, "lambda_um" => λ, "orders" => length(o), "M" => m.M,
                           "dim" => m.dim, "nl_thickness_um" => m.nl_t),
         "channels" => chans,
         "orders_R" => [Dict("G" => [g[1], g[2]], "frac" => g[3]) for g in rl], "orders_T" => [Dict("G" => [g[1], g[2]], "frac" => g[3]) for g in tl],
         "grid" => Dict("nx" => nx, "nz" => nz, "x" => [0.0, nper * S.Lx], "z" => [zs[1], zs[end]], "y0" => y0, "zL" => zL,
                        "Lx" => S.Lx, "nper" => nper),
         "ff" => Dict("Ex" => pack(Ex), "Ey" => pack(Ey), "Ez" => pack(Ez)),
         "sh" => Dict("Ex" => pack(Sx), "Ey" => pack(Sy), "Ez" => pack(Sz)),
         "region" => vec(permutedims(region)),
         "outline" => outline(S, λ, 0.0, nper * S.Lx, y0),
         "notes" => vcat(m.notes, [
             "FF: exact RCWA field (M = $(m.M), $(length(o)) orders), |E0| = $(round(E0, sigdigits = 4)) V/m for I = $(I) W/cm².",
             "η_SHG: reciprocity overlap (validated vs the 1D χ2 FDTD, results/ln_design/shg_validation.txt), all propagating SH channels.",
             "SH map (approximate): outside = radiated propagating SH plane waves (reciprocity amplitudes, evanescent SH near field omitted); inside the χ2 layers = source P_NL(2ω)/ε0 = ½χEE, not the SH field."]),
         "timing_s" => time() - t0)
end

# ---------------------------------------------------------------- spectra
"FWHM (nm) of the peak of r(λ) with linearly interpolated half-maximum crossings."
function fwhm_nm(λ, r)
    i = argmax(r); h = r[i] / 2
    lo = i; while lo > 1 && r[lo] >= h; lo -= 1; end
    hi = i; while hi < length(r) && r[hi] >= h; hi += 1; end
    xl = r[lo] < h ? λ[lo] + (h - r[lo]) / (r[lo+1] - r[lo]) * (λ[lo+1] - λ[lo]) : λ[lo]
    xr = r[hi] < h ? λ[hi-1] + (r[hi-1] - h) / (r[hi-1] - r[hi]) * (λ[hi] - λ[hi-1]) : λ[hi]
    (xr - xl) * 1e3
end
"""Adaptive spectrum of fr (returns a tuple whose first entry is refined on): coarse nc points on [a, b], then zoom on the
peak until its FWHM holds >= 8 points (as refined_spectrum in scripts/81_ln_design.jl)."""
function refined(fr, a, b; nc = 61, nf = 31, levels = 6)
    λ = collect(range(a, b, length = nc)); v = tmap(fr, λ)
    w = 2 * (λ[2] - λ[1])
    for _ in 1:levels
        r = [x[1] for x in v]
        c = λ[argmax(r)]
        λf = collect(range(max(a, c - w), min(b, c + w), length = nf)); vf = tmap(fr, λf)
        λ = vcat(λ, λf); v = vcat(v, vf); p = sortperm(λ); λ = λ[p]; v = v[p]
        r = [x[1] for x in v]
        st = 2w / (nf - 1); fw = fwhm_nm(λ, r) * 1e-3
        fw >= 8st && break
        w = max(2fw, 3st)
    end
    # drop duplicates
    keep = [i == 1 || λ[i] - λ[i-1] > 1e-12 for i in eachindex(λ)]
    λ[keep], v[keep]
end

function wave_spectrum(s, lo, hi; n = 61, levels = 6, M = nothing)
    t0 = time()
    m = SR.rcwa_model(s; M)
    S, o = m.S, m.o
    fr = function (λ)
        sp = SP.pump_solution(S, o, λ, m.side, m.pol; θ = m.θ, φ = m.φ)
        R, T, _, _ = SR.order_flux(sp)
        # `local`: wave_spectrum also has an `η` below; without it this closure would write a Core.Box shared by every
        # concurrent call of fr (threaded tmap), swapping η between wavelengths.
        local η, ch = SR.shg_eff(S, o, λ, m.χ; M = m.M, side_in = m.side, pol = m.pol, θ = m.θ, φ = m.φ, sp = sp)
        η0 = sum((c.ηI for c in ch if c.side === :top && c.Gx == 0 && c.Gy == 0); init = 0.0)
        (η, R, T, η0)
    end
    λ, v = refined(fr, lo, hi; nc = n, nf = 31, levels)
    η = [x[1] for x in v]
    i = argmax(η); fw = fwhm_nm(λ, η)
    edge = i == 1 || i == length(λ)
    Q = edge || fw <= 0 ? nothing : λ[i] / (fw * 1e-3 / sqrt(sqrt(2) - 1))
    Dict("x" => λ, "xlabel" => "λ (µm)",
         "series" => Dict("R" => [x[2] for x in v], "T" => [x[3] for x in v], "eta_shg_cm2_W" => η, "eta_shg_top0_cm2_W" => [x[4] for x in v]),
         "metrics" => Dict("lambda_res_um" => λ[i], "eta_peak_cm2_W" => η[i], "fwhm_eta_nm" => fw, "Q" => Q, "peak_at_edge" => edge,
                           "points" => length(λ)),
         "notes" => ["Q from the FWHM of η(λ) ∝ |L|⁴ of a Lorentzian line: Q = λ / (FWHM_η / sqrt(√2 − 1)).",
                     "Adaptive refinement: coarse $(n) points, then zoom on the η peak until its FWHM holds ≥ 8 points."],
         "timing_s" => time() - t0)
end

route!("POST", "/api/wave/compute", function (q, b)
    s = as_structure(b)
    M = b === nothing || get(b, "M", nothing) === nothing ? nothing : getint(b, "M", 15; lo = 0, hi = 40)
    nper = getint(b, "nper", 2; lo = 1, hi = 6); nxp = getint(b, "nxp", 64; lo = 16, hi = 160); nz = getint(b, "nz", 200; lo = 40, hi = 400)
    checked_model(s; M)
    key = struct_key("wave", s, M, nper, nxp, nz)
    v, hit = lru_get!(WAVE_CACHE, key, () -> physics(() -> wave_compute(s; M, nper, nxp, nz)))
    merge(v, Dict("cached" => hit, "key" => key))
end)
route!("POST", "/api/wave/spectrum", function (q, b)
    s = as_structure(b)
    λc = Float64(s["source"]["lambda_um"])
    lo = getnum(b, "lo", λc - 0.05; lo = 0.2, hi = 20); hi = getnum(b, "hi", λc + 0.05; lo = 0.2, hi = 20)
    hi > lo || throw(ApiError(400, "need hi > lo"))
    n = getint(b, "n", 61; lo = 5, hi = 401); levels = getint(b, "levels", 6; lo = 0, hi = 12)
    M = get(b, "M", nothing) === nothing ? nothing : getint(b, "M", 15; lo = 0, hi = 40)
    checked_model(s; M)
    key = struct_key("spec", s, lo, hi, n, levels, M)
    v, hit = lru_get!(SPEC_CACHE, key, () -> physics(() -> wave_spectrum(s, lo, hi; n, levels, M)))
    merge(v, Dict("cached" => hit))
end)

warmup!(() -> physics(() -> wave_compute(JSON.parse(JSON.json(DEFAULT_STRUCTURE)))))
