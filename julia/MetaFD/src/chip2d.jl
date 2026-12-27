# Chip2D: top-view FDTD of a many-guide chip made of columns of directional couplers and phase sections, all wavelengths of a pulse in one run, one excited guide per batch member.
# Add-on file (functions in Main): include fdtd2d_te.jl and pic2d.jl first. Quasi-TE light, effective-index model (pol :H of pic2d.jl); guides run along y, `sep` apart; fields ~ exp(-i w t).
using KernelAbstractions

"""ChipSpec: `columns` = vector of (pairs, Lc): neighbouring guides brought to `gap` over S-bends of length Ls, straight coupling length Lc; behind every column but the last a phase section of length Lp.
All guides of a column that are paired have the same length, so phases differ only where a phase section is driven.
`sep` and `margin` must be whole numbers of cells: otherwise the guides sit differently on the grid and get different phases (0.05 pi per coupler at h = 0.03)."""
Base.@kwdef struct ChipSpec
    n::Int; columns::Vector{Tuple{Vector{Tuple{Int,Int}},Float64}}
    sep::Float64 = 1.6; width::Float64 = 0.4; gap::Float64 = 0.16; Ls::Float64 = 6.0; Lp::Float64 = 9.0; h::Float64 = 0.032
    ncore::Float64 = pic_soi_core(); nclad::Float64 = PIC_N_SIO2; lead::Float64 = 3.0; margin::Float64 = 1.504; npml::Int = 24
    outer_bumps::Vector{Float64} = Float64[]          # optional per-column outward bump amplitude (um) on idle guides for passive path-length matching
end
chip_x(s::ChipSpec, r) = s.npml * s.h + s.margin + (r - 1) * s.sep
function chip_starts(s::ChipSpec); y = s.npml * s.h + s.lead; v = Float64[]; for (_, L) in s.columns; push!(v, y); y += 2s.Ls + L + s.Lp; end; v; end
chip_size(s::ChipSpec) = (2chip_x(s, 1) + (s.n - 1) * s.sep, chip_starts(s)[end] + 2s.Ls + s.columns[end][2] + s.lead + s.npml * s.h)
"Centre and half-width of guide r at height y. Idle guides in a column with `outer_bumps[c] > 0` bow outward smoothly to match the optical path of coupled inner guides."
function chip_guide(s::ChipSpec, dir, y0, r, y)
    c = searchsortedlast(y0, y); c == 0 && return chip_x(s, r), s.width / 2; L = s.columns[c][2]; ya = y0[c]
    if dir[c][r] == 0
        amp = c <= length(s.outer_bumps) ? s.outer_bumps[c] : 0.0
        if amp > 0 && ya < y < ya + 2s.Ls + L
            sgn = r <= s.n ÷ 2 ? -1.0 : 1.0
            o, f = pic_bump(y, ya, 2s.Ls + L, amp; shape = :sin)
            return chip_x(s, r) + sgn * o, s.width / 2 * f
        end
        return chip_x(s, r), s.width / 2
    end
    d = dir[c][r] * (s.sep - s.width - s.gap) / 2; yb = ya + s.Ls + L
    x, f = y < yb ? pic_sbend(y, ya, s.Ls, chip_x(s, r), d; shape = :sin) : pic_sbend(y, yb, s.Ls, chip_x(s, r) + d, -d; shape = :sin); x, s.width / 2 * f
end
"Bump amplitude (um) on idle outer guides of column `col` that adds `dphi` rad of passive optical phase at `lam` (zero heater power needed to match coupled inner guides)."
function chip_match_bump(s::ChipSpec, col::Int, dphi::Real, lam::Real = 1.31)
    dphi <= 0 && return 0.0
    ne = pic_slab_mode(s.ncore, s.nclad, s.width, lam; pol = :H).neff
    dL = dphi * lam / (2π * ne)
    pic_bump_amp(2s.Ls + s.columns[col][2], 0.0, dL; shape = :sin)
end
"Exact index step of a phase section for a phase of p rad: solves 2 pi/lam (neff(ncore+dn) - neff(ncore)) Lp = p by Newton from the linear estimate."
function chip_dn(s::ChipSpec, p, lam)
    abs(p) < 1e-15 && return 0.0
    e = 1e-4; f(n) = pic_slab_mode(n, s.nclad, s.width, lam; pol = :H).neff; n0 = f(s.ncore)
    d = p * lam / (2π * s.Lp * (f(s.ncore + e) - f(s.ncore - e)) / 2e)
    target = n0 + p * lam / (2π * s.Lp)
    for _ in 1:6
        nc = max(s.ncore + d, s.nclad + 2e)
        res = f(nc) - target
        abs(res) < 1e-13 && break
        df = (f(nc + e) - f(nc - e)) / 2e
        d = clamp(d - res / df, s.nclad + 2e - s.ncore, 1.0)
    end
    d
end
"Smooth raised-cosine weight profile over [a, a + Lp] normalized so that sum(w) * h == Lp exactly (eliminates cell-length staircasing and step-index reflections)."
function chip_phase_weights(ys, a, Lp, h; smooth::Bool = true)
    w = zeros(length(ys)); ramp = smooth ? min(0.4, Lp / 10) : 0.0; b = a + Lp
    for j in eachindex(ys)
        y = ys[j]; (y <= a || y >= b) && continue
        if ramp > 0 && y < a + ramp; w[j] = 0.5 * (1 - cos(π * (y - a) / ramp))
        elseif ramp > 0 && y > b - ramp; w[j] = 0.5 * (1 - cos(π * (b - y) / ramp))
        else; w[j] = 1.0; end
    end
    s = sum(w) * h; s > 0 && (w .*= Lp / s); w
end
"""chip_run(spec, runs; backend, T, lams, settle, ss, smooth_phase) -> (S, R, info): runs = vector of (guide, phases) with phases[section][guide] in rad (in -pi..pi) at the centre wavelength. S[out, run, wavelength]: complex amplitude of the
forward mode at the far end over that launched, same reference for all guides; R the total power reflected into all guides at the near end.
Monitors sit at fixed physical distances from source, bends and PML so grid convergence is free of near-field contamination; modal projection uses the exact overlap inverse.
`field = k > 0`: also the steady-state |Hz| at the centre wavelength of run k, every 4th node, relative to its largest value."""
function chip_run(s::ChipSpec, runs; backend = CPU(), T = Float32, lams = [1.31], settle = 1.5, scheme = :compact4, field = 0, ss::Int = 8, smooth_phase::Bool = true)
    all(x -> abs(x / s.h - round(x / s.h)) < 1e-6, (s.sep, s.margin)) || throw(ArgumentError("sep and margin must be multiples of h"))
    h = s.h; W, L = chip_size(s); nx, ny = round(Int, W / h) + 1, round(Int, L / h) + 1; nb = length(runs); y0 = chip_starts(s); lam0 = 2 / (1 / maximum(lams) + 1 / minimum(lams))
    dir = [(d = zeros(Int, s.n); for (a, b) in p; b == a + 1 || error("couplers join neighbours"); d[a] = 1; d[b] = -1; end; d) for (p, _) in s.columns]
    ins(x, y) = begin r = clamp(round(Int, (x - chip_x(s, 1)) / s.sep) + 1, 1, s.n); any(q -> 1 <= q <= s.n && ((c, w) = chip_guide(s, dir, y0, q, y); abs(x - c) <= w), (r - 1, r, r + 1)); end
    xi, xn, yi, yn = [(i - 0.5) * h for i in 1:nx], [(i - 1) * h for i in 1:nx], [(j - 1) * h for j in 1:ny], [(j - 0.5) * h for j in 1:ny]; eb = s.nclad^2
    w1, n1, _ = pic_fill(ins, xi, yi, h; ss); w2, _, n2 = pic_fill(ins, xn, yn, h; ss)
    dn = zeros(length(s.columns) - 1, s.n, nb); for (k, (_, ph)) in enumerate(runs), c in eachindex(ph), r in 1:s.n; dn[c, r, k] = chip_dn(s, rem2pi(ph[c][r], RoundNearest), lam0); end
    function eps(w, n, xs, ys)
        A = Array{T}(undef, nx, ny, nb)
        pw = [chip_phase_weights(ys, y0[c] + 2s.Ls + s.columns[c][2], s.Lp, h; smooth = smooth_phase) for c in 1:max(length(y0) - 1, 0)]
        Threads.@threads for j in 1:ny
            c = searchsortedlast(y0, ys[j]); a = c == 0 || c == length(y0) ? 0.0 : y0[c] + 2s.Ls + s.columns[c][2]; wt_j = (a > 0 && c <= length(pw)) ? pw[c][j] : 0.0; on = wt_j > 0.0
            for i in 1:nx, k in 1:nb; nc = s.ncore + (on ? dn[c, clamp(round(Int, (xs[i] - chip_x(s, 1)) / s.sep) + 1, 1, s.n), k] * wt_j : 0.0); A[i, j, k] = pic_eps_inplane(w[i, j], n[i, j], nc^2, eb); end
        end
        A
    end
    z = zeros(T, nx, ny, nb); st = FDTD2DTE(backend, T, h, eps(w1, n1, xi, yi), eps(w2, n2, xn, yn), z, copy(z), Material(eps_inf = 1.0), fill(eb, nb); scheme, npml = s.npml, amp = 0.0, t0 = 0.0, tw = 1.0); dt = Float64(st.dt)
    prof(r, lam) = (m = pic_slab_mode(s.ncore, s.nclad, s.width, lam; pol = :H); [abs(x - chip_x(s, r)) <= s.sep / 2 + 0.4 ? m.profile(x - chip_x(s, r)) : 0.0 for x in xi])
    wt = [any(r -> abs(x - chip_x(s, r)) <= s.width / 2, 1:s.n) ? 1 / s.ncore^2 : 1 / eb for x in xi]
    f0 = 1 / lam0; df = max((1 / minimum(lams) - 1 / maximum(lams)) / 2, 0.02f0); tw = 0.35 / (π * df); t0 = 4.5tw
    D = max(1, round(Int, 0.128 / h)); pad = s.npml * h; y_end = y0[end] + 2s.Ls + s.columns[end][2]
    js = max(s.npml + 6, round(Int, (pad + min(0.55, 0.18 * s.lead)) / h) + 1)
    jm1 = max(js + D + 4, round(Int, (pad + 0.72 * s.lead) / h) + 1)
    jm2 = min(ny - s.npml - D - 4, round(Int, (y_end + 0.45 * s.lead) / h) + 1)
    jm = (jm1, jm2); line(j) = (j - D, j, j + D)
    src = zeros(T, nx, nb); for (k, (r, _)) in enumerate(runs); src[:, k] .= prof(r, lam0); end; src = todev(backend, T, src); om = 2π ./ lams
    A = zeros(ComplexF64, 3, s.n, nb, length(lams), 2)
    PM = map(lams) do l
        Phi = reduce(hcat, [prof(r, l) for r in 1:s.n]); WPhi = wt .* Phi; WPhi / (transpose(Phi) * WPhi)
    end
    l_lo, l_hi = 0.992 * lam0, 1.008 * lam0
    ng = (pic_slab_mode(s.ncore, s.nclad, s.width, l_lo; pol = :H).neff / l_lo - pic_slab_mode(s.ncore, s.nclad, s.width, l_hi; pol = :H).neff / l_hi) / (1 / l_lo - 1 / l_hi)
    n = ceil(Int, (2t0 + settle * ng * L) / dt); every = max(1, floor(Int, lam0 / dt / 12)); buf = [Array{T}(undef, nx, nb) for _ in 1:3]
    Fr = field > 0 ? KernelAbstractions.zeros(backend, T, nx, ny) : nothing; Fi = field > 0 ? copy(Fr) : nothing
    for i in 1:n
        te_step!(st); t = Float64(st.t); tH = t - dt / 2; g = dt * exp(-((t - t0) / tw)^2) * sin(2π * f0 * (t - t0)); abs(g) > 1e-9 && @views(st.Hz[:, js, :] .+= T(g) .* src)
        if field > 0 && i % every == 0; Hk = view(st.Hz, :, :, field); cr, ci = T(cos(2π * f0 * tH)), T(sin(2π * f0 * tH)); Fr .+= cr .* Hk; Fi .+= ci .* Hk; end
        i % every == 0 && for e in 1:2, p in 1:3
            copyto!(buf[p], Array(st.Hz[:, line(jm[e])[p], :])); for f in eachindex(lams); A[p, :, :, f, e] .+= transpose(PM[f]) * Float64.(buf[p]) .* cis(om[f] * tH); end
        end
    end
    S = zeros(ComplexF64, s.n, nb, length(lams)); R = zeros(nb, length(lams)); th = zeros(length(lams))
    for f in eachindex(lams), k in 1:nb
        r = runs[k][1]; c = A[:, r, k, f, 1]; th[f] = real(acos(complex((c[1] + c[3]) / 2c[2]))); fw(c) = (c[3] - c[2] * cis(-th[f])) / (2im * sin(th[f])); a0 = fw(c)
        for q in 1:s.n; S[q, k, f] = fw(A[:, q, k, f, 2]) / a0; b = A[:, q, k, f, 1]; R[k, f] += abs2((b[2] - fw(b)) / a0); end
    end
    (S = S, R = R, neff = th ./ (om .* D * h), n = (nx, ny, nb), steps = n, last = Float64(maximum(abs, Array(st.Hz))), field = field > 0 ? (F = hypot.(Array(Fr), Array(Fi))[1:4:end, 1:4:end]; F ./ maximum(F)) : nothing)
end
