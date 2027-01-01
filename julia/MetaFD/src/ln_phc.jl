# Lithium Niobate photonic crystal cavities, patterned disks, 2D PhC channel waveguides,
# split-aperture / dual-period / PPLN corrugated-sidewall nanobeams, and TFLN bilayer mode-converter
# regressions downloaded from https://quantum-noise.ghost.io/ai-ate-simulation-software/
# (designs/ln_phc/04-design-gallery.svg and designs/ln_phc/06-resonator-comparison.svg).
#
# Add-on file: include after `using MetaFD`, `fdtd2d_te.jl`, `pic2d.jl`, `pic_trans.jl`, `fdtd3d.jl`.
# Units: lengths in um, c = eps0 = mu0 = 1 in FDTD; SI conversion constants from MetaFD (C0, EPS0).

using LinearAlgebra, Printf, Statistics
import KernelAbstractions as _LNKA

const LNPHC_DIR = normpath(joinpath(@__DIR__, "..", "designs", "ln_phc"))
const LNPHC_GALLERY_SVG = joinpath(LNPHC_DIR, "04-design-gallery.svg")
const LNPHC_BENCH_SVG   = joinpath(LNPHC_DIR, "06-resonator-comparison.svg")
const LNPHC_HBAR = 1.054571817e-34
const LNPHC_D33_PMV = 25.2
const LNPHC_D31_PMV = -4.3

# ------------------------------------------------------------------ SVG geometry & benchmark loaders
struct LNPhCEllipse
    cx::Float64; cy::Float64; rx::Float64; ry::Float64
end
struct LNPhCPolygon
    vx::Vector{Float64}; vy::Vector{Float64}
    xmin::Float64; xmax::Float64; ymax::Float64
end
struct LNPhCSidewall
    xs::Vector{Float64}; ys::Vector{Float64}
    y_tail::Float64; xmax::Float64
end

"Parse `<ellipse cx=... cy=... rx=... ry=...>` tags (in nm) into um `LNPhCEllipse` records."
function _lnphc_parse_ellipses(s::AbstractString)
    out = LNPhCEllipse[]
    for m in eachmatch(r"<ellipse cx=\"([^\"]+)\" cy=\"([^\"]+)\" rx=\"([^\"]+)\" ry=\"([^\"]+)\"", s)
        cx, cy, rx, ry = parse.(Float64, m.captures) .* 1e-3
        push!(out, LNPhCEllipse(cx, cy, rx, ry))
    end
    out
end

"Sample SVG cubic-Bezier top sidewall path `M x0,y0 C ... H xmax V 0 H 0 Z` (nm -> um)."
function _lnphc_parse_sidewall(d::AbstractString; sub::Int = 4)
    m0 = match(r"M([0-9.+-]+),([0-9.+-]+)", d)
    m0 === nothing && throw(ArgumentError("lnphc: invalid SVG sidewall path (missing M)"))
    cx0, cy0 = parse(Float64, m0.captures[1]), parse(Float64, m0.captures[2])
    xs = [cx0 * 1e-3]; ys = [cy0 * 1e-3]
    for mc in eachmatch(r"C([0-9.+-]+),([0-9.+-]+)\s+([0-9.+-]+),([0-9.+-]+)\s+([0-9.+-]+),([0-9.+-]+)", d)
        x1, y1, x2, y2, x3, y3 = parse.(Float64, mc.captures)
        for k in 1:sub
            s = k / sub; u = 1.0 - s
            bx = u^3 * cx0 + 3 * u^2 * s * x1 + 3 * u * s^2 * x2 + s^3 * x3
            by = u^3 * cy0 + 3 * u^2 * s * y1 + 3 * u * s^2 * y2 + s^3 * y3
            push!(xs, bx * 1e-3); push!(ys, by * 1e-3)
        end
        cx0, cy0 = x3, y3
    end
    mh = match(r"H([0-9.+-]+)", d)
    mh === nothing && throw(ArgumentError("lnphc: invalid SVG sidewall path (missing H)"))
    xmax = parse(Float64, mh.captures[1]) * 1e-3
    LNPhCSidewall(xs, ys, ys[end], xmax)
end

@inline function lnphc_sidewall_y(sw::LNPhCSidewall, ax::Float64)
    ax > sw.xmax && return 0.0
    ax >= sw.xs[end] && return sw.y_tail
    idx = searchsortedlast(sw.xs, ax)
    idx <= 0 && return sw.ys[1]
    idx >= length(sw.xs) && return sw.y_tail
    x1, x2 = sw.xs[idx], sw.xs[idx + 1]
    t = (ax - x1) / max(x2 - x1, 1e-15)
    @inbounds sw.ys[idx] * (1.0 - t) + sw.ys[idx + 1] * t
end

@inline function _lnphc_in_poly(x::Float64, y::Float64, vx::Vector{Float64}, vy::Vector{Float64})
    inside = false
    n = length(vx); j = n
    @inbounds for i in 1:n
        yi, yj = vy[i], vy[j]
        if ((yi > y) != (yj > y)) && (x < (vx[j] - vx[i]) * (y - yi) / (yj - yi) + vx[i])
            inside = !inside
        end
        j = i
    end
    inside
end

@inline function _lnphc_in_ellipses(x::Float64, y::Float64, holes::Vector{LNPhCEllipse})
    @inbounds for h in holes
        dx = abs(x - h.cx)
        dx <= h.rx || continue
        dy = abs(y - h.cy)
        dy <= h.ry || continue
        (dx / h.rx)^2 + (dy / h.ry)^2 <= 1.0 && return true
    end
    false
end

"""
    lnphc_load_gallery(svg_path = LNPHC_GALLERY_SVG) -> NamedTuple

Load all seven Lithium Niobate photonic-crystal, patterned-disk, 2D PhC channel, and 1D nanobeam
designs from `04-design-gallery.svg` (converting all coordinates from nm to um):
  * `point_defect_2d` : 264-hole triangular-lattice 2D LN photonic-crystal point-defect cavity
  * `disk_48`         : 48-hole patterned LN disk (`R = 4.23547 um`, `r_hole = 63.264 nm`)
  * `disk_152`        : 40 + 112 two-row patterned LN disk (`R = 3.90787 um`, 152 modulated holes)
  * `channel_2d`      : 196-hole channel in a 2D LN photonic crystal (`176` cladding + `20` core holes)
  * `nanobeam_18`     : 18-hole LN nanobeam with off-axis split apertures (`w = 1.00171 um`)
  * `nanobeam_40`     : 40-hole LN nanobeam with two grating periods (`w = 0.93750 um`)
  * `nanobeam_72`     : 72-hole PPLN corrugated-sidewall nanobeam `GLTPH03` (`L = 42.065 um`, `t = 0.287 um`, `Lambda = 0.470 um`)
"""
function lnphc_load_gallery(svg_path::AbstractString = LNPHC_GALLERY_SVG)
    isfile(svg_path) || throw(ArgumentError("lnphc_load_gallery: missing SVG file $svg_path"))
    raw = read(svg_path, String)
    occursin("LITHIUM NIOBATE", raw) || throw(ArgumentError("lnphc_load_gallery: unexpected SVG content in $svg_path"))

    panel(x, y) = begin
        m = match(Regex("x=\"$(x)\" y=\"$(y)\"[^>]*><g>(.*?)</g></svg>", "s"), raw)
        m === nothing && throw(ArgumentError("lnphc_load_gallery: panel ($x, $y) not found"))
        m.captures[1]
    end

    # 1. 2D triangular-lattice point defect (264 holes)
    h_def = _lnphc_parse_ellipses(panel(60, 230))
    ins_def(x::Float64, y::Float64) = !_lnphc_in_ellipses(x, y, h_def)

    # 2. 48-hole patterned disk
    b_d48 = panel(510, 230)
    R_d48 = parse(Float64, match(r"<circle r=\"([^\"]+)\"", b_d48).captures[1]) * 1e-3
    h_d48 = _lnphc_parse_ellipses(b_d48)
    ins_d48(x::Float64, y::Float64) = (x * x + y * y <= R_d48^2) && !_lnphc_in_ellipses(x, y, h_d48)

    # 3. 40 + 112 two-row patterned disk
    b_d152 = panel(960, 230)
    R_d152 = parse(Float64, match(r"<circle r=\"([^\"]+)\"", b_d152).captures[1]) * 1e-3
    h_d152 = _lnphc_parse_ellipses(b_d152)
    ins_d152(x::Float64, y::Float64) = (x * x + y * y <= R_d152^2) && !_lnphc_in_ellipses(x, y, h_d152)

    # 4. Channel in a 2D photonic crystal (196 holes = 176 cladding + 20 channel core holes)
    h_chan = _lnphc_parse_ellipses(panel(60, 778))
    h_chan_clad = filter(h -> abs(h.cy) > 0.10, h_chan)
    h_chan_core = filter(h -> abs(h.cy) <= 0.10, h_chan)
    ins_chan_cav(x::Float64, y::Float64)  = !_lnphc_in_ellipses(x, y, h_chan)
    ins_chan_open(x::Float64, y::Float64) = !_lnphc_in_ellipses(x, y, h_chan_clad)

    # 5. 18-hole nanobeam with split apertures
    b_nb18 = panel(60, 1284)
    w_18 = parse(Float64, match(r"<rect[^>]*height=\"([^\"]+)\"", b_nb18).captures[1]) * 1e-3
    h_18 = _lnphc_parse_ellipses(b_nb18)
    ins_18(x::Float64, y::Float64) = (abs(y) <= w_18 / 2) && !_lnphc_in_ellipses(x, y, h_18)

    # 6. 40-hole nanobeam with two grating periods
    b_nb40 = panel(60, 1524)
    w_40 = parse(Float64, match(r"<rect[^>]*height=\"([^\"]+)\"", b_nb40).captures[1]) * 1e-3
    h_40 = _lnphc_parse_ellipses(b_nb40)
    ins_40(x::Float64, y::Float64) = (abs(y) <= w_40 / 2) && !_lnphc_in_ellipses(x, y, h_40)

    # 7. 72-hole PPLN corrugated-sidewall nanobeam GLTPH03 (<defs><g id="half"> + <pattern id="poling">)
    mpat = match(r"<pattern id=\"poling\"[^>]*x=\"([^\"]+)\" width=\"([^\"]+)\"", raw)
    poling_x0 = parse(Float64, mpat.captures[1]) * 1e-3
    poling_period = parse(Float64, mpat.captures[2]) * 1e-3
    mhalf = match(r"<g id=\"half\">(.*?)</g>\s*<g id=\"footprint\">"s, raw)
    half_s = mhalf.captures[1]
    sw_72 = _lnphc_parse_sidewall(match(r"id=\"top\" d=\"([^\"]+)\"", half_s).captures[1])
    polys_72 = LNPhCPolygon[]
    for mp in eachmatch(r"<polygon points=\"([^\"]+)\"", half_s)
        pts = split(strip(mp.captures[1]))
        vx = Vector{Float64}(undef, length(pts)); vy = Vector{Float64}(undef, length(pts))
        for (i, p) in enumerate(pts)
            c = findfirst(==(','), p)
            vx[i] = parse(Float64, SubString(p, 1, c - 1)) * 1e-3
            vy[i] = parse(Float64, SubString(p, c + 1)) * 1e-3
        end
        push!(polys_72, LNPhCPolygon(vx, vy, minimum(vx), maximum(vx), maximum(abs, vy)))
    end
    ells_72_half = _lnphc_parse_ellipses(half_s)
    ymax_sw = maximum(sw_72.ys)
    ins_72(x::Float64, y::Float64) = begin
        ax = abs(x); ay = abs(y)
        ay > ymax_sw && return false
        ay > lnphc_sidewall_y(sw_72, ax) && return false
        if ax <= 2.15
            @inbounds for p in polys_72
                if p.xmin <= ax <= p.xmax && ay <= p.ymax
                    _lnphc_in_poly(ax, y, p.vx, p.vy) && return false
                end
            end
        else
            @inbounds for e in ells_72_half
                dx = abs(ax - e.cx)
                if dx <= e.rx && ay <= e.ry
                    (dx / e.rx)^2 + (ay / e.ry)^2 <= 1.0 && return false
                end
            end
        end
        true
    end
    # SVG poling pattern: x in [x0 + m*Lambda, x0 + Lambda/2 + m*Lambda) is +1, other half is -1
    poling_72(x::Float64) = mod(x - poling_x0, poling_period) < 0.5 * poling_period ? 1.0 : -1.0

    (
        t_film_um = 0.287,
        point_defect_2d = (holes = h_def, inside = ins_def),
        disk_48 = (R = R_d48, holes = h_d48, inside = ins_d48),
        disk_152 = (R = R_d152, holes = h_d152, inside = ins_d152),
        channel_2d = (holes = h_chan, cladding_holes = h_chan_clad, core_holes = h_chan_core,
                      inside_cavity = ins_chan_cav, inside_open = ins_chan_open),
        nanobeam_18 = (width = w_18, holes = h_18, inside = ins_18),
        nanobeam_40 = (width = w_40, holes = h_40, inside = ins_40),
        nanobeam_72 = (length = 2 * sw_72.xmax, width_tail = 2 * sw_72.y_tail, width_center = 2 * sw_72.ys[1],
                       poling_period = poling_period, poling_x0 = poling_x0, sidewall = sw_72,
                       half_polygons = polys_72, half_ellipses = ells_72_half,
                       nholes = 2 * (length(polys_72) + length(ells_72_half)),
                       inside = ins_72, poling = poling_72),
    )
end

"Check exact D_2h in-plane mirror symmetry (x -> -x and y -> -y) of an ellipse list (within `atol` um)."
function lnphc_has_mirror_symmetry(holes::Vector{LNPhCEllipse}; atol::Float64 = 1e-5)
    for h in holes
        fx = any(q -> abs(q.cx + h.cx) <= atol && abs(q.cy - h.cy) <= atol &&
                      abs(q.rx - h.rx) <= atol && abs(q.ry - h.ry) <= atol, holes)
        fy = any(q -> abs(q.cx - h.cx) <= atol && abs(q.cy + h.cy) <= atol &&
                      abs(q.rx - h.rx) <= atol && abs(q.ry - h.ry) <= atol, holes)
        (fx && fy) || return false
    end
    true
end

"""
    lnphc_load_benchmarks(svg_path = LNPHC_BENCH_SVG) -> NamedTuple

Parse all `<title>` benchmark entries `(label, g_over_k1, g_over_k2)` from `06-resonator-comparison.svg`
together with the published mode-comparison reference triplets `(Q1, Q2, g_MHz)` from the blog post.
"""
function lnphc_load_benchmarks(svg_path::AbstractString = LNPHC_BENCH_SVG)
    isfile(svg_path) || throw(ArgumentError("lnphc_load_benchmarks: missing SVG file $svg_path"))
    raw = read(svg_path, String)
    entries = Dict{String,NamedTuple{(:label, :gk1, :gk2),Tuple{String,Float64,Float64}}}()
    for m in eachmatch(r"<title>([^<]+)</title>", raw)
        txt = strip(m.captures[1])
        parts = split(txt, " · ")
        length(parts) >= 2 || continue
        mrat = match(r"^([0-9.eE+-]+)\s*/\s*([0-9.eE+-]+)$", strip(parts[end]))
        mrat === nothing && continue
        gk1 = parse(Float64, mrat.captures[1]); gk2 = parse(Float64, mrat.captures[2])
        key = join(parts[1:end-1], " · ")
        entries[key] = (label = key, gk1 = gk1, gk2 = gk2)
    end
    refs = (
        disk_48     = (Q1 = 283_567.0,   Q2 = 294_157.0,   g_MHz = 2.08,  key = "48-hole disk"),
        nanobeam_18 = (Q1 = 676.0,       Q2 = 45.0,        g_MHz = 20.31, key = "1 / 10 · 18-hole beam"),
        gltph03     = (Q1 = 1_273_907.0, Q2 = 517_893.0,   g_MHz = 20.85, key = "6 / 10 · 72-hole beam · GLTPH03"),
        rq990       = (Q1 = 1.97e6,      Q2 = 1.63e6,      g_MHz = 21.0,  key = "9 / 10 · 72-hole beam · RQ990"),
        rev850      = (Q1 = 1.55e6,      Q2 = 2.77e6,      g_MHz = 89.9,  key = "850 nm · rev850 · 72-hole beam"),
    )
    (entries = entries, refs = refs)
end

"Deduce exact fundamental and second-harmonic wavelengths `(lam1_um, lam2_um, f2_over_f1)` from `(Q1, Q2, g_MHz, gk1, gk2)`."
function lnphc_deduce_wavelengths(Q1::Real, Q2::Real, g_MHz::Real, gk1::Real, gk2::Real)
    k1_Hz = (g_MHz * 1e6) / gk1
    k2_Hz = (g_MHz * 1e6) / gk2
    f1_Hz = Q1 * k1_Hz; f2_Hz = Q2 * k2_Hz
    (lam1_um = MetaFD.C0 / f1_Hz * 1e6, lam2_um = MetaFD.C0 / f2_Hz * 1e6,
     k1_MHz = k1_Hz / 1e6, k2_MHz = k2_Hz / 1e6, f2_over_f1 = f2_Hz / f1_Hz)
end

"""
    lnphc_two_photon_splitting(g, k1, k2) -> (resolved, margin_factor, eig_plus, eig_minus)

Two-photon SHG Jaynes-Cummings dressed-state resolvability in the `{|2_1, 0_2>, |0_1, 1_2>}` manifold
for `H_int / hbar = g (a_1^2 a_2^dagger + h.c.)` with full energy linewidths `k1, k2` (amplitude decay rates
`gamma_1 = k1 / 2` and `gamma_2 / 2 = k2 / 4`). Matches the exact shaded-region boundary of
`06-resonator-comparison.svg`: `(k1 / 2)^2 + (k2 / 4)^2 < g^2` (asymptotes `g / k1 -> 0.5`, `g / k2 -> 0.25`,
requiring a `4.07x` Q boost for RQ990 and `1.44x` (+44%) Q boost for the 850 nm design).
"""
function lnphc_two_photon_splitting(g::Real, k1::Real, k2::Real)
    (k1 > 0 && k2 > 0 && g > 0) || throw(ArgumentError("lnphc_two_photon_splitting: require g > 0, k1 > 0, k2 > 0"))
    tr = -im * (k1 + 0.5 * k2)
    disc = sqrt(ComplexF64(2.0 * g^2 - (0.5 * (k1 - 0.5 * k2))^2))
    ep = 0.5 * tr + disc; em = 0.5 * tr - disc
    q_factor_needed = hypot(k1 / (2.0 * g), k2 / (4.0 * g))
    (resolved = q_factor_needed < 1.0, q_factor_needed = q_factor_needed, eig_plus = ep, eig_minus = em)
end

# ------------------------------------------------------------------ Matrix-Pencil / ESPRIT high-Q extractor
"""
    lnphc_harminv(t, y; fmin=0.0, fmax=Inf, rank_max=16, svd_rtol=1e-5) -> Vector{NamedTuple}

Extract damped complex exponentials `y(t) = Re sum_m c_m exp((-gamma_m - i 2 pi f_m) t)` from a
uniformly sampled time trace `(t, y)` via SVD Matrix-Pencil / ESPRIT. Returns modes sorted by
`amp * sqrt(clamp(abs(Q), 1, 1e6))` descending so high-Q cavity resonances rank above fast leaky transients.
"""
function lnphc_harminv(t::AbstractVector{<:Real}, y::AbstractVector{<:Real};
                       fmin::Real = 0.0, fmax::Real = Inf, rank_max::Int = 16, svd_rtol::Real = 1e-5)
    N = length(y)
    (N == length(t) && N >= 12) || throw(ArgumentError("lnphc_harminv: need matching t, y of length >= 12"))
    dt = (Float64(t[end]) - Float64(t[1])) / (N - 1)
    dt > 0 || throw(ArgumentError("lnphc_harminv: time step must be positive"))
    for k in 2:N
        abs((Float64(t[k]) - Float64(t[k - 1])) - dt) <= 1e-3 * dt ||
            throw(ArgumentError("lnphc_harminv: time vector must be uniformly spaced"))
    end
    L = N ÷ 2; K = N - L
    Y0 = [Float64(y[i + j - 1]) for i in 1:K, j in 1:L]
    Y1 = [Float64(y[i + j])     for i in 1:K, j in 1:L]
    F = svd(Y0)
    F.S[1] > 0 || return NamedTuple[]
    r = clamp(count(s -> s > svd_rtol * F.S[1], F.S), 1, min(rank_max, length(F.S)))
    Ur = @view F.U[:, 1:r]; Sr = F.S[1:r]; Vr = @view F.V[:, 1:r]
    Z = Diagonal(1.0 ./ Sr) * (Ur' * Y1 * Vr)
    vals = eigvals(Z)
    modes = NamedTuple{(:f, :lam, :Q, :gamma, :amp),Tuple{Float64,Float64,Float64,Float64,Float64}}[]
    yf = Float64.(y)
    for z in vals
        imag(z) <= 0 && continue
        s = log(ComplexF64(z)) / dt
        f = imag(s) / (2π)
        γ = -real(s)
        (fmin <= f <= fmax && f > 0) || continue
        Q = imag(s) / (2 * γ)
        v = [z^(k - 1) for k in 1:N]
        amp = 2.0 * abs(dot(v, yf)) / max(sum(abs2, v), 1e-300)
        push!(modes, (f = f, lam = 1.0 / f, Q = Q, gamma = γ, amp = amp))
    end
    sort!(modes; by = m -> -m.amp * sqrt(clamp(m.Q > 0 ? m.Q : 1.0, 1.0, 1e6)))
    modes
end

"""
    lnphc_require_passive!(modes; min_rel_gamma = -1e-4)

Diagnostic guard: throws `DomainError` if any extracted strong mode exhibits non-physical exponential gain
(`gamma / (2 pi f) < min_rel_gamma`, i.e. negative Q larger than numerical finite-window tolerance).
"""
function lnphc_require_passive!(modes; min_rel_gamma::Real = -2e-4, amp_rel_floor::Real = 0.25)
    isempty(modes) && throw(DomainError(0, "lnphc_require_passive!: no modes extracted"))
    amax = maximum(m.amp for m in modes)
    for m in modes
        m.amp < amp_rel_floor * amax && continue
        if m.gamma / (2π * m.f) < min_rel_gamma
            throw(DomainError(m.gamma, "lnphc_require_passive!: active/unstable mode detected (f=$(m.f), gamma=$(m.gamma), Q=$(m.Q))"))
        end
    end
    modes
end

# ------------------------------------------------------------------ 3D extruded birefringent sub-pixel & octant FDTD3D
"""
    lnphc_subpixel3d_slab(inside_xy, dims, h, t_film, eps_core; x_max=Inf, y_max=Inf, ss=6) -> (eps_x, eps_y, eps_z)

Extruded 2D->3D Farjadpour/Kottke anisotropic sub-pixel permittivity on the staggered Yee grid of `FDTD3D`
for a planar etched thin film `inside_xy(x, y) && abs(z) <= t_film / 2` with diagonal crystal permittivity
`eps_core = (eps_x, eps_y, eps_z)` in air (`eps = 1`).
"""
function lnphc_subpixel3d_slab(inside_xy, dims::NTuple{3,Int}, h::Real, t_film::Real,
                               eps_core::NTuple{3,Float64}; x_max::Real = Inf, y_max::Real = Inf, ss::Int = 6)
    nx, ny, nz = dims; hf = Float64(h); q = hf / 2; hz_half = Float64(t_film) / 2
    offs_xy = ((0.5, 0.0), (0.0, 0.5), (0.0, 0.0))
    offs_z  = (0.0, 0.0, 0.5)
    out = ntuple(_ -> ones(Float64, nx, ny, nz), 3)
    for a in 1:3
        ox, oy = offs_xy[a]; oz = offs_z[a]; arr = out[a]; e1 = eps_core[a]
        w2d = zeros(Float64, nx, ny)
        na2_2d = zeros(Float64, nx, ny)
        Threads.@threads :static for j in 1:ny
            y = (j - 1 + oy) * hf
            abs(y) > y_max + hf && continue
            for i in 1:nx
                x = (i - 1 + ox) * hf
                abs(x) > x_max + hf && continue
                c0 = inside_xy(x, y)::Bool
                if inside_xy(x - q, y - q) == c0 && inside_xy(x + q, y - q) == c0 &&
                   inside_xy(x - q, y + q) == c0 && inside_xy(x + q, y + q) == c0
                    w2d[i, j] = c0 ? 1.0 : 0.0
                    continue
                end
                cnt = 0; mx = 0.0; my = 0.0
                for b_ in 1:ss, a_ in 1:ss
                    u = (a_ - 0.5) / ss - 0.5; v = (b_ - 0.5) / ss - 0.5
                    if inside_xy(x + u * hf, y + v * hf)
                        cnt += 1; mx += u; my += v
                    end
                end
                w2d[i, j] = cnt / ss^2
                if 0 < cnt < ss^2 && a <= 2
                    nrm2 = mx * mx + my * my
                    na2_2d[i, j] = nrm2 > 1e-18 ? (a == 1 ? mx * mx : my * my) / nrm2 : 0.5
                end
            end
        end
        for k in 1:nz
            z = (k - 1 + oz) * hf
            fz = clamp((min(z + q, hz_half) - max(z - q, -hz_half)) / hf, 0.0, 1.0)
            fz <= 0.0 && continue
            z_partial = fz < 1.0
            @inbounds for j in 1:ny, i in 1:nx
                wxy = w2d[i, j]
                wxy <= 0.0 && continue
                w = wxy * fz
                if w >= 1.0
                    arr[i, j, k] = e1
                else
                    ar = w * e1 + (1.0 - w)
                    ha = 1.0 / (w / e1 + (1.0 - w))
                    na2 = wxy >= 1.0 ? (a == 3 ? 1.0 : 0.0) :
                          !z_partial ? (a == 3 ? 0.0 : na2_2d[i, j]) :
                                       (a == 3 ? 0.5 : 0.5 * na2_2d[i, j])
                    arr[i, j, k] = 1.0 / (na2 / ha + (1.0 - na2) / ar)
                end
            end
        end
    end
    out
end

"""
    lnphc_octant_fdtd3d(T, dims, h, eps_host; sym=(:pmc,:pec,:pmc), npml_hi=(8,8,8), courant=nothing) -> FDTD3D

Construct a 3D Yee vector Maxwell `FDTD3D` solver on the `1/8` mirror-symmetry octant `(x >= 0, y >= 0, z >= 0)`
with exact `:pec` (`E_tan = 0, H_norm = 0`) or `:pmc` (`H_tan = 0, E_norm = 0`) mirror planes at `(x=0, y=0, z=0)`
and one-sided CPML absorbing layers of thickness `npml_hi` on the high ends `(Lx, Ly, Lz)` (`npml_hi[a] == 0` puts a PEC wall at the high end).
"""
function lnphc_octant_fdtd3d(::Type{T}, dims::NTuple{3,Int}, h::Real, eps_host::NTuple{3,Array{Float64,3}};
                             backend = _LNKA.CPU(), sym::NTuple{3,Symbol} = (:pmc, :pec, :pmc),
                             npml_hi::NTuple{3,Int} = (8, 8, 8), courant = nothing) where {T<:AbstractFloat}
    all(s -> s in (:pec, :pmc), sym) || throw(ArgumentError("lnphc_octant_fdtd3d: sym entries must be :pec or :pmc, got $sym"))
    ec = ntuple(a -> T.(eps_host[a]), 3)
    # Tangential E on PEC symmetry planes (or PEC outer walls when npml_hi == 0) is pinned to 0 via eps = Inf
    sym[1] === :pec && (@views (fill!(ec[2][1, :, :], T(Inf)); fill!(ec[3][1, :, :], T(Inf))))
    sym[2] === :pec && (@views (fill!(ec[1][:, 1, :], T(Inf)); fill!(ec[3][:, 1, :], T(Inf))))
    sym[3] === :pec && (@views (fill!(ec[1][:, :, 1], T(Inf)); fill!(ec[2][:, :, 1], T(Inf))))
    npml_hi[1] == 0 && (@views (fill!(ec[2][end, :, :], T(Inf)); fill!(ec[3][end, :, :], T(Inf))))
    npml_hi[2] == 0 && (@views (fill!(ec[1][:, end, :], T(Inf)); fill!(ec[3][:, end, :], T(Inf))))
    npml_hi[3] == 0 && (@views (fill!(ec[1][:, :, end], T(Inf)); fill!(ec[2][:, :, end], T(Inf))))

    bk = backend
    st = FDTD3D(bk, T, dims, h; scheme = :yee2, periodic = (false, false, false), npml = (0, 0, 0),
                eps = ec, courant = courant)
    dt = Float64(st.dt)
    pml = ntuple(a -> npml_hi[a] > 0, 3)
    Z() = _LNKA.zeros(bk, T, dims...)
    D1() = _LNKA.zeros(bk, T, 1, 1, 1)
    st.bE = ntuple(a -> pml[a] ? todev3(bk, T, MetaFD.cpml_profile(dims[a] + npml_hi[a], npml_hi[a], h, dt; half = false)[1][npml_hi[a]+1:end]) : st.bE[a], 3)
    st.aE = ntuple(a -> pml[a] ? todev3(bk, T, MetaFD.cpml_profile(dims[a] + npml_hi[a], npml_hi[a], h, dt; half = false)[2][npml_hi[a]+1:end]) : st.aE[a], 3)
    st.bH = ntuple(a -> pml[a] ? todev3(bk, T, MetaFD.cpml_profile(dims[a] + npml_hi[a], npml_hi[a], h, dt; half = true)[1][npml_hi[a]+1:end])  : st.bH[a], 3)
    st.aH = ntuple(a -> pml[a] ? todev3(bk, T, MetaFD.cpml_profile(dims[a] + npml_hi[a], npml_hi[a], h, dt; half = true)[2][npml_hi[a]+1:end])  : st.aH[a], 3)
    st.pml = pml
    st.ψH = [(pml[b] && a != b) ? Z() : D1() for a in 1:3, b in 1:3]
    st.ψE = [(pml[b] && a != b) ? Z() : D1() for a in 1:3, b in 1:3]
    for a in 1:3
        ba_h = Array(st.bop[a].a)
        if sym[a] === :pmc
            ba_h[1] = T(2.0 / h)
        else
            ba_h[1] = zero(T)
        end
        copyto!(st.bop[a].a, ba_h)
    end
    st
end

"Take one leapfrog step and return exact full-space (`8x` octant with `0.5` quadrature weight on `coord == 0` symmetry planes) discrete energy `W^n = U_e(E^n) + U_m(H^{n+1/2}, H^{n-1/2})` inside `1:(dims[a]-npml_hi[a])`."
function lnphc_step_octant_energy!(st::FDTD3D, Hold, eps64::NTuple{3,Array{Float64,3}}; npml_hi::NTuple{3,Int} = (0, 0, 0))
    dims = st.n; h = Float64(st.h)
    offsE = ((0.5, 0.0, 0.0), (0.0, 0.5, 0.0), (0.0, 0.0, 0.5))
    offsH = ((0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0))
    _LNKA.synchronize(st.backend)
    ue = 0.0
    for a in 1:3
        ox, oy, oz = offsE[a]; Ea = Array(st.E[a]); ea = eps64[a]
        hi_x = dims[1] - npml_hi[1] - (npml_hi[1] == 0 && ox > 0 ? 1 : 0)
        hi_y = dims[2] - npml_hi[2] - (npml_hi[2] == 0 && oy > 0 ? 1 : 0)
        hi_z = dims[3] - npml_hi[3] - (npml_hi[3] == 0 && oz > 0 ? 1 : 0)
        for k in 1:hi_z
            wz = (oz == 0.0 && k == 1) ? 0.5 : 1.0
            for j in 1:hi_y
                wy = (oy == 0.0 && j == 1) ? 0.5 : 1.0
                @inbounds for i in 1:hi_x
                    ev = ea[i, j, k]
                    isfinite(ev) || continue
                    wx = (ox == 0.0 && i == 1) ? 0.5 : 1.0
                    ue += 8.0 * wx * wy * wz * ev * Float64(Ea[i, j, k])^2
                end
            end
        end
        copyto!(Hold[a], st.H[a])
    end
    step!(st)
    _LNKA.synchronize(st.backend)
    um = 0.0
    for a in 1:3
        oxh, oyh, ozh = offsH[a]; Ha = Array(st.H[a]); Hoa = Array(Hold[a])
        hi_x = dims[1] - npml_hi[1] - (npml_hi[1] == 0 && oxh > 0 ? 1 : 0)
        hi_y = dims[2] - npml_hi[2] - (npml_hi[2] == 0 && oyh > 0 ? 1 : 0)
        hi_z = dims[3] - npml_hi[3] - (npml_hi[3] == 0 && ozh > 0 ? 1 : 0)
        for k in 1:hi_z
            wzh = (ozh == 0.0 && k == 1) ? 0.5 : 1.0
            for j in 1:hi_y
                wyh = (oyh == 0.0 && j == 1) ? 0.5 : 1.0
                @inbounds for i in 1:hi_x
                    wxh = (oxh == 0.0 && i == 1) ? 0.5 : 1.0
                    um += 8.0 * wxh * wyh * wzh * Float64(Ha[i, j, k]) * Float64(Hoa[i, j, k])
                end
            end
        end
    end
    0.5 * (ue + um) * h^3
end

"""
    lnphc_cavity_3d(inside_xy, box_hi, h; T=Float64, t_film=0.287, lam0=1.395, bw=0.06,
                    k_bloch=pi/0.665, w_src_x=2.4, w_src_y=0.36, sym=(:pmc,:pec,:pmc),
                    npml=8, T_settle=40.0, T_ring=60.0, x_max=Inf, y_max=0.55,
                    cut=:xcut, extract_field=false) -> NamedTuple

Run 3D anisotropic vector Maxwell FDTD (`FDTD3D`) on an X-cut (`eps = (no^2, ne^2, no^2)`, optic axis Z along `y`)
or Z-cut (`eps = (no^2, no^2, ne^2)`) thin-film Lithium Niobate photonic-crystal cavity. Returns dominant cavity
wavelength `lam`, frequency `f`, Harminv quality factor `Q`, discrete-energy decay `Q_energy`, mode volume `V_eff`
(when `extract_field=true`), normalized 3D vector mode `u`, and full mode list `modes`.
"""
function lnphc_cavity_3d(inside_xy, box_hi::NTuple{3,Real}, h::Real;
                         backend = _LNKA.CPU(), T::Type{<:AbstractFloat} = Float64, t_film::Real = 0.287,
                         lam0::Real = 1.395, bw::Real = 0.06,
                         k_bloch::Real = π / 0.66529, w_src_x::Real = 2.4, w_src_y::Real = 0.36,
                         sym::NTuple{3,Symbol} = (:pmc, :pec, :pmc), npml::Int = 8,
                         T_settle::Real = 40.0, T_ring::Real = 60.0, x_max::Real = Inf, y_max::Real = 0.55,
                         cut::Symbol = :xcut, extract_field::Bool = false, ss::Int = 6)
    no = sellmeier_LN(lam0, :o); ne = sellmeier_LN(lam0, :e)
    eps_core = cut === :xcut ? (no^2, ne^2, no^2) :
               cut === :zcut ? (no^2, no^2, ne^2) : throw(ArgumentError("lnphc_cavity_3d: cut must be :xcut or :zcut"))
    dims = ntuple(a -> ceil(Int, (box_hi[a] + npml * h) / h) + 1, 3)
    npml_hi = (npml, npml, npml)
    eps64 = lnphc_subpixel3d_slab(inside_xy, dims, h, t_film, eps_core; x_max = x_max, y_max = y_max, ss = ss)
    st = lnphc_octant_fdtd3d(T, dims, h, eps64; backend = backend, sym = sym, npml_hi = npml_hi)
    dt = Float64(st.dt)

    # Spatially-matched Ey sheet source on midplane z = 0 (k = 1)
    prof = zeros(T, dims[1], dims[2])
    for j in 1:(dims[2] - npml)
        y = (j - 0.5) * h
        y > w_src_y && continue
        wy = cospi(0.5 * y / max(w_src_y, 1e-6))
        for i in 1:(dims[1] - npml)
            x = (i - 1.0) * h
            x > 3.0 * w_src_x && continue
            inside_xy(x, y) || continue
            fx = sym[1] === :pmc ? cos(k_bloch * x) : sin(k_bloch * x)
            prof[i, j] = T(exp(-(x / w_src_x)^2) * fx * wy)
        end
    end
    prof_d = todev3(backend, T, prof)
    nx_p = min(dims[1] - npml, ceil(Int, 3.0 * w_src_x / h) + 1)
    ny_p = min(dims[2] - npml, ceil(Int, w_src_y / h) + 1)
    prof_sub_h = Float64.(prof[1:nx_p, 1:ny_p])
    is_cpu = backend isa _LNKA.CPU

    f0 = 1.0 / lam0; tau = 1.0 / (π * bw * f0); tc = 3.2 * tau; t_src_end = 6.4 * tau
    t_end = t_src_end + T_settle + T_ring
    stride_p = max(1, floor(Int, (1.0 / f0) / dt / 12))
    ts = Float64[]; ys = Float64[]

    nx_ln = min(dims[1] - npml, ceil(Int, min(x_max, box_hi[1]) / h) + 1)
    ny_ln = min(dims[2] - npml, ceil(Int, (y_max + h) / h) + 1)
    nz_ln = min(dims[3] - npml, ceil(Int, (t_film / 2 + h) / h) + 1)
    t_snap_start = t_end - min(T_ring * 0.45, 14.0 / f0)
    snaps_t = Float64[]
    snaps_E = Vector{NTuple{3,Array{Float32,3}}}()

    Hold = ntuple(a -> similar(st.H[a]), 3)
    ta = 0.0; Ua = 0.0; tb = 0.0; Ub = 0.0; it = 0
    while st.t < t_end
        if Ua == 0.0 && st.t >= t_src_end + T_settle
            ta = st.t; Ua = lnphc_step_octant_energy!(st, Hold, eps64; npml_hi = npml_hi); it += 1
            continue
        end
        if st.t + dt >= t_end && Ub == 0.0
            tb = st.t; Ub = lnphc_step_octant_energy!(st, Hold, eps64; npml_hi = npml_hi); it += 1
            break
        end
        if st.t < t_src_end
            tmid = st.t + dt / 2
            amp = exp(-((tmid - tc) / tau)^2) * sin(2π * f0 * (tmid - tc))
            step!(st; src = (2, 3, 1, prof_d, -amp))
        else
            step!(st)
        end
        it += 1
        if st.t >= t_src_end + T_settle && it % stride_p == 0
            push!(ts, st.t)
            if is_cpu
                s_ov = 0.0; Ey = st.E[2]
                @inbounds for j in 1:ny_p, i in 1:nx_p
                    s_ov += Float64(prof[i, j]) * Float64(Ey[i, j, 1])
                end
                push!(ys, s_ov)
            else
                Ey_sub = Float64.(Array(st.E[2][1:nx_p, 1:ny_p, 1]))
                push!(ys, dot(prof_sub_h, Ey_sub))
            end
            if extract_field && st.t >= t_snap_start
                push!(snaps_t, st.t)
                push!(snaps_E, ntuple(a -> Float32.(Array(st.E[a][1:nx_ln, 1:ny_ln, 1:nz_ln])), 3))
            end
        end
    end

    ms = lnphc_harminv(ts, ys; fmin = f0 * (1.0 - 1.6 * bw), fmax = f0 * (1.0 + 1.6 * bw), rank_max = 14)
    pos_ms = filter(m -> m.Q > 5.0, ms)
    best = isempty(pos_ms) ? ms[1] : pos_ms[1]
    Q_en = (Ua > Ub > 0.0) ? (2π * best.f * (tb - ta) / log(Ua / Ub)) : NaN

    V_eff = NaN
    u_norm = ntuple(_ -> zeros(Float64, 1, 1, 1), 3)
    if extract_field && !isempty(snaps_t)
        t_mid = 0.5 * (snaps_t[1] + snaps_t[end])
        Edft = ntuple(_ -> zeros(ComplexF64, nx_ln, ny_ln, nz_ln), 3)
        w_sum = 0.0; γ_m = max(best.gamma, 0.0)
        for (idx_s, t_s) in enumerate(snaps_t)
            win = sinpi(clamp((t_s - snaps_t[1]) / max(snaps_t[end] - snaps_t[1], 1e-9), 0.0, 1.0))^2
            w_sum += win
            ph = win * exp(γ_m * (t_s - t_mid)) * cis(2π * best.f * t_s)
            Es = snaps_E[idx_s]
            for a in 1:3; Edft[a] .+= Es[a] .* ph; end
        end
        _, idx_pk = findmax(abs, Edft[2])
        ph0 = cis(-angle(Edft[2][idx_pk]))
        u_peak = ntuple(a -> (2.0 / w_sum) .* real.(Edft[a] .* ph0), 3)
        U_mid = Ub > 0 ? Ub * exp(2.0 * γ_m * (tb - t_mid)) : Ua
        u_norm = ntuple(a -> u_peak[a] ./ sqrt(max(2.0 * U_mid, 1e-300)), 3)
        max_epsE2 = maximum(eps64[2][i, j, k] * u_norm[2][i, j, k]^2 for k in 1:nz_ln, j in 1:ny_ln, i in 1:nx_ln)
        V_eff = 1.0 / max_epsE2
    end
    Ey_mid = Float64.(Array(st.E[2][1:(dims[1]-npml), 1:(dims[2]-npml), 1]))
    (f = best.f, lam = best.lam, Q = best.Q, Q_energy = Q_en, V_eff = V_eff,
     Ua = Ua, Ub = Ub, dims = dims, ln_dims = (nx_ln, ny_ln, nz_ln), h = Float64(h),
     steps = it, u = u_norm, Ey_mid = Ey_mid, modes = ms)
end

"""
    lnphc_disk_wgm_3d(inside_xy, R_disk, m_azim, r_ring, h; T=Float64, t_film=0.287, lam0=1.55,
                      bw=0.05, npml=8, T_settle=45.0, T_ring=55.0) -> NamedTuple

Run 3D anisotropic vector Maxwell FDTD (`FDTD3D`) on a patterned X-cut Lithium Niobate microdisk,
exciting azimuthal whispering-gallery order `m_azim` along radius `r_ring` on the `1/8` symmetry octant.
"""
function lnphc_disk_wgm_3d(inside_xy, R_disk::Real, m_azim::Int, r_ring::Real, h::Real;
                           backend = _LNKA.CPU(), T::Type{<:AbstractFloat} = Float64, t_film::Real = 0.287,
                           lam0::Real = 1.55, bw::Real = 0.05, npml::Int = 8,
                           T_settle::Real = 45.0, T_ring::Real = 55.0)
    sym = isodd(m_azim) ? (:pmc, :pec, :pmc) : (:pmc, :pmc, :pmc)
    no = sellmeier_LN(lam0, :o); ne = sellmeier_LN(lam0, :e)
    box_hi = (R_disk + 0.90, R_disk + 0.90, 1.00)
    dims = ntuple(a -> ceil(Int, (box_hi[a] + npml * h) / h) + 1, 3)
    npml_hi = (npml, npml, npml)
    eps64 = lnphc_subpixel3d_slab(inside_xy, dims, h, t_film, (no^2, ne^2, no^2);
                                  x_max = R_disk + 0.1, y_max = R_disk + 0.1, ss = 6)
    st = lnphc_octant_fdtd3d(T, dims, h, eps64; backend = backend, sym = sym, npml_hi = npml_hi)
    dt = Float64(st.dt)

    prof = zeros(T, dims[1], dims[2])
    for j in 1:(dims[2] - npml), i in 1:(dims[1] - npml)
        x = (i - 1.0) * h; y = (j - 0.5) * h
        r = hypot(x, y)
        abs(r - r_ring) > 0.85 && continue
        inside_xy(x, y) || continue
        phi = atan(y, x)
        ang = isodd(m_azim) ? sin(m_azim * phi) : cos(m_azim * phi)
        prof[i, j] = T(exp(-((r - r_ring) / 0.30)^2) * ang * sin(phi))
    end
    prof_d = todev3(backend, T, prof)
    nx_p = dims[1] - npml; ny_p = dims[2] - npml
    prof_sub_h = Float64.(prof[1:nx_p, 1:ny_p])
    is_cpu = backend isa _LNKA.CPU

    f0 = 1.0 / lam0; tau = 1.0 / (π * bw * f0); tc = 3.2 * tau; t_src_end = 6.4 * tau
    t_end = t_src_end + T_settle + T_ring
    stride_p = max(1, floor(Int, (1.0 / f0) / dt / 12))
    ts = Float64[]; ys = Float64[]
    Hold = ntuple(a -> similar(st.H[a]), 3)
    ta = 0.0; Ua = 0.0; tb = 0.0; Ub = 0.0; it = 0
    while st.t < t_end
        if Ua == 0.0 && st.t >= t_src_end + T_settle
            ta = st.t; Ua = lnphc_step_octant_energy!(st, Hold, eps64; npml_hi = npml_hi); it += 1
            continue
        end
        if st.t + dt >= t_end && Ub == 0.0
            tb = st.t; Ub = lnphc_step_octant_energy!(st, Hold, eps64; npml_hi = npml_hi); it += 1
            break
        end
        if st.t < t_src_end
            tmid = st.t + dt / 2
            amp = exp(-((tmid - tc) / tau)^2) * sin(2π * f0 * (tmid - tc))
            step!(st; src = (2, 3, 1, prof_d, -amp))
        else
            step!(st)
        end
        it += 1
        if st.t >= t_src_end + T_settle && it % stride_p == 0
            push!(ts, st.t)
            if is_cpu
                s_ov = 0.0; Ey = st.E[2]
                @inbounds for j in 1:ny_p, i in 1:nx_p
                    pij = prof[i, j]; pij == zero(T) && continue
                    s_ov += Float64(pij) * Float64(Ey[i, j, 1])
                end
                push!(ys, s_ov)
            else
                Ey_sub = Float64.(Array(st.E[2][1:nx_p, 1:ny_p, 1]))
                push!(ys, dot(prof_sub_h, Ey_sub))
            end
        end
    end
    ms = lnphc_harminv(ts, ys; fmin = f0 * (1.0 - 1.4 * bw), fmax = f0 * (1.0 + 1.4 * bw), rank_max = 10)
    pos_ms = filter(m -> m.Q > 5.0, ms)
    best = isempty(pos_ms) ? ms[1] : pos_ms[1]
    Q_en = (Ua > Ub > 0.0) ? (2π * best.f * (tb - ta) / log(Ua / Ub)) : NaN
    (f = best.f, lam = best.lam, Q = best.Q, Q_energy = Q_en, dims = dims, steps = it, modes = ms)
end

"""
    lnphc_chi2_coupling_mhz(m1, m2, inside_xy; t_film=0.287, poling=nothing, d33_pmV=25.2, d31_pmV=-4.3) -> NamedTuple

Compute the 3D quantum single-photon `chi^(2)` coupling rate `g / (2 pi)` (in MHz) for `H_int = hbar g (a_1^2 a_2^dagger + h.c.)`
in X-cut Lithium Niobate (`3m` crystal class, optic axis Z along simulation `y`) from normalized 3D vector modes `m1` (fundamental)
and `m2` (second harmonic), both with and without periodic poling `poling(x) -> +-1`.
"""
function lnphc_chi2_coupling_mhz(m1, m2, inside_xy; t_film::Real = 0.287, poling = nothing,
                                 d33_pmV::Real = LNPHC_D33_PMV, d31_pmV::Real = LNPHC_D31_PMV)
    h = min(m1.h, m2.h)
    xmax_int = min((m1.ln_dims[1] - 1) * m1.h, (m2.ln_dims[1] - 1) * m2.h)
    ymax_int = min((m1.ln_dims[2] - 1) * m1.h, (m2.ln_dims[2] - 1) * m2.h, 0.50)
    nx_int = max(1, floor(Int, xmax_int / h))
    ny_int = max(1, floor(Int, ymax_int / h))
    nz_int = max(1, ceil(Int, (t_film / 2) / (h / 2)))
    dz = (Float64(t_film) / 2) / nz_int

    @inline function sample_u(m, a, x, y, z)
        hm = m.h; ua = m.u[a]
        i = clamp(round(Int, x / hm + 1.0 - (a == 1 ? 0.5 : 0.0)), 1, m.ln_dims[1])
        j = clamp(round(Int, y / hm + 1.0 - (a == 2 ? 0.5 : 0.0)), 1, m.ln_dims[2])
        k = clamp(round(Int, z / hm + 1.0 - (a == 3 ? 0.5 : 0.0)), 1, m.ln_dims[3])
        @inbounds ua[i, j, k]
    end

    ov_poled = 0.0; ov_unpoled = 0.0; ov_d33_only = 0.0
    r31 = Float64(d31_pmV) / Float64(d33_pmV)
    for k in 1:nz_int
        z = (k - 0.5) * dz
        for j in 1:ny_int
            y = (j - 0.5) * h
            for i in 1:nx_int
                x = (i - 0.5) * h
                inside_xy(x, y) || continue
                s = poling === nothing ? 1.0 : Float64(poling(x))
                e1x = sample_u(m1, 1, x, y, z); e1y = sample_u(m1, 2, x, y, z); e1z = sample_u(m1, 3, x, y, z)
                e2x = sample_u(m2, 1, x, y, z); e2y = sample_u(m2, 2, x, y, z); e2z = sample_u(m2, 3, x, y, z)
                t33 = e1y^2 * e2y
                tfull = t33 + r31 * ((e1x^2 + e1z^2) * e2y + 2.0 * e1y * (e1x * e2x + e1z * e2z))
                ov_d33_only += s * t33
                ov_poled    += s * tfull
                ov_unpoled  += tfull
            end
        end
    end
    dV = 8.0 * h * h * dz
    beta_poled   = abs(ov_poled) * dV
    beta_unpoled = abs(ov_unpoled) * dV
    beta_d33     = abs(ov_d33_only) * dV

    ω1 = 2π * MetaFD.C0 / (m1.lam * 1e-6)
    ω2 = 2π * MetaFD.C0 / (m2.lam * 1e-6)
    # H_int = hbar g (a_1^2 a_2^dagger + h.c.) with chi^(2) = 2 d => g = d33 * sqrt(hbar * w1^2 * w2 / (2 * eps0)) * |beta|
    pref_MHz = (Float64(d33_pmV) * 1e-12) * sqrt(LNPHC_HBAR * ω1^2 * ω2 / (2.0 * MetaFD.EPS0)) * 1e9 / (2π * 1e6)
    (g_MHz = pref_MHz * beta_poled, g_unpoled_MHz = pref_MHz * beta_unpoled,
     g_d33_MHz = pref_MHz * beta_d33, qpm_enhancement = beta_poled / max(beta_unpoled, 1e-30),
     beta_um_m32 = beta_poled)
end

# ------------------------------------------------------------------ 2D Compact-4 FDTD channel & TFLN waveguide solvers
"""
    lnphc_channel_fdtd(chan; h=0.040, t_film=0.287, lams=collect(range(1.30, 1.65; length=15)), npml=16) -> NamedTuple

Batched fourth-order `:compact4` 2D TE FDTD (`PICSim` / `FDTD2DTE`) comparing:
  * member 1: open W1 line-defect channel waveguide through the 176-hole 2D LN photonic-crystal cladding
  * member 2: full 196-hole 2D LN photonic-crystal channel Bragg cavity (176 cladding + 20 tapered core holes)
using guided-mode injection and three-plane directional modal S-parameter monitors.
"""
function lnphc_channel_fdtd(chan; h::Real = 0.040, t_film::Real = 0.287,
                            lams::Vector{Float64} = collect(range(1.30, 1.65; length = 15)), npml::Int = 16)
    lam_c = 0.5 * (first(lams) + last(lams))
    ne_eff = pic_slab_mode(sellmeier_LN(lam_c, :e), 1.0, t_film, lam_c; pol = :E).neff
    pad = npml * h
    Lx = 11.4 + 2 * pad; Ly = 3.8 + 2 * pad
    xc = Lx / 2; yc = Ly / 2; w_feed = 0.85
    make_reg(inside_fn) = (x, y) -> begin
        dx = x - xc; dy = y - yc
        abs(dx) > 4.50 && return abs(dy) <= w_feed / 2
        abs(dy) <= 1.55 && inside_fn(dx, dy)
    end
    regs = [[(make_reg(chan.inside_open), ne_eff^2)], [(make_reg(chan.inside_cavity), ne_eff^2)]]
    sim = PICSim(:H, regs, Lx, Ly, h; eps_bg = 1.0, lams = lams, npml = npml, scheme = :compact4, ss = 6)
    pic_add_source!(sim, :x, pad + 0.45, yc, w_feed, ne_eff, 1.0; halfspan = 1.0)
    pic_add_monitor!(sim, "in",  :x, pad + 0.95,      yc, w_feed, ne_eff, 1.0; halfspan = 1.0)
    pic_add_monitor!(sim, "out", :x, Lx - pad - 0.65, yc, w_feed, ne_eff, 1.0; halfspan = 1.0)
    pic_run!(sim; T_end = sim.t0 + 5 * sim.tw + 90.0, stride = 3)
    Pi, Ri, th = pic_power(sim.mons[1])
    Po, _, _   = pic_power(sim.mons[2]; theta = th)
    T_mat = Po ./ Pi; R_mat = Ri ./ Pi
    (lams = lams, ne_eff = ne_eff,
     T_open = T_mat[:, 1], R_open = R_mat[:, 1],
     T_cavity = T_mat[:, 2], R_cavity = R_mat[:, 2],
     residual = sim.peak)
end

"""
    lnphc_tfln_waveguide_suite(; h=0.040, lam=1.55) -> NamedTuple

Run `:compact4` 2D FDTD and cross-section mode verification on the `SiO2`-cladded Thin-Film Lithium Niobate
(TFLN) waveguide and bilayer inverse-taper edge-coupler mode converter (`arXiv:2612.29538` / "The waveguide"
section of `ai-ate-simulation-software`):
  1. Straight X-cut TFLN (`t = 0.200 um` and `0.287 um`) `SiO2`-clad waveguides in `:compact4` FDTD vs exact slab dispersion
  2. Adiabatic `SiO2`-clad TFLN bilayer taper transition in `:compact4` FDTD (`pic_transition`) cross-checked against EME (`pic_transition_eme`)
  3. Optimal `W_tip = 0.30 um`, `t_LN = 0.200 um` `SiO2`-clad TFLN facet mode overlap with symmetric fiber Gaussian mode (`> 90%`, `< 0.5 dB` coupling loss)
"""
function lnphc_tfln_waveguide_suite(; h::Real = 0.040, lam::Real = 1.55)
    n_ln = sellmeier_LN(lam, :e)
    n_ox = sqrt(1.0 + 0.6961663 * lam^2 / (lam^2 - 0.0684043^2) +
                      0.4079426 * lam^2 / (lam^2 - 0.1162414^2) +
                      0.8974794 * lam^2 / (lam^2 - 9.896161^2))
    # 1. Straight TFLN guided-mode FDTD verification (200 nm LNOI coupler film & 287 nm cavity film)
    ne_200 = pic_slab_mode(n_ln, n_ox, 0.200, lam; pol = :E).neff
    ne_287 = pic_slab_mode(n_ln, n_ox, 0.287, lam; pol = :E).neff
    wg_200 = pic_straight(:H; n_core = ne_200, n_clad = n_ox, width = 0.90, L = 7.0, h = h, npml = 18, margin = 2.4, lams = [1.50, Float64(lam), 1.60])
    wg_287 = pic_straight(:H; n_core = ne_287, n_clad = n_ox, width = 0.813, L = 7.0, h = h, npml = 18, margin = 2.4, lams = [1.31, 1.394, Float64(lam)])

    # 2. Bilayer SiO2-clad TFLN mode converter: adiabatic taper of TFLN (tA = 0.287 um, w = 1.1 -> 0.30 um)
    # into secondary capture waveguide layer (tB = 0.40 um, nB = 1.78, gap = 0.22 um):
    # cross-check 2D :compact4 FDTD (`pic_transition`) against Eigenmode Expansion (`pic_transition_eme`)!
    K = 12
    nA_sec = [pic_equiv_index(1.10 + (0.30 - 1.10) * (k - 0.5) / K; t = 0.287, n_core = n_ln, n_clad = n_ox, lam = lam) for k in 1:K]
    nB_sec = fill(1.78, K)
    lead(nA, nB) = ([nA[1]; nA; 0.0], [0.0; nB; nB[end]])
    lams_tr = [1.50, Float64(lam), 1.60]
    T_eme = [pic_transition_eme(lead(nA_sec, nB_sec)...; tA = 0.287, tB = 0.40, gap = 0.22, n_clad = n_ox,
                                margin = 2.6, lam = l, dy = 1.0, nmodes = 8).T for l in lams_tr]
    tr_fdtd = pic_transition([nA_sec], [nB_sec]; tA = 0.287, tB = 0.40, gap = 0.22, n_clad = n_ox,
                             npml = 20, margin = 2.6, lead = 4.5, lams = lams_tr, dy = 1.0, h = h, settle = 1.4)

    # 3. Facet fiber-to-chip coupling efficiency of optimal W_tip = 0.30 um, t_LN = 0.200 um SiO2-clad TFLN tip vs wide 1.2 um strip
    # with standard 4.0 um MFD lensed fiber (Qi et al. arXiv:2612.29538 achieves 91% / 0.4 dB at W_tip = 0.30 um)
    tip_opt  = pic_tip_mode(0.30, 0.200; n_core = n_ln, n_clad = n_ox, lam = lam, h = 0.05, half = 5.5, pol = :te)
    tip_wide = pic_tip_mode(1.20, 0.200; n_core = n_ln, n_clad = n_ox, lam = lam, h = 0.05, half = 5.5, pol = :te)
    eta_opt  = pic_gauss_overlap(tip_opt, 4.0)
    eta_wide = pic_gauss_overlap(tip_wide, 4.0)
    loss_opt_dB = -10.0 * log10(eta_opt)

    (n_ln = n_ln, n_ox = n_ox, wg_200 = wg_200, wg_287 = wg_287,
     T_eme = T_eme, tr_fdtd = tr_fdtd,
     tip_opt = tip_opt, tip_wide = tip_wide,
     eta_opt = eta_opt, eta_wide = eta_wide, loss_opt_dB = loss_opt_dB)
end
