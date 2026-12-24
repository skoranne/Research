# PICCAD: component-level CAD for photonic integrated circuits, on the 2D guided-mode FDTD of src/pic2d.jl.
# Add-on file (not part of the MetaFD module). A script does
#     using MetaFD; include("../src/fdtd2d_te.jl"); include("../src/pic2d.jl"); include("../src/pic_cad.jl")
#
# A component is a top-view layout (one core material in a cladding), a mode source on its input guide, three-plane
# modal monitors on its ports, and the figures of merit a designer asks for. The components here are the photonic
# studies of the Kronos gallery (kronosai.co/gallery):
#   pcad_yjunction   Silicon Y Junction Splitter: 13-width spline junction (Zhang et al. 2013), two S-bend arms
#   pcad_mmi         SOI Multimode Interference Splitter: 1 x 2, abrupt junctions, a batch over the box length
#   pcad_crossing    O-Band Cosine Waveguide Crossing: four cosine tapers into a centre square
#   pcad_ring        Heated Silicon Ring Tuning: all-pass ring, cold and heated in one batch
#   pcad_heat        steady heat conduction on the same grid (the heater of the ring study)
#
# Model. The layouts are solved in the chip plane with the quasi-TE polarisation (pol :H of pic2d.jl: E in the plane).
# For a slab of finite thickness the core index is the effective index of the TE0 slab mode (`pcad_core`): the
# effective-index method. It keeps the in-plane diffraction, interference and bend radiation and drops the light
# scattered out of the plane at abrupt junctions, so a loss it reports is a lower bound on the 3D loss. The ring
# studies of the gallery are planar (uniform through the depth) and use the bulk index: there the model is the same
# as the published one.
# Lengths in um, wavelengths in um, temperatures in K, heater power per unit depth in W/m.

const PCAD_N_SI_1550 = 3.478       # silicon at 1550 nm (the gallery study quotes 3.478)
const PCAD_N_SIO2_1550 = 1.444     # fused silica at 1550 nm
const PCAD_DNDT_SI = 1.8e-4        # thermo-optic coefficient of silicon at 1550 nm, 1/K
const PCAD_DNDT_SIO2 = 1.0e-5      # of silica
const PCAD_K_SI = 148.0            # thermal conductivity W/(m K) (the gallery study quotes 148 for silicon)
const PCAD_K_SIO2 = 1.38
const PCAD_K_TI = 21.9
"the 13 widths (um) of the Y junction of Zhang et al., Opt. Express 21, 1310 (2013), over a 2 um long taper"
const PCAD_ZHANG13 = [0.5, 0.5, 0.6, 0.7, 0.9, 1.26, 1.4, 1.4, 1.4, 1.4, 1.31, 1.2, 1.2]

"core index of the top-view model: TE0 slab mode of a silicon layer of thickness `t` in silica"
pcad_core(; t = 0.22, lam = 1.55, n_si = PCAD_N_SI_1550, n_ox = PCAD_N_SIO2_1550) = pic_slab_mode(n_si, n_ox, t, lam; pol = :E).neff

# ------------------------------------------------------------------ geometry helpers
"centre coordinate of a domain of length L that is a symmetry point of the field nodes of pic2d.jl for pol :H"
pcad_centre(L, h) = (round(Int, L / h) + 1) * h / 2

"""
    pcad_spline(v) -> f(t), t in [0, 1]

Natural cubic spline through the equally spaced values `v` (v[1] at t = 0, v[end] at t = 1).
"""
function pcad_spline(v::AbstractVector)
    n = length(v); n >= 3 || throw(ArgumentError("a spline needs at least 3 values"))
    # second derivatives M (natural: M_1 = M_n = 0) from the tridiagonal system M_{i-1} + 4 M_i + M_{i+1} = 6 d2 v_i
    a = fill(1.0, n - 2); b = fill(4.0, n - 2); c = fill(1.0, n - 2)
    d = [6.0 * (v[i-1] - 2v[i] + v[i+1]) for i in 2:n-1]
    for i in 2:n-2
        w = a[i] / b[i-1]; b[i] -= w * c[i-1]; d[i] -= w * d[i-1]
    end
    M = zeros(n)
    M[n-1] = d[n-2] / b[n-2]
    for i in n-3:-1:1
        M[i+1] = (d[i] - c[i] * M[i+2]) / b[i]
    end
    function f(t)
        u = clamp(t, 0.0, 1.0) * (n - 1); i = min(floor(Int, u) + 1, n - 1); s = u - (i - 1)
        (1 - s) * v[i] + s * v[i+1] + ((1 - s)^3 - (1 - s)) * M[i] / 6 + (s^3 - s) * M[i+1] / 6
    end
end

"width (um) of the cosine taper of the gallery crossing at distance `s` from its narrow end: w0 + (wc - w0)(1 - cos(pi s / Lt)) / 2"
pcad_cos_taper(s, w0, wc, Lt) = w0 + (wc - w0) * (1 - cos(π * clamp(s, 0.0, Lt) / Lt)) / 2

"""
    pcad_monitor!(sim, name, axis, at, centre, width, n_core, n_clad; halfspan)

`pic_add_monitor!` with the port width enlarged by one part in 1e9. The monitor of pic2d.jl weights a field node as
core or cladding by comparing its distance from the port centre with half the width. When a node lies exactly on
the core edge (0.5 um guides on a 20 nm grid do that), rounding decides, and can decide differently for two ports
that should be identical: the arms of a Y junction then differ by 0.6 % in power. With the nudge an edge node always
counts as core, at every port, so the choice cancels in every power ratio.

The three monitor planes separate the forward and backward mode from the phase advance between them, which must stay
away from pi. Four cells between planes (the default of pic2d.jl) is used while that phase is below 2.5 rad at the
shortest wavelength, two cells on coarser grids; a grid too coarse for two cells is refused.
"""
function pcad_monitor!(sim, name, axis, at, centre, width, n_core, n_clad; halfspan)
    phase(D) = 2π * n_core / minimum(sim.lams) * D * sim.h
    D = phase(4) <= 2.5 ? 4 : 2
    phase(D) <= 2.5 || throw(ArgumentError("grid too coarse for the port monitors: h = $(sim.h) um gives $(round(phase(2); digits = 2)) rad between planes"))
    pic_add_monitor!(sim, name, axis, at, centre, width * (1 + 1e-9), n_core, n_clad; halfspan = halfspan, spacing = D)
end

"wavelength of the minimum of y(x) near index i, from the parabola through the three points around it"
function pcad_parabola_min(x, y, i)
    (1 < i < length(x)) || return x[i]
    d1 = y[i] - y[i-1]; d2 = y[i+1] - y[i]
    abs(d2 - d1) < 1e-300 && return x[i]
    x[i] - (x[i+1] - x[i-1]) / 2 * (d1 + d2) / (2 * (d2 - d1))
end

# ------------------------------------------------------------------ Y junction
"""
    pcad_yjunction(; widths=PCAD_ZHANG13, Lj=2.0, wg=0.5, gap=0.2, sep=2.4, Ls=8.0, lams, h=0.02, ...) -> NamedTuple

1 x 2 splitter: an input guide `wg`, a junction of length `Lj` whose width is the cubic spline through `widths`, and
two arms that start `gap` apart and move to a centre spacing `sep` over cosine S-bends of length `Ls`; the arms run
on through the absorbing layer. Returns per wavelength the arm transmissions `T1`, `T2`, the arm losses in dB, the
excess loss `-10 log10(T1 + T2)`, the imbalance `|10 log10(T1 / T2)|` and the reflection `R`.
"""
function pcad_yjunction(; widths = PCAD_ZHANG13, Lj = 2.0, wg = 0.5, gap = 0.2, sep = 2.4, Ls = 8.0,
                        n_core = pcad_core(), n_clad = PCAD_N_SIO2_1550, lams = collect(1.50:0.01:1.60), h = 0.02,
                        npml::Int = 40, lead = 3.0, tail = 3.0, margin = 1.6, scheme = :compact4)
    abs(widths[end] - (2wg + gap)) < 1e-9 || throw(ArgumentError("the last junction width must equal 2 wg + gap"))
    pad = npml * h; Lx = 2pad + 2margin + sep + wg; Ly = 2pad + lead + Lj + Ls + tail; xc = pcad_centre(Lx, h)
    y0 = pad + lead; y1 = y0 + Lj
    wj = pcad_spline(widths); c0 = (wg + gap) / 2
    function inside(x, y)
        u = abs(x - xc)
        y <= y0 && return u <= wg / 2
        y <= y1 && return u <= wj((y - y0) / Lj) / 2
        c, f = pic_sbend(y, y1, Ls, c0, sep / 2 - c0)        # arm centre offset and horizontal width factor
        abs(u - c) <= wg / 2 * f
    end
    sim = PICSim(:H, [[(inside, n_core^2)]], Lx, Ly, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme)
    hs = min(1.2, sep / 2 - 0.05)
    pic_add_source!(sim, :y, pad + 0.8, xc, wg, n_core, n_clad; halfspan = 1.2)
    pcad_monitor!(sim, "in", :y, pad + 2.2, xc, wg, n_core, n_clad; halfspan = 1.2)
    pcad_monitor!(sim, "arm1", :y, Ly - pad - 1.2, xc - sep / 2, wg, n_core, n_clad; halfspan = hs)
    pcad_monitor!(sim, "arm2", :y, Ly - pad - 1.2, xc + sep / 2, wg, n_core, n_clad; halfspan = hs)
    ng = n_core^2 / pic_slab_mode(n_core, n_clad, wg, 1 / sim.f0; pol = :H).neff
    pic_run!(sim; T_end = sim.t0 + 5sim.tw + 1.3ng * Ly + 10)
    Pi, Ri, th = pic_power(sim.mons[1])
    P1, _, _ = pic_power(sim.mons[2]; theta = th); P2, _, _ = pic_power(sim.mons[3]; theta = th)
    T1 = (P1 ./ Pi)[:, 1]; T2 = (P2 ./ Pi)[:, 1]
    (lams = sim.lams, T1 = T1, T2 = T2, arm1_dB = -pic_dB.(T1), arm2_dB = -pic_dB.(T2), excess_dB = -pic_dB.(T1 .+ T2),
     imbalance_dB = abs.(pic_dB.(T1 ./ T2)), R = (Ri ./ Pi)[:, 1], residual = pic_residual(sim), n_core = n_core, sim = sim)
end

# ------------------------------------------------------------------ 1 x 2 MMI
"two-image length estimate of a symmetric 1 x 2 MMI, L = 3 L_pi / 8 with the beat length of the two lowest even-odd modes"
function pcad_mmi_estimate(W; n_core = pcad_core(), n_clad = PCAD_N_SIO2_1550, lam = 1.55)
    b0 = pic_slab_mode(n_core, n_clad, W, lam; pol = :H, m = 0).neff
    b1 = pic_slab_mode(n_core, n_clad, W, lam; pol = :H, m = 1).neff
    Lpi = lam / (2 * (b0 - b1))
    3Lpi / 8
end

"""
    pcad_mmi(Ls; W=3.0, wg=0.5, off=0.75, lams=[1.55], h=0.02, ...) -> NamedTuple

1 x 2 multimode-interference splitter with abrupt junctions: a centred input guide, a box of width `W`, two output
guides at `+-off`. `Ls` is a vector of box lengths solved as one batch (the output end is fixed, the input end
moves). `Tmult` lengthens the run. Returns matrices (wavelength, length): `T1`, `T2`, `excess_dB`, `imbalance_dB`, `R`, and `best`, the index
of the length with the lowest excess loss at the first wavelength.
"""
function pcad_mmi(Ls::AbstractVector; W = 3.0, wg = 0.5, off = 0.75, n_core = pcad_core(), n_clad = PCAD_N_SIO2_1550,
                  lams = [1.55], h = 0.02, npml::Int = 40, lead = 3.0, tail = 3.5, margin = 1.5, Tmult = 1.0, scheme = :compact4)
    off + wg / 2 <= W / 2 + 1e-9 || throw(ArgumentError("the output guides must lie inside the box width"))
    pad = npml * h; Lm = maximum(Ls); Lx = 2pad + 2margin + W; Ly = 2pad + lead + Lm + tail; xc = pcad_centre(Lx, h)
    yend = pad + lead + Lm
    regs = Vector{Any}[]
    for L in Ls
        ys = yend - L
        push!(regs, [((x, y) -> (u = abs(x - xc); y < ys ? u <= wg / 2 : y <= yend ? u <= W / 2 : abs(u - off) <= wg / 2), n_core^2)])
    end
    sim = PICSim(:H, regs, Lx, Ly, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme)
    hs = min(1.2, off - 0.02)
    pic_add_source!(sim, :y, pad + 0.8, xc, wg, n_core, n_clad; halfspan = 1.2)
    pcad_monitor!(sim, "in", :y, pad + 2.0, xc, wg, n_core, n_clad; halfspan = 1.2)
    pcad_monitor!(sim, "out1", :y, Ly - pad - 1.0, xc - off, wg, n_core, n_clad; halfspan = hs)
    pcad_monitor!(sim, "out2", :y, Ly - pad - 1.0, xc + off, wg, n_core, n_clad; halfspan = hs)
    # the box is a resonator in this lossless planar model (its end walls reflect what the outputs do not collect):
    # check `residual` and raise `Tmult` until the field has left
    pic_run!(sim; T_end = Tmult * (sim.t0 + 5sim.tw + 2.5n_core * Ly + 20))
    Pi, Ri, th = pic_power(sim.mons[1])
    P1, _, _ = pic_power(sim.mons[2]; theta = th); P2, _, _ = pic_power(sim.mons[3]; theta = th)
    T1 = P1 ./ Pi; T2 = P2 ./ Pi; ex = -pic_dB.(T1 .+ T2)
    (Ls = collect(Float64, Ls), lams = sim.lams, T1 = T1, T2 = T2, excess_dB = ex, imbalance_dB = abs.(pic_dB.(T1 ./ T2)),
     R = Ri ./ Pi, best = argmin(ex[1, :]), residual = pic_residual(sim), n_core = n_core, sim = sim)
end

# ------------------------------------------------------------------ cosine crossing
"""
    pcad_crossing(; w0=0.35, wc=1.1, Lt=5.3, half=7.8, lams, h=0.02, ...) -> NamedTuple

90-degree crossing of the gallery study: each of the four arms widens from `w0` to the centre square `wc` over a
cosine taper of length `Lt`; the box is `2 half` wide. Returns the through transmission `T`, the power into one side
arm `X`, the reflection `R`, and the losses in dB.
"""
function pcad_crossing(; w0 = 0.35, wc = 1.1, Lt = 5.3, half = 7.8, t_si = 0.161, lam0 = 1.31,
                       n_core = pic_slab_mode(PIC_N_SI, PIC_N_SIO2, t_si, lam0; pol = :E).neff, n_clad = PIC_N_SIO2,
                       lams = collect(1.26:0.01:1.36), h = 0.02, npml::Int = 40, scheme = :compact4)
    half >= wc / 2 + Lt + 1.5 || throw(ArgumentError("the box is too small for the tapers and the monitors"))
    pad = npml * h; L = 2pad + 2half; c = pcad_centre(L, h)
    hw(d) = (d = abs(d); d <= wc / 2 ? wc / 2 : pcad_cos_taper(Lt - (d - wc / 2), w0, wc, Lt) / 2)
    inside(x, y) = abs(x - c) <= hw(y - c) || abs(y - c) <= hw(x - c)
    sim = PICSim(:H, [[(inside, n_core^2)]], L, L, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme)
    hs = 1.4
    pic_add_source!(sim, :y, c - half + 0.7, c, w0, n_core, n_clad; halfspan = hs)
    pcad_monitor!(sim, "in", :y, c - half + 1.5, c, w0, n_core, n_clad; halfspan = hs)
    pcad_monitor!(sim, "through", :y, c + half - 1.1, c, w0, n_core, n_clad; halfspan = hs)
    pcad_monitor!(sim, "side", :x, c + half - 1.1, c, w0, n_core, n_clad; halfspan = hs)
    ng = n_core^2 / pic_slab_mode(n_core, n_clad, w0, 1 / sim.f0; pol = :H).neff
    pic_run!(sim; T_end = sim.t0 + 5sim.tw + 1.5ng * L + 10)
    Pi, Ri, th = pic_power(sim.mons[1])
    Pt, _, _ = pic_power(sim.mons[2]; theta = th); Ps, _, _ = pic_power(sim.mons[3]; theta = th)
    T = (Pt ./ Pi)[:, 1]; X = (Ps ./ Pi)[:, 1]
    (lams = sim.lams, T = T, X = X, R = (Ri ./ Pi)[:, 1], loss_dB = -pic_dB.(T), xtalk_dB = pic_dB.(X),
     residual = pic_residual(sim), n_core = n_core, sim = sim)
end

# ------------------------------------------------------------------ heat conduction
"""
    pcad_heat(k, q; Tb=300.0, tol=1e-9, maxit=20000) -> (T, iterations, residual)

Steady conduction  -div(k grad T) = q  on a uniform 2D grid with the temperature `Tb` held on the outer ring of
cells. `k` is the conductivity per cell (W/(m K)) and `q` the heat put into each cell per unit depth (W/m). Finite
volumes with harmonic-mean face conductivities, solved by conjugate gradients with a diagonal preconditioner. The
cell size does not enter: in 2D the conductance of a face between two square cells is the conductivity itself.
"""
function pcad_heat(k::AbstractMatrix, q::AbstractMatrix; Tb = 300.0, tol = 1e-9, maxit::Int = 20000)
    nx, ny = size(k); size(q) == (nx, ny) || throw(DimensionMismatch("k and q must have the same size"))
    kx = [2k[i, j] * k[i+1, j] / (k[i, j] + k[i+1, j]) for i in 1:nx-1, j in 1:ny]      # face between (i, j) and (i+1, j)
    ky = [2k[i, j] * k[i, j+1] / (k[i, j] + k[i, j+1]) for i in 1:nx, j in 1:ny-1]
    inner(i, j) = 1 < i < nx && 1 < j < ny
    function A!(out, u)             # u is the temperature rise, zero on the boundary ring
        fill!(out, 0.0)
        Threads.@threads for j in 2:ny-1
            @inbounds for i in 2:nx-1
                out[i, j] = kx[i-1, j] * (u[i, j] - u[i-1, j]) + kx[i, j] * (u[i, j] - u[i+1, j]) +
                            ky[i, j-1] * (u[i, j] - u[i, j-1]) + ky[i, j] * (u[i, j] - u[i, j+1])
            end
        end
        out
    end
    b = [inner(i, j) ? Float64(q[i, j]) : 0.0 for i in 1:nx, j in 1:ny]
    dg = [inner(i, j) ? kx[i-1, j] + kx[i, j] + ky[i, j-1] + ky[i, j] : 1.0 for i in 1:nx, j in 1:ny]
    u = zeros(nx, ny); r = copy(b); z = r ./ dg; p = copy(z); Ap = similar(u)
    rz = sum(r .* z); bn = sqrt(sum(abs2, b)); it = 0
    bn == 0 && return fill(Float64(Tb), nx, ny), 0, 0.0
    while it < maxit && sqrt(sum(abs2, r)) > tol * bn
        A!(Ap, p)
        α = rz / sum(p .* Ap)
        u .+= α .* p; r .-= α .* Ap
        z .= r ./ dg
        rz2 = sum(r .* z); p .= z .+ (rz2 / rz) .* p; rz = rz2; it += 1
    end
    u .+ Tb, it, sqrt(sum(abs2, r)) / bn
end

# ------------------------------------------------------------------ ring resonator, cold and heated
"resonance wavelengths of a through spectrum: local minima below `depth`, refined by a parabola"
function pcad_resonances(lams, T; depth = 0.7)
    out = Float64[]
    for i in 2:length(T)-1
        T[i] < depth && T[i] <= T[i-1] && T[i] < T[i+1] && push!(out, pcad_parabola_min(lams, T, i))
    end
    out
end

"""
    pcad_ring_estimate(dT; w, n_core, n_clad, lam, dndt_core, dndt_clad) -> (shift_um, n_g, dneff_dT)

First-order thermal shift of a resonance at `lam` for a uniform temperature rise `dT` of a straight guide of width
`w`: d lam = lam (d n_eff / dT) dT / n_g, with n_eff and the group index n_g of the slab mode (constant material
indices, as the gallery study assumes).
"""
function pcad_ring_estimate(dT; w = 0.45, n_core = PCAD_N_SI_1550, n_clad = PCAD_N_SIO2_1550, lam = 1.55,
                            dndt_core = PCAD_DNDT_SI, dndt_clad = PCAD_DNDT_SIO2)
    ne(l, a = 0.0, b = 0.0) = pic_slab_mode(n_core + a, n_clad + b, w, l; pol = :H).neff
    dl = 1e-4
    ng = ne(lam) - lam * (ne(lam + dl) - ne(lam - dl)) / (2dl)
    dn = (ne(lam, dndt_core, dndt_clad) - ne(lam)) / 1.0            # per kelvin (the coefficients are per kelvin)
    lam * dn * dT / ng, ng, dn
end

"""
    pcad_ring(; R=2.0, w=0.45, gap=0.08, heater=1500.0, r_heater=1.0, sink=2.0, lams, h=0.025, ...) -> NamedTuple

All-pass ring of the gallery study "Heated Silicon Ring Tuning", planar (bulk indices): a bus along y and a ring of
centre-line radius `R`. Batch member 1 is cold; member 2 has the index raised by the thermo-optic coefficients times
the temperature rise of `pcad_heat`, for a disc heater of radius `r_heater` at the ring centre that puts `heater`
W/m into the plane, with 300 K held `sink` um outside the optical grid. `heater = 0` solves the cold ring only.
Returns the through spectra `T` (wavelength, member), the resonances, the shift of the resonance nearest `lam0`,
the mean and largest temperature rise of the ring, and the first-order estimate of the shift.
"""
function pcad_ring(; R = 2.0, w = 0.45, gap = 0.08, n_core = PCAD_N_SI_1550, n_clad = PCAD_N_SIO2_1550, heater = 1500.0,
                   r_heater = 1.0, sink = 2.0, lam0 = 1.555, lams = collect(1.50:0.0005:1.60), h = 0.025, npml::Int = 40,
                   margin = 1.5, lead = 2.5, Tmult = 1.0, k_core = PCAD_K_SI, k_clad = PCAD_K_SIO2, k_heater = PCAD_K_TI,
                   dndt_core = PCAD_DNDT_SI, dndt_clad = PCAD_DNDT_SIO2, scheme = :compact4)
    r_heater < R - w / 2 || throw(ArgumentError("the heater disc must lie inside the ring"))
    pad = npml * h
    xb = pad + margin + w / 2; xr = xb + w + gap + R                       # bus centre, ring centre
    Lx = xr + R + w / 2 + margin + pad; Ly = 2pad + 2lead + 2R + w; yr = Ly / 2
    inring(x, y) = abs(hypot(x - xr, y - yr) - R) <= w / 2
    inside(x, y) = abs(x - xb) <= w / 2 || inring(x, y)
    hot = heater > 0
    sim = PICSim(:H, [[(inside, n_core^2)] for _ in 1:(hot ? 2 : 1)], Lx, Ly, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme)
    dTmean = 0.0; dTmax = 0.0; Tmap = nothing; cg = (0, 0.0)
    if hot
        # heat problem on the optical grid extended by the sink distance (cell centres at (i - 1/2) h)
        ns = round(Int, sink / h); nx = sim.nx + 2ns; ny = sim.ny + 2ns
        cx(i) = (i - ns - 0.5) * h; cy(j) = (j - ns - 0.5) * h
        inheat(x, y) = hypot(x - xr, y - yr) <= r_heater
        kmap = [inheat(cx(i), cy(j)) ? k_heater : (abs(cx(i) - xb) <= w / 2 || inring(cx(i), cy(j))) ? k_core : k_clad for i in 1:nx, j in 1:ny]
        nh = count(inheat(cx(i), cy(j)) for i in 1:nx, j in 1:ny)
        q = [inheat(cx(i), cy(j)) ? heater / nh : 0.0 for i in 1:nx, j in 1:ny]
        Tfull, its, res = pcad_heat(kmap, q); cg = (its, res)
        dT = Tfull[ns+1:ns+sim.nx, ns+1:ns+sim.ny] .- 300.0
        ringT = [dT[i, j] for i in 1:sim.nx, j in 1:sim.ny if inring((i - 0.5) * h, (j - 0.5) * h)]
        dTmean = sum(ringT) / length(ringT); dTmax = maximum(ringT); Tmap = dT
        # heated member: scale the permittivity cell by cell, (1 + dn/n)^2 with the coefficient of the local material
        st = sim.st; mid = (n_core^2 + n_clad^2) / 2
        for arr in (st.einfx, st.einfy)            # Ex and Ey nodes sit half a cell from the centres: the temperature of cell (i, j) is used
            a = Array(arr)
            for j in 1:sim.ny, i in 1:sim.nx
                core = a[i, j, 2] > mid
                dn = (core ? dndt_core : dndt_clad) * dT[i, j]
                a[i, j, 2] *= (1 + dn / (core ? n_core : n_clad))^2
            end
            copyto!(arr, a)
        end
    end
    pic_add_source!(sim, :y, pad + 0.6, xb, w, n_core, n_clad; halfspan = min(margin, 1.2))
    pcad_monitor!(sim, "in", :y, pad + 1.5, xb, w, n_core, n_clad; halfspan = min(margin, 1.0))
    pcad_monitor!(sim, "out", :y, Ly - pad - 1.0, xb, w, n_core, n_clad; halfspan = min(margin, 1.0))
    # the ring must ring down: run until the field has decayed
    T_end = Tmult * (sim.t0 + 5sim.tw + 1500.0)
    pic_run!(sim; T_end = T_end)
    Pi, _, th = pic_power(sim.mons[1]); Po, _, _ = pic_power(sim.mons[2]; theta = th)
    # the input monitor also sees light that returns through the ring only as backward power, so Pi is the incident power
    T = Po ./ Pi
    res = [pcad_resonances(sim.lams, T[:, k]) for k in 1:sim.nb]
    near(v) = isempty(v) ? NaN : v[argmin(abs.(v .- lam0))]
    lc = near(res[1]); lh = hot ? near(filter(x -> x >= lc - 1e-4, res[2])) : NaN
    est = hot ? pcad_ring_estimate(dTmean; w = w, n_core = n_core, n_clad = n_clad, lam = lc, dndt_core = dndt_core, dndt_clad = dndt_clad) : (NaN, NaN, NaN)
    (lams = sim.lams, T = T, resonances = res, lam_cold = lc, lam_hot = lh, shift_nm = 1e3 * (lh - lc), dT_mean = dTmean,
     dT_max = dTmax, Tmap = Tmap, estimate_nm = 1e3 * est[1], n_g = est[2], cg = cg, residual = pic_residual(sim), sim = sim)
end
