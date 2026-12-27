# PIC2D: 2D FDTD of photonic-integrated-circuit building blocks with guided-mode sources and modal S-parameters.
# Add-on file (not part of the MetaFD module). A script does
#     using MetaFD; include("../src/fdtd2d_te.jl"); include("../src/pic2d.jl")
# It drives the two existing 2D solvers unchanged:
#   pol = :E  -> FDTD2D   (src/fdtd2d.jl, Ez out of plane)   e.g. side view of a layer stack, TE slab modes
#   pol = :H  -> FDTD2DTE (src/fdtd2d_te.jl, Hz out of plane) e.g. top view (effective-index model) of quasi-TE strips
# Units: um, c = 1, f = 1/lambda, fields ~ e^{-i w t}.
#
# Method. The out-of-plane field F (Ez or Hz) is the only field used:
#   source : F += dt g(t) phi(u) on one grid line across a waveguide (phi = analytic slab-mode profile); it launches
#            the mode in both directions, the backward part leaves through the CPML;
#   monitor: on three parallel grid lines (spacing D cells) the modal coefficient c_p(w) = <F, phi>_w is accumulated
#            as a running DFT (weight 1 for pol :E, 1/eps for pol :H: the slab-mode orthogonality relations). With
#            c_p = A e^{i th p} + B e^{-i th p}:  cos th = (c_1 + c_3) / (2 c_2),  A = (c_3 - c_2 e^{-i th}) / (2i sin th),
#            B = c_2 - A, which separates the forward and backward mode amplitudes and measures the numerical
#            propagation constant th / (D h) without any reference run.
#   power  : |A|^2 neff sum(phi^2 weight) h, so ratios between ports of different width are flux ratios.
using KernelAbstractions, LinearAlgebra, Printf

# ------------------------------------------------------------------ slab modes
"""
    pic_slab_mode(n1, n2, w, lam; pol, m=0) -> (neff, profile(u))

Guided mode m of a symmetric slab (core index n1, width w, cladding n2). `pol = :E`: E parallel to the interfaces
(TE slab mode, kappa w = m pi + 2 atan(gamma/kappa)); `pol = :H`: H parallel to the interfaces (TM slab mode,
gamma/kappa multiplied by n1^2/n2^2). `profile(u)` is that parallel field, u measured from the core centre.
`neff` is NaN (and the profile zero) when the mode is cut off.
"""
function pic_slab_mode(n1, n2, w, lam; pol::Symbol, m::Int = 0)
    pol in (:E, :H) || throw(ArgumentError("pol must be :E or :H"))
    k0 = 2π / lam
    kap(ne) = k0 * sqrt(n1^2 - ne^2); gam(ne) = k0 * sqrt(ne^2 - n2^2)
    g(ne) = kap(ne) * w - m * π - 2atan((pol == :E ? 1.0 : n1^2 / n2^2) * gam(ne) / kap(ne))
    lo = n2 * (1 + 1e-13); hi = n1 * (1 - 1e-13)
    g(lo) > 0 || return (neff = NaN, profile = u -> 0.0)
    for _ in 1:200
        mid = (lo + hi) / 2
        g(mid) > 0 ? (lo = mid) : (hi = mid)
    end
    ne = (lo + hi) / 2; κ = kap(ne); γ = gam(ne)
    prof(u) = abs(u) <= w / 2 ? cos(κ * u - m * π / 2) :
              cos(κ * sign(u) * w / 2 - m * π / 2) * exp(-γ * (abs(u) - w / 2))
    (neff = ne, profile = prof)
end

# ------------------------------------------------------------------ rasterisation
"""
    pic_fill(inside, xs, ys, h; ss=8) -> (w, n1sq, n2sq)

Fill fraction of the h x h cell around every node (xs[i], ys[j]) for the region `inside(x, y)`, by ss x ss
supersampling of the cells whose centre and corners disagree, and the squared x / y components of the interface
normal (cell centre -> centroid of the inside part) of partially filled cells.
"""
function pic_fill(inside, xs::AbstractVector, ys::AbstractVector, h; ss::Int = 8)
    nx = length(xs); ny = length(ys)
    w = zeros(nx, ny); n1 = zeros(nx, ny); n2 = zeros(nx, ny)
    Threads.@threads for j in 1:ny
        y = ys[j]
        for i in 1:nx
            x = xs[i]; c0 = inside(x, y)::Bool; q = h / 2
            if inside(x - q, y - q) == c0 && inside(x + q, y - q) == c0 && inside(x - q, y + q) == c0 && inside(x + q, y + q) == c0
                w[i, j] = c0; continue
            end
            c = 0; sx = 0.0; sy = 0.0
            for b in 1:ss, a in 1:ss
                u = (a - 0.5) / ss - 0.5; v = (b - 0.5) / ss - 0.5
                if inside(x + u * h, y + v * h)
                    c += 1; sx += u; sy += v
                end
            end
            w[i, j] = c / ss^2
            if 0 < c < ss^2
                nr = hypot(sx, sy)
                nr > 0 && (n1[i, j] = (sx / nr)^2; n2[i, j] = (sy / nr)^2)
            end
        end
    end
    w, n1, n2
end

"Kottke-type diagonal average for an E component with squared normal component nn: 1/eps = nn/harm + (1-nn)/arith."
function pic_eps_inplane(w, nn, ec, eb)
    ar = w * ec + (1 - w) * eb; ha = 1 / (w / ec + (1 - w) / eb)
    1 / (nn / ha + (1 - nn) / ar)
end

# ------------------------------------------------------------------ simulation object
struct PICSource
    axis::Symbol                 # :y = line of constant j (mode travels along y), :x = line of constant i
    idx::Int
    prof::Matrix{Float64}        # (transverse nodes, nb)
end
mutable struct PICMonitor
    name::String
    axis::Symbol
    idx::NTuple{3,Int}
    rng::UnitRange{Int}
    wprof::Array{Float64,3}      # (transverse, nf, nb): phi * weight * h / sum(phi^2 weight h)
    pnorm::Matrix{Float64}       # (nf, nb): neff * sum(phi^2 weight) h
    neff::Matrix{Float64}        # analytic slab neff (nf, nb)
    A::Array{ComplexF64,3}       # (3, nf, nb) running DFT of the modal coefficient
end
mutable struct PICSim
    pol::Symbol
    st::Any
    h::Float64
    nx::Int; ny::Int; nb::Int
    lams::Vector{Float64}
    f0::Float64; tw::Float64; t0::Float64
    srcs::Vector{PICSource}
    mons::Vector{PICMonitor}
    peak::Float64
end
pic_field(sim::PICSim) = sim.pol == :E ? sim.st.Ez : sim.st.Hz
"Coordinates of the out-of-plane field nodes."
pic_xs(sim::PICSim) = sim.pol == :E ? [(i - 1) * sim.h for i in 1:sim.nx] : [(i - 0.5) * sim.h for i in 1:sim.nx]
pic_ys(sim::PICSim) = sim.pol == :E ? [(j - 1) * sim.h for j in 1:sim.ny] : [(j - 0.5) * sim.h for j in 1:sim.ny]

"""
    PICSim(pol, regions, Lx, Ly, h; eps_bg, lams, npml=40, scheme=:compact4, tw=nothing, ss=8)

`regions` is a vector over batch members; each member is a vector of `(inside(x, y), eps)` pairs (non-overlapping)
embedded in `eps_bg`. Interfaces are sub-pixel averaged: area average for pol :E; for pol :H the diagonal
anisotropic average per E component (only one region material per member is supported for pol :H).
`lams`: wavelengths (um) of the S-parameters; the source pulse is centred on their mean frequency.
"""
function PICSim(pol::Symbol, regions::Vector, Lx, Ly, h; eps_bg, lams, npml::Int = 40, scheme = :compact4,
                tw = nothing, ss::Int = 8, T = Float64, backend = CPU())
    nx = round(Int, Lx / h) + 1; ny = round(Int, Ly / h) + 1; nb = length(regions)
    lams = collect(Float64, lams); fs = 1 ./ lams
    f0 = (maximum(fs) + minimum(fs)) / 2
    df = max((maximum(fs) - minimum(fs)) / 2, 0.02 * f0)
    tw = tw === nothing ? 0.35 / (π * df) : tw             # spectral amplitude exp(-0.35^2) = 0.88 at the band edges
    if pol == :E
        xs = [(i - 1) * h for i in 1:nx]; ys = [(j - 1) * h for j in 1:ny]
        eps = fill(Float64(eps_bg), nx, ny, nb)
        for (k, regs) in enumerate(regions), (ins, e) in regs
            w, _, _ = pic_fill(ins, xs, ys, h; ss = ss)
            @views eps[:, :, k] .+= w .* (e - eps_bg)
        end
        st = FDTD2D(backend, T, eps, h; scheme = scheme, periodic_x = false, npml_x = npml, npml_y = npml)
    elseif pol == :H
        ex = fill(Float64(eps_bg), nx, ny, nb); ey = fill(Float64(eps_bg), nx, ny, nb)
        for (k, regs) in enumerate(regions)
            length(regs) <= 1 || throw(ArgumentError("pol :H supports one region material per batch member"))
            for (ins, e) in regs
                w, n1, _ = pic_fill(ins, [(i - 0.5) * h for i in 1:nx], [(j - 1) * h for j in 1:ny], h; ss = ss)
                @views ex[:, :, k] .= pic_eps_inplane.(w, n1, e, eps_bg)
                w, _, n2 = pic_fill(ins, [(i - 1) * h for i in 1:nx], [(j - 0.5) * h for j in 1:ny], h; ss = ss)
                @views ey[:, :, k] .= pic_eps_inplane.(w, n2, e, eps_bg)
            end
        end
        z = zeros(nx, ny, nb)
        st = FDTD2DTE(backend, T, h, ex, ey, z, copy(z), Material(eps_inf = 1.0), fill(Float64(eps_bg), nb);
                      scheme = scheme, npml = npml, amp = 0.0, t0 = 0.0, tw = 1.0)
    else
        throw(ArgumentError("pol must be :E or :H"))
    end
    PICSim(pol, st, h, nx, ny, nb, lams, f0, tw, 4.5tw, PICSource[], PICMonitor[], 0.0)
end

"Nearest field-node index to coordinate v along an axis."
pic_index(sim::PICSim, v) = sim.pol == :E ? round(Int, v / sim.h) + 1 : round(Int, v / sim.h + 0.5)

"""
    pic_port_profile(sim, axis, centre, width, n_core, n_clad, lam; halfspan) -> (rng, phi, weight, neff)

Slab-mode profile on the field nodes of a line across a waveguide whose axis is `axis`; `centre` is a vector
(per batch member) of the transverse coordinate of the core centre, `width` a scalar or a vector.
"""
function pic_port_profile(sim::PICSim, axis::Symbol, centre, width, n_core, n_clad, lam; halfspan)
    us = axis == :y ? pic_xs(sim) : pic_ys(sim)
    c = centre isa Number ? fill(Float64(centre), sim.nb) : collect(Float64, centre)
    wd = width isa Number ? fill(Float64(width), sim.nb) : collect(Float64, width)
    lo = max(pic_index(sim, minimum(c) - halfspan), 2); hi = min(pic_index(sim, maximum(c) + halfspan), length(us) - 1)
    rng = lo:hi
    phi = zeros(length(rng), sim.nb); wt = ones(length(rng), sim.nb); ne = zeros(sim.nb)
    for k in 1:sim.nb
        md = pic_slab_mode(n_core, n_clad, wd[k], lam; pol = sim.pol)
        isnan(md.neff) && error("port mode is cut off (width $(wd[k]), lambda $lam)")
        ne[k] = md.neff
        for (t, i) in enumerate(rng)
            u = us[i] - c[k]
            abs(u) <= halfspan || continue
            phi[t, k] = md.profile(u)
            if sim.pol == :H
                f_in = max(min(u + sim.h / 2, wd[k] / 2) - max(u - sim.h / 2, -wd[k] / 2), 0.0) / sim.h
                wt[t, k] = f_in / n_core^2 + (1.0 - f_in) / n_clad^2
            end
        end
    end
    rng, phi, wt, ne
end

"Add a mode source on the line `at` (coordinate along `axis`) for a waveguide centred at `centre`."
function pic_add_source!(sim::PICSim, axis::Symbol, at, centre, width, n_core, n_clad; halfspan = 1.2)
    us = axis == :y ? pic_xs(sim) : pic_ys(sim)
    rng, phi, _, _ = pic_port_profile(sim, axis, centre, width, n_core, n_clad, 1 / sim.f0; halfspan = halfspan)
    prof = zeros(length(us), sim.nb); prof[rng, :] .= phi
    push!(sim.srcs, PICSource(axis, pic_index(sim, at), prof)); sim
end

"Add a three-plane mode monitor centred on the line `at`; `spacing` cells between the planes."
function pic_add_monitor!(sim::PICSim, name, axis::Symbol, at, centre, width, n_core, n_clad; halfspan = 1.2, spacing::Int = 4)
    nf = length(sim.lams); j0 = pic_index(sim, at)
    local rng
    wp = nothing; pn = zeros(nf, sim.nb); ne = zeros(nf, sim.nb)
    for (f, lam) in enumerate(sim.lams)
        rng, phi, wt, n = pic_port_profile(sim, axis, centre, width, n_core, n_clad, lam; halfspan = halfspan)
        wp === nothing && (wp = zeros(length(rng), nf, sim.nb))
        for k in 1:sim.nb
            nrm = sum(abs2.(phi[:, k]) .* wt[:, k]) * sim.h
            wp[:, f, k] .= phi[:, k] .* wt[:, k] .* sim.h ./ nrm
            pn[f, k] = n[k] * nrm; ne[f, k] = n[k]
        end
    end
    push!(sim.mons, PICMonitor(String(name), axis, (j0 - spacing, j0, j0 + spacing), rng, wp, pn, ne,
                               zeros(ComplexF64, 3, nf, sim.nb)))
    sim
end

pic_pulse(sim::PICSim, t) = exp(-((t - sim.t0) / sim.tw)^2) * sin(2π * sim.f0 * (t - sim.t0))

function pic_accumulate!(m::PICMonitor, F, ω, t, wgt)
    nf = size(m.wprof, 2); nb = size(m.wprof, 3)
    for k in 1:nb, p in 1:3
        line = m.axis == :y ? view(F, m.rng, m.idx[p], k) : view(F, m.idx[p], m.rng, k)
        for f in 1:nf
            c = 0.0
            wv = view(m.wprof, :, f, k)
            @inbounds @simd for i in eachindex(wv)
                c += wv[i] * line[i]
            end
            m.A[p, f, k] += c * cis(ω[f] * t) * wgt
        end
    end
end

"""
    pic_run!(sim; T_end, stride=4) -> sim

Time-step to T_end (um of c t). Sources are added after every step; monitors accumulate every `stride` steps.
`sim.peak` records the largest |F| seen and the return value of `pic_residual(sim)` the final max |F| / peak.
"""
function pic_run!(sim::PICSim; T_end, stride::Int = 4, progress::Int = 0)
    st = sim.st; F = pic_field(sim); dt = Float64(st.dt); ω = 2π ./ sim.lams
    nsteps = ceil(Int, T_end / dt)
    for n in 1:nsteps
        sim.pol == :E ? step!(st) : te_step!(st)
        g = dt * pic_pulse(sim, st.t)
        if abs(g) > 1e-30
            for s in sim.srcs
                s.axis == :y ? (@views F[:, s.idx, :] .+= g .* s.prof) : (@views F[s.idx, :, :] .+= g .* s.prof)
            end
        end
        if n % stride == 0
            for m in sim.mons; pic_accumulate!(m, F, ω, st.t, stride * dt); end
        end
        if n % 200 == 0
            sim.peak = max(sim.peak, maximum(abs, F))
            progress > 0 && n % progress == 0 && @printf("    step %d / %d  max|F| = %.3e\n", n, nsteps, maximum(abs, F))
        end
    end
    sim
end
"Final field level relative to the peak (how completely the pulse has left the domain)."
pic_residual(sim::PICSim) = maximum(abs, pic_field(sim)) / max(sim.peak, 1e-300)

"""
    pic_modal(m; theta=nothing) -> (Aplus, Aminus, theta), each (nf, nb)

Amplitudes of the mode travelling towards +axis / -axis at the middle plane. `theta` (phase advance between
planes) is measured from the monitor itself unless given (pass the value of a strongly excited port of the same
waveguide to decompose a weak port).
"""
function pic_modal(m::PICMonitor; theta = nothing)
    c1 = m.A[1, :, :]; c2 = m.A[2, :, :]; c3 = m.A[3, :, :]
    th = theta === nothing ? real.(acos.(complex.((c1 .+ c3) ./ (2 .* c2)))) : theta
    Ap = (c3 .- c2 .* cis.(-th)) ./ (2im .* sin.(th))
    Ap, c2 .- Ap, th
end
"Modal power travelling towards +axis and -axis, (nf, nb) each."
function pic_power(m::PICMonitor; theta = nothing)
    Ap, Am, th = pic_modal(m; theta = theta)
    abs2.(Ap) .* m.pnorm, abs2.(Am) .* m.pnorm, th
end
"Numerical effective index measured by a monitor: theta / (k0 D h)."
pic_neff_measured(sim::PICSim, m::PICMonitor) = pic_modal(m)[3] ./ ((2π ./ sim.lams) .* ((m.idx[2] - m.idx[1]) * sim.h))

pic_dB(x) = 10 * log10(max(x, 1e-300))

# ------------------------------------------------------------------ components
const PIC_N_SI = 3.5035        # Si at 1310 nm
const PIC_N_SIO2 = 1.4468      # SiO2 at 1310 nm
const PIC_N_SIN = 1.995        # stoichiometric Si3N4 at 1310 nm
const PIC_OBAND = [1.271, 1.291, 1.311, 1.331]    # CWDM4 grid (um)

"Effective index of the TE0 mode of a 220 nm Si slab in SiO2 at 1310 nm: the core index of the top-view model."
pic_soi_core(; t = 0.22, lam = 1.31) = pic_slab_mode(PIC_N_SI, PIC_N_SIO2, t, lam; pol = :E).neff
"Effective index of the TM0 mode of the same slab: the core index of the top-view model of quasi-TM strips (pol :E)."
pic_soi_core_tm(; t = 0.22, lam = 1.31) = pic_slab_mode(PIC_N_SI, PIC_N_SIO2, t, lam; pol = :H).neff

"""
    pic_straight(pol; n_core, n_clad, width, L=10, h=0.02, lams=PIC_OBAND, npml=40) -> NamedTuple

Straight waveguide along y: the validation case. Returns the measured / analytic neff, the transmission between
two monitors a distance apart (1 for a lossless guide), the reflection seen at the first monitor (noise floor of
the forward/backward separation) and the residual field.
"""
function pic_straight(pol::Symbol; n_core, n_clad, width, L = 10.0, h = 0.02, lams = PIC_OBAND, npml::Int = 40,
                      scheme = :compact4, margin = 1.6)
    pad = npml * h; Lx = 2pad + 2margin + width; Ly = 2pad + L; xc = Lx / 2
    wg = (x, y) -> abs(x - xc) <= width / 2
    sim = PICSim(pol, [[(wg, n_core^2)]], Lx, Ly, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme)
    hs = min(margin, 1.2)
    pic_add_source!(sim, :y, pad + 1.0, xc, width, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "in", :y, pad + 3.0, xc, width, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "out", :y, Ly - pad - 1.5, xc, width, n_core, n_clad; halfspan = hs)
    ng = n_core^2 / pic_slab_mode(n_core, n_clad, width, 1 / sim.f0; pol = pol).neff      # upper bound of the group index
    pic_run!(sim; T_end = sim.t0 + 5sim.tw + ng * L + 10)
    Pi, Ri, _ = pic_power(sim.mons[1]); Po, _, _ = pic_power(sim.mons[2])
    (neff_fdtd = pic_neff_measured(sim, sim.mons[1])[:, 1], neff_slab = sim.mons[1].neff[:, 1],
     T = (Po ./ Pi)[:, 1], R = (Ri ./ Pi)[:, 1], residual = pic_residual(sim), sim = sim)
end

"""
    pic_interlayer(gaps; n_bus, t_bus, n_bar, t_bar, w_bar, L=18, margin=2, ...) -> NamedTuple

Side view (pol :E, TE slab mode; `pol = :H` for the TM slab mode, bus and bar of one material) of a bus waveguide layer (thickness t_bus, index n_bus) passing a crossing
waveguide of another layer seen end-on (a t_bar x w_bar bar at vertical gap `gaps[k]`). Batch member 1 is the bus
alone (reference); the loss per crossing is T_k / T_1. The bus is a slab (infinitely wide out of plane).

The bar is centred 5.5 um after the start of the open region; the output is measured twice, `Tnear` 6 um behind the
bar and `T` at the end of the domain (L - 7 um behind it). Scattered radiation that still overlaps the guide
projects on the mode profile at first order, so the two values differ by the uncertainty of the measurement.
"""
function pic_interlayer(gaps::AbstractVector; n_bus = PIC_N_SIN, t_bus = 0.4, n_bar = PIC_N_SIN, t_bar = 0.4, w_bar = 1.0,
                        n_clad = PIC_N_SIO2, h = 0.02, lams = PIC_OBAND, npml::Int = 40, L = 18.0, margin = 2.0,
                        scheme = :compact4, pol::Symbol = :E)
    L >= 14 || throw(ArgumentError("L must be at least 14 um (monitors need 6 um behind the bar)"))
    pad = npml * h; gmax = maximum(gaps)
    Lx = 2pad + 2margin + t_bus + gmax + t_bar; Ly = 2pad + L
    xb = pad + margin + t_bus / 2; yc = pad + 5.5
    bus = (x, y) -> abs(x - xb) <= t_bus / 2
    pol == :E || n_bus == n_bar || throw(ArgumentError("pic_interlayer with pol :H needs bus and bar of one material"))
    regs = Vector{Any}[[(bus, n_bus^2)]]
    for g in gaps
        xbar = xb + t_bus / 2 + g + t_bar / 2
        bar = (x, y) -> abs(x - xbar) <= t_bar / 2 && abs(y - yc) <= w_bar / 2
        push!(regs, pol == :E ? [(bus, n_bus^2), (bar, n_bar^2)] : [((x, y) -> bus(x, y) || bar(x, y), n_bus^2)])   # pol :H: one region per member
    end
    sim = PICSim(pol, regs, Lx, Ly, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme)
    hs = margin
    pic_add_source!(sim, :y, pad + 1.0, xb, t_bus, n_bus, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "in", :y, pad + 2.6, xb, t_bus, n_bus, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "near", :y, yc + 6.0, xb, t_bus, n_bus, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "out", :y, Ly - pad - 1.5, xb, t_bus, n_bus, n_clad; halfspan = hs)
    ng = n_bus^2 / pic_slab_mode(n_bus, n_clad, t_bus, 1 / sim.f0; pol = pol).neff
    pic_run!(sim; T_end = sim.t0 + 5sim.tw + ng * L + 10)
    Pi, Ri, th = pic_power(sim.mons[1])
    Pn, _, _ = pic_power(sim.mons[2]; theta = th); Po, _, _ = pic_power(sim.mons[3]; theta = th)
    T = Po ./ Pi; Tn = Pn ./ Pi
    (T = T[:, 2:end] ./ T[:, 1], Tnear = Tn[:, 2:end] ./ Tn[:, 1], Tref = T[:, 1], R = (Ri ./ Pi)[:, 2:end],
     Rref = (Ri ./ Pi)[:, 1], residual = pic_residual(sim), sim = sim)
end

"""
Centre line x(y) and horizontal half-width factor of an S-bend from x0 to x0 + dx over y0 .. y0 + Ls. `shape = :cos`:
half a cosine period, whose curvature is largest at the two ends, where it meets the straight guides. `shape = :sin`:
s - sin(2 pi s) / (2 pi), whose curvature is zero at the ends and in the middle, so that no junction has a step of
curvature (a step shifts the mode sideways and loses power; it matters for weakly confined guides).
"""
function pic_sbend(y, y0, Ls, x0, dx; shape::Symbol = :cos)
    s = clamp((y - y0) / Ls, 0.0, 1.0)
    shape == :cos && return x0 + dx * (1 - cos(π * s)) / 2, hypot(1.0, dx * π / (2Ls) * sin(π * s))
    shape == :sin || throw(ArgumentError("shape must be :cos or :sin"))
    x0 + dx * (s - sin(2π * s) / (2π)), hypot(1.0, dx / Ls * (1 - cos(2π * s)))
end

"""
Run a two-guide, four-port top-view device: `insides[k](x - xm, y)` is the core region of batch member k in
coordinates centred on the device axis; the guides are `sep` apart at both ends. Port 1 (left guide, bottom) is
excited. Returns bar (left, top) and cross (right, top) power transmission, the reflection into port 1, the power
coupled back into the other input guide (`iso`) and the phase of cross relative to bar.
"""
function pic_two_guide(pol::Symbol, insides::AbstractVector, Ly; width, n_core, n_clad, sep, h, lams, npml, margin, scheme, settle = 1.0)
    pad = npml * h; Lx = 2pad + 2margin + sep + width; xm = Lx / 2; d0 = sep / 2
    regs = Vector{Any}[[((x, y) -> ins(x - xm, y), n_core^2)] for ins in insides]
    sim = PICSim(pol, regs, Lx, Ly, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme)
    hs = min(margin, 1.2, sep / 2)
    pic_add_source!(sim, :y, pad + 1.0, xm - d0, width, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "in", :y, pad + 2.6, xm - d0, width, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "bar", :y, Ly - pad - 1.5, xm - d0, width, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "cross", :y, Ly - pad - 1.5, xm + d0, width, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "iso", :y, pad + 2.6, xm + d0, width, n_core, n_clad; halfspan = hs)
    ng = n_core^2 / pic_slab_mode(n_core, n_clad, width, 1 / sim.f0; pol = pol).neff
    pic_run!(sim; T_end = sim.t0 + 5sim.tw + settle * ng * Ly + 10)       # raise `settle` to let late reflections leave (see `residual`)
    Pi, Ri, th = pic_power(sim.mons[1])
    Pb, _, _ = pic_power(sim.mons[2]; theta = th); Pc, _, _ = pic_power(sim.mons[3]; theta = th)
    _, Piso, _ = pic_power(sim.mons[4]; theta = th)
    Ab = pic_modal(sim.mons[2]; theta = th)[1]; Ac = pic_modal(sim.mons[3]; theta = th)[1]
    (bar = Pb ./ Pi, cross = Pc ./ Pi, R = Ri ./ Pi, iso = Piso ./ Pi, phase = angle.(Ac ./ Ab),
     residual = pic_residual(sim), sim = sim)
end

"""
    pic_dc(Lcs; pol=:H, gap, width, n_core, n_clad, sep=3.0, Ls=8.0, ...) -> NamedTuple

Top view of a directional coupler: two guides `sep` apart at the ports, brought to `gap` over cosine S-bends of
length Ls, straight coupling length Lcs[k] (batch). `pol = :H` is the quasi-TE strip mode (core index = TE0 slab
index), `pol = :E` the quasi-TM strip mode (pass `n_core = pic_soi_core_tm()`). See `pic_two_guide` for the result.
"""
function pic_dc(Lcs::AbstractVector; pol::Symbol = :H, gap = 0.2, width = 0.4, n_core = pic_soi_core(), n_clad = PIC_N_SIO2,
                sep = 3.0, Ls = 8.0, h = 0.02, lams = PIC_OBAND, npml::Int = 40, lead = 3.0, margin = 1.4, scheme = :compact4,
                bend::Symbol = :cos)
    pad = npml * h; Ly = 2pad + 2lead + 2Ls + maximum(Lcs); yc = Ly / 2; d0 = sep / 2; d1 = (width + gap) / 2
    insides = map(Lcs) do Lc
        ya = yc - Lc / 2 - Ls; yb = yc + Lc / 2
        (x, y) -> begin
            d, f = y < yc ? pic_sbend(y, ya, Ls, d0, d1 - d0; shape = bend) : pic_sbend(y, yb, Ls, d1, d0 - d1; shape = bend)
            abs(abs(x) - d) <= width / 2 * f
        end
    end
    pic_two_guide(pol, insides, Ly; width = width, n_core = n_core, n_clad = n_clad, sep = sep, h = h, lams = lams, npml = npml,
                  margin = margin, scheme = scheme)
end

"""
Offset and horizontal half-width factor of a bump of amplitude `amp` over y0 .. y0 + L: one cosine period (`shape = :cos`)
or two `:sin` S-bends back to back (no step of curvature anywhere, see `pic_sbend`).
"""
function pic_bump(y, y0, L, amp; shape::Symbol = :cos)
    s = clamp((y - y0) / L, 0.0, 1.0)
    shape == :cos && return amp * (1 - cos(2π * s)) / 2, hypot(1.0, amp * π / L * sin(2π * s))
    shape == :sin || throw(ArgumentError("shape must be :cos or :sin"))
    u = s <= 0.5 ? 2s : 2 - 2s
    amp * (u - sin(2π * u) / (2π)), hypot(1.0, 2amp / L * (1 - cos(2π * u)))
end
"Extra path length of that bump over the straight line (um), by quadrature."
function pic_bump_extra(L, amp; n::Int = 4000, shape::Symbol = :cos)
    ds = L / n
    shape == :cos && return sum(hypot(1.0, amp * π / L * sin(2π * (j - 0.5) / n)) - 1 for j in 1:n) * ds
    sum(pic_bump((j - 0.5) * ds, 0.0, L, amp; shape = shape)[2] - 1 for j in 1:n) * ds
end
"Amplitude added to an arm bump of base amplitude `dm` so that this arm is `dL` longer than the other."
function pic_bump_amp(L, dm, dL; shape::Symbol = :cos)
    lo = 0.0; hi = 4.0; base = pic_bump_extra(L, dm; shape = shape)
    for _ in 1:80
        mid = (lo + hi) / 2
        pic_bump_extra(L, dm + mid; shape = shape) - base < dL ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end

"""
    pic_winc(designs; gap, width, ...) -> NamedTuple

Top view (pol :H, the quasi-TE strip mode; `pol = :E` with the TM slab index for quasi-TM) of a wavelength-insensitive 2 x 2 coupler: two directional couplers of straight lengths `La`,
`Lb` joined by a section of length `Lm` in which both arms bulge outward by `dm` (so that they decouple) and the
left arm by `dm + A`, which makes it longer by the delay that flattens the splitting ratio. Each design is a
NamedTuple `(La, Lb, A)`. `bend` is the shape of the S-bends and of the bulges (`pic_sbend`); `settle` multiplies the
transit time the run allows (the reflection is only as good as the residual field is small). See `pic_two_guide` for
the result; `pic_winc_model` is the circuit model.
"""
function pic_winc(designs::AbstractVector; gap = 0.2, width = 0.4, n_core = pic_soi_core(), n_clad = PIC_N_SIO2, sep = 3.0,
                  Ls = 8.0, Lm = 14.0, dm = 0.9, h = 0.02, lams = PIC_OBAND, npml::Int = 40, lead = 3.0, margin = 1.4,
                  scheme = :compact4, pol::Symbol = :H, bend::Symbol = :cos, settle = 1.0)
    pad = npml * h; body = maximum(d.La + d.Lb for d in designs) + Lm
    Ly = 2pad + 2lead + 2Ls + body; d0 = sep / 2; d1 = (width + gap) / 2
    maximum(d1 + dm + d.A for d in designs) <= d0 + margin - 0.8 || throw(ArgumentError("pic_winc: the arm bump leaves the domain"))
    insides = map(designs) do d
        y1 = pad + lead + Ls; y2 = y1 + d.La; y3 = y2 + Lm; y4 = y3 + d.Lb
        (x, y) -> begin
            if y < y1
                o, f = pic_sbend(y, y1 - Ls, Ls, d0, d1 - d0; shape = bend); abs(abs(x) - o) <= width / 2 * f
            elseif y > y4
                o, f = pic_sbend(y, y4, Ls, d1, d0 - d1; shape = bend); abs(abs(x) - o) <= width / 2 * f
            elseif y2 < y < y3
                oL, fL = pic_bump(y, y2, Lm, dm + d.A; shape = bend); oR, fR = pic_bump(y, y2, Lm, dm; shape = bend)
                abs(-x - d1 - oL) <= width / 2 * fL || abs(x - d1 - oR) <= width / 2 * fR
            else
                abs(abs(x) - d1) <= width / 2
            end
        end
    end
    pic_two_guide(pol, insides, Ly; width = width, n_core = n_core, n_clad = n_clad, sep = sep, h = h, lams = lams, npml = npml,
                  margin = margin, scheme = scheme, settle = settle)
end

"""
    pic_winc_model(c0, c1, neff, lams, La, Lb, dL) -> cross-coupled power at each wavelength

Circuit model of `pic_winc`: couplers with phases phi = c0 + c1 L (per wavelength, from a length sweep of `pic_dc`)
and a delay theta = 2 pi neff dL / lambda between them:
  P_cross = sin^2(pb) cos^2(pa) + cos^2(pb) sin^2(pa) + 2 sin(pa) cos(pa) sin(pb) cos(pb) cos(theta).
"""
function pic_winc_model(c0, c1, neff, lams, La, Lb, dL)
    map(eachindex(lams)) do f
        pa = c0[f] + c1[f] * La; pb = c0[f] + c1[f] * Lb; th = 2π * neff[f] * dL / lams[f]
        sin(pb)^2 * cos(pa)^2 + cos(pb)^2 * sin(pa)^2 + 2sin(pa) * cos(pa) * sin(pb) * cos(pb) * cos(th)
    end
end

"Grid search of (La, Lb, dL) for the flattest 3 dB splitting of `pic_winc_model`; returns (error, La, Lb, dL)."
function pic_winc_design(c0, c1, neff, lams; Lmax = 30.0, total = 40.0)
    best = (Inf, 0.0, 0.0, 0.0)
    for La in 2:0.5:Lmax, Lb in 2:0.5:min(La, total - La), dL in 0:0.005:0.6
        e = maximum(abs.(pic_winc_model(c0, c1, neff, lams, La, Lb, dL) .- 0.5))
        e < best[1] && (best = (e, Float64(La), Float64(Lb), Float64(dL)))
    end
    best
end

"""
    pic_crossing(designs; width, n_core, n_clad, ...) -> NamedTuple

Top view (pol :H) of a 90-degree waveguide crossing. Each design is a NamedTuple `(wm, lt, lm)`: every arm is
tapered linearly from `width` to `wm` over `lt` and continues at `wm` for `lm` up to the centre (wm = width gives
the plain crossing). The bottom port is excited; returns through transmission, crosstalk into one side arm,
reflection.
"""
function pic_crossing(designs::AbstractVector; width = 0.4, n_core = pic_soi_core(), n_clad = PIC_N_SIO2, h = 0.02,
                      lams = PIC_OBAND, npml::Int = 40, lead = 2.8, scheme = :compact4)
    pad = npml * h; arm = maximum(d.lt + d.lm for d in designs)
    L = 2pad + 2lead + 2arm; c = L / 2
    regs = Vector{Any}[]
    for d in designs
        hw(s) = (s = abs(s); s <= d.lm ? d.wm / 2 : s >= d.lm + d.lt ? width / 2 :
                 d.wm / 2 + (width - d.wm) / 2 * (s - d.lm) / d.lt)
        push!(regs, [((x, y) -> abs(x - c) <= hw(y - c) || abs(y - c) <= hw(x - c), n_core^2)])
    end
    sim = PICSim(:H, regs, L, L, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme)
    hs = 1.2
    pic_add_source!(sim, :y, pad + 0.8, c, width, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "in", :y, pad + 2.2, c, width, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "through", :y, L - pad - 1.2, c, width, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "side", :x, L - pad - 1.2, c, width, n_core, n_clad; halfspan = hs)
    ng = n_core^2 / pic_slab_mode(n_core, n_clad, width, 1 / sim.f0; pol = :H).neff
    pic_run!(sim; T_end = sim.t0 + 5sim.tw + 1.5ng * L + 10)       # 1.5: light trapped in the multimode section rings down
    Pi, Ri, th = pic_power(sim.mons[1])
    Pt, _, _ = pic_power(sim.mons[2]; theta = th); Ps, _, _ = pic_power(sim.mons[3]; theta = th)
    (T = Pt ./ Pi, X = Ps ./ Pi, R = Ri ./ Pi, residual = pic_residual(sim), sim = sim)
end

# ------------------------------------------------------------------ circuit level
"""
    pic_mzi(kappa1, kappa2 = kappa1; il_dc = 0.0, il_arm = 0.0) -> (cross0, bar0, crosspi, barpi)

Power transmission of a Mach-Zehnder 2 x 2 switch made of two couplers with power cross-coupling kappa and excess
loss `il_dc` (dB each), arms with loss `il_arm` (dB), for arm phase difference 0 and pi.
  dphi = 0 : cross = (sqrt(k1 (1-k2)) + sqrt(k2 (1-k1)))^2,  bar = (sqrt((1-k1)(1-k2)) - sqrt(k1 k2))^2
  dphi = pi: cross = (sqrt(k1 (1-k2)) - sqrt(k2 (1-k1)))^2,  bar = (sqrt((1-k1)(1-k2)) + sqrt(k1 k2))^2
"""
function pic_mzi(k1, k2 = k1; il_dc = 0.0, il_arm = 0.0)
    a = 10^(-(2il_dc + il_arm) / 10)
    s1 = sqrt(k1 * (1 - k2)); s2 = sqrt(k2 * (1 - k1)); b1 = sqrt((1 - k1) * (1 - k2)); b2 = sqrt(k1 * k2)
    (cross0 = a * (s1 + s2)^2, bar0 = a * (b1 - b2)^2, crosspi = a * (s1 - s2)^2, barpi = a * (b1 + b2)^2)
end
