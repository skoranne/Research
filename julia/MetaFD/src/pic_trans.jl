# Layer transitions and fibre facets for the projective-plane switch: what scripts/86_pg_ocs.jl had only as targets.
# Add-on to src/pic2d.jl (include that first; this file uses pic_slab_mode, PICSim and the monitors).
#
#   pic_equiv_index      side-view core index that stands for a strip of a given width (effective-index method)
#   pic_stack_modes      TE modes of a stack of slabs, finite differences (exact Helmholtz in the side view)
#   pic_transition_eme   adiabatic vertical coupler between two layers by eigenmode expansion over sections
#   pic_transition       the same sectioned structure in the 2D FDTD of pic2d.jl (the check of the expansion)
#   pic_tip_mode         scalar mode of a strip cross-section, finite differences, shift-invert iteration
#   pic_gauss_overlap    power overlap of that mode with a Gaussian fibre mode, and the Fresnel term of the facet
#
# Models and their limits. The transition is a side-view model: a width taper of a layer is represented by a core
# index that falls from the wide-guide value to the tip value (effective-index method), as everywhere in pic2d.jl.
# The facet number is a mode overlap from a scalar cross-section solver: it leaves out the loss of the taper that
# makes the tip, the vector corrections of a high-contrast tip, and any misalignment.
using LinearAlgebra, SparseArrays

"""
    pic_equiv_index(w; t, n_core, n_clad, lam) -> n_eq

Core index of the side-view slab (thickness `t`) that has the effective index of the quasi-TE mode of a strip of
width `w`: slab mode of the thickness first, then the lateral slab with that index (effective-index method).
"""
function pic_equiv_index(w; t, n_core, n_clad, lam)
    ns = pic_slab_mode(n_core, n_clad, t, lam; pol = :E).neff
    isnan(ns) && throw(ArgumentError("the slab of thickness $t does not guide"))
    ne = pic_slab_mode(ns, n_clad, w, lam; pol = :H).neff
    isnan(ne) && throw(ArgumentError("the strip of width $w does not guide"))
    lo = ne; hi = Float64(n_core)                         # slab(t, n).neff rises with n and is below n
    for _ in 1:200
        mid = (lo + hi) / 2
        m = pic_slab_mode(mid, n_clad, t, lam; pol = :E).neff
        (isnan(m) || m < ne) ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end

"""
    pic_stack_modes(layers, n_clad, lam; nmodes=2, dx=0.01, window) -> (neff, E, xs)

The `nmodes` TE modes of largest effective index of a stack of slabs `(centre, thickness, index)` in cladding
`n_clad`, on the grid of `window = (lo, hi)` with hard walls; cell-averaged permittivity. `E[:, j]` is normalised
to sum(E^2) dx = 1. A mode with neff below n_clad is a mode of the box, not of the stack.
"""
function pic_stack_modes(layers, n_clad, lam; nmodes::Int = 2, dx = 0.01, window)
    lo, hi = window; N = round(Int, (hi - lo) / dx); xs = [lo + (i - 0.5) * dx for i in 1:N]
    eps = fill(Float64(n_clad)^2, N)
    for (c, t, n) in layers, i in 1:N
        ov = min(xs[i] + dx / 2, c + t / 2) - max(xs[i] - dx / 2, c - t / 2)
        ov > 0 && (eps[i] += ov / dx * (n^2 - n_clad^2))
    end
    k0 = 2π / lam
    F = eigen(SymTridiagonal(k0^2 .* eps .- 2 / dx^2, fill(1 / dx^2, N - 1)), N-nmodes+1:N)
    b2 = reverse(F.values); E = F.vectors[:, end:-1:1] ./ sqrt(dx)
    (neff = [v > 0 ? sqrt(v) / k0 : 0.0 for v in b2], E = E, xs = xs)
end

"""
    pic_transition_eme(nA, nB; tA, tB, gap, n_clad, lam, dy=1.0, nmodes=2, dx=0.01, margin=3.0) -> NamedTuple

Layer A (thickness tA, centre 0) and layer B (thickness tB, `gap` above A) in sections of length `dy`; section k
has core indices nA[k] and nB[k] (a value at or below n_clad means the layer is absent there). The mode of A in
the first section is launched; the amplitudes of `nmodes` local modes are carried through the sections with
their phases and projected at every joint (forward waves only). Returns `T`, the power in the mode of B in the
last section, `guided`, the power in all carried modes, and the confinement of the launch and exit modes.
"""
function pic_transition_eme(nA::AbstractVector, nB::AbstractVector; tA = 0.4, tB = 0.4, gap = 0.5, n_clad = PIC_N_SIO2, lam, dy = 1.0,
                            nmodes::Int = 2, dx = 0.01, margin = 3.0)
    length(nA) == length(nB) || throw(ArgumentError("nA and nB must have one value per section"))
    K = length(nA); xB = tA / 2 + gap + tB / 2; win = (-tA / 2 - margin, xB + tB / 2 + margin); k0 = 2π / lam
    stack(k) = [(c, t, n) for (c, t, n) in ((0.0, tA, nA[k]), (xB, tB, nB[k])) if n > n_clad]
    frac(m, c, t) = [sum(abs2(m.E[i, j]) for i in eachindex(m.xs) if abs(m.xs[i] - c) <= t / 2) * dx for j in 1:nmodes]
    m = pic_stack_modes(stack(1), n_clad, lam; nmodes = nmodes, dx = dx, window = win)
    fa = frac(m, 0.0, tA); j0 = argmax(fa); a = zeros(ComplexF64, nmodes); a[j0] = 1
    for k in 1:K
        a .*= cis.(-k0 .* m.neff .* dy)
        k == K && break
        m2 = pic_stack_modes(stack(k + 1), n_clad, lam; nmodes = nmodes, dx = dx, window = win)
        O = (m2.E' * m.E) .* dx                                   # O[j, i] = <mode j of the next section | mode i of this one>
        Tm = [(m2.neff[j] > 0 && m.neff[i] > 0) ? 2sqrt(m.neff[i] * m2.neff[j]) / (m.neff[i] + m2.neff[j]) * O[j, i] : 0.0 for j in 1:nmodes, i in 1:nmodes]
        a = Tm * a; m = m2
    end
    fb = frac(m, xB, tB); j1 = argmax(fb)
    (T = abs2(a[j1]), guided = sum(abs2, a), conf_in = fa[j0], conf_out = fb[j1], neff_out = m.neff[j1])
end

"""
    pic_transition(nAs, nBs; tA, tB, gap, n_clad, dy=1.0, lead=6.0, h=0.04, lams, ...) -> NamedTuple

The sectioned structure of `pic_transition_eme` in the side-view FDTD (pol :E): batch member k has the section
indices nAs[k], nBs[k]. Layer A alone leads in with its first index, layer B alone leads out with its last index.
`T[f, k]` is the power in the slab mode of B at the exit over the power launched in A; `R` the reflection.
"""
function pic_transition(nAs::AbstractVector, nBs::AbstractVector; tA = 0.4, tB = 0.4, gap = 0.5, n_clad = PIC_N_SIO2, dy = 1.0, lead = 6.0,
                        h = 0.04, lams = PIC_OBAND, npml::Int = 40, margin = 2.0, scheme = :compact4, settle = 1.0)
    nb = length(nAs); K = length(nAs[1]); all(length(v) == K for v in nAs) && all(length(v) == K for v in nBs) || throw(ArgumentError("section counts differ"))
    nin = nAs[1][1]; nout = nBs[1][end]
    all(v[1] == nin for v in nAs) && all(v[end] == nout for v in nBs) || throw(ArgumentError("all members need the same port indices"))
    pad = npml * h; xA = pad + margin + tA / 2; xB = xA + tA / 2 + gap + tB / 2
    Lx = xB + tB / 2 + margin + pad; y0 = pad + lead; Ly = y0 + K * dy + lead + pad
    regs = Vector{Any}[]
    for k in 1:nb
        r = Any[((x, y) -> abs(x - xA) <= tA / 2 && y < y0, nin^2), ((x, y) -> abs(x - xB) <= tB / 2 && y >= y0 + K * dy, nout^2)]
        for s in 1:K
            ya = y0 + (s - 1) * dy; yb = y0 + s * dy
            nAs[k][s] > n_clad && push!(r, ((x, y) -> abs(x - xA) <= tA / 2 && ya <= y < yb, nAs[k][s]^2))
            nBs[k][s] > n_clad && push!(r, ((x, y) -> abs(x - xB) <= tB / 2 && ya <= y < yb, nBs[k][s]^2))
        end
        push!(regs, r)
    end
    sim = PICSim(:E, regs, Lx, Ly, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme)
    hs = min(margin, gap / 2 + min(tA, tB) / 2 + 0.6)
    pic_add_source!(sim, :y, pad + 1.0, xA, tA, nin, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "in", :y, pad + 2.6, xA, tA, nin, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "out", :y, Ly - pad - 1.5, xB, tB, nout, n_clad; halfspan = hs)
    ng = max(nin, nout)^2 / pic_slab_mode(nin, n_clad, tA, 1 / sim.f0; pol = :E).neff
    pic_run!(sim; T_end = sim.t0 + 5sim.tw + settle * ng * (Ly - 2pad) + 20)       # raise `settle` until `residual` is small
    Pi, Ri, _ = pic_power(sim.mons[1]); Po, _, _ = pic_power(sim.mons[2])      # each monitor fits its own phase step: the two guides differ
    (T = Po ./ Pi, R = Ri ./ Pi, residual = pic_residual(sim), sim = sim)
end

"""
    pic_tip_mode(w, t; n_core, n_clad, lam, h=0.05, half=8.0) -> NamedTuple

Fundamental scalar mode of a strip `w` x `t` in a uniform cladding, on a square window of half-width `half` (um)
with hard walls: five-point Helmholtz operator with cell-averaged permittivity, shift-invert iteration from the
core index downward, then Rayleigh-quotient steps. Returns `neff`, the field `E[i, j]` on `xs`, `ys`, four times the
rms half-widths of the intensity (the 1/e^2 diameter of a Gaussian), and `nodeless` (true for the fundamental mode).
"""
pic_tip_mode(w::Real, t; kw...) = pic_tip_mode([(0.0, Float64(w))], t; kw...)

"""
    pic_tip_mode(strips, t; ...) -> NamedTuple

The same for several strips side by side in one layer, `strips = [(centre, width), ...]` (um): the fundamental mode
of a two- or three-tip facet coupler. The strips must not overlap.
"""
function pic_tip_mode(strips::AbstractVector{<:Tuple}, t; n_core, n_clad, lam, h = 0.05, half = 8.0, iters::Int = 12)
    N = round(Int, 2half / h); xs = [-half + (i - 0.5) * h for i in 1:N]; k0 = 2π / lam
    ov(c, d) = clamp(min(c + h / 2, d / 2) - max(c - h / 2, -d / 2), 0.0, h) / h
    sx = sort(collect(strips)); all(sx[i][1] + sx[i][2] / 2 <= sx[i+1][1] - sx[i+1][2] / 2 + 1e-12 for i in 1:length(sx)-1) || throw(ArgumentError("strips overlap"))
    fx(x) = sum(ov(x - c, w) for (c, w) in strips)
    eps = [n_clad^2 + fx(x) * ov(y, t) * (n_core^2 - n_clad^2) for x in xs, y in xs]
    id(i, j) = (j - 1) * N + i
    I = Int[]; J = Int[]; V = Float64[]
    for j in 1:N, i in 1:N
        push!(I, id(i, j)); push!(J, id(i, j)); push!(V, k0^2 * eps[i, j] - 4 / h^2)
        for (a, b) in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1))
            (1 <= a <= N && 1 <= b <= N) && (push!(I, id(i, j)); push!(J, id(a, b)); push!(V, 1 / h^2))
        end
    end
    A = sparse(I, J, V, N^2, N^2)
    # The fundamental mode is the largest eigenvalue and the only mode without a node. A few shift-invert steps from far
    # above, then Rayleigh-quotient steps (the shift follows the estimate), which converge to the mode the vector is near.
    sg = max(1.0, maximum(abs(c) + w / 2 for (c, w) in strips))
    v = vec([exp(-(x^2 + y^2) / (2sg^2)) for x in xs, y in xs]); v ./= norm(v)
    F = lu(A - k0^2 * n_core^2 * LinearAlgebra.I)
    for _ in 1:5; u = F \ v; v = u ./ norm(u); end
    for _ in 1:iters
        r = dot(v, A * v); norm(A * v - r * v) < 1e-10 * abs(r) && break
        u = lu(A - (r + 1e-12 * abs(r)) * LinearAlgebra.I) \ v; v = u ./ norm(u)
    end
    b2 = dot(v, A * v); E = reshape(v, N, N); E .*= sign(E[N÷2, N÷2])
    P = E .^ 2; tot = sum(P)
    rx = sqrt(sum(P[i, j] * xs[i]^2 for i in 1:N, j in 1:N) / tot); ry = sqrt(sum(P[i, j] * xs[j]^2 for i in 1:N, j in 1:N) / tot)
    (neff = sqrt(b2) / k0, E = E, xs = xs, ys = xs, mfd_x = 4rx, mfd_y = 4ry, residual = norm(A * v - b2 * v) / abs(b2), nodeless = minimum(E) > -1e-6 * maximum(E))
end

"""
    pic_gauss_overlap(m, mfd; dy=0.0) -> eta

Power overlap of the mode `m` of `pic_tip_mode` with a circular Gaussian of mode-field diameter `mfd` (1/e^2
intensity diameter), centred `dy` above the strip; `mfd_y` for an elliptical spot.
"""
function pic_gauss_overlap(m, mfd; dy = 0.0, mfd_y = mfd)
    w0 = mfd / 2; w1 = mfd_y / 2; G = [exp(-x^2 / w0^2 - (y - dy)^2 / w1^2) for x in m.xs, y in m.ys]
    sum(m.E .* G)^2 / (sum(abs2, m.E) * sum(abs2, G))
end

"Fresnel power transmission of a flat interface between media of index n1 and n2 at normal incidence."
pic_fresnel(n1, n2) = 1 - ((n1 - n2) / (n1 + n2))^2
