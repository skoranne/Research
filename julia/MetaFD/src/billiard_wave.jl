# Waves in the billiard table of billiard.jl (add-on, not part of the module; include billiard.jl first). Scalar field, E out of the plane.
#
#   u'' = lap u,  E = -du/dt        lengths in sides, the medium has index 1, so the time unit is (side) x (index) / c
#   Kerr: D = E + chi E^3,  D' = -lap u
#
# Space: five-point Laplacian with the fourth-order correction -(h^2/12)(Dxx M Dxx + Dyy M Dyy), M = 1 on nodes whose neighbours are all inside. The
# walls are not staircases: an edge that leaves the domain is cut at the true wall (Gibou et al. 2002), which keeps the matrix symmetric.
# Wall law on every cut edge, with q the outward derivative along the edge, g the cut length and c the cosine between edge and wall normal:
#   (g + L/c) q' + (S/c) q = -u' + 2 a'(t) f(s)       S + i w L: surface impedance over that of the medium; mirror S = L = 0, matched port S = 1
# Time: leapfrog, with the wall terms averaged over neighbouring steps. They are local, so nothing has to be solved, the step does not depend on how short a
# cut edge is, and without loss the discrete energy (bw_energy) is conserved to rounding, also with the Kerr term.
using SparseArrays, LinearAlgebra, Random

"Intersection of half planes n.x < d, without the disc of radius r about the origin."
struct BWDomain; nx::Vector{Float64}; ny::Vector{Float64}; d::Vector{Float64}; r::Float64; box::NTuple{4, Float64}; end
BWDomain(t::BLTable) = BWDomain(collect(t.ty), collect(-1 .* t.tx), collect(t.d), t.r, (minimum(t.vx), maximum(t.vx), minimum(t.vy), maximum(t.vy)))
"One twelfth of the hexagon with disc: between the axis through the middle of a side and the axis through a corner. Mirrors on both axes pick one symmetry class."
bw_wedge(r) = BWDomain([1.0, 0.0, -0.5], [0.0, -1.0, sqrt(3) / 2], [sqrt(3) / 2, 0.0, 0.0], r, (0.0, sqrt(3) / 2, 0.0, 0.5))
bw_inside(D::BWDomain, x, y) = hypot(x, y) > D.r + 1e-12 && all(D.nx[i] * x + D.ny[i] * y < D.d[i] - 1e-12 for i in eachindex(D.d))
"From the inside point (x, y) along (ex, ey): distance to the wall, cosine to its normal, wall number (0 = disc)."
function bw_exit(D::BWDomain, x, y, ex, ey)
    g = Inf; c = 0.0; w = -1
    for i in eachindex(D.d); v = D.nx[i] * ex + D.ny[i] * ey; v > 0 || continue; s = (D.d[i] - D.nx[i] * x - D.ny[i] * y) / v; s < g && (g = s; c = v; w = i); end
    b = x * ex + y * ey; q = b^2 - (x^2 + y^2 - D.r^2)
    if D.r > 0 && b < 0 && q > 0; s = -b - sqrt(q); s < g && (g = s; c = sqrt(q) / D.r; w = 0); end
    g, c, w
end

struct BWEdge; node::Int; g::Float64; c::Float64; wall::Int; x::Float64; y::Float64; end      # node (linear index in the grid), cut length, cosine, wall, wall point
struct BWGrid
    h::Float64; x0::Float64; y0::Float64; nx::Int; ny::Int
    inside::BitMatrix; spans::Vector{NTuple{3, Int}}                  # (j, first i, last i) of the nodes with the plain wide stencil
    irr::Vector{Int}; ptr::Vector{Int}; col::Vector{Int}; val::Vector{Float64}      # rows of the other nodes, -h^2 lap without the cut edges
    edges::Vector{BWEdge}
end
bw_xy(G::BWGrid, I) = (j = (I - 1) ÷ G.nx; (G.x0 + (I - 1 - j * G.nx) * G.h, G.y0 + j * G.h))
"Grid of step h; `shift` moves it by fractions of a cell so that no node lies on a wall by accident."
function BWGrid(D::BWDomain, h; shift = (0.37, 0.41), order = 4)
    a, b, c, d = D.box; x0 = a - (3 + shift[1]) * h; y0 = c - (3 + shift[2]) * h; nx = ceil(Int, (b - x0) / h) + 4; ny = ceil(Int, (d - y0) / h) + 4
    ins = BitMatrix(bw_inside(D, x0 + (i - 1) * h, y0 + (j - 1) * h) for i in 1:nx, j in 1:ny)
    rx = falses(nx, ny); ry = falses(nx, ny); for j in 2:ny-1, i in 2:nx-1; ins[i, j] || continue; rx[i, j] = ins[i-1, j] && ins[i+1, j]; ry[i, j] = ins[i, j-1] && ins[i, j+1]; end
    k4 = order == 4 ? 1 / 12 : 0.0; full(i, j) = k4 > 0 && all(rx[i+o, j] && ry[i, j+o] for o in -1:1)
    spans = NTuple{3, Int}[]; irr = Int[]; ptr = [1]; col = Int[]; val = Float64[]; edges = BWEdge[]
    for j in 1:ny
        s = 0
        for i in 1:nx
            f = ins[i, j] && full(i, j); f && s == 0 && (s = i); if !f && s > 0; push!(spans, (j, s, i - 1)); s = 0; end
            (!ins[i, j] || f) && continue
            I = i + (j - 1) * nx; push!(irr, I); row = Dict{Int, Float64}(); add(J, v) = (row[J] = get(row, J, 0.0) + v)
            for (R, o, ex, ey) in ((rx, 1, 1.0, 0.0), (ry, nx, 0.0, 1.0))
                for σ in (1, -1)
                    J = I + σ * o
                    if ins[J]; add(I, 1.0); add(J, -1.0)
                    else; x = x0 + (i - 1) * h; y = y0 + (j - 1) * h; g, c, w = bw_exit(D, x, y, σ * ex, σ * ey); push!(edges, BWEdge(I, max(g, 1e-9h), c, w, x + g * σ * ex, y + g * σ * ey)); end
                end
                for (J, w) in ((I - o, 1.0), (I, -2.0), (I + o, 1.0)); R[J] && for (K, v) in ((J - o, 1.0), (J, -2.0), (J + o, 1.0)); add(K, k4 * w * v); end; end
            end
            for (J, v) in row; push!(col, J); push!(val, v); end; push!(ptr, length(col) + 1)
        end
    end
    BWGrid(h, x0, y0, nx, ny, ins, spans, irr, ptr, col, val, edges)
end

"out = h^2 lap u on all inside nodes, without the cut edges."
function bw_lap!(out, u, G::BWGrid)
    n = G.nx; a = 4 / 3; b = -1 / 12
    Threads.@threads :static for s in G.spans
        o = (s[1] - 1) * n
        @inbounds @simd ivdep for I in o+s[2]:o+s[3]
            out[I] = a * (u[I-1] + u[I+1] + u[I-n] + u[I+n]) + b * (u[I-2] + u[I+2] + u[I-2n] + u[I+2n]) - 5u[I]
        end
    end
    Threads.@threads :static for k in eachindex(G.irr)
        @inbounds begin; s = 0.0; for m in G.ptr[k]:G.ptr[k+1]-1; s -= G.val[m] * u[G.col[m]]; end; out[G.irr[k]] = s; end
    end
    out
end

"Symmetric matrix of -lap (mirror walls, moved outwards by `L`) and the grid index of each row."
function bw_matrix(G::BWGrid; L = 0.0)
    id = zeros(Int, G.nx, G.ny); nodes = findall(vec(G.inside)); id[nodes] = 1:length(nodes); Is = Int[]; Js = Int[]; V = Float64[]; n = G.nx; put(a, b, v) = (push!(Is, id[a]); push!(Js, id[b]); push!(V, v))
    for (j, a, b) in G.spans, i in a:b; I = i + (j - 1) * n; put(I, I, 5.0); for o in (1, n), σ in (1, -1); put(I, I + σ * o, -4 / 3); put(I, I + 2σ * o, 1 / 12); end; end
    for k in eachindex(G.irr), m in G.ptr[k]:G.ptr[k+1]-1; put(G.irr[k], G.col[m], G.val[m]); end
    for e in G.edges; put(e.node, e.node, G.h / (e.g + L / e.c)); end
    sparse(Is, Js, V ./ G.h^2, length(nodes), length(nodes)), nodes
end
"Eigenvalues of the symmetric matrix `A` nearest to `s`: Lanczos on (A - s)^-1 with full reorthogonalisation, `m` steps, those converged to `tol` (relative)."
function bw_eigs(A, s, m; tol = 1e-9, rng = Xoshiro(1), vectors = false)
    F = lu(A - s * I); n = size(A, 1); m = min(m, n - 1); Q = zeros(n, m + 1); a = zeros(m); b = zeros(m); q = randn(rng, n); Q[:, 1] = q / norm(q)
    for k in 1:m
        w = F \ Q[:, k]; a[k] = dot(w, view(Q, :, k)); for _ in 1:2; c = view(Q, :, 1:k)' * w; mul!(w, view(Q, :, 1:k), c, -1, 1); end
        b[k] = norm(w); Q[:, k+1] = w / b[k]
    end
    E = eigen(SymTridiagonal(a, b[1:m-1])); ok = findall(i -> abs(b[m] * E.vectors[m, i]) < tol * abs(E.values[i]), 1:m); v = s .+ 1 ./ E.values[ok]; p = sortperm(v)
    vectors ? (v[p], Q[:, 1:m] * E.vectors[:, ok[p]]) : v[p]
end
"""
All eigenvalues of `A` below `top`, `dens` per unit on average: windows from the top down, each around a shift with `m` Lanczos steps. The number in every
window is checked against the inertia of A - x (LDL'), so no level is missed or doubled. Levels must be simple. `count` is the number below `top`.
"""
function bw_levels(A, top; m = 200, dens)
    cnt(x) = count(<(0), diag(ldlt(Symmetric(A - x * I)))); N = cnt(top); o = Float64[]; lo = top; nl = N; d = 0.1m / dens; k = 0
    while nl > 0
        s = max(lo - 0.8d, 0.45lo); v = bw_eigs(A, s, min(m + 40k, 2m); rng = Xoshiro(k + 1)); up = maximum(v) - s; dn = s - minimum(v); a = s - 0.999dn; na = cnt(a); w = filter(x -> a < x < lo, v)
        if up < lo - s || length(w) != nl - na; k += 1; k > 12 && error("levels missed near $s: a multiple level?"); d = 0.7min(d, up, dn); continue; end
        prepend!(o, w); lo = a; nl = na; d = min(up, dn); k = 0
    end
    (levels = o, count = N)
end

# ------------------------------------------------------------------ time stepping
"Surface impedance of a metal of index `nm` seen from a medium of index `n`, as (S, L) at the angular frequency `w` of the medium units."
bw_metal(n, nm, w) = (z = n / nm; (real(z), -imag(z) / w))
struct BWPort; s::Float64; w::Float64; end                            # middle (arc length from vertex 1) and width, in sides
struct BWCavity
    G::BWGrid; dt::Float64; chi::Float64; gain::Float64; sat::Float64; om::Float64
    a::Vector{Float64}; b::Vector{Float64}; gi::Vector{Float64}       # cut edges: q+ = a q- - b (u+ - u-) + 2 dt b 2a'(t) f, inertia for the energy
    port::Vector{Int}; prof::Vector{Float64}; wt::Vector{Float64}     # port of the edge, mode profile there, wall length it stands for
    first::Vector{Int}; pe::Vector{Int}                               # edges of the k-th irregular node: first[k] : first[k + 1] - 1; edges with a port
end
mutable struct BWState; u::Vector{Float64}; um::Vector{Float64}; w::Vector{Float64}; q::Vector{Float64}; t::Float64; end
"""
Cavity on table `t` with grid step `h`: walls (S, L) for the polygon and the disc, matched ports, Kerr coefficient `chi`. The port profile is the lowest mode
sqrt(2/w) cos(pi s/w); all light that hits a port is absorbed, only this mode is read. `rough(wall, s)`: small displacement of the wall into the metal at the arc length `s` (wall 0: the disc), to first order the
same as a deeper zero of the field; wall + displacement must stay positive. A pumped medium adds the term g u' with the power gain per unit length
g = `gain` / (1 + I / `sat`), I = (E^2 + (om u)^2) / 2: local saturation by the intensity at the carrier frequency `om`. Gain and Kerr effect exclude each other.
"""
function BWCavity(t::BLTable, h; wall = (0.0, 0.0), ports = BWPort[], chi = 0.0, gain = 0.0, sat = Inf, om = 0.0, courant = 0.55, order = 4, shift = (0.37, 0.41), rough = nothing, rough_loss = 0.0)
    chi == 0 || gain == 0 || throw(ArgumentError("gain and Kerr effect together are not implemented")); isfinite(sat) && om == 0 && throw(ArgumentError("saturation needs the carrier frequency"))
    G = BWGrid(BWDomain(t), h; order, shift); dt = courant * h; n = length(G.edges); a = zeros(n); b = zeros(n); gi = zeros(n); port = zeros(Int, n); prof = zeros(n); wt = zeros(n)
    rloss(w, s) = rough_loss isa Function ? Float64(rough_loss(w, s)) : Float64(rough_loss)
    for (k, e) in enumerate(G.edges)
        S, L = wall
        if e.wall == 0
            s0 = t.r * mod2pi(atan(e.y, e.x))
            rough !== nothing && (L += rough(0, s0))
            S += rloss(0, s0)
        end
        if e.wall > 0
            s = t.s[e.wall] + (e.x - t.vx[e.wall]) * t.tx[e.wall] + (e.y - t.vy[e.wall]) * t.ty[e.wall]
            rough !== nothing && (L += rough(e.wall, s)); S += rloss(e.wall, s)
            for (p, P) in enumerate(ports); d = mod(s - P.s + t.per / 2, t.per) - t.per / 2; abs(d) < P.w / 2 && (S = 1.0; L = 0.0; port[k] = p; prof[k] = sqrt(2 / P.w) * cospi(d / P.w)); end
        end
        g = e.g + L / e.c; r = S / e.c; a[k] = (2g - r * dt) / (2g + r * dt); b[k] = 1 / (2g + r * dt); gi[k] = g; wt[k] = h * e.c
    end
    cnt = Dict{Int, Int}(); for e in G.edges; cnt[e.node] = get(cnt, e.node, 0) + 1; end; first = cumsum([1; [get(cnt, I, 0) for I in G.irr]])      # edges are in the order of irr
    BWCavity(G, dt, chi, gain, sat, om, a, b, gi, port, prof, wt, first, findall(>(0), port))
end
"State from the fields u(x, y) at time 0 and at time -dt."
function BWState(C::BWCavity, f0, fm)
    G = C.G; N = G.nx * G.ny; u = zeros(N); um = zeros(N); for I in findall(vec(G.inside)); x, y = bw_xy(G, I); u[I] = f0(x, y); um[I] = fm(x, y); end
    BWState(u, um, zeros(N), [-(u[e.node] + um[e.node]) / 2 / g for (e, g) in zip(G.edges, C.gi)], 0.0)
end
BWState(C::BWCavity) = BWState(C, (x, y) -> 0.0, (x, y) -> 0.0)
"Root e of (1 + 1.5 chi (e^2 + m^2)) (e - m) + s e = r; the left side increases with e, so Newton converges."
@inline function bw_kerr(m, s, r, chi)
    e = (r + m) / (1 + s)
    for _ in 1:12; f = (1 + 1.5chi * (e^2 + m^2)) * (e - m) + s * e - r; d = f / (1 + s + 1.5chi * (3e^2 - 2e * m + m^2)); e -= d; abs(d) <= 1e-15 * (abs(e) + abs(m)) && break; end
    e
end
"""
One step from t to t + dt. `amp[p]`: incoming amplitude of port p at time t (rate a' of the port mode, that is minus its electric field). If `out` is given it
receives the outgoing amplitudes of the port modes at the same time t.
"""
function bw_step!(S::BWState, C::BWCavity, amp = nothing, out = nothing)
    G = C.G; n = G.nx; u = S.u; um = S.um; w = S.w; q = S.q; c = (C.dt / G.h)^2; χ = C.chi; dt = C.dt; d = dt^2 / 2G.h; bw_lap!(w, u, G)
    g0 = C.gain * dt / 2; lin = !isfinite(C.sat); i1 = 1 / (2C.sat * dt^2); i2 = C.om^2 / 8C.sat
    γ(I) = @inbounds lin ? g0 : g0 / (1 + i1 * (u[I] - um[I])^2 + i2 * (u[I] + um[I])^2)
    f(m) = (p = C.port[m]; amp === nothing || p == 0 ? 0.0 : 4dt * C.b[m] * amp[p] * C.prof[m])
    if out !== nothing; fill!(out, 0.0); for m in C.pe; out[C.port[m]] += C.wt[m] * C.prof[m] * ((amp === nothing ? 0.0 : amp[C.port[m]] * C.prof[m]) - q[m] / 2C.G.edges[m].c); end; end
    Threads.@threads :static for s in G.spans
        o = (s[1] - 1) * n
        if g0 != 0; @inbounds for I in o+s[2]:o+s[3]; g = γ(I); w[I] = u[I] + ((1 + g) * (u[I] - um[I]) + c * w[I]) / (1 - g); end
        elseif χ == 0; @inbounds @simd ivdep for I in o+s[2]:o+s[3]; w[I] = 2u[I] - um[I] + c * w[I]; end
        else; @inbounds for I in o+s[2]:o+s[3]; w[I] = u[I] + dt * bw_kerr((u[I] - um[I]) / dt, 0.0, c * w[I] / dt, χ); end; end
    end
    Threads.@threads :static for k in eachindex(G.irr)
        I = G.irr[k]; s = 0.0; r = 0.0
        for m in C.first[k]:C.first[k+1]-1; s += d * C.b[m]; r += d * ((1 + C.a[m]) * q[m] + f(m)); end           # q+ + q- = (1 + a) q- - b (u+ - u-) + f
        δ = u[I] - um[I]; g = g0 == 0 ? 0.0 : γ(I)
        v = χ == 0 ? u[I] + ((1 + g - s) * δ + c * w[I] + r) / (1 + s - g) : u[I] + dt * bw_kerr(δ / dt, s, (c * w[I] + r - s * δ) / dt, χ); w[I] = v
        for m in C.first[k]:C.first[k+1]-1; q[m] = C.a[m] * q[m] - C.b[m] * (v - um[I]) + f(m); end
    end
    if out !== nothing; for m in C.pe; out[C.port[m]] -= C.wt[m] * C.prof[m] * q[m] / 2C.G.edges[m].c; end; end
    S.u, S.um, S.w = w, u, um; S.t += dt; S
end
"Conserved energy between the last two times: E^2/2 + 3 chi E^4/4 with E = (u - um)/dt, bending energy <u, -lap um>/2, energy of the wall edges."
function bw_energy(S::BWState, C::BWCavity)
    bw_lap!(S.w, S.um, C.G); e = 0.0; h2 = C.G.h^2
    for I in findall(vec(C.G.inside)); v = (S.u[I] - S.um[I]) / C.dt; e += h2 * (v^2 / 2 + 0.75C.chi * v^4) - S.u[I] * S.w[I] / 2; end
    e + sum(C.G.h * g * q^2 / 2 for (g, q) in zip(C.gi, S.q))
end
"Energy density at the nodes (index list, values): (E^2 + |grad u|^2) / 2 with centred differences between the last two times."
function bw_density(S::BWState, C::BWCavity)
    G = C.G; id = findall(vec(G.inside)); n = G.nx; o = zeros(length(id))
    Threads.@threads for k in eachindex(id); I = id[k]; m(J) = (S.u[J] + S.um[J]) / 2; o[k] = ((S.u[I] - S.um[I]) / C.dt)^2 / 2 + ((m(I + 1) - m(I - 1))^2 + (m(I + n) - m(I - n))^2) / 8G.h^2; end
    id, o
end

# ------------------------------------------------------------------ a beam against rays
"Pulse with Gaussian profile exp(-(s/w)^2 - (x/l)^2) (s across, x along the unit direction) and wavelength `lam`, centred at (x0, y0), moving along (vx, vy)."
bw_pulse(x0, y0, vx, vy, w, l, lam) = (x, y, t) -> (a = (x - x0) * vx + (y - y0) * vy - t; b = (y - y0) * vx - (x - x0) * vy; exp(-(b / w)^2 - (a / l)^2) * cos(2π / lam * a))
"""
Centroids at the times `ts` of the classical particles that make up the same pulse: position across N(0, w/2), along N(0, l/2), angle N(0, lam / (2 pi w)),
the widths of |E|^2 and of its angular spectrum. With `blur` = false all particles start on the axis: the ray itself, with the length of the pulse.
"""
function bw_bundle(t::BLTable, x0, y0, vx, vy, w, l, lam, ts; n = 20_000, blur = true, rng = Xoshiro(1))
    X = zeros(length(ts)); Y = zeros(length(ts)); k = 0; D = BWDomain(t); m = 0
    while k < n && m < 20n
        m += 1; b = blur ? w / 2 * randn(rng) : 0.0; a = l / 2 * randn(rng); θ = blur ? lam / (2π * w) * randn(rng) : 0.0; x = x0 - b * vy; y = y0 + b * vx; bw_inside(D, x, y) || continue
        c, s = cos(θ), sin(θ); d = (vx * c - vy * s, vx * s + vy * c); k += 1; S = (x, y, d[1], d[2], -1)            # a head start a < 0 is a straight step back
        T = 0.0; N = bl_next(t, S...)
        for (i, τ) in enumerate(ts); τ += a; while T + N[6] < τ; T += N[6]; S = N[1:5]; N = bl_next(t, S...); end; X[i] += S[1] + (τ - T) * S[3]; Y[i] += S[2] + (τ - T) * S[4]; end
    end
    X ./ k, Y ./ k
end

# ------------------------------------------------------------------ statistics of levels and symbols
"Distance of the sorted sample `x` from the distribution function `F` (Kolmogorov-Smirnov), and its p-value for a sample of independent values."
function bw_ks(x, F); y = sort(x); n = length(y); D = maximum(max(F(v) - (i - 1) / n, i / n - F(v)) for (i, v) in enumerate(y)); z = (sqrt(n) + 0.12 + 0.11 / sqrt(n)) * D
    (D = D, p = z < 0.3 ? 1.0 : clamp(2sum((-1)^(k - 1) * exp(-2k^2 * z^2) for k in 1:100), 0, 1)); end
bw_wigner(s) = 1 - exp(-π * s^2 / 4); bw_poisson(s) = 1 - exp(-s)
"Entropy per symbol, SP 800-90B: 6.3.1 most common value, 6.3.2 collision and 6.3.3 Markov (bits only), 6.3.5 t-tuple and 6.3.6 longest repeated substring."
bw_upper(p, L) = min(1.0, p + 2.576sqrt(p * (1 - p) / (L - 1)))
bw_counts(s, t) = (d = Dict{UInt128, Int}(); for i in 1:length(s)-t+1; k = UInt128(0); for j in 0:t-1; k = k * 0x100 + s[i+j]; end; d[k] = get(d, k, 0) + 1; end; d)      # symbols < 256, t <= 16
bw_mcv(s) = -log2(bw_upper(maximum(values(bw_counts(s, 1))) / length(s), length(s)))
function bw_ttuple(s; cut = 35); L = length(s); p = 0.0; for t in 1:16; q = maximum(values(bw_counts(s, t))); q < cut && break; p = max(p, (q / (L - t + 1))^(1 / t)); end; -log2(bw_upper(p, L)); end
function bw_lrs(s; cut = 35)
    L = length(s); p = 0.0
    for t in 1:16; c = values(bw_counts(s, t)); m = maximum(c); m >= cut && continue; m < 2 && break; p = max(p, (sum(x -> x * (x - 1) / 2, c) / ((L - t + 1) * (L - t) / 2))^(1 / t)); end
    p == 0 ? NaN : -log2(bw_upper(p, L))
end
function bw_collision(s)
    t = Int[]; i = 1; while i < length(s); j = s[i] == s[i+1] ? 2 : 3; i + j - 1 > length(s) && break; push!(t, j); i += j; end
    v = length(t); m = sum(t) / v; x = m - 2.576sqrt(sum(abs2, t .- m) / (v - 1)) / sqrt(v)
    F(q) = 1 / q^-3 * (1 / q^2 + 2 / q + 2) ; f(p) = (q = 1 - p; p / q^2 * (1 + (1 / p - 1 / q) / 2) * F(q) - p / q * (1 / p - 1 / q) / 2)            # Gamma(3, z) e^z = z^2 + 2 z + 2
    x >= f(0.5) && return 1.0; a, b = 0.5, 1 - 1e-12; for _ in 1:100; c = (a + b) / 2; f(c) > x ? (a = c) : (b = c); end; -log2(a)
end
function bw_markov(s)
    L = length(s); p1 = sum(s) / L; n = zeros(2, 2); for i in 1:L-1; n[s[i]+1, s[i+1]+1] += 1; end; P = n ./ max.(sum(n; dims = 2), 1); l(x) = x > 0 ? log2(x) : -Inf; m(k, x) = k == 0 ? 0.0 : k * l(x)
    a, b = l(1 - p1), l(p1); z = max(a + m(127, P[1, 1]), a + m(64, P[1, 2]) + m(63, P[2, 1]), a + l(P[1, 2]) + m(126, P[2, 2]), b + l(P[2, 1]) + m(126, P[1, 1]), b + m(64, P[2, 1]) + m(63, P[1, 2]), b + m(127, P[2, 2]))
    min(-z / 128, 1.0)
end
"Bits of symbols of `k` bits, first bit first."
bw_unpack(s, k) = [Int((x >> (k - j)) & 1) for x in s for j in 1:k]
"""
Chance to guess an APSK symbol when the noise-free field `E` (rms 1) is known and reading adds circular Gaussian noise of variance `v` (Inf: noise alone). The likely
symbol is chosen from one half of `n` draws and scored on the other, so that chance does not make the guess look better than it is. Its mean over fields gives the
entropy that is left against an attacker who knows the cavity and its input.
"""
function bw_guess(E, v, R, P; n = 4000, rng = Xoshiro(1))
    h = zeros(Int, R * P, 2); g = bl_apsk_rings(R); a, s = isinf(v) ? (0.0, sqrt(0.5)) : (1 / sqrt(1 + v), sqrt(v / 2 / (1 + v)))
    for i in 1:n; h[bl_apsk(a * E + s * complex(randn(rng), randn(rng)), R, P; rings = g)+1, 1+isodd(i)] += 1; end; h[argmax(h[:, 1]), 2] / sum(h[:, 2])
end
