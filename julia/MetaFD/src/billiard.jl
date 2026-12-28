# Convex polygon billiard with a circular obstacle at its centre (add-on, not part of the module): the ray side of the photonic
# random number generator of LaTeX/billiards_pic.tex. Needs SpecialFunctions and Random; bl_metal_n and bl_reflect use nothing else.
#
#   rays        BLTable, bl_start, bl_next: exact flight from collision to collision; bl_lyapunov (tangent map), bl_free_orbits
#   numbers     bl_wall_map (Birkhoff coordinates of the wall), bl_bits, bl_orbit_length (cycles in finite precision), bl_predict
#   tests       bl_sts: eight tests of NIST SP 800-22 rev. 1a (checked against the worked examples of that document)
#   light       bl_metal_n, bl_reflect (metal walls), bl_scales (ray, wave and thermal scales of a cavity)
#   APSK        bl_apsk_rings, bl_apsk: equiprobable amplitude and phase keying of a circular Gaussian field
#
# Units: lengths in units of the polygon side unless said otherwise, speed 1. The state after a collision is (x, y, vx, vy, w): the
# point, the outgoing unit velocity and the obstacle just left (w = 1 ... N wall, 0 disc, -1 none). Birkhoff coordinates of a wall
# collision: u = arc length / perimeter in [0, 1), p = sine of the outgoing angle in (-1, 1); the invariant measure is du dp / 2.
using Random, SpecialFunctions

struct BLTable{N}
    vx::NTuple{N, Float64}; vy::NTuple{N, Float64}     # vertices, counter-clockwise, centre of the disc at the origin
    tx::NTuple{N, Float64}; ty::NTuple{N, Float64}     # unit tangent of wall i (vertex i to i + 1); outward normal (ty, -tx)
    d::NTuple{N, Float64}                              # distance of wall i from the origin
    s::NTuple{N, Float64}                              # arc length at vertex i
    per::Float64; area::Float64; r::Float64            # perimeter and area of the polygon alone, radius of the disc
end
function BLTable(v::Vector{<:Tuple}, r::Real)
    N = length(v); e = [v[mod1(i + 1, N)] .- v[i] for i in 1:N]; l = [hypot(q...) for q in e]; t = [e[i] ./ l[i] for i in 1:N]
    all(t[i][1] * t[mod1(i + 1, N)][2] - t[i][2] * t[mod1(i + 1, N)][1] > 1e-12 for i in 1:N) || throw(ArgumentError("vertices must be convex and counter-clockwise"))
    d = [v[i][1] * t[i][2] - v[i][2] * t[i][1] for i in 1:N]
    0 <= r < minimum(d) || throw(ArgumentError("the disc must lie inside the polygon"))
    BLTable{N}(Tuple(Float64(q[1]) for q in v), Tuple(Float64(q[2]) for q in v), Tuple(q[1] for q in t), Tuple(q[2] for q in t), Tuple(d),
               Tuple(sum(l[1:i-1]; init = 0.0) for i in 1:N), sum(l), sum(d .* l) / 2, Float64(r))
end
"Regular n-gon of side 1 with a disc of radius r at its centre; wall 1 is the bottom one."
function bl_regular(n::Int, r::Real)
    R = 1 / (2sinpi(1 / n)); BLTable([(R * cospi(-0.5 - 1 / n + 2k / n), R * sinpi(-0.5 - 1 / n + 2k / n)) for k in 0:n-1], r)
end
"Mean distance between collisions (Santalo): pi x free area / total boundary length."
bl_mean_path(t::BLTable) = π * (t.area - π * t.r^2) / (t.per + 2π * t.r)

"Next collision: (x, y, vx, vy, w, flight length, cosine at the disc or 0 at a wall)."
@inline function bl_next(t::BLTable{N}, x, y, vx, vy, w) where {N}
    if w != 0 && t.r > 0
        b = x * vx + y * vy; q = b^2 - (x^2 + y^2 - t.r^2)
        if b < 0 && q > 0
            τ = -b - sqrt(q); x += τ * vx; y += τ * vy; c = sqrt(q) / t.r; g = hypot(x, y); nx = x / g; ny = y / g; k = 2(vx * nx + vy * ny)
            vx -= k * nx; vy -= k * ny; g = hypot(vx, vy)                          # without this the speed drifts away from 1 exponentially
            return t.r * nx, t.r * ny, vx / g, vy / g, 0, τ, c
        end
    end
    τ = Inf; j = 0
    @inbounds for i in 1:N
        i == w && continue
        vn = vx * t.ty[i] - vy * t.tx[i]
        if vn > 0; s = (t.d[i] - (x * t.ty[i] - y * t.tx[i])) / vn; s < τ && (τ = s; j = i); end
    end
    j == 0 && error("ray lost")
    @inbounds begin
        k = 2(vx * t.ty[j] - vy * t.tx[j]); return x + τ * vx, y + τ * vy, vx - k * t.ty[j], vy + k * t.tx[j], j, τ, 0.0
    end
end

"Birkhoff coordinates (u, p) of a state that has just left a wall, and back."
function bl_birkhoff(t::BLTable, S)
    x, y, vx, vy, w = S; ((t.s[w] + (x - t.vx[w]) * t.tx[w] + (y - t.vy[w]) * t.ty[w]) / t.per, vx * t.tx[w] + vy * t.ty[w])
end
function bl_state(t::BLTable{N}, u, p) where {N}
    a = clamp(u, 0, prevfloat(1.0)) * t.per; w = 1; while w < N && a >= t.s[w+1]; w += 1; end
    a -= t.s[w]; c = sqrt(max(0.0, 1 - p^2)); (t.vx[w] + a * t.tx[w], t.vy[w] + a * t.ty[w], p * t.tx[w] - c * t.ty[w], p * t.ty[w] + c * t.tx[w], w)
end
"Random wall state, distributed as the invariant measure."
bl_start(t::BLTable, rng) = bl_state(t, rand(rng), 2rand(rng) - 1)
"Next wall collision, through the disc if it is in the way: the map (u, p) -> (u', p')."
@inline function bl_wall(t::BLTable, S); while true; S = bl_next(t, S[1], S[2], S[3], S[4], S[5]); S[5] != 0 && return (S[1], S[2], S[3], S[4], S[5]); end; end
bl_wall_map(t::BLTable, u, p) = bl_birkhoff(t, bl_wall(t, bl_state(t, u, p)))

"""
Largest Lyapunov exponent from the tangent map over `n` collisions (walls and disc). Free flight: dq += tau dθ. Wall: sign change. Disc:
dθ -> -(dθ + 2 dq / (r cos)). Returns the exponent per unit length and per collision, the mean path, and the number of disc collisions.
"""
function bl_lyapunov(t::BLTable, n::Int; rng = Xoshiro(1), skip = 100)
    S = bl_start(t, rng); q = 0.6; a = 0.8; L = 0.0; T = 0.0; nd = 0
    for i in 1-skip:n
        x, y, vx, vy, w, τ, c = bl_next(t, S[1], S[2], S[3], S[4], S[5]); S = (x, y, vx, vy, w)
        q += τ * a; w == 0 ? ((q, a) = (-q, -(a + 2q / (t.r * c)))) : ((q, a) = (-q, -a))
        m = hypot(q, a); q /= m; a /= m; if i > 0; L += log(m); T += τ; nd += w == 0; end
    end
    (len = L / T, col = L / n, path = T / n, disc = nd)
end

"""
Orbits of the empty regular triangle, square or hexagon (n = 3, 4, 6) that stay away from the centre. Every other orbit of these polygons is dense
in directions that are not lattice directions, so it is enough to follow lattice directions up to `kmax`. Returns the largest distance d such that an
orbit keeps all its chords at least d from the centre: a disc with radius above d is hit by every orbit. `m` starting points per direction.
"""
function bl_free_orbits(n::Int; kmax = 12, m = 2000, hits = 400)
    n in (3, 4, 6) || throw(ArgumentError("only the regular polygons that tile the plane")); t = bl_regular(n, 0.0); best = 0.0; dir = (0, 0)
    e2 = n == 4 ? (0.0, 1.0) : (0.5, sqrt(3) / 2)
    for a in -kmax:kmax, b in 0:kmax
        (gcd(a, b) == 1 && (b > 0 || a > 0)) || continue
        g = hypot(a + b * e2[1], b * e2[2]); vx = (a + b * e2[1]) / g; vy = b * e2[2] / g; vy > 1e-9 || continue      # leave wall 1 upward
        for i in 1:m
            S = (t.vx[1] + (i - 0.5) / m, t.vy[1], vx, vy, 1); d = Inf
            for _ in 1:hits; d = min(d, abs(S[1] * S[4] - S[2] * S[3])); d <= best && break; q = bl_next(t, S...); S = q[1:5]; end
            d > best && (best = d; dir = (a, b))
        end
    end
    (d = best, dir = dir, apothem = t.d[1])
end
"Number of wall collisions between two visits to the disc, over `n` visits: counts[k + 1] visits had k wall collisions in between (last bin: more)."
function bl_runs(t::BLTable, n::Int; rng = Xoshiro(1), kmax = 10_000)
    c = zeros(Int, kmax + 2); S = bl_start(t, rng); k = 0; m = -1
    while m < n; S = bl_next(t, S[1], S[2], S[3], S[4], S[5])[1:5]; if S[5] == 0; m += 1; m > 0 && (c[min(k, kmax + 1)+1] += 1); k = 0; else; k += 1; end; end
    c
end

"""
Autocorrelation of two observables along the wall collisions of one orbit of `M` steps, at the lags `ns`: |p| (angle) and cos 2 pi u (which corner the
ray is in). Both are normalised to 1 at lag 0 with the exact variances 1/12 and 1/2.
"""
function bl_memory(t::BLTable, M::Int, ns; rng = Xoshiro(1))
    S = bl_start(t, rng); a = Vector{Float64}(undef, M); b = similar(a)
    for i in 1:M; S = bl_wall(t, S); u, p = bl_birkhoff(t, S); a[i] = abs(p) - 0.5; b[i] = cospi(2u); end
    c(x, n, v) = (s = 0.0; for i in 1:M-n; s += x[i] * x[i+n]; end; s / (M - n) / v)
    ([c(a, n, 1 / 12) for n in ns], [c(b, n, 1 / 2) for n in ns])
end
"""
Rays enter at the middle of one corner region (all angles, invariant measure; corner region k = the wall within half a side of vertex k) and end at a wall
collision with probability `q` per collision (wall or disc). Share of the rays that end in each corner region, the starting one first.
"""
function bl_corner_share(t::BLTable{N}, q; n = 10^6, rng = Xoshiro(1)) where {N}
    h = zeros(Int, N); region(S) = mod(round(Int, N * bl_birkhoff(t, S)[1]), N)
    for _ in 1:n
        S = bl_state(t, (1 + (rand(rng) - 0.5)) / N, 2rand(rng) - 1); while true; S = bl_next(t, S[1], S[2], S[3], S[4], S[5])[1:5]; S[5] != 0 && rand(rng) < q && break; S[5] == 0 && rand(rng) < q && (S = bl_wall(t, S); break); end
        h[mod(region(S) - 1, N)+1] += 1
    end
    h ./ n
end

# ------------------------------------------------------------------ numbers from an orbit
"`n` wall positions u, one every `every` wall collisions, from the seed (u0, p0)."
function bl_sequence(t::BLTable, u0, p0, n::Int; every::Int = 1)
    S = bl_state(t, u0, p0); o = Vector{Float64}(undef, n)
    for i in 1:n; for _ in 1:every; S = bl_wall(t, S); end; o[i] = bl_birkhoff(t, S)[1]; end
    o
end
"The `k` leading bits of every number, after `drop` bits are discarded."
function bl_bits(u::AbstractVector, k::Int; drop::Int = 0)
    b = BitVector(undef, k * length(u)); for (i, x) in enumerate(u); z = floor(Int, x * 2.0^(k + drop)) & (1 << k - 1); for j in 1:k; b[(i-1)*k+j] = (z >> (k - j)) & 1 == 1; end; end
    b
end
"""
Wall map on a grid of `b` bits for u and `b` bits for p: number of steps before a state returns, as (tail, cycle), from the start `rng` picks.
A random map on 2^(2b) states repeats after sqrt(pi/2) 2^b steps in the mean.
"""
function bl_orbit_length(t::BLTable, b::Int; rng = Xoshiro(1))
    M = 1 << b; f((i, j)) = ((u, p) = bl_wall_map(t, (i + 0.5) / M, 2(j + 0.5) / M - 1); (min(floor(Int, u * M), M - 1), clamp(floor(Int, (p + 1) / 2 * M), 0, M - 1)))
    x0 = (rand(rng, 0:M-1), rand(rng, 0:M-1)); pw = 1; c = 1; a = x0; h = f(x0)                                 # Brent
    while a != h; if pw == c; a = h; pw *= 2; c = 0; end; h = f(h); c += 1; end
    a = x0; h = x0; for _ in 1:c; h = f(h); end; m = 0; while a != h; a = f(a); h = f(h); m += 1; end
    (tail = m, cycle = c)
end
"""
An observer sees two consecutive wall positions with `k` bits each, draws the straight line between them (through the disc if it is in the way
the attempt is skipped) and predicts the following wall positions. Median number of further positions right to within `tol` of the perimeter.
"""
function bl_predict(t::BLTable, k::Int; trials = 2001, tol = 1 / 32, rng = Xoshiro(1), nmax = 500)
    r(u) = (floor(u * 2.0^k) + 0.5) / 2.0^k; o = Int[]
    while length(o) < trials
        S = bl_start(t, rng); Q = bl_next(t, S...); Q[5] == 0 && continue
        a = bl_state(t, r(bl_birkhoff(t, S)[1]), 0.0); b = bl_state(t, r(bl_birkhoff(t, Q[1:5])[1]), 0.0); a[5] == b[5] && continue
        dx = b[1] - a[1]; dy = b[2] - a[2]; g = hypot(dx, dy); w = b[5]; vx = dx / g; vy = dy / g; c = 2(vx * t.ty[w] - vy * t.tx[w])
        P = (b[1], b[2], vx - c * t.ty[w], vy + c * t.tx[w], w); T = Q[1:5]; n = 0
        while n < nmax
            P = bl_wall(t, P); T = bl_wall(t, T); e = abs(bl_birkhoff(t, P)[1] - bl_birkhoff(t, T)[1]); min(e, 1 - e) > tol && break; n += 1
        end
        push!(o, n)
    end
    sort!(o)[(end+1)÷2]
end

# ------------------------------------------------------------------ statistical tests, NIST SP 800-22 rev. 1a, sections 2.1 - 2.4, 2.6, 2.11 - 2.13
bl_igamc(a, x) = gamma_inc(a, max(x, 0.0))[2]
bl_frequency(e) = (n = length(e); erfc(abs(2count(e) - n) / sqrt(n) / sqrt(2)))
function bl_block(e, M); N = length(e) ÷ M; c = 4M * sum((count(view(e, (i-1)*M+1:i*M)) / M - 0.5)^2 for i in 1:N); bl_igamc(N / 2, c / 2); end
function bl_runs_test(e)
    n = length(e); π1 = count(e) / n; abs(π1 - 0.5) >= 2 / sqrt(n) && return 0.0
    V = 1 + count(i -> e[i] != e[i+1], 1:n-1); erfc(abs(V - 2n * π1 * (1 - π1)) / (2sqrt(2n) * π1 * (1 - π1)))
end
function bl_longest(e)
    n = length(e)
    M, lo, pr = n < 6272 ? (8, 1, [0.2148, 0.3672, 0.2305, 0.1875]) : n < 750_000 ? (128, 4, [0.1174, 0.2430, 0.2493, 0.1752, 0.1027, 0.1124]) :
                (10_000, 10, [0.0882, 0.2092, 0.2483, 0.1933, 0.1208, 0.0675, 0.0727])
    N = n ÷ M; v = zeros(length(pr))
    for i in 1:N; m = 0; c = 0; for j in (i-1)*M+1:i*M; c = e[j] ? c + 1 : 0; m = max(m, c); end; v[clamp(m - lo + 1, 1, length(pr))] += 1; end
    bl_igamc((length(pr) - 1) / 2, sum((v .- N .* pr) .^ 2 ./ (N .* pr)) / 2)
end
function bl_dft(e, fft)
    n = length(e); a = abs.(fft([b ? 1.0 : -1.0 for b in e])[1:n÷2]); T = sqrt(log(1 / 0.05) * n); erfc(abs(count(<(T), a) - 0.95n / 2) / sqrt(n * 0.95 * 0.05 / 4) / sqrt(2))
end
function bl_patterns(e, m); m <= 0 && return Int[]; n = length(e); c = zeros(Int, 1 << m); z = 0; for i in 1:m-1; z = 2z + e[i]; end
    for i in m:n+m-1; z = (2z + e[mod1(i, n)]) & (1 << m - 1); c[z+1] += 1; end; c; end
function bl_serial(e, m)
    n = length(e); ψ(k) = k <= 0 ? 0.0 : 2.0^k / n * sum(abs2, bl_patterns(e, k)) - n; a, b, c = ψ(m), ψ(m - 1), ψ(m - 2)
    (bl_igamc(2.0^(m - 2), (a - b) / 2), bl_igamc(2.0^(m - 3), (a - 2b + c) / 2))
end
function bl_apen(e, m); n = length(e); φ(k) = sum(x -> x == 0 ? 0.0 : x / n * log(x / n), bl_patterns(e, k)); bl_igamc(2.0^(m - 1), n * (log(2) - (φ(m) - φ(m + 1)))); end
function bl_cusum(e)
    n = length(e); s = 0; z = 0; for b in e; s += 2b - 1; z = max(z, abs(s)); end; Φ(x) = erfc(-x / sqrt(2)) / 2; q = sqrt(n)
    1 - sum(Φ((4k + 1) * z / q) - Φ((4k - 1) * z / q) for k in ceil(Int, (-n / z + 1) / 4):floor(Int, (n / z - 1) / 4); init = 0.0) +
        sum(Φ((4k + 3) * z / q) - Φ((4k + 1) * z / q) for k in ceil(Int, (-n / z - 3) / 4):floor(Int, (n / z - 1) / 4); init = 0.0)
end
const BL_STS = ("frequency", "block frequency", "runs", "longest run", "spectral", "serial 1", "serial 2", "approximate entropy", "cumulative sums")
"p-values of the eight tests (nine numbers, in the order of BL_STS) for one bit string."
bl_sts(e; fft, m = 10) = (s = bl_serial(e, m); (bl_frequency(e), bl_block(e, 128), bl_runs_test(e), bl_longest(e), bl_dft(e, fft), s[1], s[2], bl_apen(e, m - 2), bl_cusum(e)))

# ------------------------------------------------------------------ light: metal walls and the scales of a cavity
# Lorentz-Drude model of Rakic et al., Appl. Opt. 37, 5271 (1998): plasma energy, then (strength, width, resonance), all in eV.
const BL_METALS = Dict(:Al => (14.98, ((0.523, 0.047, 0.0), (0.227, 0.333, 0.162), (0.050, 0.312, 1.544), (0.166, 1.351, 1.808), (0.030, 3.382, 3.473))),
                       :Cu => (10.83, ((0.575, 0.030, 0.0), (0.061, 0.378, 0.291), (0.104, 1.056, 2.957), (0.723, 3.213, 5.300), (0.638, 4.305, 11.18))),
                       :Ag => (9.01,  ((0.845, 0.048, 0.0), (0.065, 3.886, 0.816), (0.124, 0.452, 4.481), (0.011, 0.065, 8.185), (0.840, 0.916, 9.083), (5.646, 2.419, 20.29))),
                       :Au => (9.03,  ((0.760, 0.053, 0.0), (0.024, 0.241, 0.415), (0.010, 0.345, 0.830), (0.071, 0.870, 2.969), (0.601, 2.494, 4.304), (4.384, 2.214, 13.32))),
                       :Ti => (7.29,  ((0.148, 0.082, 0.0), (0.899, 2.276, 0.777), (0.393, 2.518, 1.545), (0.187, 1.663, 2.509), (0.001, 1.762, 19.43))))
# Linear temperature coefficients of electrical resistivity alpha_R (1/K near 25 C) for scaling the Drude damping rate.
const BL_METAL_ALPHA = Dict(:Cu => 0.0039, :Al => 0.0043, :Ag => 0.0038, :Au => 0.0034, :Ti => 0.0038)
# Representative CMOS barrier/liner optical constants (940-1550 nm); TaN/TiN vary with stoichiometry, Al2O3 is lossless.
const BL_BARRIERS = Dict(:TaN => 2.9 + 2.8im, :TiN => 1.8 + 3.3im, :Al2O3 => 1.75 + 0.0im)
"Complex index n + ik of the metal at wavelength `lam` (um)."
function bl_metal_n(m::Symbol, lam); wp, L = BL_METALS[m]; E = 1.239841984 / lam; sqrt(1 + sum(f * wp^2 / (w0^2 - E^2 - im * E * g) for (f, g, w0) in L)); end
"Complex index n + ik of metal `m` at wavelength `lam` (um) and temperature `T` (C), scaling the Drude damping by 1 + alpha_R (T - 25)."
function bl_metal_n(m::Symbol, lam, T::Real)
    haskey(BL_BARRIERS, m) && return BL_BARRIERS[m]
    wp, L = BL_METALS[m]; E = 1.239841984 / lam; x = max(0.1, 1 + get(BL_METAL_ALPHA, m, 0.0039) * (T - 25.0))
    sqrt(1 + sum(f * wp^2 / (w0^2 - E^2 - im * E * g * (k == 1 ? x : 1.0)) for (k, (f, g, w0)) in enumerate(L)))
end
"Planar transfer-matrix reflectance of a multilayer stack `layers = [(n_j, d_j_um), ...]` on substrate `nsub` from incident index `n1` at angle `θ` (rad); pol = :E (s-pol at wall / slab TM) or :H (p-pol / slab TE)."
function bl_tmm_reflect(n1, layers, nsub, θ, pol::Symbol; lam = 0.94)
    k0 = 2π / lam; kx = n1 * sin(θ)
    kz(n) = (q = sqrt(complex(n^2 - kx^2)); imag(q) < 0 ? -q : q)
    eta(n, q) = pol == :E ? q : q / n^2
    M = ComplexF64[1 0; 0 1]
    for (n, d) in layers
        q = kz(n); e = eta(n, q); ph = k0 * q * d; c = cos(ph); s = sin(ph)
        M = M * ComplexF64[c (-im * s / e); (-im * e * s) c]
    end
    e1 = eta(n1, kz(n1)); es = eta(nsub, kz(nsub))
    abs2((e1 * (M[1, 1] + M[1, 2] * es) - (M[2, 1] + M[2, 2] * es)) / (e1 * (M[1, 1] + M[1, 2] * es) + (M[2, 1] + M[2, 2] * es)))
end
"Multilayer reflectance averaged over the ergodic invariant measure cos θ dθ."
bl_tmm_mean(n1, layers, nsub, pol::Symbol; lam = 0.94, m = 1000) = sum(bl_tmm_reflect(n1, layers, nsub, asin((i - 0.5) / m), pol; lam) for i in 1:m) / m
"Power reflectance of a wall between index `n1` and (complex) `n2` at angle θ. pol = :E: E out of the chip plane, :H: H out of the plane."
function bl_fresnel(n1, n2, θ, pol::Symbol)
    c1 = cos(θ); c2 = sqrt(complex(1 - (n1 / n2 * sin(θ))^2)); imag(n2 * c2) < 0 && (c2 = -c2)
    pol == :E ? abs2((n1 * c1 - n2 * c2) / (n1 * c1 + n2 * c2)) : abs2((n2 * c1 - n1 * c2) / (n2 * c1 + n1 * c2))
end
"Reflectance averaged over the invariant measure cos θ dθ (what a ray meets on average in an ergodic cavity)."
bl_reflect(n1, n2, pol; m = 4000) = sum(bl_fresnel(n1, n2, asin((i - 0.5) / m), pol) for i in 1:m) / m

"""
Scales of a cavity: side `a` (um), table `t` (side 1), effective index `n`, group index `ng`, wavelength `lam` (um), mean wall reflectance `R`, total port width
`w` (um), Lyapunov exponent per unit length for side 1, thermo-optic coefficient `dn` (1/K).
"""
function bl_scales(; a, t::BLTable, n, ng, lam, R, w, lyap, dn)
    C = 299.792458; path = a * bl_mean_path(t); B = a * (t.per + 2π * t.r); A = a^2 * (t.area - π * t.r^2); k = 2π * n / lam; pw = w / B; q = 1 - R + pw  # um/ps
    τ = path / q * ng / C; dν = 1 / (2π * τ) * 1e3                                                                                  # ps, GHz
    (path = path, bounces = 1 / q, tau_ps = τ, Q = 2π * C / lam * τ, dnu_GHz = dν, port = pw / q, area = A, boundary = B, modes = A * k^2 / 4π - B * k / 4π,
     spacing_GHz = 1e3 * C / (n * ng * 2π * A / lam), ehrenfest = log(a * n / lam) / (lyap * bl_mean_path(t)), stretch_bits = lyap * bl_mean_path(t) / q / log(2),
     dT = dν / (C / lam / ng * dn * 1e3), channels = w / (lam / 2n), gap = a * (minimum(t.d) - t.r))
end

# ------------------------------------------------------------------ amplitude and phase shift keying of a random field
"Ring limits (as multiples of the rms amplitude) that a circular Gaussian field fills with equal probability: |E|^2 is exponential."
bl_apsk_rings(R::Int) = [sqrt(-log(1 - k / R)) for k in 1:R-1]
"Symbol 0 ... R P - 1 of a field E (rms amplitude 1): ring * P + sector."
function bl_apsk(E::Complex, R::Int, P::Int; rings = bl_apsk_rings(R)); k = count(<(abs(E)), rings); k * P + min(floor(Int, mod(angle(E), 2π) / 2π * P), P - 1); end
"Share of symbols read wrong when the field with mean `photons` per reading is read by dual homodyne detection (noise of one photon in all, the vacuum of both copies)."
function bl_apsk_error(photons, R, P; n = 200_000, rng = Xoshiro(1))
    g() = complex(randn(rng), randn(rng)) / sqrt(2); s = 1 / sqrt(photons); rg = bl_apsk_rings(R)
    count(_ -> (E = g(); bl_apsk(E, R, P; rings = rg) != bl_apsk((E + s * g()) / sqrt(1 + s^2), R, P; rings = rg)), 1:n) / n
end
