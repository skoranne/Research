# Three-dimensional check of the parts of the billiard chip (add-on, not part of the module). Include src/billiard_pic.jl and what it needs first.
#
# Full Maxwell equations, explicit staggered grid, fourth-order differences in space, leapfrog in time, units c = 1, lengths in um. KernelAbstractions: CPU and CUDA.
# The nitride film (thickness BP.t) lies in oxide that is equal above and below, so the middle plane z = 0 is a mirror: for the guided mode with E normal to the chip, Ez, Hx, Hy
# are even and Ex, Ey, Hz are odd in z. Only z > 0 is computed. The same symmetry forbids conversion into the mode with E in the plane as long as the side walls are vertical.
# Grid: Ex (i+1/2, j, k), Ey (i, j+1/2, k), Ez (i, j, k+1/2), H on the faces, plane k = 1 at z = 0. Edges of the core are averaged (harmonic along the normal, arithmetic across).
# Copper: one Drude term that has the index of bl_metal_n at the carrier wavelength, on the cells whose sample point is in the metal.
#
#   bp3_mode     vector mode of a guide (or of the film) on the same grid
#   bp3_run      pulse through a part, amplitudes of the guide mode at monitors
#   bp3_mmi, bp3_bend, bp3_crossing, bp3_port, bp3_wall     the parts, with the geometry of the two-dimensional models
using KernelAbstractions, LinearAlgebra, SparseArrays
const BP3_C = (9 / 8, 1 / 24)

"Share of the core in the cell around (x, y) and direction cosine squared of the edge normal along x."
function bp3_fill(inside, x, y, h)
    c = inside(x, y); all(inside(x + a, y + b) == c for a in (-h / 2, 0.0, h / 2), b in (-h / 2, 0.0, h / 2)) && return (Float64(c), 0.5)
    n = 0; mx = 0.0; my = 0.0; for a in ((1:10) .- 5.5) ./ 10, b in ((1:10) .- 5.5) ./ 10; if inside(x + a * h, y + b * h); n += 1; mx += a; my += b; end; end
    (n / 100, mx^2 + my^2 < 1e-12 ? 0.5 : mx^2 / (mx^2 + my^2))
end
"Inverse permittivity seen by a field component: `f` share of the core, `w` weight of the harmonic mean (field along the normal)."
bp3_inv(f, w, e1, e2) = w * (f / e1 + (1 - f) / e2) + (1 - w) / (f * e1 + (1 - f) * e2)

# ------------------------------------------------------------------ modes on the grid
bp3_dfwd(n, h; odd = false, even = false) = ((c1, c2) = BP3_C ./ h; D = spzeros(n, n); add(i, j, v) = j < 1 ? (odd && j == 0 && (D[i, 2] -= v); even && j == 0 && (D[i, 2] += v)) : j <= n && (D[i, j] += v); for i in 1:n; add(i, i + 1, c1); add(i, i, -c1); add(i, i + 2, -c2); add(i, i - 1, c2); end; D)
bp3_dbwd(n, h; even = false, odd = false) = ((c1, c2) = BP3_C ./ h; D = spzeros(n, n); add(i, j, v) = j < 1 ? (even && (D[i, 1-j] += v); odd && (D[i, 1-j] -= v)) : j <= n && (D[i, j] += v); for i in 1:n; add(i, i, c1); add(i, i - 1, -c1); add(i, i + 1, -c2); add(i, i - 2, c2); end; D)
"""
Mode of a guide of width `w` (`Inf`: the bare film) for polarization `pol` (`:TM`: E normal to chip, PEC at z = 0; `:TE`: E in plane, PMC at z = 0) and thickness `t_film`.
Lateral points u = (j - 1) h - `half`, j = 1:nu. Returns the index and profiles Eu, Ez, Hu, Hz [lateral, z], normalized to unit half-domain flux.
"""
function bp3_mode(w, half, nu, h, hz, nz; lam = BP.lam, n1 = bp_sin(lam), n2 = bp_ox(), t_film = BP.t, pol::Symbol = :TM,
                  guess = nothing)
    pol in (:TM, :TE) || throw(ArgumentError("pol must be :TM or :TE"))
    ns = pic_slab_mode(n1, n2, t_film, lam; pol = pol == :TM ? :H : :E).neff
    g0 = guess !== nothing ? guess : (isinf(w) ? ns : pic_slab_mode(ns, n2, w, lam; pol = pol == :TM ? :E : :H).neff)
    M, Q, k0 = bp3_operator(w, half, nu, h, hz, nz; lam, n1, n2, t_film, pol); N = nu * nz
    keep = pol == :TM ? [nu+1:N; N+1:2N] : collect(1:2N); U(j) = (j - 1) * h - half
    F = lu(M - (k0 * g0)^2 * I)
    prof(j, k) = (isinf(w) ? 1.0 : exp(-(U(j) / max(w, 0.2))^2)) * exp(-4 * (k - 0.5) * hz)
    x = pol == :TM ? [zeros(N - nu); vec([prof(j, k) for j in 1:nu, k in 1:nz])] : [vec([prof(j, k) for j in 1:nu, k in 1:nz]); zeros(N)]
    b2 = 0.0
    for _ in 1:14; y = F \ x; b2 = (k0 * g0)^2 + dot(x, x) / dot(x, y); x = y ./ norm(y); end
    β = sqrt(b2); E = zeros(2N); E[keep] = x; H = Q * E ./ β
    r(v, a) = reshape(v[(1:N) .+ a * N], nu, nz); Eu, Ez, Hu, Hz = r(E, 0), r(E, 1), r(H, 0), r(H, 1)
    wz = reshape([k == 1 ? 0.5 : 1.0 for k in 1:nz], 1, nz)
    s = sum(wz .* Eu .* Hz) - sum(Ez .* Hu)
    dom = pol == :TM ? Ez[(nu+1)÷2, 1] : Eu[(nu+1)÷2, 1]
    g = (dom == 0 ? 1.0 : sign(dom)) / sqrt(abs(s))
    (n = β / k0, Eu = g .* Eu, Ez = g .* Ez, Hu = g .* Hu, Hz = g .* Hz, residual = norm(M * x - b2 * x) / b2,
     inplane = sum(abs2, Eu) / max(sum(abs2, Ez), 1e-30))
end
"Matrix whose eigenvalues are the squared propagation constants of the modes (Eu, Ez) for `pol` (:TM or :TE) and thickness `t_film`, and the one that gives (Hu, Hz) x beta."
function bp3_operator(w, half, nu, h, hz, nz; lam, n1, n2, t_film = BP.t, pol::Symbol = :TM)
    pol in (:TM, :TE) || throw(ArgumentError("pol must be :TM or :TE"))
    k0 = 2π / lam; kf = round(Int, t_film / 2 / hz); abs(kf * hz - t_film / 2) < 1e-9 || throw(ArgumentError("hz must divide half the film"))
    e1, e2 = n1^2, n2^2; f(u) = isinf(w) ? 1.0 : clamp((w / 2 - abs(u)) / h + 0.5, 0.0, 1.0); U(j) = (j - 1) * h - half; I2 = sparse(1.0I, nu, nu); Iz = sparse(1.0I, nz, nz); Du(A) = kron(Iz, A); Dz(A) = kron(A, I2)
    lay(k) = k <= kf ? 1.0 : k == kf + 1 ? 0.5 : 0.0; em(k) = (l = lay(k); l * e1 + (1 - l) * e2)
    xx = [1 / (f(U(j)) * em(k) + (1 - f(U(j))) * e2) for j in 1:nu, k in 1:nz]; yy = [1 / bp3_inv(f(U(j) + h / 2), 1.0, em(k), e2) for j in 1:nu, k in 1:nz]; zz = [(g = k <= kf ? f(U(j)) : 0.0; g * e1 + (1 - g) * e2) for j in 1:nu, k in 1:nz]
    (uf, ub) = isinf(w) ? (spzeros(nu, nu), spzeros(nu, nu)) : (bp3_dfwd(nu, h), bp3_dbwd(nu, h))
    zf = bp3_dfwd(nz, hz; odd = pol == :TM, even = pol == :TE); zb = bp3_dbwd(nz, hz; even = pol == :TM, odd = pol == :TE)
    V(a) = spdiagm(vec(a)); N = nu * nz; Id = sparse(1.0I, N, N)
    A = V(xx) * hcat(-Dz(zb), Du(ub)); P = vcat(Du(uf) * A / k0 + k0 * hcat(spzeros(N, N), Id), Dz(zf) * A / k0 - k0 * hcat(Id, spzeros(N, N)))                      # beta (Eu, Ez) = P (Hu, Hz)
    B = hcat(-Dz(zf), Du(uf)); Q = vcat(-Du(ub) * B / k0 - k0 * hcat(spzeros(N, N), V(zz)), -Dz(zb) * B / k0 + k0 * hcat(V(yy), spzeros(N, N)))                      # beta (Hu, Hz) = Q (Eu, Ez)
    keep = pol == :TM ? [nu+1:N; N+1:2N] : collect(1:2N); ((P * Q)[keep, keep], Q, k0)
end
"Indices above that of the oxide of all modes of a guide of width `w` with `pol` symmetry about z = 0 (subspace iteration)."
function bp3_guided(w; h = 0.04, hz = 0.05, half = 1.6, m = 6, lam = BP.lam, n1 = bp_sin(lam), n2 = bp_ox(), t_film = BP.t, pol::Symbol = :TM)
    nu = 2round(Int, half / h) + 1; M, _, k0 = bp3_operator(w, (nu - 1) / 2 * h, nu, h, hz, round(Int, 1.6 / hz); lam, n1, n2, t_film, pol); F = lu(M - (k0 * (n1 - 0.05))^2 * I); X = randn(Xoshiro(1), size(M, 1), 2m)
    for _ in 1:40; X = Matrix(qr(F \ X).Q); end; sort([real(sqrt(v)) / k0 for v in eigvals(X' * (M * X)) .+ 0im if real(v) > (k0 * n2)^2]; rev = true)
end

# The carrier of the pulse is shifted so that the leapfrog step acts on it exactly as the wave number k0 of the mode solver.
# ------------------------------------------------------------------ time stepping: arrays carry two ghost cells on each side
@kernel function bp3_h!(Hx, Hy, Hz, @Const(Ex), @Const(Ey), @Const(Ez), @Const(xi), @Const(xh), @Const(yi), @Const(yh), @Const(zi), @Const(zh), dt, x1, x2, y1, y2, z1, z2)
    I0 = @index(Global, NTuple); i, j, k = I0 .+ 2
    @inbounds begin
        dyEz = (y1 * (Ez[i, j+1, k] - Ez[i, j, k]) - y2 * (Ez[i, j+2, k] - Ez[i, j-1, k])); dzEy = z1 * (Ey[i, j, k+1] - Ey[i, j, k]) - z2 * (Ey[i, j, k+2] - Ey[i, j, k-1])
        dzEx = z1 * (Ex[i, j, k+1] - Ex[i, j, k]) - z2 * (Ex[i, j, k+2] - Ex[i, j, k-1]); dxEz = x1 * (Ez[i+1, j, k] - Ez[i, j, k]) - x2 * (Ez[i+2, j, k] - Ez[i-1, j, k])
        dxEy = x1 * (Ey[i+1, j, k] - Ey[i, j, k]) - x2 * (Ey[i+2, j, k] - Ey[i-1, j, k]); dyEx = (y1 * (Ex[i, j+1, k] - Ex[i, j, k]) - y2 * (Ex[i, j+2, k] - Ex[i, j-1, k]))
        a, b, c = I0; s = xi[a] + yh[b] + zh[c]; Hx[i, j, k] = ((1 - s) * Hx[i, j, k] - dt * (dyEz - dzEy)) / (1 + s)
        s = xh[a] + yi[b] + zh[c]; Hy[i, j, k] = ((1 - s) * Hy[i, j, k] - dt * (dzEx - dxEz)) / (1 + s); s = xh[a] + yh[b] + zi[c]; Hz[i, j, k] = ((1 - s) * Hz[i, j, k] - dt * (dxEy - dyEx)) / (1 + s)
    end
end
@inline bp3_eps(m, a, b, c, kf, e2) = @inbounds c <= kf ? m[a, b, 1] : c == kf + 1 ? m[a, b, 2] : e2
@kernel function bp3_e!(Ex, Ey, Ez, @Const(Hx), @Const(Hy), @Const(Hz), @Const(mx), @Const(my), @Const(mz), @Const(xi), @Const(xh), @Const(yi), @Const(yh), @Const(zi), @Const(zh), dt, x1, x2, y1, y2, z1, z2, kf, e2)
    I0 = @index(Global, NTuple); i, j, k = I0 .+ 2
    @inbounds begin
        dyHz = (y1 * (Hz[i, j, k] - Hz[i, j-1, k]) - y2 * (Hz[i, j+1, k] - Hz[i, j-2, k])); dzHy = z1 * (Hy[i, j, k] - Hy[i, j, k-1]) - z2 * (Hy[i, j, k+1] - Hy[i, j, k-2])
        dzHx = z1 * (Hx[i, j, k] - Hx[i, j, k-1]) - z2 * (Hx[i, j, k+1] - Hx[i, j, k-2]); dxHz = x1 * (Hz[i, j, k] - Hz[i-1, j, k]) - x2 * (Hz[i+1, j, k] - Hz[i-2, j, k])
        dxHy = x1 * (Hy[i, j, k] - Hy[i-1, j, k]) - x2 * (Hy[i+1, j, k] - Hy[i-2, j, k]); dyHx = (y1 * (Hx[i, j, k] - Hx[i, j-1, k]) - y2 * (Hx[i, j+1, k] - Hx[i, j-2, k]))
        a, b, c = I0; s = xh[a] + yi[b] + zi[c]; Ex[i, j, k] = ((1 - s) * Ex[i, j, k] + dt * bp3_eps(mx, a, b, c, kf, e2) * (dyHz - dzHy)) / (1 + s)
        s = xi[a] + yh[b] + zi[c]; Ey[i, j, k] = ((1 - s) * Ey[i, j, k] + dt * bp3_eps(my, a, b, c, kf, e2) * (dzHx - dxHz)) / (1 + s); s = xi[a] + yi[b] + zh[c]; Ez[i, j, k] = ((1 - s) * Ez[i, j, k] + dt * bp3_eps(mz, a, b, c, kf, e2) * (dxHy - dyHx)) / (1 + s)
    end
end
"Drude current in the metal (eps = 1 - wp^2 / (w^2 + i g w)); the update of E above used 1/eps = 1 there."
@kernel function bp3_j!(Ex, Ey, Ez, Jx, Jy, Jz, @Const(gx), @Const(gy), @Const(gz), ja, jb, dt)
    a, b, c = @index(Global, NTuple); i, j, k = (a, b, c) .+ 2
    @inbounds begin
        if gx[a, b]; Jx[a, b, c] = ja * Jx[a, b, c] + jb * Ex[i, j, k]; Ex[i, j, k] -= dt * Jx[a, b, c]; end; if gy[a, b]; Jy[a, b, c] = ja * Jy[a, b, c] + jb * Ey[i, j, k]; Ey[i, j, k] -= dt * Jy[a, b, c]; end
        if gz[a, b]; Jz[a, b, c] = ja * Jz[a, b, c] + jb * Ez[i, j, k]; Ez[i, j, k] -= dt * Jz[a, b, c]; end
    end
end
bp3_dev(be, ::Type{T}, v) where {T} = (d = KernelAbstractions.allocate(be, T, size(v)); copyto!(d, Array{T}(v)); d)
"""
Pulse through the part `inside(x, y)` of nitride in oxide on a domain `Lx` x `Ly` (um). `srcs`, `mons`: guides as (axis, position, centre, width), as in `bp_fdtd`; width `Inf` is the film, uniform
along x (then `Lx` counts for nothing). `metal(x, y)`: copper up to the height `zmetal`. `top`: oxide above the film before the damped rim. Returns for every monitor the amplitudes (forward,
backward) at `lam`, the power through its line and the part of it within 0.5 um of the film (width 0: a line across the whole domain, power only, H taken between its two half planes for light with the index of the film), and the share of the peak field that is left at the end. `hz` must divide half the film.
"""
function bp3_run(inside, Lx, Ly, h; srcs, mons, Tend, be = CPU(), T = Float32, hz = h, metal = nothing, metal_n = nothing, zmetal = Inf, top = 1.0, rim = 1.5, hs = 1.0, lam = BP.lam, n1 = bp_sin(lam), n2 = bp_ox(), t_film = BP.t, pol::Symbol = :TM, tw = 6.0, courant = 0.95, log = false)
    pol in (:TM, :TE) || throw(ArgumentError("pol must be :TM or :TE"))
    film = isinf(srcs[1][4]); nx = film ? 1 : round(Int, Lx / h) + 1; ny = round(Int, Ly / h) + 1; kf = round(Int, t_film / 2 / hz); abs(kf * hz - t_film / 2) < 1e-9 || throw(ArgumentError("hz must divide half the film")); rz = 0.9; nz = kf + round(Int, (top + rz) / hz); e1, e2 = n1^2, n2^2
    k0 = 2π / lam; nm = metal_n === nothing ? bl_metal_n(:Cu, lam) : metal_n; c = 1 - nm^2; wp2 = k0^2 / real(1 / c); γ = wp2 * imag(1 / c) / k0; q2 = (7 / 6)^2 * ((film ? 1 : 2) / h^2 + 1 / hz^2)      # Drude metal
    dt = metal === nothing ? courant * n2 / sqrt(q2) : courant / sqrt(q2 + wp2 / 4); ω = 2asin(k0 * dt / 2) / dt; X(i) = (i - 1) * h; mt(x, y) = metal !== nothing && metal(x, y)
    σ(d, w) = d <= 0 ? 0.0 : 9.0 / w * (d / w)^3 * dt / 2 / n2; rate(n, L, o, on) = [on ? σ(max(rim - (X(i) + o), rim - (L - X(i) - o)), rim) : 0.0 for i in 1:n]; zr(o) = [σ((k - 1 + o) * hz - (t_film / 2 + top), rz) for k in 1:nz]
    prof = map(v -> bp3_dev(be, T, v), (rate(nx, Lx, 0.0, !film), rate(nx, Lx, h / 2, !film), rate(ny, Ly, 0.0, true), rate(ny, Ly, h / 2, true), zr(0.0), zr(0.5)))
    function map2(ox, oy, comp)                                                                          # inverse permittivity in the film and on its surface
        m = zeros(nx, ny, 2); Threads.@threads for j in 1:ny; for i in 1:nx; local x, y, s, c, wn, ei                       # own variables of each thread
            x = X(i) + ox; y = X(j) + oy; s, c = bp3_fill(inside, x, y, h); wn = comp == 1 ? c : comp == 2 ? 1 - c : 0.0; ei = (e1 + e2) / 2
            m[i, j, 1] = bp3_inv(s, wn, e1, e2); m[i, j, 2] = comp == 3 ? 1 / e2 : bp3_inv(s, wn, ei, e2); end; end; m; end
    m = [map2(h / 2, 0.0, 1), map2(0.0, h / 2, 2), map2(0.0, 0.0, 3)]; iso = 1 / e2; J = nothing; Jm = nothing; ja = jb = 0.0; km = nz
    G = [falses(nx, ny) for _ in 1:3]; if metal !== nothing                                                 # metal cells: E is first updated with the oxide or film value; corrected below by its ratio
        for (g, (ox, oy)) in zip(G, ((h / 2, 0.0), (0.0, h / 2), (0.0, 0.0))), j in 1:ny, i in 1:nx; g[i, j] = mt(X(i) + ox, X(j) + oy); end
        zmetal > t_film / 2 + top + rz || (km = round(Int, zmetal / hz)); ja = (1 - γ * dt / 2) / (1 + γ * dt / 2); jb = wp2 * dt / (1 + γ * dt / 2)
        Jm = map(g -> bp3_dev(be, Bool, g), G); J = [KernelAbstractions.zeros(be, T, nx, ny, km) for _ in 1:3]
    end
    # in the metal eps = 1: the height of the metal is at least the film, so the maps can carry it inside the film; above the film the correction is made by bp3_fix!
    if metal !== nothing; for (g, a) in zip(G, m), j in 1:ny, i in 1:nx; g[i, j] && (a[i, j, 1] = 1.0; a[i, j, 2] = 1.0); end; end
    M = map(a -> bp3_dev(be, T, a), m); Z() = KernelAbstractions.zeros(be, T, nx + 4, ny + 4, nz + 4); E = [Z() for _ in 1:3]; H = [Z() for _ in 1:3]; f(x) = T(x); c1, c2 = f.(BP3_C ./ h); z1, z2 = f.(BP3_C ./ hz); cx1, cx2 = film ? (f(0), f(0)) : (c1, c2)
    kh = bp3_h!(be); ke = bp3_e!(be); kj = bp3_j!(be); fix = bp3_fix!(be); nd = (nx, ny, nz); r = 3:nx+2; q = 3:ny+2
    ns_film = pic_slab_mode(n1, n2, t_film, lam; pol = pol == :TM ? :H : :E).neff
    # guides: profile on the lines of the grid; along y the lateral direction is x, a mirrored system: H changes its sign
    memo = Dict{Any, Any}(); function line((ax, at, c, w))
        n = ax == :y ? nx : ny; at = round(Int, at / h) + 1; w == 0 && (z = zeros(n, nz); return (ax, at, 1:n, (n = ns_film, Eu = z, Ez = z, Hu = z, Hz = z))); film && (md = get!(() -> bp3_mode(Inf, 0.0, 1, h, hz, nz; lam, n1, n2, t_film, pol), memo, :film); return (ax, at, 1:1, md)); a = max(1, round(Int, (c - hs - 0.6) / h) + 1); b = min(n, round(Int, (c + hs + 0.6) / h) + 1); half = c - X(a)
        (ax, at, a:b, get!(() -> bp3_mode(w, half, b - a + 1, h, hz, nz; lam, n1, n2, t_film, pol), memo, (w, round(half; digits = 6), b - a)))
    end
    So = line.(srcs); Mo = line.(mons); pk = 1:nz; dev(v) = bp3_dev(be, T, v)
    Sd = [(ax, at, l .+ 2, dev(sg .* s.Hz ./ h), dev(-sg .* s.Hu ./ h), dev(s.Ez ./ h), dev(s.Eu ./ h), sg) for (ax, at, l, s) in So for sg in (ax == :y ? -1 : 1,)]
    Md = [(ax, at, l, s, [KernelAbstractions.zeros(be, Complex{T}, length(l), nz) for _ in 1:6]) for (ax, at, l, s) in Mo]; peak = 0.0; t0 = 4.2tw; nt = ceil(Int, Tend / dt); every = max(1, floor(Int, lam / 9 / dt)); t1 = time()
    pl(A, ax, at, l) = ax == :y ? view(A, l .+ 2, at + 2, 3:nz+2) : view(A, at + 2, l .+ 2, 3:nz+2)
    Iv = map(((ax, at, l, s),) -> (g(c) = dev([k <= kf + 1 ? (a = ax == :y ? (l[i], at) : (at, l[i]); m[c][a..., k <= kf ? 1 : 2]) : iso for i in eachindex(l), k in 1:nz]); (g(ax == :y ? 1 : 2), g(3))), So)
    wz = reshape([k == 1 ? 0.5 : 1.0 for k in 1:nz], 1, nz)
    for n in 1:nt
        th = (n - 0.5) * dt; te = n * dt; env(t) = t < 2t0 ? exp(-((t - t0) / tw)^2) * sin(ω * (t - t0)) : 0.0
        kh(H..., E..., prof..., f(dt), cx1, cx2, c1, c2, z1, z2; ndrange = nd)
        if th < 2t0 + dt; for (ax, at, l, jz, ju, ez, eu, sg) in Sd; a = f(dt * env((n - 1) * dt)); hu = pl(H[ax == :y ? 1 : 2], ax, at, l .- 2); hz_ = pl(H[3], ax, at, l .- 2); hu .-= a * f(sg) .* ez; hz_ .+= a * f(sg) .* eu; end; end
        if pol == :TM
            for A in (H[1], H[2]); view(A, :, :, 2) .= view(A, :, :, 3); view(A, :, :, 1) .= view(A, :, :, 4); end
        else
            for A in (H[1], H[2]); view(A, :, :, 2) .= .-view(A, :, :, 3); view(A, :, :, 1) .= .-view(A, :, :, 4); end
        end
        n % every == 0 && for (ax, at, l, s, D) in Md; w = Complex{T}(cis(ω * th)); u = H[ax == :y ? 1 : 2]; for (d, A, o) in ((3, u, 0), (4, H[3], 0), (5, u, -1), (6, H[3], -1)); D[d] .+= w .* pl(A, ax, at + o, l); end; end
        J === nothing || kj(E..., J..., Jm..., f(ja), f(jb), f(dt); ndrange = (nx, ny, km))
        ke(E..., H..., M..., prof..., f(dt), cx1, cx2, c1, c2, z1, z2, kf, f(iso); ndrange = nd)
        if J !== nothing; km > kf + 1 && fix(E..., H..., Jm..., f(dt), cx1, cx2, c1, c2, z1, z2, kf, f(1 - iso); ndrange = (nx, ny, km - kf)); end
        if te < 2t0 + dt; for ((ax, at, l, jz, ju, ez, eu, sg), (iu, iz)) in zip(Sd, Iv); a = f(dt * env((n - 0.5) * dt)); eu_ = pl(E[ax == :y ? 1 : 2], ax, at, l .- 2); ez_ = pl(E[3], ax, at, l .- 2); eu_ .+= a * f(sg) .* iu .* jz; ez_ .+= a * f(sg) .* iz .* ju; end; end
        if pol == :TM
            for A in (E[1], E[2]); view(A, :, :, 3) .= 0; view(A, :, :, 2) .= .-view(A, :, :, 4); view(A, :, :, 1) .= .-view(A, :, :, 5); end
        else
            for A in (E[1], E[2]); view(A, :, :, 2) .= view(A, :, :, 4); view(A, :, :, 1) .= view(A, :, :, 5); end
        end
        n % every == 0 && for (ax, at, l, s, D) in Md; w = Complex{T}(cis(ω * te)); for (d, A) in ((1, E[ax == :y ? 1 : 2]), (2, E[3])); D[d] .+= w .* pl(A, ax, at, l); end; end
        if n % 200 == 0; v = pol == :TM ? Float64(maximum(abs, E[3])) : max(Float64(maximum(abs, E[1])), Float64(maximum(abs, E[2]))); isfinite(v) || error("unstable at step $n"); peak = max(peak, v); log && n % 2000 == 0 && (println("      step $n of $nt, $(round(time() - t1; digits = 0)) s"); flush(stdout)); end
    end
    KernelAbstractions.synchronize(be); v_end = pol == :TM ? Float64(maximum(abs, E[3])) : max(Float64(maximum(abs, E[1])), Float64(maximum(abs, E[2]))); left = v_end / max(peak, 1e-30)
    map(Md) do (ax, at, l, s, D); d = [ComplexF64.(Array(x)) for x in D]; sg = ax == :y ? -1 : 1; g = 2cos(s.n * k0 * h / 2); hu = sg .* (d[3] .+ d[5]) ./ g; hz_ = sg .* (d[4] .+ d[6]) ./ g; a = sum(wz .* d[1] .* s.Hz .- d[2] .* s.Hu); b = sum(wz .* s.Eu .* hz_ .- s.Ez .* hu); p = real.(wz .* d[1] .* conj.(hz_) .- d[2] .* conj.(hu)); ((a + b) / 2, (a - b) / 2, sum(p), sum(p[:, 1:min(nz, kf + round(Int, 0.5 / hz))])); end, left, (cells = nx * ny * nz, steps = nt, seconds = time() - t1, index = So[1][4].n)
end
"Metal above the film: the update used 1/eps of the oxide there; add what is missing to 1/eps = 1."
@kernel function bp3_fix!(Ex, Ey, Ez, @Const(Hx), @Const(Hy), @Const(Hz), @Const(gx), @Const(gy), @Const(gz), dt, x1, x2, y1, y2, z1, z2, kf, d)
    a, b, c0 = @index(Global, NTuple); c = c0 + kf; i, j, k = (a, b, c) .+ 2
    @inbounds begin
        if c > kf + 1 && gx[a, b]; Ex[i, j, k] += dt * d * (y1 * (Hz[i, j, k] - Hz[i, j-1, k]) - y2 * (Hz[i, j+1, k] - Hz[i, j-2, k]) - z1 * (Hy[i, j, k] - Hy[i, j, k-1]) + z2 * (Hy[i, j, k+1] - Hy[i, j, k-2])); end
        if c > kf + 1 && gy[a, b]; Ey[i, j, k] += dt * d * (z1 * (Hx[i, j, k] - Hx[i, j, k-1]) - z2 * (Hx[i, j, k+1] - Hx[i, j, k-2]) - x1 * (Hz[i, j, k] - Hz[i-1, j, k]) + x2 * (Hz[i+1, j, k] - Hz[i-2, j, k])); end
        if c > kf + 1 && gz[a, b]; Ez[i, j, k] += dt * d * (x1 * (Hy[i, j, k] - Hy[i-1, j, k]) - x2 * (Hy[i+1, j, k] - Hy[i-2, j, k]) - y1 * (Hx[i, j, k] - Hx[i, j-1, k]) + y2 * (Hx[i, j+1, k] - Hx[i, j-2, k])); end
    end
end

# ------------------------------------------------------------------ parts, geometry from the two-dimensional models
"Slowest guided light travels a length `s` in this time (group index with a margin)."
bp3_time(s) = 62 + 2.5s
"Box of a splitter, coupler or hybrid: amplitudes S[output, input], reflected power, field left."
function bp3_mmi(W, L, ins, outs; wa = BP.wa, h = 0.04, o...)
    f, Lx, Ly, src, mon = bp_mmi_geom(W, L, ins, outs; wa); hs = min(0.8, length(outs) > 1 ? (outs[2] - outs[1]) / 2 : 1.0); S = zeros(ComplexF64, length(outs), length(ins)); R = zeros(length(ins)); z = 0.0; info = nothing
    for (k, c) in enumerate(ins); q, e, info = bp3_run(f, Lx, Ly, h; srcs = [src(c)], mons = [[mon(c, 2.8)]; [mon(o, Ly - 2.2) for o in outs]], Tend = bp3_time(Ly), hs, o...); S[:, k] = [q[1+j][1] / q[1][1] for j in eachindex(outs)]; R[k] = abs2(q[1][2] / q[1][1]); z = max(z, e); end
    (S = S, R = R, residual = z, info = info)
end
bp3_bend(R; h = 0.04, o...) = ((f, L, _, src, mon) = bp_bend_geom(R); (q, e, i) = bp3_run(f, L, L, h; srcs = [src], mons = mon, Tend = bp3_time(π / 2 * R + 8), hs = 1.4, o...); (through = abs2(q[2][1] / q[1][1]), back = abs2(q[1][2] / q[1][1]), residual = e, info = i))
bp3_crossing(wc, Lt; Lb = wc, h = 0.04, o...) = ((f, L, _, src, mon) = bp_crossing_geom(wc, Lt, Lb); (q, e, i) = bp3_run(f, L, L, h; srcs = [src], mons = mon, Tend = bp3_time(1.5L), hs = 1.4, o...); (through = abs2(q[2][1] / q[1][1]), side = abs2(q[3][1] / q[1][1]), back = abs2(q[1][2] / q[1][1]), residual = e, info = i))
"Share of the film mode that a copper wall (thickness `tm`, height `zmetal` above the middle of the film, normal incidence) reflects into the film mode."
function bp3_wall(; zmetal = Inf, tm = 0.3, h = 0.02, hz = 0.025, o...)
    q, e, i = bp3_run((x, y) -> y < 6.0, 0.0, 10.0, h; srcs = [(:y, 1.9, 0.0, Inf)], mons = [(:y, 2.8, 0.0, Inf)], metal = (x, y) -> 6.0 <= y < 6.0 + tm, zmetal, Tend = bp3_time(14.0), hz, o...); (R = abs2(q[1][2] / q[1][1]), residual = e, info = i)
end
"Guide that widens to an opening `w` in the copper wall: share reflected into the guide, share that passes the opening (1 um behind the wall), and the part of it near the film."
function bp3_port(; w = BP.port, h = 0.03, hz = 0.03, zmetal = Inf, o...)
    f, Lx, Ly, src, mon, metal = bp_port_geom(w); q, e, i = bp3_run(f, Lx, Ly, h; srcs = [src], mons = [mon, (:y, 4.0 + BP.taper + BP.wall + 1.0, 0.0, 0)], metal, zmetal, Tend = bp3_time(2Ly), hz, hs = 1.4, o...); (back = abs2(q[1][2] / q[1][1]), through = q[2][3] / abs2(q[1][1]), film = q[2][4] / abs2(q[1][1]), residual = e, info = i)
end
"""
Waves exp(i ku u) along the wall in a stack with permittivity `e(z)`: matrix that gives (Hu, Hz) from (Eu, Ez) for waves that leave the wall, vectors and propagation constants across the wall.
Second-order staggered grid in z, `s` the complex stretching; Eu and Hz vanish at z = 0.
"""
function bp3_side(k0, ku, N, dz, s, e)
    sp(v) = Matrix(Diagonal(ComplexF64.(v))); zi(i) = (i - 1) * dz; zh(i) = (i - 0.5) * dz; em(z) = (e(z - 1e-7) + e(z + 1e-7)) / 2; O = zeros(ComplexF64, N, N); Id = sp(ones(N))
    f = ComplexF64[j == i + 1 ? 1 / dz / s(zh(i)) : j == i ? -1 / dz / s(zh(i)) : 0im for i in 1:N, j in 1:N]; b = ComplexF64[j == i ? 1 / dz / s(zi(i)) : j == i - 1 ? -1 / dz / s(zi(i)) : 0im for i in 1:N, j in 1:N]; b[1, 1] = 0      # whole -> half points, half -> whole (even at z = 0)
    ei = sp([em(max(zi(i), 1e-6)) for i in 1:N]); eh = sp([e(zh(i)) for i in 1:N]); D = im * ku * Id; A = inv(ei) * [-b D]; B = [-f D]                                                                 # Es on whole, Hs on half points
    P = [D*A/k0+k0*[O Id]; f*A/k0-k0*[Id O]]; Q = [-D*B/k0-k0*[O eh]; -b*B/k0+k0*[ei O]]; keep = [2:N; N+1:2N]; kh = [1:N; N+2:2N]; F = eigen(P[keep, kh] * Q[kh, keep]); β = map(v -> (r = sqrt(v); real(r) + imag(r) < 0 ? -r : r), F.values)
    (Q[kh, keep] * F.vectors * Diagonal(1 ./ β) / F.vectors, F.vectors, β)
end
"""
Reference for bp3_wall without time stepping: the waves of the oxide, film, oxide stack on one side and of the wall (copper up to `zmetal`, oxide above) on the other are matched at the plane of the wall:
(Yl + Yr) E = 2 Yl Ein. Film mode at `deg` from the normal, absorbing layer of 1 um above `top`, `dz` a divisor of half the film, wall infinitely thick. Returns the share
reflected into the film mode and `other`, the share that comes back in the second mode of the film (field in the plane, odd about the middle), which a film above 0.336 um guides.
"""
function bp3_wall_exact(; deg = 0.0, zmetal = Inf, dz = 0.025, top = 1.0, t = BP.t, lam = BP.lam, n1 = bp_sin(lam), n2 = bp_ox(), nm = bl_metal_n(:Cu, lam))
    k0 = 2π / lam; N = round(Int, (top + 1.0) / dz); s(z) = 1 + 6im * max(0.0, z - top)^2; film(z) = complex(abs(z) < t / 2 ? n1^2 : n2^2); pick(β, n) = argmin(abs.(β ./ k0 .- n)); nf = bp_neff(lam; t)
    _, _, β0 = bp3_side(k0, 0.0, N, dz, s, film); nf = real(β0[pick(β0, nf)]) / k0; Yl, V, β = bp3_side(k0, k0 * nf * sind(deg), N, dz, s, film); Yr, _, _ = bp3_side(k0, k0 * nf * sind(deg), N, dz, s, z -> abs(z) < zmetal ? nm^2 : complex(n2^2))
    m = pick(β, nf * cosd(deg)); E = V[:, m]; T = (Yl + Yr) \ (2 * (Yl * E)); c = V \ (T - E); H = Yl * V; flux(i) = abs(real(sum(V[1:N-1, i] .* conj.(H[N+1:2N-1, i])) - sum(V[N:2N-1, i] .* conj.(H[1:N, i]))))
    second = [real(b) / k0 for b in β0 if abs(imag(b)) < 1e-6k0 && n2 + 1e-3 < real(b) / k0 < nf - 1e-3]; other = sum(n -> n > nf * sind(deg) ? (i = pick(β, sqrt(n^2 - (nf * sind(deg))^2)); abs2(c[i]) * flux(i) / flux(m)) : 0.0, second; init = 0.0); (R = abs2(c[m]), index = nf, other = other)
end

# ------------------------------------------------------------------ extensions: multilayer vertical walls & 3D LER dissipation
"Generalized 1D-z side admittance operator for `bp3_multilayer_wall`, supporting both `:TM` (PEC at z=0) and `:TE` (PMC at z=0)."
function bp3_side_pol(k0, ku, N, dz, s, e; pol::Symbol = :TM)
    pol in (:TM, :TE) || throw(ArgumentError("pol must be :TM or :TE"))
    sp(v) = Matrix(Diagonal(ComplexF64.(v))); zi(i) = (i - 1) * dz; zh(i) = (i - 0.5) * dz; em(z) = (e(z - 1e-7) + e(z + 1e-7)) / 2
    O = zeros(ComplexF64, N, N); Id = sp(ones(N))
    f = ComplexF64[j == i + 1 ? 1 / dz / s(zh(i)) : j == i ? -1 / dz / s(zh(i)) : 0im for i in 1:N, j in 1:N]
    b = ComplexF64[j == i ? 1 / dz / s(zi(i)) : j == i - 1 ? -1 / dz / s(zi(i)) : 0im for i in 1:N, j in 1:N]
    b[1, 1] = pol == :TM ? 0.0 : 2 / dz / s(zi(1))
    ei = sp([em(max(zi(i), 1e-6)) for i in 1:N]); eh = sp([e(zh(i)) for i in 1:N]); D = im * ku * Id; A = inv(ei) * [-b D]; B = [-f D]
    P = [D * A / k0 + k0 * [O Id]; f * A / k0 - k0 * [Id O]]; Q = [-D * B / k0 - k0 * [O eh]; -b * B / k0 + k0 * [ei O]]
    keep = pol == :TM ? [2:N; N+1:2N] : collect(1:2N); kh = pol == :TM ? [1:N; N+2:2N] : collect(1:2N)
    F = eigen(P[keep, kh] * Q[kh, keep]); β = map(v -> (r = sqrt(v); real(r) + imag(r) < 0 ? -r : r), F.values)
    (Q[kh, keep] * F.vectors * Diagonal(1 ./ β) / F.vectors, F.vectors, β)
end
"""
Exact unconditionally stable 3D multilayer vertical-wall mode matching (R-matrix admittance recursion).
`layers = [(e_j(z), thickness_um), ...]` from front (film side) to back, followed by semi-infinite `e_back(z)`.
Supports both `:TM` and `:TE` slab modes, arbitrary metal barriers (TaN, TiN, Al2O3), and temperature-dependent optical constants.
Returns `(R, other, index)` where `R` is fundamental-mode reflectance and `other` is power converted into any other guided slab mode.
"""
function bp3_multilayer_wall(layers, e_back; deg = 0.0, pol::Symbol = :TM, dz = 0.05, top = 1.0, t = BP.t, lam = BP.lam, n1 = bp_sin(lam), n2 = bp_ox())
    k0 = 2π / lam; N = round(Int, (top + 1.0) / dz); s(z) = 1 + 6im * max(0.0, z - top)^2
    film(z) = complex(abs(z) < t / 2 ? n1^2 : n2^2); pick(β, n) = argmin(abs.(β ./ k0 .- n))
    nf0 = pic_slab_mode(n1, n2, t, lam; pol = pol == :TM ? :H : :E).neff
    _, _, β0 = bp3_side_pol(k0, 0.0, N, dz, s, film; pol); nf = real(β0[pick(β0, nf0)]) / k0
    ku = k0 * nf * sind(deg)
    Yl, Vl, βl = bp3_side_pol(k0, ku, N, dz, s, film; pol)
    Y_eff, _, _ = bp3_side_pol(k0, ku, N, dz, s, e_back; pol)
    for (ez, d) in reverse(layers)
        Yj, Vj, βj = bp3_side_pol(k0, ku, N, dz, s, ez; pol)
        βp = [complex(real(b), max(0.0, imag(b))) for b in βj]; P = Diagonal(exp.(im .* βp .* d))
        Rd = Vj \ ((Y_eff + Yj) \ ((Yj - Y_eff) * Vj)); M = P * Rd * P
        Y_eff = Yj * Vj * ((I - M) / (I + M)) / Vj
    end
    m = pick(βl, nf * cosd(deg)); E = Vl[:, m]; T = (Yl + Y_eff) \ (2 * (Yl * E)); c = Vl \ (T - E); H = Yl * Vl
    n_eu = pol == :TM ? N - 1 : N; n_hu = N
    weu = pol == :TM ? ones(n_eu) : [i == 1 ? 0.5 : 1.0 for i in 1:n_eu]
    flux(i) = abs(real(sum(weu .* Vl[1:n_eu, i] .* conj.(H[n_hu+1:end, i])) - sum(Vl[n_eu+1:end, i] .* conj.(H[1:n_hu, i]))))
    others = [real(b) / k0 for b in β0 if abs(imag(b)) < 1e-6k0 && n2 + 1e-3 < real(b) / k0 && abs(real(b) / k0 - nf) > 1e-3]
    ku_n = nf * sind(deg)
    other = sum(n -> n > ku_n ? (j = pick(βl, sqrt(n^2 - ku_n^2)); (flux(j) / flux(m)) * abs2(c[j])) : 0.0, others; init = 0.0)
    (R = abs2(c[m]), other = other, index = nf)
end
"Angle-averaged 3D multilayer wall reflectance (over cos θ dθ, `m` angles) using Threads.@threads without BLAS oversubscription."
function bp3_multilayer_mean(layers, e_back; m = 64, o...)
    angs = [asind((i - 0.5) / m) for i in 1:m]; res = Vector{Any}(undef, m)
    old_bt = BLAS.get_num_threads()
    try
        BLAS.set_num_threads(1)
        Threads.@threads for i in 1:m; res[i] = bp3_multilayer_wall(layers, e_back; deg = angs[i], o...); end
    finally
        BLAS.set_num_threads(old_bt)
    end
    Rs = [r.R for r in res]; Os = [r.other for r in res]; j = argmin(Rs)
    (R_mean = mean(Rs), R_min = Rs[j], deg_min = angs[j], R0 = bp3_multilayer_wall(layers, e_back; deg = 0.0, o...).R, other_mean = mean(Os), index = res[1].index)
end
"""
3D FDTD line-edge roughness (LER) waveguide dissipation check: a strip waveguide of width `w` and rough length `L_rough`
perturbed on both sidewalls by `d_left(y)` and `d_right(y)` (default: `bp_ler_profile` with `rms`, `lc` or deterministic sinusoid if `sinusoid = (amp, period)`).
Returns `(T_mode, R_mode, loss_dB, loss_dB_cm, residual, info)`.
"""
function bp3_ler_guide(w, L_rough; rms = 0.015, lc = 0.05, sinusoid = nothing, pol::Symbol = :TM, t_film = BP.t, lam = BP.lam,
                       T_C = 25.0, mat::Symbol = :SiN, clad::Symbol = :SiO2, h = 0.04, hz = 0.05, seed = 1, be = CPU())
    n1 = bp_mat_n(mat, lam, T_C); n2 = bp_mat_n(clad, lam, T_C)
    Lx = max(5.0, w + 4.4); y_a = 3.2; y_b = y_a + L_rough; Ly = y_b + 3.2; xc = Lx / 2
    dL, dR = if sinusoid !== nothing
        amp, per = sinusoid; (y -> amp * sin(2π * (y - y_a) / per), y -> -amp * sin(2π * (y - y_a) / per))
    else
        (bp_ler_profile(L_rough, rms, lc; rng = Xoshiro(seed)), bp_ler_profile(L_rough, rms, lc; rng = Xoshiro(seed + 1000)))
    end
    tap(y) = (u = min(y - y_a, y_b - y); u <= 0 ? 0.0 : u >= 0.4 ? 1.0 : 0.5 * (1 - cospi(u / 0.4)))
    core(x, y) = (s = tap(y); dl = s * dL(y); dr = s * dR(y); (x >= xc - w / 2 - dl) && (x <= xc + w / 2 + dr))
    q, res, info = bp3_run(core, Lx, Ly, h; srcs = [(:y, 1.8, xc, w)], mons = [(:y, 2.5, xc, w), (:y, Ly - 2.2, xc, w)],
                           Tend = 65 + 2.6Ly, hz, t_film, pol, lam, n1, n2, hs = 1.2, be)
    Tm = abs2(q[2][1] / q[1][1]); Rm = abs2(q[1][2] / q[1][1]); ldB = -10log10(max(Tm, 1e-12))
    (T_mode = Tm, R_mode = Rm, loss_dB = ldB, loss_dB_cm = ldB / (L_rough * 1e-4), residual = res, info = info)
end
