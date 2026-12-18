# RCWA / Fourier modal method for EUV photomasks: one z-invariant patterned layer (absorber) between
# a vacuum superstrate and a laterally uniform stack (cap, Mo/Si multilayer, substrate).
# Add-on file (not part of the MetaFD module):  include(".../src/rcwa.jl"); using .RCWA
#
# Formulation (identical discrete problem to FMMAX, Liu & Fan 2012 / Whittaker & Culshaw 1999):
#   orders G_i = (m_i, n_i), kx_i = kx0 + 2π m_i/Lx, ky_i = ky0 + 2π n_i/Ly, ω = 2π/λ (c = 1).
#   In a layer the transverse magnetic field h = [hx; hy] (2N) satisfies q² h = M h with
#     M  = ε_t Ω − K,   Ω = ω² I − 𝒦,   𝒦 = [ky; −kx] εz⁻¹ [ky, −kx],   K = [kx; ky][kx, ky]
#   and the transverse electric field is ẽ = [−ey; ex] = Ω Φ q⁻¹ (a − b) / ω for mode amplitudes
#   a (forward = down into the mask) and b (backward).  εz⁻¹ = inv(⟦ε⟧) (Laurent matrix inverse).
#   ε_t maps ẽ to [−dy; dx]:
#     :laurent  ε_t = diag(⟦ε⟧, ⟦ε⟧)                        (FMMAX Formulation.FFT)
#     :vector   ε_t = diag(⟦ε⟧,⟦ε⟧) − diag(Δ,Δ) [⟦Pyy⟧ ⟦Pyx⟧; ⟦Pxy⟧ ⟦Pxx⟧],  Δ = ⟦ε⟧ − ⟦1/ε⟧⁻¹
#               for a given tangent field (tx, ty)          (FMMAX POL / JONES_DIRECT / ...)
#     :li       ε_t = diag(ε_yy, ε_xx) with Li's factorization for Manhattan cells:
#               ε_xx = Laurent-in-y of (x-Toeplitz of 1/ε)⁻¹, ε_yy = Laurent-in-x of (y-Toeplitz of 1/ε)⁻¹
#               (1D x-periodic: ε_yy = ⟦ε⟧, ε_xx = ⟦1/ε⟧⁻¹, identical to FMMAX's vector formulations)
# Fourier coefficients ⟦f⟧ come either from the exact rectangles (`:analytic`) or from the DFT of a
# sampled grid (`:grid`, FMMAX's fft.fourier_convolution_matrix).
#
# Solve (one patterned layer, thickness h; only the zeroth-order incident wave is needed):
#   uniform stack below  -> per-order 2×2 reflection R (Airy recursion from the substrate, stable)
#                        -> admittance Y = Ψ_cap (I − R)(I + R)⁻¹ (block-diagonal, ẽ = Y h at z = 0)
#   absorber modes  Φ, q  (dense eig of M), Ψ = Ω Φ q⁻¹ / ω, X = diag(e^{iqh})
#     Γ  = (Ψ + YΦ)⁻¹ (Ψ − YΦ)                       (down/up ratio at the absorber bottom)
#     A  = Φ (I + XΓX),  B = Ψ (I − XΓX)              (h and ẽ at the absorber top per c⁺)
#     c⁺ = (Ψ₀A + B)⁻¹ 2Ψ₀ a₀,   b₀ = A c⁺ − a₀       (vacuum: ẽ = Ψ₀(a − b), h = a + b)
#   All exponentials are e^{iqh} with Im q ≥ 0 (no growing terms).  Cost per incidence direction:
#   one eig of size 2N, 3 GEMMs, 2 LUs; the 82 uniform layers cost O(N) (closed form per order),
#   where FMMAX spends 84 (or, with Redheffer doubling, ~10) dense 2N×2N star products.
module RCWA
using LinearAlgebra, FFTW, Printf

export solve_reflection_doubling, slab_doubling, pq_matrices, vacuum_side, combine_top, solve_reflection_1d, stack_admittance_sp, admittance_2x2, Rect, MaskCell, UniformStack, Orders, orders_1d, orders_rect, orders_circ_fmmax,
       LayerMatrices, layer_matrices, Incidence, solve_reflection, solve_reflection_batch,
       stack_reflection_2x2, polar_vectors, kz_vac, reflected_fields, grid_eps, coef_table_grid,
       coef_table_analytic, flat_mirror_rho

# ---------------------------------------------------------------- geometry

"Rectangle [x1, x2) × [y1, y2) of permittivity `eps` (mask nm)."
struct Rect
    x1::Float64; x2::Float64; y1::Float64; y2::Float64
    eps::ComplexF64
end

"Periodic cell Lx × Ly, background permittivity, non-overlapping rectangles; `dim` = 1 (x-periodic) or 2."
struct MaskCell
    Lx::Float64; Ly::Float64
    eps_bg::ComplexF64
    rects::Vector{Rect}
    dim::Int
end

"Uniform stack below the absorber, top to bottom: permittivities, thicknesses (nm), substrate."
struct UniformStack
    eps::Vector{ComplexF64}
    d::Vector{Float64}
    eps_sub::ComplexF64
end

# ---------------------------------------------------------------- orders

"Order list (N × 2 integer (m, n)), sorted by (m² + n², m, n): zeroth order first (FMMAX order)."
struct Orders
    G::Matrix{Int}
end
Base.length(o::Orders) = size(o.G, 1)
_sortG(G) = (p = sortperm(collect(zip(G[:, 1] .^ 2 .+ G[:, 2] .^ 2, G[:, 1], G[:, 2]))); Orders(G[p, :]))
orders_1d(M) = _sortG(hcat(collect(-M:M), zeros(Int, 2M + 1)))
orders_rect(M; My = M) = _sortG(reduce(vcat, [[m n] for m in -M:M for n in -My:My]))
"FMMAX `Truncation.CIRCULAR` for a rectangular lattice Lx × Ly with `approx` terms."
function orders_circ_fmmax(Lx, Ly, approx)
    g = fld(-approx, 2):fld(approx, 2)      # python: arange(-a//2, a//2 + 1)
    bu = (1 / Lx, 0.0); bv = (0.0, 1 / Ly)
    rmax = sqrt(approx * abs(bu[1] * bv[2] - bu[2] * bv[1]) / π)
    G = [[a b] for a in g for b in g if hypot(a * bu[1] + b * bv[1], a * bu[2] + b * bv[2]) < rmax]
    _sortG(reduce(vcat, G))
end

# ---------------------------------------------------------------- Fourier coefficients

"""
    coef_table_analytic(cell, f, Dm, Dn) -> T (2Dm+1) × (2Dn+1)

Exact Fourier coefficients of f(ε(x, y)) for the rectangle cell (f = identity or inv), for
|Δm| ≤ Dm, |Δn| ≤ Dn; T[Δm + Dm + 1, Δn + Dn + 1].
"""
function coef_table_analytic(cell::MaskCell, f, Dm::Int, Dn::Int)
    T = zeros(ComplexF64, 2Dm + 1, 2Dn + 1)
    fb = f(cell.eps_bg)
    T[Dm+1, Dn+1] = fb
    for r in cell.rects
        sx = [_seg(r.x1, r.x2, m, cell.Lx) for m in -Dm:Dm]
        sy = cell.dim == 1 ? [n == 0 ? 1.0 + 0im : 0.0im for n in -Dn:Dn] : [_seg(r.y1, r.y2, n, cell.Ly) for n in -Dn:Dn]
        T .+= (f(r.eps) - fb) .* (sx * transpose(sy))
    end
    T
end
_seg(a, b, m, L) = m == 0 ? complex((b - a) / L) : (cispi(-2m * b / L) - cispi(-2m * a / L)) / (-2im * π * m)

"Pixel-centre permittivity grid (spec.json pixel convention: pixel i holds ε at x = (i + 1/2) Lx/nx)."
function grid_eps(cell::MaskCell, nx::Int, ny::Int)
    E = fill(cell.eps_bg, nx, ny)
    for r in cell.rects, j in 1:ny, i in 1:nx
        x = (i - 0.5) * cell.Lx / nx; y = ny == 1 ? 0.5 * cell.Ly : (j - 0.5) * cell.Ly / ny
        (r.x1 <= x < r.x2 && (cell.dim == 1 || r.y1 <= y < r.y2)) && (E[i, j] = r.eps)
    end
    E
end

"""DFT coefficient table of a pixel-centre grid, same layout as the analytic table: FMMAX's
`fft.fourier_convolution_matrix` times the half-pixel shift phase e^{−iπ(Δm/nx + Δn/ny)}."""
function coef_table_grid(A::AbstractMatrix, Dm::Int, Dn::Int)
    nx, ny = size(A)
    F = fft(ComplexF64.(A)) ./ (nx * ny)
    T = zeros(ComplexF64, 2Dm + 1, 2Dn + 1)
    for (j, dn) in enumerate(-Dn:Dn), (i, dm) in enumerate(-Dm:Dm)
        T[i, j] = F[mod(dm, nx) + 1, mod(dn, ny) + 1] * cispi(-(dm / nx + dn / ny))
    end
    T
end

"Convolution (Toeplitz) matrix C[i, j] = T(G_i − G_j)."
function toeplitz(T::AbstractMatrix, o::Orders)
    Dm = (size(T, 1) - 1) ÷ 2; Dn = (size(T, 2) - 1) ÷ 2
    N = length(o); G = o.G
    C = Matrix{ComplexF64}(undef, N, N)
    @inbounds for j in 1:N, i in 1:N
        C[i, j] = T[G[i, 1] - G[j, 1] + Dm + 1, G[i, 2] - G[j, 2] + Dn + 1]
    end
    C
end

# ---------------------------------------------------------------- incidence-independent layer matrices

"""
    LayerMatrices: εz⁻¹ (N×N) and ε_t (2N×2N) of the patterned layer, independent of the incidence.
"""
struct LayerMatrices
    ezinv::Matrix{ComplexF64}
    et::Matrix{ComplexF64}
end

"""
    layer_matrices(cell, orders; form = :li, coef = :analytic, grid = nothing, tangent = nothing)

`form` ∈ (:laurent, :li, :vector); `coef` ∈ (:analytic, :grid) (`grid` = (nx, ny) for :grid);
`tangent = (tx, ty)` grids for :vector (FMMAX's tangent vector field on the permittivity grid).
"""
function layer_matrices(cell::MaskCell, o::Orders; form::Symbol = :li, coef::Symbol = :analytic,
                        grid = nothing, tangent = nothing)
    Dm = maximum(abs, o.G[:, 1]) * 2; Dn = maximum(abs, o.G[:, 2]) * 2
    Eg = coef === :grid ? grid_eps(cell, grid...) : nothing
    tab(f) = coef === :grid ? coef_table_grid(f.(Eg), Dm, Dn) : coef_table_analytic(cell, f, Dm, Dn)
    E = toeplitz(tab(identity), o)
    ezinv = inv(E)
    N = length(o)
    Z = zeros(ComplexF64, N, N)
    if form === :laurent
        et = [E Z; Z E]
    elseif form === :vector
        tangent === nothing && throw(ArgumentError(":vector needs tangent = (tx, ty)"))
        eta = toeplitz(tab(inv), o)
        Δ = E - inv(eta)
        tx, ty = tangent
        den = abs2.(tx) .+ abs2.(ty)
        den = map(d -> isapprox(d, 0; atol = 1e-8) ? 1.0 : d, den)   # jnp.isclose(denom, 0)
        Pyy = abs2.(tx) ./ den; Pyx = conj.(tx) .* ty ./ den
        Pxy = tx .* conj.(ty) ./ den; Pxx = abs2.(ty) ./ den
        T(P) = toeplitz(coef_table_grid(P, Dm, Dn), o)
        et = [E Z; Z E] - [Δ Z; Z Δ] * [T(Pyy) T(Pyx); T(Pxy) T(Pxx)]
    elseif form === :li
        if cell.dim == 1
            et = [E Z; Z inv(toeplitz(tab(inv), o))]
        else
            exx = coef === :grid ? _li_grid(Eg, o, 1) : _li_analytic(cell, o, 1)
            eyy = coef === :grid ? _li_grid(Eg, o, 2) : _li_analytic(cell, o, 2)
            et = [eyy Z; Z exx]
        end
    else
        throw(ArgumentError("unknown form $form"))
    end
    LayerMatrices(ezinv, et)
end

# Li's factorization for one direction `ax` (1: inverse rule along x, Laurent along y -> ε_xx;
# 2: inverse along y, Laurent along x -> ε_yy).  Requires a rectangular (tensor) order set.
function _li_parts(o::Orders, ax::Int)
    a = ax; b = 3 - ax
    ma = sort(unique(o.G[:, a])); Ma = maximum(abs, ma)
    length(ma) * length(unique(o.G[:, b])) == length(o) || throw(ArgumentError(":li needs a rectangular truncation"))
    a, b, Ma
end
function _li_assemble(o::Orders, ax, Ma, Pk)       # Pk(Δb) -> (2Ma+1)² matrix indexed by m + Ma + 1
    a = ax; b = 3 - ax
    N = length(o); C = Matrix{ComplexF64}(undef, N, N)
    Db = maximum(abs, o.G[:, b]) * 2
    cache = Dict(d => Pk(d) for d in -Db:Db)
    @inbounds for j in 1:N, i in 1:N
        C[i, j] = cache[o.G[i, b] - o.G[j, b]][o.G[i, a] + Ma + 1, o.G[j, a] + Ma + 1]
    end
    C
end
function _li_analytic(cell::MaskCell, o::Orders, ax::Int)
    a, b, Ma = _li_parts(o, ax)
    La = ax == 1 ? cell.Lx : cell.Ly; Lb = ax == 1 ? cell.Ly : cell.Lx
    lo(r) = ax == 1 ? (r.x1, r.x2, r.y1, r.y2) : (r.y1, r.y2, r.x1, r.x2)
    edges = sort(unique(vcat(0.0, Lb, [lo(r)[3] for r in cell.rects], [lo(r)[4] for r in cell.rects])))
    bands = Tuple{Float64,Float64,Matrix{ComplexF64}}[]
    for k in 1:length(edges)-1
        b1, b2 = edges[k], edges[k+1]; yc = (b1 + b2) / 2
        # 1D profile along a in this band: Toeplitz of 1/ε, then invert
        t = zeros(ComplexF64, 4Ma + 1); t[2Ma+1] = 1 / cell.eps_bg
        for r in cell.rects
            a1, a2, c1, c2 = lo(r)
            (c1 <= yc < c2) || continue
            for (i, m) in enumerate(-2Ma:2Ma)
                t[i] += (1 / r.eps - 1 / cell.eps_bg) * _seg(a1, a2, m, La)
            end
        end
        Tm = [t[i - j + 2Ma + 1] for i in 1:2Ma+1, j in 1:2Ma+1]
        push!(bands, (b1, b2, inv(Tm)))
    end
    _li_assemble(o, ax, Ma, d -> sum(P .* _seg(b1, b2, d, Lb) for (b1, b2, P) in bands))
end
function _li_grid(Eg::AbstractMatrix, o::Orders, ax::Int)
    a, b, Ma = _li_parts(o, ax)
    A = ax == 1 ? Eg : permutedims(Eg)            # rows: direction a, columns: direction b
    na, nb = size(A)
    # unique columns (Manhattan cells have few distinct 1D profiles)
    cols = Dict{Vector{ComplexF64},Matrix{ComplexF64}}()
    Pcol = Vector{Matrix{ComplexF64}}(undef, nb)
    for j in 1:nb
        c = A[:, j]
        Pcol[j] = get!(cols, c) do
            F = fft(1 ./ c) ./ na
            Tm = [F[mod(i - k, na) + 1] * cispi(-(i - k) / na) for i in -Ma:Ma, k in -Ma:Ma]
            inv(Tm)
        end
    end
    _li_assemble(o, ax, Ma, d -> sum(Pcol[j] .* cispi(-2 * d * (j - 0.5) / nb) for j in 1:nb) ./ nb)
end

# ---------------------------------------------------------------- incidence, uniform media

struct Incidence
    kx0::Float64; ky0::Float64
end

"kz with Im ≥ 0 (FMMAX `_select_eigenvalues_sign` on the principal square root)."
kz_vac(e, ω, kx, ky) = (q = sqrt(complex(e * ω^2 - kx^2 - ky^2)); imag(q) < 0 ? -q : q)

"Spec polarization vectors per order: e_s, e_p⁺ (up), e_p⁻ (down); u = (1, 0) when k_ρ = 0."
function polar_vectors(kx, ky, kz, k0)
    kr = hypot(kx, ky)
    ux, uy = kr <= 1e-12 * k0 ? (1.0, 0.0) : (kx / kr, ky / kr)
    es = (-uy + 0im, ux + 0im, 0.0im)
    epu = (kz * ux / k0, kz * uy / k0, complex(-kr / k0))
    epd = (-kz * ux / k0, -kz * uy / k0, complex(-kr / k0))
    es, epu, epd
end

# Ψ = Ω q⁻¹/ω of a uniform medium for one order: 2×2 block (FMMAX field-conversion matrix).
@inline function psi_uniform(e, ω, kx, ky, q)
    s = 1 / (ω * q)
    ((ω^2 - ky * ky / e) * s, (ky * kx / e) * s, (kx * ky / e) * s, (ω^2 - kx * kx / e) * s)  # (11, 12, 21, 22)
end
@inline m2mul(a, b) = (a[1]*b[1] + a[2]*b[3], a[1]*b[2] + a[2]*b[4], a[3]*b[1] + a[4]*b[3], a[3]*b[2] + a[4]*b[4])
@inline m2inv(a) = (d = a[1]*a[4] - a[2]*a[3]; (a[4]/d, -a[2]/d, -a[3]/d, a[1]/d))
@inline m2add(a, b) = (a[1]+b[1], a[2]+b[2], a[3]+b[3], a[4]+b[4])
@inline m2sub(a, b) = (a[1]-b[1], a[2]-b[2], a[3]-b[3], a[4]-b[4])
@inline m2scale(a, s) = (a[1]*s, a[2]*s, a[3]*s, a[4]*s)
const I2 = (1.0 + 0im, 0.0im, 0.0im, 1.0 + 0im)

"""
    stack_reflection_2x2(st, ω, kx, ky) -> (R at the top of the first stack layer, Ψ of that layer)

Per-order 2×2 reflection matrix b = R a (FMMAX amplitude basis: a, b are h-field amplitudes) of the
uniform stack, from the substrate upwards: R_bot = (Ψ_j + Y)⁻¹(Ψ_j − Y), R_top = e^{2iq_j d_j} R_bot.
"""
function stack_reflection_2x2(st::UniformStack, ω, kx, ky)
    es = st.eps_sub
    qs = kz_vac(es, ω, kx, ky)
    Y = psi_uniform(es, ω, kx, ky, qs)          # substrate: only downgoing waves, ẽ = Ψ h
    isempty(st.eps) && return (zero.(I2), Y)    # no layers: the 'top layer' is the substrate itself
    R = I2; Ψ = Y
    for j in length(st.eps):-1:1
        e = st.eps[j]
        q = kz_vac(e, ω, kx, ky)
        Ψ = psi_uniform(e, ω, kx, ky, q)
        Rb = m2mul(m2inv(m2add(Ψ, Y)), m2sub(Ψ, Y))
        R = m2scale(Rb, cis(2 * q * st.d[j]))
        j > 1 && (Y = m2mul(m2mul(Ψ, m2sub(I2, R)), m2inv(m2add(I2, R))))
    end
    R, Ψ
end

"""
    stack_admittance_sp(st, ω, kρ2) -> (Y_s, Y_p)

Scalar form of the stack recursion. In a uniform medium Ψ = (ω/q) P_u + (q/(εω)) P_w with
u = k_ρ/|k_ρ| and w = (u_y, −u_x): s and p decouple, z_s = ω/q, z_p = q/(εω), and per polarization
R_bot = (z_j − Y)/(z_j + Y), R_top = e^{2iq_j d_j} R_bot, Y = z_j (1 − R)/(1 + R) from the substrate
(Y = z_sub) up to the top of the first layer.  The 2×2 admittance is Y_s u uᵀ + Y_p w wᵀ.
"""
function stack_admittance_sp(st::UniformStack, ω, kρ2)
    q = sqrt(complex(st.eps_sub * ω^2 - kρ2)); imag(q) < 0 && (q = -q)
    Ys = ω / q; Yp = q / (st.eps_sub * ω)
    for j in length(st.eps):-1:1
        e = st.eps[j]
        q = sqrt(complex(e * ω^2 - kρ2)); imag(q) < 0 && (q = -q)
        zs = ω / q; zp = q / (e * ω)
        ph = cis(2 * q * st.d[j])
        Rs = (zs - Ys) / (zs + Ys) * ph; Rp = (zp - Yp) / (zp + Yp) * ph
        Ys = zs * (1 - Rs) / (1 + Rs); Yp = zp * (1 - Rp) / (1 + Rp)
    end
    Ys, Yp
end
"2×2 admittance (11, 12, 21, 22) from the scalar s/p admittances for order wavevector (kx, ky)."
@inline function admittance_2x2(Ys, Yp, kx, ky, ω)
    kr = hypot(kx, ky)
    ux, uy = kr <= 1e-12 * ω ? (1.0, 0.0) : (kx / kr, ky / kr)
    wx, wy = uy, -ux
    (Ys * ux * ux + Yp * wx * wx, Ys * ux * uy + Yp * wx * wy, Ys * uy * ux + Yp * wy * wx, Ys * uy * uy + Yp * wy * wy)
end

"Flat-mirror check: tangential-E reflection ratio ρ_s, ρ_p of the vacuum/stack interface (stack on top)."
function flat_mirror_rho(st::UniformStack, ω, kx, ky)
    R, Ψ = stack_reflection_2x2(st, ω, kx, ky)
    Y = m2mul(m2mul(Ψ, m2sub(I2, R)), m2inv(m2add(I2, R)))
    q0 = kz_vac(1.0, ω, kx, ky)
    Ψ0 = psi_uniform(1.0, ω, kx, ky, q0)
    R0 = m2mul(m2inv(m2add(Ψ0, Y)), m2sub(Ψ0, Y))
    R0, Ψ0
end

# ---------------------------------------------------------------- the patterned-layer solve

"""
    solve_reflection(L, o, cell, stack, eps_abs_thickness h, ω, inc; eig = eigen) -> b0 (2N × 2)

Reflected backward h-amplitudes b₀ (FMMAX basis: first N = hx, last N = hy per order) for the s and
p incident waves of unit E amplitude (spec conventions), at the absorber top.
"""
function solve_reflection(L::LayerMatrices, o::Orders, cell::MaskCell, st::UniformStack, h, ω, inc::Incidence;
                          eigfun = eigen)
    N = length(o)
    kx = [inc.kx0 + 2π * o.G[i, 1] / cell.Lx for i in 1:N]
    ky = [inc.ky0 + 2π * o.G[i, 2] / cell.Ly for i in 1:N]
    M, Ω = build_M(L, kx, ky, ω)
    F = eigfun(M)
    q = sqrt.(F.values); q = [imag(z) < 0 ? -z : z for z in q]
    Φ = F.vectors
    finish(Φ, q, Ω, kx, ky, st, h, ω)
end

"M = ε_t Ω − K and Ω for given order wavevectors (O(N³/4) GEMM via the rank structure of 𝒦)."
function build_M(L::LayerMatrices, kx, ky, ω)
    N = length(kx)
    Ez = L.ezinv
    # 𝒦 = [ky; −kx] Ez [ky, −kx]
    Kyy = ky .* Ez .* transpose(ky); Kyx = -(ky .* Ez .* transpose(kx))
    Kxy = -(kx .* Ez .* transpose(ky)); Kxx = kx .* Ez .* transpose(kx)
    Ω = -[Kyy Kyx; Kxy Kxx]
    @inbounds for i in 1:2N
        Ω[i, i] += ω^2
    end
    et = L.et
    # ε_t 𝒦 = (ε_t [Dky; −Dkx]) Ez [Dky, −Dkx]
    Lm = et[:, 1:N] .* transpose(ky) .- et[:, N+1:2N] .* transpose(kx)     # 2N × N
    LE = Lm * Ez
    M = ω^2 .* et .- [LE .* transpose(ky) (-LE .* transpose(kx))]
    # − K   (K = [Dkx Dkx  Dkx Dky; Dky Dkx  Dky Dky], μ = 1: block-diagonal per order)
    @inbounds for i in 1:N
        M[i, i] -= kx[i]^2; M[i, N+i] -= kx[i] * ky[i]
        M[N+i, i] -= ky[i] * kx[i]; M[N+i, N+i] -= ky[i]^2
    end
    M, Ω
end

function finish(Φ, q, Ω, kx, ky, st, h, ω)
    N = length(kx)
    Ψ = (Ω * Φ) .* transpose(1 ./ (ω .* q))
    # block-diagonal admittance of the stack below, per order
    YΦ = similar(Φ)
    Yd = Vector{NTuple{4,ComplexF64}}(undef, N)
    Ψ0 = Vector{NTuple{4,ComplexF64}}(undef, N)
    for i in 1:N
        Ys, Yp = stack_admittance_sp(st, ω, kx[i]^2 + ky[i]^2)
        Yd[i] = admittance_2x2(Ys, Yp, kx[i], ky[i], ω)
        Ψ0[i] = psi_uniform(1.0, ω, kx[i], ky[i], kz_vac(1.0, ω, kx[i], ky[i]))
    end
    @inbounds for j in 1:2N, i in 1:N
        y = Yd[i]
        a = Φ[i, j]; b = Φ[N+i, j]
        YΦ[i, j] = y[1] * a + y[2] * b
        YΦ[N+i, j] = y[3] * a + y[4] * b
    end
    Γ = (Ψ .+ YΦ) \ (Ψ .- YΦ)
    X = cis.(q .* h)
    XΓX = X .* Γ .* transpose(X)
    A = Φ .+ Φ * XΓX
    B = Ψ .- Ψ * XΓX
    # Ψ₀ A (block-diagonal Ψ₀)
    T = similar(A)
    @inbounds for j in 1:2N, i in 1:N
        p = Ψ0[i]
        T[i, j] = p[1] * A[i, j] + p[2] * A[N+i, j]
        T[N+i, j] = p[3] * A[i, j] + p[4] * A[N+i, j]
    end
    T .+= B
    a0 = incident_amplitudes(kx[1], ky[1], ω, Ψ0[1], N)
    rhs = similar(a0)
    @inbounds for j in 1:2, i in 1:N
        p = Ψ0[i]
        rhs[i, j] = 2 * (p[1] * a0[i, j] + p[2] * a0[N+i, j])
        rhs[N+i, j] = 2 * (p[3] * a0[i, j] + p[4] * a0[N+i, j])
    end
    c = T \ rhs
    A * c .- a0
end

"Incident forward h-amplitudes (2N × 2: s, p) whose transverse E at the top equals e_s / e_p⁻ of order 0."
function incident_amplitudes(kx0, ky0, ω, Ψ00, N)
    kz0 = kz_vac(1.0, ω, kx0, ky0)
    es, _, epd = polar_vectors(kx0, ky0, kz0, ω)
    a = zeros(ComplexF64, 2N, 2)
    Pi = m2inv(Ψ00)
    for (p, A) in enumerate((es, epd))
        r1, r2 = -A[2], A[1]                     # ẽ = [−ey; ex]
        a[1, p] = Pi[1] * r1 + Pi[2] * r2
        a[N+1, p] = Pi[3] * r1 + Pi[4] * r2
    end
    a
end

"""
    reflected_fields(b0, o, cell, inc, ω) -> (up (2, N, 3), rs (2, N), rp (2, N), kz)

Convert backward h-amplitudes to the spec output: reflected (Ex, Ey, Ez) per order in the z-up frame
(ẽ = −Ψ₀ b₀, Ez from transversality), and r_s = e_s·up, r_p = e_p⁺·up.
"""
function reflected_fields(b0, o::Orders, cell::MaskCell, inc::Incidence, ω)
    N = length(o)
    up = zeros(ComplexF64, 2, N, 3); rs = zeros(ComplexF64, 2, N); rp = zeros(ComplexF64, 2, N)
    kzv = zeros(ComplexF64, N)
    for i in 1:N
        kx = inc.kx0 + 2π * o.G[i, 1] / cell.Lx; ky = inc.ky0 + 2π * o.G[i, 2] / cell.Ly
        kz = kz_vac(1.0, ω, kx, ky); kzv[i] = kz
        Ψ = psi_uniform(1.0, ω, kx, ky, kz)
        es, epu, _ = polar_vectors(kx, ky, kz, ω)
        for p in 1:2
            hx, hy = b0[i, p], b0[N+i, p]
            mey = -(Ψ[1] * hx + Ψ[2] * hy)      # ẽ = −Ψ b  -> (−ey, ex)
            ex = -(Ψ[3] * hx + Ψ[4] * hy)
            ey = -mey
            ez = -(kx * ex + ky * ey) / kz
            up[p, i, :] .= (ex, ey, ez)
            rs[p, i] = es[1] * ex + es[2] * ey + es[3] * ez
            rp[p, i] = epu[1] * ex + epu[2] * ey + epu[3] * ez
        end
    end
    up, rs, rp, kzv
end

"""
    solve_reflection_1d(L, o, cell, st, h, ω, inc) -> b0

Fast path for x-periodic (1D) cells with ε_t = diag(⟦ε⟧, B) and εz⁻¹ = ⟦ε⟧⁻¹ (forms :li and :laurent).
With ky = ky0 for every order, M is block lower-triangular:
  M11 = ω²⟦ε⟧ − Kx² − ky0²,  M12 = 0,  M21 = ky0 (B Kx εz⁻¹ − Kx),  M22 = B(ω² − Kx εz⁻¹ Kx) − ky0²,
so two N×N eigensolves replace the 2N×2N one (4× fewer flops; both eigenvector sets are independent of
ky0).  The coupled eigenvectors are Φ = [V1 0; V2 Z  V2] with Z_ij = −(V2⁻¹ M21 V1)_ij / (λ2_i − λ1_j).
"""
function solve_reflection_1d(L::LayerMatrices, o::Orders, cell::MaskCell, st::UniformStack, h, ω, inc::Incidence)
    N = length(o)
    kx = [inc.kx0 + 2π * o.G[i, 1] / cell.Lx for i in 1:N]
    ky = fill(inc.ky0, N)
    E = L.et[1:N, 1:N]; B = L.et[N+1:2N, N+1:2N]; Ez = L.ezinv
    M11 = ω^2 .* E; M11[diagind(M11)] .-= kx .^ 2 .+ inc.ky0^2
    KEK = kx .* Ez .* transpose(kx)
    M22 = B * (ω^2 * I - KEK); M22[diagind(M22)] .-= inc.ky0^2
    F1 = eigen!(M11); F2 = eigen!(M22)
    Φ = zeros(ComplexF64, 2N, 2N)
    Φ[1:N, 1:N] .= F1.vectors; Φ[N+1:2N, N+1:2N] .= F2.vectors
    if inc.ky0 != 0
        M21 = inc.ky0 .* ((B .* transpose(kx)) * Ez .- Diagonal(kx))
        C = F2.vectors \ (M21 * F1.vectors)
        Z = .-C ./ (F2.values .- transpose(F1.values))
        Φ[N+1:2N, 1:N] .= F2.vectors * Z
    end
    λ = vcat(F1.values, F2.values)
    q = sqrt.(λ); q = [imag(z) < 0 ? -z : z for z in q]
    _, Ω = build_M(L, kx, ky, ω)
    finish(Φ, q, Ω, kx, ky, st, h, ω)
end

# ---------------------------------------------------------------- eigen-free (GEMM-only) solve
# In the absorber, u = [ẽ; h] obeys du/dz = iA u with A = [0 P; Q 0], P = Ω/ω, Q = ωε_t − K/ω
# (QP = M; K𝒦 = 0 gives KΩ⁻¹ = K/ω²).  exp(iAδ) for a thin slice δ = h/2^s:
#   C_h = g_c(X), C_e = I + δ² P G₂(X) Q, S_e = iδ P G_s(X), S_h = iδ G_s(X) Q,  X = δ² M,
#   g_c = Σ(−1)^k X^k/(2k)!, G_s = Σ(−1)^k X^k/(2k+1)!, G₂ = Σ_{k≥1}(−1)^k X^{k−1}/(2k)!  (k ≤ 7, ‖X‖₁ ≤ 1/2)
# In the vacuum-mode basis V₀ = [Ψ₀ −Ψ₀; I I] (per-order 2×2 blocks) the slice is a symmetric slab:
#   T̂ = T₂₂⁻¹, R̂ = −T₂₂⁻¹T₂₁ with T₂₂ = ½(Ψ₀⁻¹C_eΨ₀ − Ψ₀⁻¹S_e − S_hΨ₀ + C_h),
#                                      T₂₁ = ½(−Ψ₀⁻¹C_eΨ₀ − Ψ₀⁻¹S_e + S_hΨ₀ + C_h)
# and s Redheffer doublings  X = (I − R̂²)⁻¹T̂, T̂ ← T̂X, R̂ ← R̂ + T̂R̂X  give the full absorber.  Inverses of
# near-identity matrices use the product form (I−Y)⁻¹ = (I+Y)(I+Y²)(I+Y⁴)…, so the whole layer is GEMMs
# (on GB10: FP64-emulated ZGEMM on the tensor cores).  The stack below enters as the per-order vacuum
# reflection R_v = (Ψ₀ + Y)⁻¹(Ψ₀ − Y); b₀ = R̂a₀ + T̂ z, z = (I − R_vR̂)⁻¹R_vT̂a₀ (matrix-vector work).

# per-order 2×2 block operators stored as 4 vectors (d11, d12, d21, d22) of length N
_bl(D, X, N) = (Xt = view(X, 1:N, :); Xb = view(X, N+1:2N, :);
                vcat(D[1] .* Xt .+ D[2] .* Xb, D[3] .* Xt .+ D[4] .* Xb))
_br(X, D, N) = (Xl = view(X, :, 1:N); Xr = view(X, :, N+1:2N);
                hcat(Xl .* transpose(D[1]) .+ Xr .* transpose(D[3]), Xl .* transpose(D[2]) .+ Xr .* transpose(D[4])))

"(I − Y)⁻¹ B by the product form; `nterm` squarings (error ‖Y‖^(2^nterm))."
function _neumann_solve(Y, B, nterm)
    X = B .+ Y * B
    Yp = Y
    for _ in 2:nterm
        Yp = Yp * Yp
        X = X .+ Yp * X
    end
    X
end
_nterms(ρ, tol = 1e-17) = ρ <= 0 ? 1 : max(1, ceil(Int, log2(log(tol) / log(min(ρ, 0.9)))))
_opnorm1(A) = maximum(sum(abs, A; dims = 1))

"""
    layer_matrices_doubling(L, kx, ky, ω) -> (P, Q) dense 2N×2N for the incidence."""
function pq_matrices(L::LayerMatrices, kx, ky, ω)
    N = length(kx)
    M, Ω = build_M(L, kx, ky, ω)
    P = Ω ./ ω
    Q = ω .* L.et
    @inbounds for i in 1:N
        Q[i, i] -= kx[i]^2 / ω; Q[i, N+i] -= kx[i] * ky[i] / ω
        Q[N+i, i] -= ky[i] * kx[i] / ω; Q[N+i, N+i] -= ky[i]^2 / ω
    end
    M, P, Q
end

"""
    slab_doubling(M, P, Q, Ψ0, h; xmax = 0.5) -> (T̂, R̂, s)   (array-generic: Array or CuArray)

Symmetric vacuum-basis S-matrix (s11 = s22 = T̂, s12 = s21 = R̂) of the absorber of thickness h.
`Ψ0` = per-order 2×2 blocks of the vacuum Ψ₀ (4 vectors, same array type).
"""
function slab_doubling(M, P, Q, Ψ0, h; xmax = 0.5, last_full = true)
    n = size(M, 1); N = n ÷ 2
    μ = _opnorm1(M)
    s = max(0, ceil(Int, log2(sqrt(μ / xmax) * h)))
    δ = h / 2^s
    X = M .* δ^2
    Id = similar(M); fill!(Id, 0); Id[diagind(Id)] .= 1
    X2 = X * X; X3 = X2 * X; X4 = X2 * X2
    poly(c) = (A0 = c[1] .* Id .+ c[2] .* X .+ c[3] .* X2 .+ c[4] .* X3;
               A1 = c[5] .* Id .+ c[6] .* X .+ c[7] .* X2 .+ c[8] .* X3; A0 .+ X4 * A1)
    f(k) = factorial(big(k))
    cc = [Float64((-1)^k / f(2k)) for k in 0:7]
    cs = [Float64((-1)^k / f(2k + 1)) for k in 0:7]
    c2 = [Float64((-1)^k / f(2k)) for k in 1:8]
    Ch = poly(cc); Gs = poly(cs); G2 = poly(c2)
    Se = (im * δ) .* (P * Gs)
    Sh = (im * δ) .* (Gs * Q)
    Ce = Id .+ δ^2 .* (P * (G2 * Q))
    Pinv = _m2inv_vec(Ψ0)
    U = _bl(Pinv, _br(Ce, Ψ0, N), N)
    V = _bl(Pinv, Se, N)
    W = _br(Sh, Ψ0, N)
    T22 = 0.5 .* (U .- V .- W .+ Ch)
    T21 = 0.5 .* (.-U .- V .+ W .+ Ch)
    # T̂ = T22⁻¹, R̂ = −T22⁻¹ T21 with the diagonal of T22 as preconditioner
    d = T22[diagind(T22)]
    E = (1 ./ d) .* T22; E[diagind(E)] .-= 1                # T22 = D (I + E)
    ρ = _opnorm1(E)
    if ρ < 0.5
        k = _nterms(ρ)
        Dinv = similar(T22); fill!(Dinv, 0); Dinv[diagind(Dinv)] .= 1 ./ d
        TR = _neumann_solve(.-E, hcat(Dinv, .-((1 ./ d) .* T21)), k)
        T̂ = TR[:, 1:n]; R̂ = TR[:, n+1:2n]
    else
        T̂ = inv(T22); R̂ = .-(T̂ * T21)
    end
    for j in 1:s
        (j == s && !last_full) && break
        R2 = R̂ * R̂
        ρ = _opnorm1(R2)
        Xs = ρ < 0.5 ? _neumann_solve(R2, T̂, _nterms(ρ)) : (Id .- R2) \ T̂
        R̂ = R̂ .+ T̂ * (R̂ * Xs)
        T̂ = T̂ * Xs
    end
    T̂, R̂, s
end
_m2inv_vec(D) = (det = D[1] .* D[4] .- D[2] .* D[3]; (D[4] ./ det, .-D[2] ./ det, .-D[3] ./ det, D[1] ./ det))

"""
    solve_reflection_doubling(L, o, cell, st, h, ω, inc) -> b0   (CPU reference of the eigen-free path)
"""
function solve_reflection_doubling(L::LayerMatrices, o::Orders, cell::MaskCell, st::UniformStack, h, ω, inc::Incidence)
    N = length(o)
    kx = [inc.kx0 + 2π * o.G[i, 1] / cell.Lx for i in 1:N]
    ky = [inc.ky0 + 2π * o.G[i, 2] / cell.Ly for i in 1:N]
    M, P, Q = pq_matrices(L, kx, ky, ω)
    Ψ0, Rv, a0 = vacuum_side(st, kx, ky, ω)
    T̂, R̂, _ = slab_doubling(M, P, Q, Ψ0, h)
    combine_top(T̂, R̂, Rv, a0, N)
end

"Per-order vacuum Ψ₀ and stack reflection R_v = (Ψ₀ + Y)⁻¹(Ψ₀ − Y) (4-vector blocks) and the incident a₀."
function vacuum_side(st, kx, ky, ω)
    N = length(kx)
    P = [zeros(ComplexF64, N) for _ in 1:4]; R = [zeros(ComplexF64, N) for _ in 1:4]
    Ψ00 = I2
    for i in 1:N
        p = psi_uniform(1.0, ω, kx[i], ky[i], kz_vac(1.0, ω, kx[i], ky[i]))
        Ys, Yp = stack_admittance_sp(st, ω, kx[i]^2 + ky[i]^2)
        y = admittance_2x2(Ys, Yp, kx[i], ky[i], ω)
        r = m2mul(m2inv(m2add(p, y)), m2sub(p, y))
        i == 1 && (Ψ00 = p)
        for k in 1:4
            P[k][i] = p[k]; R[k][i] = r[k]
        end
    end
    Tuple(P), Tuple(R), incident_amplitudes(kx[1], ky[1], ω, Ψ00, N)
end

"b₀ = R̂a₀ + T̂z, (I − R_vR̂) z = R_vT̂a₀, by fixed-point iteration (matrix-vector products only)."
function combine_top(T̂, R̂, Rv, a0, N; tol = 1e-15, maxit = 200)
    a = typeof(T̂)(a0)
    y = _bl(Rv, T̂ * a, N)
    z = copy(y)
    for it in 1:maxit
        zn = y .+ _bl(Rv, R̂ * z, N)
        dz = maximum(abs, zn .- z); z = zn
        dz <= tol * maximum(abs, z) && break
        it == maxit && @warn "combine_top: fixed point not converged ($dz)"
    end
    R̂ * a .+ T̂ * z
end

"""
    solve_reflection_batch(L, o, cell, st, h, ω, incs; threads = true) -> Vector of b0

CPU path: incidence directions in parallel over Julia threads, single-threaded LAPACK per task (the
multithreaded zgeev is pathologically slow on a loaded host).
"""
function solve_reflection_batch(L, o, cell, st, h, ω, incs::Vector{Incidence}; threads::Bool = true, fast1d::Bool = false)
    f = fast1d ? solve_reflection_1d : solve_reflection
    out = Vector{Matrix{ComplexF64}}(undef, length(incs))
    if threads && Threads.nthreads() > 1
        nb = BLAS.get_num_threads(); BLAS.set_num_threads(1)
        try
            Threads.@threads :dynamic for b in eachindex(incs)
                out[b] = f(L, o, cell, st, h, ω, incs[b])
            end
        finally
            BLAS.set_num_threads(nb)
        end
    else
        for b in eachindex(incs)
            out[b] = f(L, o, cell, st, h, ω, incs[b])
        end
    end
    out
end

end # module
