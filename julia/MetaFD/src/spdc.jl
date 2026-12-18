# SPDC: photon-pair generation in chi2 films and metasurfaces via the quantum-classical correspondence.
# Add-on file (not part of the MetaFD module):  include(".../src/spdc.jl"); using .SPDC
#
# Pair amplitude.  With the chi2 Hamiltonian H = -(eps0/3) Int chi_ijk E_i E_j E_k (P_i = eps0 chi_ijk E_j E_k,
# chi = 2d, Kleinman-symmetric), a classical pump E_p(r,t) = Re[Ep(r) e^{-i w_p t}] and output modes taken as
# "out" scattering states, Fermi's golden rule gives the rate of pairs with one photon in (w_s, Omega_s):
#
#   dN/(dt dw_s dOmega_s) / P_pump = w_s^3 w_i |gamma|^2 n_s / (2 (2pi)^3 eps0 c^5 A_cell^2 n_i n_p cos(th_i) cos(th_p))
#   gamma = Int_cell chi_ijk e_p,i(r) F_s,j(r) F_i,k(r) dV          [m^4/V = (m/V) m^3]
#
# e_p = pump field for unit incident amplitude; F_s, F_i = "reverse" fields: the linear field in the structure for
# a unit-amplitude plane wave incident FROM the detection direction (wavevector -k_s, same polarization vector),
# which for a reciprocal medium equals the complex conjugate of the out-mode (Klyshko/Lorentz reciprocity).
# Plane-wave pump over a laterally periodic (or uniform) structure, cell area A_cell; the idler direction follows
# from k_i|| = k_p|| - k_s|| - G.  n_s, n_i, n_p are the indices of the detection/pump half-spaces, angles inside
# them.  The expression counts each pair once per photon in the bin: Int over all (w_s, Omega_s) = 2 x total pairs.
# Same overlap drives classical SFG: the field radiated by P(w_p) = eps0 chi E_s E_i into a plane wave
# (direction k, pol e) is E = i w^2 / (2 c^2 kz A_cell) Int_cell P . F_rev / eps0  (1D: E = (i w/2c) Int chi E_s E_i F dz).
#
# Linear fields: Fourier modal method (RCWA) for a stack of z-invariant layers between two isotropic half-spaces,
# diagonal anisotropic permittivity diag(exx, eyy, ezz) per material (X-cut LiNbO3: lab x = crystal Y, lab y =
# crystal Z = c-axis, lab z = crystal X, as designs/lnoi_metalens_1550.json).  Time e^{-iwt}, z = depth below the
# top surface (+z points from the superstrate into the substrate), k0 = 2pi/lambda, lengths in um.
# In a layer (normalised by k0): d/dz [e; h] = i [0 A; B 0][e; h], e = (Ex, Ey), h = eta0 (Hx, Hy),
#   A = [Kx Ez Ky, I - Kx Ez Kx; -I + Ky Ez Ky, -Ky Ez Kx],  B = [-Kx Ky, Kx^2 - eyy; exx - Ky^2, Ky Kx],
#   Ez = [[ezz]]^-1 (Laurent), exx/eyy with Li's inverse rule along x/y (Manhattan cells, src/rcwa.jl tables).
# Modes AB W = W q^2 (Im q >= 0), V = B W q^-1.  All layers are solved together in one global matrix with forward
# amplitudes referenced to the top and backward amplitudes to the bottom of each layer (no growing exponentials).
# Ez in real space is D_z/ezz(r) with D_z = -(Kx hy - Ky hx) (continuous normal component).
module SPDC
using LinearAlgebra, FFTW, Printf
include(joinpath(@__DIR__, "rcwa.jl"))
using .RCWA

export Block, Layer, Structure, eps_air, eps_sio2, eps_ln_xcut, n_ln, n_sio2, chi2_ln_lab, solve_rcwa, field_grid,
       plane_direction, pol_basis, overlap_gamma, pair_rate_density, Incident, film_te_fields, film_gamma_te,
       reflected_amplitude, pump_solution, reverse_solution, spdc_point, C0, EPS0

const C0 = 299_792_458.0
const EPS0 = 8.8541878128e-12

# ---------------------------------------------------------------- materials (lab-frame diagonal eps at λ, um)
"Zelmon (1997) congruent LiNbO3 Sellmeier, axis :e or :o."
function n_ln(λ, axis::Symbol)
    BC = axis === :e ? ((2.9804, 0.02047), (0.5981, 0.0666), (8.9543, 416.08)) :
                       ((2.6734, 0.01764), (1.2290, 0.05914), (12.614, 474.6))
    sqrt(1 + sum(B * λ^2 / (λ^2 - C) for (B, C) in BC))
end
"Malitson (1965) fused silica."
n_sio2(λ) = sqrt(1 + 0.6961663λ^2 / (λ^2 - 0.0684043^2) + 0.4079426λ^2 / (λ^2 - 0.1162414^2) + 0.8974794λ^2 / (λ^2 - 9.896161^2))
eps_air(λ) = (1.0 + 0im, 1.0 + 0im, 1.0 + 0im)
eps_sio2(λ) = (e = complex(n_sio2(λ)^2); (e, e, e))
"X-cut LiNbO3 with the c-axis along lab y: (no^2, ne^2, no^2)."
eps_ln_xcut(λ) = (o = complex(n_ln(λ, :o)^2); e = complex(n_ln(λ, :e)^2); (o, e, o))

"""chi2_ln_lab(; d33, d31, d22) -> chi[i,j,k] (pm/V, chi = 2d) in the lab frame of eps_ln_xcut
(crystal (X, Y, Z) = lab (z, x, y)); 3m, Kleinman (d15 = d31, d24 = d31, d21 = d16 = -d22)."""
function chi2_ln_lab(; d33 = 25.2, d31 = 4.4, d22 = 2.1)
    dc = zeros(3, 3, 3)                       # crystal frame d_ijk
    set!(i, j, k, v) = (for p in unique([(j, k), (k, j)]); dc[i, p...] = v; end)
    X, Y, Z = 1, 2, 3
    set!(Z, Z, Z, d33); set!(Z, X, X, d31); set!(Z, Y, Y, d31)
    set!(X, X, Z, d31); set!(Y, Y, Z, d31)     # d15, d24
    set!(Y, Y, Y, d22); set!(Y, X, X, -d22); set!(X, X, Y, -d22)   # d22, d21, d16
    lab = (3, 1, 2)                           # lab index of crystal X, Y, Z
    χ = zeros(3, 3, 3)
    for i in 1:3, j in 1:3, k in 1:3
        χ[lab[i], lab[j], lab[k]] = 2dc[i, j, k]
    end
    χ
end

# ---------------------------------------------------------------- structure
"Rectangle [x1,x2) x [y1,y2) (um) of material `mat` (λ -> eps tuple); `nl` = chi2-active."
struct Block
    x1::Float64; x2::Float64; y1::Float64; y2::Float64
    mat::Function
    nl::Bool
end
struct Layer
    d::Float64
    bg::Function
    bg_nl::Bool
    blocks::Vector{Block}
end
Layer(d, bg, bg_nl) = Layer(d, bg, bg_nl, Block[])
"Periodic cell Lx x Ly (dim = 1: x-periodic, invariant along y), superstrate, substrate, layers top->bottom."
struct Structure
    Lx::Float64; Ly::Float64; dim::Int
    sup::Function; sub::Function
    layers::Vector{Layer}
end

struct Incident
    λ::Float64
    kx::Float64; ky::Float64          # absolute tangential wavevector (um^-1)
    side::Symbol                      # :top (travels +z) or :bottom (travels -z)
    pol::NTuple{3,ComplexF64}         # unit polarisation vector (lab frame, z down)
end

"Unit direction vector of a plane wave in medium n with tangential (kx, ky) at λ, travelling +z (dz = +1) or -z."
function plane_direction(n, λ, kx, ky, dz)
    k = 2π * n / λ
    kz = sqrt(complex(k^2 - kx^2 - ky^2))
    (kx / k, ky / k, dz * real(kz) / k)
end
"(s, p) unit polarisation vectors for direction d; at normal incidence (x̂, ŷ)."
function pol_basis(d)
    t = hypot(d[1], d[2])
    if t < 1e-12
        return (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)
    end
    s = (-d[2] / t, d[1] / t, 0.0)                    # z × d / |..|
    p = (d[2] * s[3] - d[3] * s[2], d[3] * s[1] - d[1] * s[3], d[1] * s[2] - d[2] * s[1])   # d × s
    s, p
end

# ---------------------------------------------------------------- layer permittivity matrices
struct LayerEps
    uniform::Bool
    ed::NTuple{3,ComplexF64}                       # uniform values
    exx::Matrix{ComplexF64}; eyy::Matrix{ComplexF64}; ezinv::Matrix{ComplexF64}
end

function layer_eps(L::Layer, S::Structure, o::Orders, λ)
    bg = L.bg(λ)
    if isempty(L.blocks)
        return LayerEps(true, bg, zeros(ComplexF64, 0, 0), zeros(ComplexF64, 0, 0), zeros(ComplexF64, 0, 0))
    end
    vals = [b.mat(λ) for b in L.blocks]
    cellc(c) = MaskCell(S.Lx, S.Ly, bg[c],
                        [RCWA.Rect(b.x1, b.x2, S.dim == 1 ? 0.0 : b.y1, S.dim == 1 ? S.Ly : b.y2, v[c]) for (b, v) in zip(L.blocks, vals)],
                        S.dim)
    Dm = 2maximum(abs, o.G[:, 1]); Dn = 2maximum(abs, o.G[:, 2])
    cz = cellc(3)
    ezinv = inv(RCWA.toeplitz(coef_table_analytic(cz, identity, Dm, Dn), o))
    if S.dim == 1
        exx = inv(RCWA.toeplitz(coef_table_analytic(cellc(1), inv, Dm, Dn), o))
        eyy = RCWA.toeplitz(coef_table_analytic(cellc(2), identity, Dm, Dn), o)
    else
        exx = RCWA._li_analytic(cellc(1), o, 1)
        eyy = RCWA._li_analytic(cellc(2), o, 2)
    end
    LayerEps(false, bg, exx, eyy, ezinv)
end

struct Modes
    W::Matrix{ComplexF64}; V::Matrix{ComplexF64}; q::Vector{ComplexF64}
end
_sel(z) = (imag(z) < -1e-14 * abs(z) || (abs(imag(z)) <= 1e-14 * abs(z) && real(z) < 0)) ? -z : z

function modes(le::LayerEps, kx, ky)
    N = length(kx)
    if le.uniform
        exx, eyy, ezz = le.ed
        W = zeros(ComplexF64, 2N, 2N); V = zeros(ComplexF64, 2N, 2N); q = zeros(ComplexF64, 2N)
        for i in 1:N
            a, b = kx[i], ky[i]
            A = [a*b/ezz 1-a^2/ezz; -1+b^2/ezz -b*a/ezz]
            B = [-a*b a^2-eyy; exx-b^2 b*a]
            AB = A * B
            if abs(AB[1, 2]) + abs(AB[2, 1]) <= 1e-13 * (abs(AB[1, 1]) + abs(AB[2, 2])) && abs(AB[1, 1] - AB[2, 2]) <= 1e-12 * abs(AB[1, 1])
                vals = [AB[1, 1], AB[2, 2]]; vec = Matrix{ComplexF64}(I, 2, 2)
            else
                F = eigen(AB); vals = F.values; vec = F.vectors
            end
            qq = _sel.(sqrt.(complex.(vals)))
            Vb = B * vec * Diagonal(1 ./ qq)
            idx = (i, N + i)
            for r in 1:2, c in 1:2
                W[idx[r], idx[c]] = vec[r, c]; V[idx[r], idx[c]] = Vb[r, c]
            end
            q[i] = qq[1]; q[N+i] = qq[2]
        end
        return Modes(W, V, q)
    end
    Ez = le.ezinv
    Kx = Diagonal(kx); Ky = Diagonal(ky); Id = Matrix{ComplexF64}(I, N, N)
    A = [Kx*Ez*Ky Id-Kx*Ez*Kx; -Id+Ky*Ez*Ky -Ky*Ez*Kx]
    B = [-Kx*Ky Matrix(Kx^2)-le.eyy; le.exx-Matrix(Ky^2) Ky*Kx]
    F = eigen(A * B)
    q = _sel.(sqrt.(F.values))
    W = F.vectors
    V = B * W * Diagonal(1 ./ q)
    Modes(W, V, q)
end

struct Solution
    S::Structure; o::Orders; λ::Float64; k0::Float64
    kx::Vector{Float64}; ky::Vector{Float64}       # normalised (by k0)
    les::Vector{LayerEps}
    md::Vector{Modes}                              # layers
    m0::Modes; ms::Modes                           # superstrate, substrate
    cp::Vector{Vector{ComplexF64}}; cm::Vector{Vector{ComplexF64}}
    a0::Vector{ComplexF64}; b0::Vector{ComplexF64} # superstrate forward (incident) / backward (reflected), at z = 0
    ft::Vector{ComplexF64}; as::Vector{ComplexF64} # substrate forward (transmitted) / backward (incident), at z = zL
    inc::Incident
end

"Tangential e-vector (2N) of order 0 from a 3D polarisation vector."
function inc_vector(N, pol)
    v = zeros(ComplexF64, 2N); v[1] = pol[1]; v[N+1] = pol[2]; v
end

"""
    solve_rcwa(S, o, inc; les = nothing) -> Solution
Linear fields for one incident plane wave (order 0 of the incidence half-space).
"""
function solve_rcwa(S::Structure, o::Orders, inc::Incident; les = nothing)
    λ = inc.λ; k0 = 2π / λ; N = length(o)
    kx = [(inc.kx + 2π * o.G[i, 1] / S.Lx) / k0 for i in 1:N]
    ky = [(inc.ky + (S.dim == 1 ? 0.0 : 2π * o.G[i, 2] / S.Ly)) / k0 for i in 1:N]
    les === nothing && (les = [layer_eps(L, S, o, λ) for L in S.layers])
    m0 = modes(LayerEps(true, S.sup(λ), zeros(ComplexF64, 0, 0), zeros(ComplexF64, 0, 0), zeros(ComplexF64, 0, 0)), kx, ky)
    ms = modes(LayerEps(true, S.sub(λ), zeros(ComplexF64, 0, 0), zeros(ComplexF64, 0, 0), zeros(ComplexF64, 0, 0)), kx, ky)
    md = [modes(le, kx, ky) for le in les]
    nL = length(S.layers); n2 = 2N
    a0 = zeros(ComplexF64, n2); as = zeros(ComplexF64, n2)
    if inc.side === :top
        a0 = m0.W \ inc_vector(N, inc.pol)
    else
        as = ms.W \ inc_vector(N, inc.pol)
    end
    nu = n2 * (2nL + 2)
    Mg = zeros(ComplexF64, nu, nu); rhs = zeros(ComplexF64, nu)
    col(l) = n2 + (l - 1) * 2n2               # first column of layer l's c+ (c- follows)
    cs = n2 + nL * 2n2                        # substrate forward
    for j in 0:nL                             # interface below region j (j = 0: superstrate)
        r = j * 2n2
        # above region contributions (+), below region (-)
        if j == 0
            # e = W0 (a0 + b0), h = V0 (a0 - b0)
            Mg[r+1:r+n2, 1:n2] .+= m0.W; Mg[r+n2+1:r+2n2, 1:n2] .-= m0.V
            rhs[r+1:r+n2] .-= m0.W * a0; rhs[r+n2+1:r+2n2] .-= m0.V * a0
        else
            m = md[j]; X = Diagonal(cis.(m.q .* (k0 * S.layers[j].d)))
            c = col(j)
            Mg[r+1:r+n2, c+1:c+n2] .+= m.W * X; Mg[r+1:r+n2, c+n2+1:c+2n2] .+= m.W
            Mg[r+n2+1:r+2n2, c+1:c+n2] .+= m.V * X; Mg[r+n2+1:r+2n2, c+n2+1:c+2n2] .-= m.V
        end
        if j == nL
            # substrate: e = Ws (ft + as), h = Vs (ft - as)
            Mg[r+1:r+n2, cs+1:cs+n2] .-= ms.W; Mg[r+n2+1:r+2n2, cs+1:cs+n2] .-= ms.V
            rhs[r+1:r+n2] .+= ms.W * as; rhs[r+n2+1:r+2n2] .-= ms.V * as
        else
            m = md[j+1]; X = Diagonal(cis.(m.q .* (k0 * S.layers[j+1].d)))
            c = col(j + 1)
            Mg[r+1:r+n2, c+1:c+n2] .-= m.W; Mg[r+1:r+n2, c+n2+1:c+2n2] .-= m.W * X
            Mg[r+n2+1:r+2n2, c+1:c+n2] .-= m.V; Mg[r+n2+1:r+2n2, c+n2+1:c+2n2] .+= m.V * X
        end
    end
    x = Mg \ rhs
    b0 = x[1:n2]
    cp = [x[col(l)+1:col(l)+n2] for l in 1:nL]; cm = [x[col(l)+n2+1:col(l)+2n2] for l in 1:nL]
    ft = x[cs+1:cs+n2]
    Solution(S, o, λ, k0, kx, ky, les, md, m0, ms, cp, cm, a0, b0, ft, as, inc)
end

"Fourier coefficients (e (2N), h (2N)) in layer l at local depth s (um)."
function layer_eh(sol::Solution, l, s)
    m = sol.md[l]; d = sol.S.layers[l].d; k0 = sol.k0
    Xp = cis.(m.q .* (k0 * s)) .* sol.cp[l]; Xm = cis.(m.q .* (k0 * (d - s))) .* sol.cm[l]
    m.W * (Xp .+ Xm), m.V * (Xp .- Xm)
end

"Pixel-centre maps of a layer: eps_zz(r) and chi2 mask on an nx × ny grid."
function layer_maps(L::Layer, S::Structure, λ, nx, ny)
    ez = fill(L.bg(λ)[3], nx, ny); nl = fill(L.bg_nl, nx, ny)
    for b in L.blocks
        v = b.mat(λ)[3]
        for j in 1:ny, i in 1:nx
            x = (i - 0.5) * S.Lx / nx; y = (j - 0.5) * S.Ly / ny
            if b.x1 <= x < b.x2 && (S.dim == 1 || b.y1 <= y < b.y2)
                ez[i, j] = v; nl[i, j] = b.nl
            end
        end
    end
    ez, nl
end

"""Periodic parts (Ex, Ey, Ez) of the field in layer l at depth s on the pixel-centre grid (the full field is
this times e^{i(kx0 x + ky0 y)})."""
function field_grid(sol::Solution, l, s, nx, ny; ezmap = nothing)
    N = length(sol.o)
    e, h = layer_eh(sol, l, s)
    dz = -(sol.kx .* h[N+1:2N] .- sol.ky .* h[1:N])
    ezmap === nothing && (ezmap = layer_maps(sol.S.layers[l], sol.S, sol.λ, nx, ny)[1])
    G = sol.o.G
    function synth(c)
        # pixel centres x = (i - 1/2) Lx/nx: coefficient phase e^{iπ(m/nx + n/ny)}
        A = zeros(ComplexF64, nx, ny)
        for i in 1:N
            A[mod(G[i, 1], nx)+1, mod(G[i, 2], ny)+1] += c[i] * cispi(G[i, 1] / nx + (sol.S.dim == 1 ? 0 : G[i, 2] / ny))
        end
        bfft(A)
    end
    synth(e[1:N]), synth(e[N+1:2N]), synth(dz) ./ ezmap
end

"Reflected (superstrate) or transmitted (substrate) 3D field of order 0 for the solution."
function reflected_amplitude(sol::Solution; side = :top)
    N = length(sol.o)
    if side === :top
        et = sol.m0.W * sol.b0; n = sqrt(sol.S.sup(sol.λ)[1]); dzs = -1
    else
        et = sol.ms.W * sol.ft; n = sqrt(sol.S.sub(sol.λ)[1]); dzs = +1
    end
    kx = sol.kx[1]; ky = sol.ky[1]
    kz = dzs * sqrt(n^2 - kx^2 - ky^2)
    ex = et[1]; ey = et[N+1]; ez = -(kx * ex + ky * ey) / kz
    (ex, ey, ez)
end

# ---------------------------------------------------------------- overlap and rate
"""
    overlap_gamma(sp, ss, si, χ; nx, ny, nz) -> γ (um^3 · pm/V)

γ = Σ_layers Int_cell Int_dz χ_ijk(r) e_p,i F_s,j F_i,k e^{i(kp+ks+ki)·r} over the chi2-active regions.
`sp`, `ss`, `si` are Solutions for the pump and the two reverse fields (their Bloch vectors must add to a
reciprocal lattice vector).  χ in pm/V (lab frame, chi = 2d).
"""
function overlap_gamma(sp::Solution, ss::Solution, si::Solution, χ; nx = 64, ny = 64, nz = 16)
    S = sp.S
    ny = S.dim == 1 ? 1 : ny
    Kx = sp.inc.kx + ss.inc.kx + si.inc.kx; Ky = sp.inc.ky + ss.inc.ky + si.inc.ky
    xs = [(i - 0.5) * S.Lx / nx for i in 1:nx]; ys = [(j - 0.5) * S.Ly / ny for j in 1:ny]
    ph = [cis(Kx * x + Ky * y) for x in xs, y in ys]
    dA = S.Lx * S.Ly / (nx * ny)
    γ = 0.0im
    for (l, L) in enumerate(S.layers)
        (L.bg_nl || any(b -> b.nl, L.blocks)) || continue
        ez = [layer_maps(L, S, sol.λ, nx, ny)[1] for sol in (sp, ss, si)]
        nlm = layer_maps(L, S, sp.λ, nx, ny)[2]
        zs, wz = _gauss(nz, 0.0, L.d)
        for (z, w) in zip(zs, wz)
            Ep = field_grid(sp, l, z, nx, ny; ezmap = ez[1])
            Fs = field_grid(ss, l, z, nx, ny; ezmap = ez[2])
            Fi = field_grid(si, l, z, nx, ny; ezmap = ez[3])
            acc = 0.0im
            for i in 1:3, j in 1:3, k in 1:3
                c = χ[i, j, k]; c == 0 && continue
                acc += c * sum(Ep[i] .* Fs[j] .* Fi[k] .* ph .* nlm)
            end
            γ += w * acc * dA
        end
    end
    γ
end
function _gauss(n, a, b)
    β = [i / sqrt(4i^2 - 1) for i in 1:n-1]
    F = eigen(SymTridiagonal(zeros(n), β))
    (b - a) / 2 .* F.values .+ (a + b) / 2, (b - a) / 2 .* 2 .* F.vectors[1, :] .^ 2
end

"""
    pair_rate_density(γ, λs, λi, Acell; ns, ni, np, cosi, cosp) -> pairs / (s · sr · nm · mW)

γ from `overlap_gamma` (um^3 pm/V), wavelengths and A_cell in um / um^2.  Rate of pairs with one photon in
(λs ± dλ/2, Ω_s ± dΩ/2) per mW of pump power (plane-wave pump, power through the illuminated area).
"""
function pair_rate_density(γ, λs, λi, Acell; ns = 1.0, ni = 1.0, np = 1.0, cosi = 1.0, cosp = 1.0)
    g = γ * 1e-18 * 1e-12                   # (um^3 pm/V) -> m^4/V: um^3 -> m^3, pm/V -> m/V
    ωs = 2π * C0 / (λs * 1e-6); ωi = 2π * C0 / (λi * 1e-6)
    A = Acell * 1e-12
    per_w = ωs^3 * ωi * abs2(g) * ns / (2 * (2π)^3 * EPS0 * C0^5 * A^2 * ni * np * cosi * cosp)   # per (rad/s) sr W
    per_w * (2π * C0 / (λs * 1e-6)^2) * 1e-9 * 1e-3
end

"""Pump solution: plane wave from `side` in that half-space, angles (θ, φ) in it, polarisation vector pol (3)."""
function pump_solution(S, o, λ, side, pol; θ = 0.0, φ = 0.0, les = nothing)
    n = sqrt(real((side === :top ? S.sup : S.sub)(λ)[1]))
    k = 2π * n / λ
    solve_rcwa(S, o, Incident(λ, k * sin(θ) * cos(φ), k * sin(θ) * sin(φ), side, pol); les)
end

"""Reverse field for an out-mode leaving into half-space `side` (:top = superstrate, :bottom = substrate) with
tangential (kx, ky) and polarisation `which` (1 = s, 2 = p of pol_basis).  Returns (Solution, pol, n, cosθ)."""
function reverse_solution(S, o, λ, side, kx, ky, which; les = nothing)
    n = sqrt(real((side === :top ? S.sup : S.sub)(λ)[1]))
    dout = plane_direction(n, λ, kx, ky, side === :top ? -1 : +1)
    ps = pol_basis(dout)[which]
    din = (-dout[1], -dout[2], -dout[3])
    # polarisation of the reverse wave: same vector (it is ⟂ to both ±d)
    sol = solve_rcwa(S, o, Incident(λ, -kx, -ky, side, ComplexF64.(ps)); les)
    sol, ps, n, abs(dout[3])
end

"""
    spdc_point(S, o, sp, λs, λi, side_s, side_i, ks, χ; G = (0, 0), les_s, les_i, grid) ->
        (rate[2,2], γ[2,2])
Pair-rate density (pairs/s/sr/nm/mW, signal-photon bin) for the signal leaving into `side_s` with tangential
wavevector ks = (kx, ky) and the idler into `side_i` with k_i|| = k_p|| - ks - G, for the four (s, p)
polarisation combinations.
"""
function spdc_point(S, o, sp::Solution, λs, λi, side_s, side_i, ks, χ; G = (0, 0), les_s = nothing, les_i = nothing,
                    nx = 64, ny = 64, nz = 16)
    kpx, kpy = sp.inc.kx, sp.inc.ky
    kix = kpx - ks[1] - 2π * G[1] / S.Lx; kiy = kpy - ks[2] - (S.dim == 1 ? 0.0 : 2π * G[2] / S.Ly)
    ni_med = sqrt(real((side_i === :top ? S.sup : S.sub)(λi)[1]))
    (kix^2 + kiy^2 < (2π * ni_med / λi)^2) || return (zeros(2, 2), zeros(ComplexF64, 2, 2))
    np = sqrt(real((sp.inc.side === :top ? S.sup : S.sub)(sp.λ)[1]))
    cosp = sqrt(1 - (kpx^2 + kpy^2) / (2π * np / sp.λ)^2)
    rate = zeros(2, 2); γs = zeros(ComplexF64, 2, 2)
    sis = [reverse_solution(S, o, λi, side_i, kix, kiy, w; les = les_i) for w in 1:2]
    for a in 1:2
        ss, _, ns, _ = reverse_solution(S, o, λs, side_s, ks[1], ks[2], a; les = les_s)
        for b in 1:2
            si, _, ni, cosi = sis[b]
            γ = overlap_gamma(sp, ss, si, χ; nx, ny, nz)
            γs[a, b] = γ
            rate[a, b] = pair_rate_density(γ, λs, λi, S.Lx * S.Ly; ns, ni, np, cosi, cosp)
        end
    end
    rate, γs
end

# ---------------------------------------------------------------- closed-form thin film (TE, E || y)
"""TE (E ∥ y) plane-wave field in a 3-medium stack (n1 above, film n2 of thickness d, n3 below) for a unit
wave incident from :top (medium 1, +z) or :bottom (medium 3, -z) with tangential kx (um^-1).
Returns (A, B, kz2): E_y = A e^{i kz2 z} + B e^{-i kz2 z} in the film (0 < z < d)."""
function film_te_fields(λ, kx, n1, n2, n3, d, side)
    k0 = 2π / λ
    kz(n) = (q = sqrt(complex((n * k0)^2 - kx^2)); imag(q) < 0 ? -q : q)
    k1, k2, k3 = kz(n1), kz(n2), kz(n3)
    # unknowns: r (medium 1 outgoing), A, B, t (medium 3 outgoing)
    # medium 1: E = I1 e^{ik1 z} + r e^{-ik1 z};  medium 3: E = t e^{ik3 (z-d)} + I3 e^{-ik3 (z-d)}
    I1, I3 = side === :top ? (1.0, 0.0) : (0.0, 1.0)
    M = ComplexF64[1 -1 -1 0;
                   -k1 -k2 k2 0;
                   0 cis(k2 * d) cis(-k2 * d) -1;
                   0 k2*cis(k2 * d) -k2*cis(-k2 * d) -k3]
    rhs = ComplexF64[-I1, -k1 * I1, I3, -k3 * I3]
    x = M \ rhs
    x[2], x[3], k2
end
"γ per unit area (um · pm/V) of a TE film, all three fields y-polarised: χ_yyy Int_0^d E_p E_s E_i dz (exact)."
function film_gamma_te(fp, fs, fi, d, χyyy)
    s = 0.0im
    for (ap, kp) in ((fp[1], fp[3]), (fp[2], -fp[3])), (as, ks) in ((fs[1], fs[3]), (fs[2], -fs[3])), (ai, ki) in ((fi[1], fi[3]), (fi[2], -fi[3]))
        Δ = kp + ks + ki
        I = abs(Δ * d) < 1e-8 ? complex(d) : (cis(Δ * d) - 1) / (im * Δ)
        s += ap * as * ai * I
    end
    χyyy * s
end

end # module
