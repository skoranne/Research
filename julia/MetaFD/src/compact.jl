# Compact (Padé) and explicit high-order finite-difference operators.
#
# Staggered first derivative (Yee grids), Lele (1992) family:
#   α f'_{i-1} + f'_i + α f'_{i+1} = a (f_{i+1/2}-f_{i-1/2})/h + b (f_{i+3/2}-f_{i-3/2})/(3h)
#     :yee2      α=0      a=1      b=0          O(h^2)
#     :exp4      α=0      a=9/8    b=-1/8       O(h^4) explicit (Fang / "2M=4" of the poster)
#     :compact4  α=1/22   a=12/11  b=0          O(h^4) compact, 3-point stencil + tridiagonal
#     :compact6  α=9/62   a=63/62  b=17/62      O(h^6) compact
# Collocated second derivative (wave equation of wave_eqn.jl):
#   α f''_{i-1} + f''_i + α f''_{i+1} = a (f_{i+1}-2f_i+f_{i-1})/h^2 + b (f_{i+2}-2f_i+f_{i-2})/(4h^2)
#     :c2   α=0     a=1      b=0       O(h^2)
#     :e4   α=0     a=4/3    b=-1/3    O(h^4) explicit
#     :p4   α=1/10  a=6/5    b=0       O(h^4) compact
#     :p6   α=2/11  a=12/11  b=3/11    O(h^6) compact

struct StaggeredScheme
    name::Symbol; α::Float64; a::Float64; b::Float64; order::Int
end
const STAGGERED = Dict(
    :yee2     => StaggeredScheme(:yee2, 0.0, 1.0, 0.0, 2),
    :exp4     => StaggeredScheme(:exp4, 0.0, 9 / 8, -1 / 8, 4),
    :compact4 => StaggeredScheme(:compact4, 1 / 22, 12 / 11, 0.0, 4),
    :compact6 => StaggeredScheme(:compact6, 9 / 62, 63 / 62, 17 / 62, 6),
)
struct CollocatedScheme2
    name::Symbol; α::Float64; a::Float64; b::Float64; order::Int
end
const COLLOCATED2 = Dict(
    :c2 => CollocatedScheme2(:c2, 0.0, 1.0, 0.0, 2),
    :e4 => CollocatedScheme2(:e4, 0.0, 4 / 3, -1 / 3, 4),
    :p4 => CollocatedScheme2(:p4, 1 / 10, 6 / 5, 0.0, 4),
    :p6 => CollocatedScheme2(:p6, 2 / 11, 12 / 11, 3 / 11, 6),
)

"Modified wavenumber k' h of the staggered scheme for k h = θ (exact: θ)."
modified_wavenumber(s::StaggeredScheme, θ) = (2s.a * sin(θ / 2) + (2s.b / 3) * sin(3θ / 2)) / (1 + 2s.α * cos(θ))
"Modified wavenumber squared (k'' h^2) of the collocated 2nd-derivative scheme (exact: θ^2)."
modified_wavenumber2(s::CollocatedScheme2, θ) = (2s.a * (1 - cos(θ)) + (s.b / 2) * (1 - cos(2θ))) / (1 + 2s.α * cos(θ))
"Spectral radius factor ρ = max_θ k'h/2 (Yee: 1). 2D leapfrog stability: c dt/h <= 1/(sqrt(2) ρ)."
stability_rho(s::StaggeredScheme) = maximum(modified_wavenumber(s, θ) for θ in range(0, π; length = 2001)) / 2

"""
Thomas factorisation of the constant tridiagonal matrix with unit diagonal and off-diagonal
`α` (rows listed in `explicit_rows` get α=0, used as boundary closure). For `periodic=true`
the cyclic matrix is handled by Sherman–Morrison (correction vector `z`).
"""
struct TriFactor{V}
    n::Int
    lower::V    # sub-diagonal of row i (coupling to i-1)
    cprime::V   # modified super-diagonal
    invden::V   # 1/denominator
    periodic::Bool
    z::V        # SM correction vector
    vn::Float64 # weight on last entry (v = e1 + vn e_n)
    den::Float64
end
function TriFactor(n::Int, α::Float64; periodic::Bool = false, explicit_rows = Int[])
    n >= 2 || α == 0 || throw(ArgumentError("TriFactor: n = $n < 2 is not supported for a tridiagonal (α ≠ 0) operator"))
    lo = fill(α, n); up = fill(α, n); d = ones(n)
    if !periodic
        lo[1] = 0; up[n] = 0
    end
    for r in explicit_rows; lo[r] = 0; up[r] = 0; end
    γ = -1.0
    cyc = periodic && α != 0
    if cyc
        d[1] -= γ; d[n] -= α * α / γ
    end
    lo[1] = 0; up[n] = 0   # corners handled by Sherman–Morrison
    cp = zeros(n); inv = zeros(n)
    inv[1] = 1 / d[1]; cp[1] = up[1] * inv[1]
    for i in 2:n
        inv[i] = 1 / (d[i] - lo[i] * cp[i-1]); cp[i] = up[i] * inv[i]
    end
    z = zeros(n); vn = 0.0; den = 1.0
    if cyc
        u = zeros(n); u[1] = γ; u[n] = α
        z = thomas!(copy(u), lo, cp, inv)
        vn = α / γ
        den = 1 + z[1] + vn * z[n]
    end
    TriFactor(n, lo, cp, inv, cyc, z, vn, den)
end
function thomas!(d, lo, cp, inv)
    n = length(d)
    d[1] *= inv[1]
    for i in 2:n; d[i] = (d[i] - lo[i] * d[i-1]) * inv[i]; end
    for i in n-1:-1:1; d[i] -= cp[i] * d[i+1]; end
    d
end
function solve!(d::AbstractVector, F::TriFactor)
    thomas!(d, F.lower, F.cprime, F.invden)
    if F.periodic
        s = (d[1] + F.vn * d[end]) / F.den
        d .-= s .* F.z
    end
    d
end

"Apply the staggered derivative to a periodic 1D grid function. fwd: integer -> half nodes (out[i] ~ i+1/2)."
function staggered_derivative(f::AbstractVector, h, s::StaggeredScheme; fwd::Bool = true)
    n = length(f); P(i) = mod1(i, n)
    r = similar(f)
    for i in 1:n
        if fwd
            r[i] = (s.a * (f[P(i+1)] - f[i]) + s.b / 3 * (f[P(i+2)] - f[P(i-1)])) / h
        else
            r[i] = (s.a * (f[i] - f[P(i-1)]) + s.b / 3 * (f[P(i+1)] - f[P(i-2)])) / h
        end
    end
    s.α == 0 ? r : solve!(r, TriFactor(n, s.α; periodic = true))
end

"Collocated compact 2nd derivative on a periodic grid."
function collocated_d2(f::AbstractVector, h, s::CollocatedScheme2)
    n = length(f); P(i) = mod1(i, n)
    r = [(s.a * (f[P(i+1)] - 2f[i] + f[P(i-1)]) + s.b / 4 * (f[P(i+2)] - 2f[i] + f[P(i-2)])) / h^2 for i in 1:n]
    s.α == 0 ? r : solve!(r, TriFactor(n, s.α; periodic = true))
end
