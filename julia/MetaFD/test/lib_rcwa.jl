# Shared helpers of t_rcwa.jl / t_spdc.jl (core suite).  Include after `addon("spdc.jl")`.
# The structure builders and the SHG-by-reciprocity efficiency are verbatim re-statements of scripts/81_ln_design.jl
# (film_structure, dimer_structure, pillar_structure, shg_eff) and scripts/80_spdc_sections.jl (power_balance): the scripts
# are not includable (they run sections at load), and the suite must not depend on them.
using LinearAlgebra
const LIB_RCWA = true
const RCS = SPDC.RCWA                         # the copy of rcwa.jl that spdc.jl uses

const POLY = (0.0im, 1.0 + 0im, 0.0im)        # y = c-axis (d33)
const CEPS = 299_792_458.0 * 8.8541878128e-12 # c ε0 (S)
const χ252 = SPDC.chi2_ln_lab()               # d33 = 25.2, d31 = 4.4, d22 = 2.1 pm/V
const BEST_DIMER_Λ = 0.9124561076800916       # results/spdc/design.txt, scripts/81_ln_design.jl BEST_DIMER (α = 0.1)

film_structure(t; sub = SPDC.eps_sio2, sup = SPDC.eps_air) =
    SPDC.Structure(1.0, 1.0, 1, sup, sub, [SPDC.Layer(t, SPDC.eps_ln_xcut, true)])
"Dimerised 1D grating: bars f Λ/2 and f(1-α) Λ/2 centred at Λ/4, 3Λ/4, etched e into an LN film t on `sub`."
function dimer_structure(Λ, t, e, f, α; sub = SPDC.eps_sio2, mat = SPDC.eps_ln_xcut)
    w1 = f * Λ / 2; w2 = f * (1 - α) * Λ / 2
    bl = [SPDC.Block(Λ / 4 - w1 / 2, Λ / 4 + w1 / 2, 0.0, 1.0, mat, true),
          SPDC.Block(3Λ / 4 - w2 / 2, 3Λ / 4 + w2 / 2, 0.0, 1.0, mat, true)]
    layers = [SPDC.Layer(e, SPDC.eps_air, false, bl)]
    t > e + 1e-9 && push!(layers, SPDC.Layer(t - e, mat, true))
    SPDC.Structure(Λ, 1.0, 1, SPDC.eps_air, sub, layers)
end
pillar_structure(Λ, w, h; r = 0.0, sub = SPDC.eps_sio2) = SPDC.Structure(Λ, Λ, 2, SPDC.eps_air, sub,
    vcat([SPDC.Layer(h, SPDC.eps_air, false, [SPDC.Block((Λ - w) / 2, (Λ + w) / 2, (Λ - w) / 2, (Λ + w) / 2, SPDC.eps_ln_xcut, true)])],
         r > 0 ? [SPDC.Layer(r, SPDC.eps_ln_xcut, true)] : SPDC.Layer[]))
orders_for(S, M) = S.dim == 1 ? RCS.orders_1d(M) : RCS.orders_rect(M)
grid_for(S, M) = M == 0 ? (1, 1) : S.dim == 1 ? (max(8(2M + 1), 64), 1) : (max(4(2M + 1), 48), max(4(2M + 1), 48))
"LN with Im ε = Re ε / Qm (scripts/81_ln_design.jl eps_ln_lossy). No captured boxed variable (see gui t_determinism)."
eps_ln_lossy(Qm) = λ -> map(x -> x * (1 + im / Qm), SPDC.eps_ln_xcut(λ))

"""SHG by reciprocity (scripts/81_ln_design.jl shg_eff): η/I in cm²/W summed over propagating SH channels."""
function shg_eff(S, o, λf, χ; M = 0, side_in = :top, nz = 20, sides = (:top, :bottom), only0 = false)
    nx, ny = grid_for(S, M)
    sp = SPDC.pump_solution(S, o, λf, side_in, POLY)
    λh = λf / 2; k0 = 2π / λh; A = S.Lx * S.Ly
    nin = sqrt(real((side_in === :top ? S.sup : S.sub)(λf)[1]))
    les_h = [SPDC.layer_eps(L, S, o, λh) for L in S.layers]
    tot = 0.0
    for side in sides
        n = sqrt(real((side === :top ? S.sup : S.sub)(λh)[1])); k = n * k0
        for i in 1:length(o)
            only0 && (o.G[i, 1] != 0 || o.G[i, 2] != 0) && continue
            kx = 2sp.inc.kx + 2π * o.G[i, 1] / S.Lx; ky = 2sp.inc.ky + (S.dim == 1 ? 0.0 : 2π * o.G[i, 2] / S.Ly)
            kx^2 + ky^2 < k^2 * (1 - 1e-9) || continue
            for which in 1:2
                rs, _, _, cosθ = SPDC.reverse_solution(S, o, λh, side, kx, ky, which; les = les_h)
                γ = SPDC.overlap_gamma(rs, sp, sp, χ; nx, ny, nz)
                C = k0^2 * abs(γ) / (4 * k * cosθ * A) * 1e-12
                tot += n * C^2 * cosθ / (0.5 * CEPS * nin^2) * 1e4
            end
        end
    end
    tot
end

"Degenerate SPDC rate density (pairs/s/sr/nm/mW), both photons into `side`, pump λp normal from air (y-pol)."
function spdc_rate(S, o, λs, χ; M = 0, λp = 0.775, side = :top, nz = 20, which = :sum)
    sp = SPDC.pump_solution(S, o, λp, :top, POLY)
    λi = 1 / (1 / sp.λ - 1 / λs)
    nx, ny = grid_for(S, M)
    r, _ = SPDC.spdc_point(S, o, sp, λs, λi, side, side, (0.0, 0.0), χ; nx, ny, nz)
    which === :sum ? sum(r) : r
end

"R + T over propagating orders (incident from the top, isotropic half-spaces): scripts/80_spdc_sections.jl power_balance."
function power_balance(sol)
    N = length(sol.o); λ = sol.λ
    n1 = sqrt(real(sol.S.sup(λ)[1])); n3 = sqrt(real(sol.S.sub(λ)[1]))
    function flux(et, n, kx, ky, dir)
        tot = 0.0
        for i in 1:N
            kzz = n^2 - kx[i]^2 - ky[i]^2
            kzz <= 0 && continue
            kz = sqrt(kzz); ex = et[i]; ey = et[N+i]; ez = -dir * (kx[i] * ex + ky[i] * ey) / kz
            tot += (abs2(ex) + abs2(ey) + abs2(ez)) * kz
        end
        tot
    end
    inc = flux(sol.m0.W * sol.a0, n1, sol.kx, sol.ky, 1)
    (flux(sol.m0.W * sol.b0, n1, sol.kx, sol.ky, -1) + flux(sol.ms.W * sol.ft, n3, sol.kx, sol.ky, 1)) / inc
end

"""Independent scalar Airy/Fresnel reflection of a planar stack eps = [e_inc, e_1, ..., e_sub], interior thicknesses ds,
tangential kρ, ω = 2π/λ (c = 1); pol :s (TE, r of E) or :p (TM, r of H)."""
function airy_r(eps, ds, ω, kρ, pol)
    kz(e) = (q = sqrt(complex(e * ω^2 - kρ^2)); imag(q) < 0 ? -q : q)
    n = length(eps); r = 0.0im
    for j in n-1:-1:1
        ea, eb = eps[j], eps[j+1]; qa, qb = kz(ea), kz(eb)
        rf = pol === :s ? (qa - qb) / (qa + qb) : (eb * qa - ea * qb) / (eb * qa + ea * qb)
        if j == n - 1
            r = rf
        else
            ph = cis(2qb * ds[j]); r = (rf + r * ph) / (1 + rf * r * ph)
        end
    end
    r
end
