# Travelling-wave ("kink") reduction of the 1D nonlinear Maxwell system of
# skoranne_nl_wave.tex, Sec. "Travelling wave propagation" and "Phase Plot Analysis".
#
# Dimensional form (paper eq. mykink), xi = z - v t,  E' = W,
#   W' = [6 gamma E v^2 W^2 + 2 beta v^2 W^2 - E w0^2 (c^2/v^2 - eps_s - beta E - gamma E^2)]
#        / [c^2 - v^2 (eps_inf + 2 beta E + 3 gamma E^2)]
#
# Rescaled form (all variants share one generic structure, `RescaledKink`):
#   W' = [ 2 E v^2 W^2 + cW v^2 W^2 - E (1/v^2 - s) + cq E^2 + E^3/3 ]
#        / [ 1 - v^2 - cd0 - cdE * (v^2 if cdE_v2) * E - v^2 E^2 ]
#
#   :ode        aut_optics.ode as written    s=2.33  cW=1   cq=0.58  cd0=0  cdE=0.58 (no v^2)
#   :paper      eq. numeric-eqn as printed  s=eps_s/eps_inf, cW=1, cq=b, cd0=b, cdE=0
#   :corrected  re-derived here             s=eps_s/eps_inf, cW=b, cq=b/2, cd0=0, cdE=b*v^2
#   with b = 2 beta / sqrt(3 gamma eps_inf).

Base.@kwdef struct KinkParams
    eps_inf::Float64 = 2.25
    eps_s::Float64   = 5.25
    beta::Float64    = 0.15
    gamma::Float64   = 0.05
    omega_a::Float64 = 3.65
    omega_b::Float64 = 4.65
    c::Float64       = 1.0
end
omega0(p::KinkParams) = sqrt(p.omega_a^2 + p.omega_b^2)
bcoef(p::KinkParams)  = 2p.beta / sqrt(3p.gamma * p.eps_inf)

struct RescaledKink
    s::Float64; cW::Float64; cq::Float64; cd0::Float64; cdE::Float64; cdE_v2::Bool
    name::Symbol
end
function RescaledKink(variant::Symbol, p::KinkParams = KinkParams())
    b = bcoef(p); s = p.eps_s / p.eps_inf
    variant === :ode       && return RescaledKink(2.33, 1.0, 0.58, 0.0, 0.58, false, :ode)
    variant === :paper     && return RescaledKink(s, 1.0, b, b, 0.0, false, :paper)
    variant === :corrected && return RescaledKink(s, b, b / 2, 0.0, b, true, :corrected)
    error("unknown variant $variant")
end

numer(k::RescaledKink, E, W, v) = 2E * v^2 * W^2 + k.cW * v^2 * W^2 - E * (1 / v^2 - k.s) + k.cq * E^2 + E^3 / 3
denom(k::RescaledKink, E, v) = 1 - v^2 - k.cd0 - k.cdE * (k.cdE_v2 ? v^2 : 1.0) * E - v^2 * E^2

"In-place RHS for OrdinaryDiffEq, parameter p = v."
function kink_rhs!(du, u, pv, ξ, k::RescaledKink)
    E, W = u
    du[1] = W
    du[2] = numer(k, E, W, pv) / denom(k, E, pv)
    nothing
end
kink_rhs(k::RescaledKink) = (du, u, p, t) -> kink_rhs!(du, u, p, t, k)

"Dimensional RHS (paper eq. mykink), parameter p = v."
function kink_dim_rhs!(du, u, v, ξ, p::KinkParams)
    E, W = u; c = p.c; β = p.beta; γ = p.gamma
    w02 = omega0(p)^2
    du[1] = W
    du[2] = (6γ * E * v^2 * W^2 + 2β * v^2 * W^2 - E * w02 * (c^2 / v^2 - p.eps_s - β * E - γ * E^2)) /
            (c^2 - v^2 * (p.eps_inf + 2β * E + 3γ * E^2))
    nothing
end

"Equilibria (E, W=0) of the rescaled system at velocity v: E=0 and the real roots of E^2/3 + cq E - K = 0."
function kink_equilibria(k::RescaledKink, v)
    K = 1 / v^2 - k.s
    disc = k.cq^2 + 4K / 3
    eqs = [0.0]
    if disc >= 0
        push!(eqs, (-k.cq + sqrt(disc)) * 1.5, (-k.cq - sqrt(disc)) * 1.5)
    end
    eqs
end

"lambda^2 of the Jacobian [[0,1],[N_E/D,0]] at an equilibrium (reversible system: center if <0, saddle if >0)."
function kink_lambda2(k::RescaledKink, E, v)
    h = 1e-7 * max(1, abs(E))
    NE = (numer(k, E + h, 0.0, v) - numer(k, E - h, 0.0, v)) / 2h
    NE / denom(k, E, v)
end

"Analytic bifurcation points: BP (transcritical at E=0, K=0) and LP (fold of the nonzero branch)."
kink_bp(k::RescaledKink) = 1 / sqrt(k.s)
kink_lp(k::RescaledKink) = 1 / sqrt(k.s - 3k.cq^2 / 4)

# --- Paper Cases I-III (dimensional eigenvalue^2 as functions of v, gnuplot case*.gnu) --------
"Case I: lambda^2 = w0^2 (c^2/v^2 - eps_s) / (eps_inf v^2 - c^2)  (paper eq. caseI)."
caseI(v, p::KinkParams = KinkParams(); w0 = omega0(p)) = w0^2 * (p.c^2 / v^2 - p.eps_s) / (p.eps_inf * v^2 - p.c^2)
"Case II/III (paper eqs. caseII/caseIII), sgn=-1 -> Case II, +1 -> Case III. Complex for v > c/sqrt(eps_s)."
function caseII_III(v, sgn, p::KinkParams = KinkParams(); w0 = omega0(p), twoc2 = 2p.c^2)
    K = complex(p.c^2 / v^2 - p.eps_s)
    r = p.beta / sqrt(p.gamma) * sqrt(K)
    w0^2 * (sgn * r + 2K) / (v^2 * (-sgn * r + 3p.eps_s - p.eps_inf) - twoc2)
end

# --- Linear dispersion (paper Thm "Refractive index", "Group velocity") ----------------------
"n^2(omega) = eps_inf + alpha_a chi_d/(1-(w/wa)^2 - i w delta_a/wa^2) + alpha_b ..."
function refractive_index2(ω; eps_inf = 2.25, alpha_a = 0.15, alpha_b = 0.85, chi_d = 5.5,
                           omega_a = 3.65, omega_b = 4.65, delta_a = 0.0, delta_b = 0.0)
    eps_inf + alpha_a * chi_d / (1 - (ω / omega_a)^2 - im * ω * delta_a / omega_a^2) +
              alpha_b * chi_d / (1 - (ω / omega_b)^2 - im * ω * delta_b / omega_b^2)
end
