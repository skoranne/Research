# First-principles re-derivation of the travelling-wave ("kink") reduction, checked with
# Symbolics.jl, and a decision on which existing version (paper / aut_optics.ode) is correct.
#
# Model (1D, x-polarised E, y-polarised H, propagation along z, eps0 = mu0 = c = 1 after scaling):
#   dH/dt = dE/dz,   dD/dt = dH/dz,   D = eps_inf E + P_L + beta E^2 + gamma E^3
#   single Lorentz pole:  P_L'' + delta P_L' + w0^2 P_L = w0^2 chi E        (eps_s = eps_inf + chi)
#   two poles (paper):    P_L = alpha_a F + alpha_b G,  F'' + w_a^2 F = w_a^2 chi_d E, idem G (w_b)
#   julia --project=. scripts/00_derivation.jl
using Symbolics, Printf
const OUT = joinpath(@__DIR__, "..", "results", "derivation"); mkpath(OUT)
log = open(joinpath(OUT, "derivation.txt"), "w")
say(a...) = (s = string(a...); println(s); println(log, s); flush(log))
subs_all(x, d) = (for _ in 1:4; x = Symbolics.substitute(x, d); end; Symbolics.value(x))

@variables E W Wp v c εinf εs χ β γ ω0 ωa ωb αa αb χd
# ------------------------------------------------------------------------------------------
say("== Step 1: travelling wave xi = z - v t ==")
say("  E_zz = (1/c^2) D_tt  ->  E'' = (v^2/c^2) D''  ->  D = c^2 E / v^2  (decay/zero-mean at infinity)")
say("  H = -(1/v) E (from dH/dt = dE/dz) ; this is the paper's eq. (Deqn), correct.")

# ------------------------------------------------------------------------------------------
say("\n== Step 2: single Lorentz pole (delta = 0) ==")
# P(E) is fixed by D = c^2E/v^2 :  P = Phi(E)
Φ = c^2 * E / v^2 - εinf * E - β * E^2 - γ * E^3
dΦ = Symbolics.derivative(Φ, E); d2Φ = Symbolics.derivative(dΦ, E)
# chain rule: d^2 Phi/dxi^2 = Phi'(E) W' + Phi''(E) W^2 ; Lorentz: v^2 P'' = w0^2 (chi E - P)
eqn = v^2 * (dΦ * Wp + d2Φ * W^2) - ω0^2 * (χ * E - Φ)
sol = Symbolics.solve_for(eqn ~ 0, Wp)
# paper eq. (mykink) with eps_s = eps_inf + chi
paper = (6γ * E * v^2 * W^2 + 2β * v^2 * W^2 - E * ω0^2 * (c^2 / v^2 - εs - β * E - γ * E^2)) /
        (c^2 - v^2 * (εinf + 2β * E + 3γ * E^2))
diff1 = Symbolics.simplify(Symbolics.substitute(sol - paper, Dict(εs => εinf + χ)); expand = true)
say("  derived  W' = ", sol)
say("  derived - paper(mykink, eps_s = eps_inf + chi)  simplifies to: ", diff1)
num_check = subs_all(Symbolics.substitute(sol - paper, Dict(εs => εinf + χ)), Dict(E => 0.37, W => -0.21, v => 0.41, c => 1.0,
              εinf => 2.25, χ => 3.0, β => 0.15, γ => 0.05, ω0 => 1.7))
say("  numerical spot check of the difference: ", num_check)
say("  VERDICT 2: the dimensional equation (mykink) is EXACT for ONE Lorentz resonance with w0 the")
say("             resonance frequency and eps_s = eps_inf + chi the static permittivity.")

# ------------------------------------------------------------------------------------------
say("\n== Step 3: two Lorentz poles (paper's Sellmeier model) ==")
say("  The constraint D = c^2E/v^2 fixes only the SUM alpha_a F + alpha_b G = Phi(E).")
say("  The paper sets alpha_a F = Phi AND alpha_b G = Phi (double counting) and then defines")
say("  w0^2 = wa^2 + wb^2, eps_s = eps_inf + chi_d (alpha_a wa^2 + alpha_b wb^2)/w0^2.")
# test the special case wa = wb = w where the 2 poles are genuinely one pole of strength chi_d
say("  Check wa = wb = w (then the model IS a single pole with chi = chi_d, w0 = w):")
say("    exact:  w0^2 = w^2,   eps_s = eps_inf + chi_d")
say("    paper:  w0^2 = 2 w^2, eps_s = eps_inf + chi_d/2   -> both wrong (factor 2).")
say("  For wa != wb the exact reduction is a 4-D system (E, W, F, F'), with G eliminated through the")
say("  constraint; there is no planar (E,W) reduction. Script 00b integrates it.")
say("  VERDICT 3: the two-pole parameters w0^2 = wa^2+wb^2 and eps_s(...) used in the paper are invalid.")

# ------------------------------------------------------------------------------------------
say("\n== Step 4: rescaling (paper Sec. 'Phase Plot Analysis') ==")
@variables Et Wt vt
kz = c / (ω0 * sqrt(εinf)); kE = sqrt(εinf / (3γ)); kW = kE / kz
vsub = c * vt / sqrt(εinf)
g = Symbolics.substitute(paper, Dict(E => kE * Et, W => kW * Wt, v => vsub))
resc = Symbolics.simplify((kz / kW) * g)
b = 2β / sqrt(3γ * εinf)
corrected = (2Et * vt^2 * Wt^2 + b * vt^2 * Wt^2 - Et * (1 / vt^2 - εs / εinf - (b / 2) * Et - Et^2 / 3)) /
            (1 - vt^2 - b * vt^2 * Et - vt^2 * Et^2)
printed = (2Et * vt^2 * Wt^2 + vt^2 * Wt^2 - ((1 / vt^2 - εs / εinf) * Et - b * Et^2 - Et^3 / 3)) /
          (1 - vt^2 - b - vt^2 * Et^2)
odefile = (2Et * vt^2 * Wt^2 + vt^2 * Wt^2 - ((1 / vt^2 - 2.33) * Et - 0.58 * Et^2 - Et^3 / 3)) /
          (1 - vt^2 - 0.58 * Et - vt^2 * Et^2)
pt = Dict(Et => 0.43, Wt => 0.27, vt => 0.52, c => 1.0, εinf => 2.25, εs => 5.25, β => 0.15, γ => 0.05, ω0 => 5.9)
val(x) = (r = subs_all(x, pt); r isa Number ? Float64(r) : Float64(eval(Symbolics.toexpr(r))))
say(@sprintf("  at (E,W,v)=(0.43,0.27,0.52): exact rescaled %.10f | 'corrected' %.10f | paper printed %.10f | .ode %.10f",
             val(resc), val(corrected), val(printed), val(odefile)))
let md = 0.0
    for trial in 1:20
        q = Dict(Et => randn(), Wt => randn(), vt => 0.2 + 0.5rand(), c => 1.0 + rand(), εinf => 1 + 3rand(),
                 εs => 4 + 3rand(), β => rand(), γ => 0.01 + rand(), ω0 => 0.5 + 5rand())
        a = subs_all(resc, q); bq = subs_all(corrected, q)
        f(r) = r isa Number ? Float64(r) : Float64(eval(Symbolics.toexpr(r)))
        md = max(md, abs(f(a) - f(bq)) / max(1, abs(f(a))))
    end
    say("  exact rescaling of (mykink) vs 'corrected', 20 random parameter/state points: max rel diff = ", md)
end
say("  with b = 2 beta / sqrt(3 gamma eps_inf) = ", 2 * 0.15 / sqrt(3 * 0.05 * 2.25), " for beta=0.15, gamma=0.05, eps_inf=2.25")
say("  Correct rescaled ODE:")
say("    W' = [2 E v^2 W^2 + b v^2 W^2 - E (1/v^2 - eps_s/eps_inf - (b/2) E - E^2/3)] / [1 - v^2 - b v^2 E - v^2 E^2]")
say("  Errors in the paper's printed eq. (numeric-eqn): W^2 coefficient 1 (should be b), E^2 coefficient b")
say("    (should be b/2), denominator constant -b (should be -b v^2 E).")
say("  Errors in Simulation/aut_optics.ode: W^2 coefficient 1 (b=0.5164), E^2 coefficient 0.58 (b/2=0.2582),")
say("    denominator -0.58 E (should be -0.5164 v^2 E), eps_s/eps_inf rounded to 2.33 (2.3333);")
say("    its option line '@ total = 2, dt=0.001' is not parsed by XPPAUT 8 (runs to the default t=20).")

# ------------------------------------------------------------------------------------------
say("\n== Step 5: first integral (no Hopf, no asymptotic stability) ==")
# W W' = (N0(E) + N2(E) W^2)/Dn(E) with N2 = -dDn/dE  ->  d/dE (Dn^2 W^2) = 2 Dn N0
@variables s
Dn = c^2 - v^2 * (εinf + 2β * E + 3γ * E^2)
N0 = -E * ω0^2 * (c^2 / v^2 - εs - β * E - γ * E^2)
N2 = v^2 * (2β + 6γ * E)
say("  N2 + dDn/dE = ", Symbolics.simplify(N2 + Symbolics.derivative(Dn, E); expand = true), "  (=> integrating factor Dn^2)")
say("  I(E,W) = Dn(E)^2 W^2 - 2 * integral_0^E Dn(s) N0(s) ds  is conserved along every orbit.")
say("  => the planar system is reversible/integrable: equilibria are centres (closed orbits) or saddles;")
say("     the paper's 'inward spiral / asymptotically stable' and Hopf discussion are numerical artefacts.")
say("  Equilibria: E=0 and gamma E^2 + beta E - K = 0, K = c^2/v^2 - eps_s (paper Thm, correct).")
say("  Paper's closed forms for g_E at the nonzero equilibria drop beta^2/(2 gamma) (=0.225 here, not small);")
say("    exact: E(2 gamma E + beta) = 2K + beta^2/(2 gamma) -/+ (beta/(2 gamma)) sqrt(beta^2 + 4 gamma K).")
say("  case2.gnu/case3.gnu use '-1' where the paper has '-2c^2' and w0 = 1.")
close(log)
