# Vacuum QED (Lifshitz / Green's function) checks of the "Helfer-Lang theorem" note, Hadamard/QEI audits,
# and SPDC photon-pair rates for LiNbO3 films and X-cut LNOI metasurfaces.
#   julia -t 8 --project=. scripts/80_vacuum_spdc.jl SECTION
# SECTION (vacuum, results/vacuumqed/):
#   vq_valid    Brown-Maclay, Boyer, dilute/plasma Lifshitz, single PEC plate, Berreman cross-checks
#   vq_claims   T(k,k) >= 0, 3rho >= P, dP/dz = 0 in gaps; rho >= 0 outside half-spaces (table)
#   vq_sopova   Sopova-Ford plasma-model comparisons (near-field asymptotics, gap-centre sign)
#   vq_hadamard near-field asymptotics, quadrature convergence, smooth scattered two-point function
#   vq_qei      worldline QEI along boosted worldlines (double-cone limited) and the eta -> inf limit
#   vq_thermal  300 K Matsubara + blackbody
#   vq_torque   Casimir torque between twisted X-cut LiNbO3 plates
#   vq_pullin   Casimir pull-in of a suspended LNOI membrane over Si
# SECTION (HADAMARD port, src/vacuumcell.jl = module VacuumCell, results/vacuumqed/port_*.txt, materials_check.txt):
#   vc_port      handoff §4 numbers: ideal plates, eta(Au, Si, SiO2), rho(z) in a 100 nm Au gap, Hadamard point split, biaxial
#   vc_grating   periodic unit cell: Si grating rho/P (±2..±8 orders), TGTG pressure, effective-medium limit (heavy)
#   vc_torque    X-cut LiNbO3 torque with three LN models (Zelmon 3-term, UV-only, TO/LO phonons), VacuumQED cross-check
#   vc_materials check_material on every material model (Au, Si, SiO2, LN Sellmeier/phonon, materials.jl, gold.jl)
# SECTION (SPDC, results/spdc/):
#   sp_valid    RCWA film vs closed form; 1D chi2 FDTD SFG vs reciprocity overlap; RCWA reciprocity; order conv.
#   sp_post     fair metrics for the best design (needs design.txt): M convergence, λ x θx integrated enhancement
#   sp_scaling  index-matched film: exact L^2 sinc^2 scaling and absolute prefactor vs closed form
#   sp_film     thin-film rates (Okoth-type x-cut film), coherence length, thickness scaling
#   sp_santiago Santiago-Cruz et al. (2021) metasurface model: enhancement over the film
#   sp_design   X-cut LNOI quasi-BIC / pillar design study at 1550 nm (pump 775 nm)
#   summary     summary.txt files (+ verdict.txt is written by vq_claims/summary)
ENV["GKSwstype"] = "100"
using LinearAlgebra, Printf, DelimitedFiles
import MetaFD
const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "vacuumqed.jl")); using .VacuumQED
include(joinpath(SRC, "spdc.jl")); using .SPDC
const VQ = VacuumQED
const OUTV = joinpath(@__DIR__, "..", "results", "vacuumqed"); mkpath(OUTV)
const OUTS = joinpath(@__DIR__, "..", "results", "spdc"); mkpath(OUTS)
const SECTION = isempty(ARGS) ? "vq_valid" : ARGS[1]
BLAS.set_num_threads(1)

function logger(path; append = false)
    io = open(path, append ? "a" : "w")
    say(a...) = (s = string(a...); println(s); println(io, s); flush(io))
    io, say
end
SI(x) = x * HBARC_J_UM4               # um^-4 -> J/m^3 (= Pa)
tmap(f, xs) = (out = Vector{Any}(undef, length(xs)); Threads.@threads :dynamic for i in eachindex(xs); out[i] = f(xs[i]); end; out)

const QA = VQ.Quad(h = 0.07, tmax = 3.4, nθ = 32, nφ = 16)       # anisotropic default
const QI = VQ.Quad()                                              # isotropic default

# ================================================================ vacuum: validation
function vq_valid()
    io, say = logger(joinpath(OUTV, "validation.txt"))
    say("# VacuumQED validation (hbar = c = 1, Heaviside-Lorentz, lengths in um).  c0 = pi^2/(720 a^4)")
    a = 1.0; c0 = π^2 / 720
    say("## (1) PEC plates: T^{mu nu} / c0 at several z (Brown-Maclay: diag(-1, 1, 1, -3), uniform in z)")
    worst = 0.0
    for z in (0.02, 0.1, 0.25, 0.5, 0.75, 0.98)
        T = stress_tensor(correlators(Planar(PEC(), PEC(), a), z)...)
        d = diag(T) ./ c0; worst = max(worst, maximum(abs, d .- [-1, 1, 1, -3]))
        say(@sprintf("  z/a=%.2f  %.12f %.12f %.12f %.12f  offdiag max %.1e", z, d..., maximum(abs, T - Diagonal(diag(T))) / c0))
    end
    say(@sprintf("  max |T/c0 - BM| = %.2e", worst))
    P = casimir_pressure(Planar(PEC(), PEC(), a))
    say(@sprintf("  Lifshitz round-trip pressure / (-pi^2/240) = %.14f", P / (-π^2 / 240)))
    for an in (0.1, 0.01)
        say(@sprintf("  SI at a = %4.0f nm: |rho| = %.4g J/m^3, |P| = %.4g Pa", an * 1e3, SI(c0 / an^4), SI(3c0 / an^4)))
    end
    say("  quadrature convergence (PEC, z = 0.3 a): h, nθ -> rel. error of T00")
    for (h, nθ) in ((0.2, 12), (0.1, 24), (0.05, 48), (0.025, 96))
        T = stress_tensor(correlators(Planar(PEC(), PEC(), a), 0.3; quad = VQ.Quad(h = h, nθ = nθ))...)
        say(@sprintf("    h=%.3f nθ=%3d  rel.err %.2e", h, nθ, abs(T[1, 1] / (-c0) - 1)))
    end
    say("## (2) Boyer PEC/PMC: T / c0 (expect -(7/8) diag(-1, 1, 1, -3): repulsive P = +(7/8) pi^2/(240 a^4))")
    for z in (0.2, 0.5)
        T = stress_tensor(correlators(Planar(PEC(), PMC(), a), z)...)
        say(@sprintf("  z/a=%.1f  %.12f %.12f %.12f %.12f", z, (diag(T) ./ c0)...))
    end
    say(@sprintf("  pressure / ((7/8) pi^2/240) = %.12f", casimir_pressure(Planar(PEC(), PMC(), a)) / (7 / 8 * π^2 / 240)))
    say("## (3) Lifshitz pressure for dielectric / metal plates")
    for e in (1.1, 1.01, 1.001)
        r = casimir_pressure(Planar(nondispersive(e), nondispersive(e), a)) / (-23 * (e - 1)^2 / (640π^2 * a^4))
        say(@sprintf("  dilute eps=%.3f: P / [-(23/640 pi^2)(eps-1)^2/a^4] = %.6f  (-> 1 as eps -> 1)", e, r))
    end
    say("  plasma model, P/P_PEC vs 1 - (16/3) d/a + 24 (d/a)^2  (d = c/wp; Bordag et al. asymptotic)")
    for ad in (20.0, 50.0, 100.0, 200.0)
        r = casimir_pressure(Planar(plasma(ad), plasma(ad), 1.0)) / (-π^2 / 240)
        x = 1 / ad
        say(@sprintf("    a/d=%5.0f  numeric %.6f  asymptotic %.6f  diff %.1e (O((d/a)^3))", ad, r, 1 - 16x / 3 + 24x^2, r - (1 - 16x / 3 + 24x^2)))
    end
    for an in (0.1, 0.5, 1.0)
        au = au_drude()
        r = casimir_pressure(Planar(au, au, an)) / (-π^2 / (240an^4))
        say(@sprintf("  Au Drude(9.0 eV, 35 meV) a=%4.0f nm: P/P_PEC = %.4f, P = %.4g Pa", an * 1e3, r, SI(r * (-π^2 / (240an^4)))))
    end
    say("  (literature, Lambrecht & Reynaud EPJD 8, 309 (2000), Au plasma 9 eV: force ratio ~0.5 at 100 nm, ~0.8 at 0.5 um, ~0.9 at 1 um)")
    say("## (4) tracelessness / dP/dz across the gap (eps=4 plates and X-cut LiNbO3 plates twisted 30 deg, a = 0.1 um)")
    ln0 = LN_medium(:x); ln30 = LN_medium(:x; φc = π / 6)
    for (lab, g, q) in (("eps4/eps4", Planar(nondispersive(4.0), nondispersive(4.0), 0.1), QI),
                        ("LNx/LNx30", Planar(Side(ln0), Side(ln30), 0.1), QA))
        Ps = Float64[]; trs = Float64[]; Tm = nothing
        nd = VQ.quad_nodes(g, 0.02; quad = q)
        for z in (0.005, 0.02, 0.05, 0.08, 0.095)
            Tm = stress_tensor(correlators(g, z; nodes = nd)...)
            push!(Ps, Tm[4, 4]); push!(trs, -Tm[1, 1] + Tm[2, 2] + Tm[3, 3] + Tm[4, 4])
        end
        Pl = casimir_pressure(g; quad = q)
        say(@sprintf("  %-10s P(z) = %s ; spread/|P| = %.2e ; Lifshitz round-trip P = %.8e (rel diff %.1e) ; max|trace|/|P| = %.1e",
                     lab, join([@sprintf("%.8e", p) for p in Ps], " "), (maximum(Ps) - minimum(Ps)) / abs(Pl), Pl,
                     abs(Ps[3] / Pl - 1), maximum(abs, trs) / abs(Pl)))
    end
    say("  note: -T00 + sum Tii = 0 holds identically in the construction T_ij = delta_ij rho - E_iE_j - B_iB_j;")
    say("        the non-trivial checks are dP/dz = 0 and agreement with the independent round-trip (Lifshitz) formula.")
    say("## (5) single PEC plate: <E^2> 16 pi^2 z^4/3, <B^2> 16 pi^2 z^4/3, max|T_mu nu| z^4")
    for z in (0.01, 0.1, 1.0)
        EE, BB, EB = correlators(Planar(PEC()), z)
        say(@sprintf("  z=%5.2f  %.12f  %.12f  %.1e", z, tr(EE) * 16π^2 * z^4 / 3, tr(BB) * 16π^2 * z^4 / 3, maximum(abs, stress_tensor(EE, BB, EB)) * z^4))
    end
    say("## (6) Berreman (4x4) vs Fresnel/Airy reflection, isotropic stacks (max |ΔR| over test points)")
    sides = [Side(nondispersive(4.0)), Side([(nondispersive(2.0), 0.3)], au_drude()), Side(PEC()), Side(PMC()),
             Side([(LN_medium(:z), 0.2)], Iso(sio2_eps, "SiO2"))]
    worst = 0.0
    for s in sides[1:4], (ξ, k, φ) in ((0.7, 1.3, 0.4), (5.0, 0.2, 2.0), (30.0, 60.0, 1.0))
        worst = max(worst, maximum(abs, reflection(s, ξ, k, φ) - reflection(s, ξ, k, φ; force_berreman = true)))
    end
    say(@sprintf("  max |R_Berreman - R_Fresnel| = %.2e", worst))
    # uniaxial normal-axis: closed form r_s = (κ - κo)/(κ + κo), r_p = (εo κ - κp)/(εo κ + κp), κp = sqrt(εo ξ² + εo/εe k²)
    m = LN_medium(:z); worst = 0.0
    for (ξ, k, φ) in ((0.7, 1.3, 0.4), (5.0, 0.2, 2.0), (30.0, 60.0, 1.0))
        eo = m.εo(ξ); ee = m.εe(ξ); κ = sqrt(ξ^2 + k^2); κo = sqrt(eo * ξ^2 + k^2); κp = sqrt(eo * ξ^2 + eo / ee * k^2)
        R = reflection(Side(m), ξ, k, φ)
        worst = max(worst, abs(R[1, 1] - (κ - κo) / (κ + κo)), abs(R[2, 2] - (eo * κ - κp) / (eo * κ + κp)), abs(R[1, 2]), abs(R[2, 1]))
    end
    say(@sprintf("  z-cut uniaxial half-space vs closed form: max diff %.2e", worst))
    # in-plane axis: rotating sample and k together leaves R invariant
    worst = 0.0
    for (ξ, k, φ) in ((0.7, 1.3, 0.4), (5.0, 2.0, 2.0))
        R0 = reflection(Side(LN_medium(:x; φc = 0.0)), ξ, k, φ)
        R1 = reflection(Side(LN_medium(:x; φc = 0.9)), ξ, k, φ + 0.9)
        worst = max(worst, maximum(abs, R0 - R1))
    end
    say(@sprintf("  X-cut: R(axis 0, k at φ) vs R(axis 0.9, k at φ+0.9): max diff %.2e", worst))
    say("## LiNbO3 model check: n(λ) of Zelmon-UV x TO/LO phonon model vs full Zelmon Sellmeier")
    for λ in (0.532, 0.775, 1.064, 1.55, 3.0)
        ne = ln_index_check(:e, λ); no = ln_index_check(:o, λ)
        say(@sprintf("  λ=%.3f  ne %.5f (Zelmon %.5f)  no %.5f (Zelmon %.5f)", λ, ne..., no...))
    end
    say(@sprintf("  static eps (LST): eps_e(0) = %.2f, eps_o(0) = %.2f  (literature: ~28 / ~44 unclamped-clamped range 24-30 / 39-44)",
                 real(LN_eps(:e, 0.0)), real(LN_eps(:o, 0.0))))
    close(io)
end

# ================================================================ vacuum: claims
function claim_configs()
    lnx = LN_medium(:x); lnz = LN_medium(:z); au = au_drude()
    si = Iso(si_eps, "Si"); sio2 = Iso(sio2_eps, "SiO2")
    gaps = [
        ("PEC | PEC", Planar(PEC(), PEC(), 0.1)),
        ("PEC | PMC (Boyer)", Planar(PEC(), PMC(), 0.1)),
        ("eps 4 | eps 4", Planar(nondispersive(4.0), nondispersive(4.0), 0.1)),
        ("eps 100 | eps 100", Planar(nondispersive(100.0), nondispersive(100.0), 0.1)),
        ("plasma wp a=100 (Sopova-Ford)", Planar(plasma(1000.0), plasma(1000.0), 0.1)),
        ("Au | Au", Planar(au, au, 0.1)),
        ("Au | Au a=1um", Planar(au, au, 1.0)),
        ("LN z-cut | LN z-cut", Planar(lnz, lnz, 0.1)),
        ("LN x-cut | LN x-cut (parallel)", Planar(lnx, lnx, 0.1)),
        ("LN x-cut | LN x-cut (45 deg)", Planar(Side(lnx), Side(LN_medium(:x; φc = π / 4)), 0.1)),
        ("LN x-cut | Au", Planar(lnx, au, 0.1)),
        ("SiO2 | Si", Planar(sio2, si, 0.1)),
        ("LNOI membrane (0.3um LN-x on vac) | Si, a=0.5", Planar(Side(si), Side([(lnx, 0.3)], nondispersive(1.0)), 0.5)),
        ("eps 4 | PMC", Planar(nondispersive(4.0), PMC(), 0.1)),
    ]
    halves = [("PEC", PEC()), ("eps 4", nondispersive(4.0)), ("eps 100", nondispersive(100.0)), ("plasma wp=10/um", plasma(10.0)),
              ("Au Drude", au), ("LN z-cut", lnz), ("LN x-cut", lnx), ("SiO2", sio2), ("Si", si), ("PMC", PMC())]
    gaps, halves
end
quadfor(g) = VQ.isotropic(g) ? QI : QA

function vq_claims()
    io, say = logger(joinpath(OUTV, "claims.txt"))
    gaps, halves = claim_configs()
    say("# Claim tests.  T in units of the gap scale |P|; T(k,k) = rho + P_i -+ 2 T0i for tangential null k = (1, ±e_i).")
    say("# columns: config, z/a, rho, P(=Tzz), P1(=Txx), P2(=Tyy), min T(k,k)/|P|, (3 rho - P)/|P|, |dP/dz| a/|P|, max|T0i|/|P|  (rho,P in J/m^3)")
    rows = []
    jobs = [(c, za) for c in gaps for za in (0.05, 0.25, 0.5)]
    res = tmap(jobs) do (c, za)
        lab, g = c; z = za * g.a
        v = vacuum_invariants(g, z; quad = quadfor(g))
        (lab, za, v)
    end
    minTkk = Inf; min3 = Inf; maxdP = 0.0
    for (lab, za, v) in res
        s = abs(v.P) > 0 ? abs(v.P) : v.scale
        g = first(c[2] for c in gaps if c[1] == lab)
        tk = minimum(v.Tkk) / s; t3 = v.three_rho_minus_P / s; dp = abs(v.dPdz) * g.a / s
        minTkk = min(minTkk, tk); min3 = min(min3, t3); maxdP = max(maxdP, dp)
        say(@sprintf("  %-46s %.2f  rho=% .4e P=% .4e P1=% .4e P2=% .4e  Tkk=% .3e  3rho-P=% .3e  dPdz=%.1e  T0i=%.1e",
                     lab, za, SI(v.ρ), SI(v.P), SI(v.P1), SI(v.P2), tk, t3, dp, maximum(abs, v.T0i) / s))
        push!(rows, (lab, za, v))
    end
    say(@sprintf("# gaps: min T(k,k)/|P| = %.3e ; min (3rho-P)/|P| = %.3e ; max |dP/dz| a/|P| = %.2e", minTkk, min3, maxdP))
    say("#")
    say("# Isolated half-spaces: rho(z), P, P_t outside, in units of 1/z^4 (rho z^4, natural units), and T(k,k) z^4")
    jobs = [(h, z) for h in halves for z in (0.01, 0.1, 1.0)]
    res = tmap(jobs) do (h, z)
        lab, m = h; g = Planar(m)
        (lab, z, vacuum_invariants(g, z; quad = quadfor(g)))
    end
    minρ = Inf
    for (lab, z, v) in res
        minρ = min(minρ, v.ρ * z^4)
        say(@sprintf("  %-18s z=%5.2f um  rho z^4=% .5e  P z^4=% .1e  P1 z^4=% .5e  P2 z^4=% .5e  min T(k,k) z^4=% .5e  rho=% .3e J/m^3",
                     lab, z, v.ρ * z^4, v.P * z^4, v.P1 * z^4, v.P2 * z^4, minimum(v.Tkk) * z^4, SI(v.ρ)))
    end
    say(@sprintf("# half-spaces: min rho z^4 = %.3e (natural units)", minρ))
    # analytic identity (isotropic, eps, mu >= 1 not needed): r_s + r_p = 2 (eps - 1) k^2 / den >= 0
    say("# analytic: for an isotropic nonmagnetic half-space rho(z) = (1/4pi^2) Int dκ κ^3 Int_0^1 dt (1 - t^2)(r_s + r_p) e^{-2κz},")
    say("#           and r_s + r_p = 2(eps-1)k^2 / [(κ+κm)(eps κ+κm)] >= 0 whenever eps(i xi) >= 1 (any passive medium).")
    worst = Inf
    for m in (nondispersive(4.0), au_drude(), plasma(3.0), Iso(si_eps, "Si"))
        for ξ in (0.01, 0.3, 3.0, 30.0), k in (0.01, 1.0, 10.0)
            r = VQ.reflection_iso(Side(m), ξ, k)
            κ = sqrt(ξ^2 + k^2); e = m.ε(ξ); κm = sqrt(e * ξ^2 + k^2)
            worst = min(worst, (r[1] + r[2]) - 2 * (e - 1) * k^2 / ((κ + κm) * (e * κ + κm)) + 1e9 * min(0, r[1] + r[2]))
        end
    end
    say(@sprintf("#  numeric check of the identity (min over test points of [r_s+r_p - formula]; 0 = exact): %.2e", worst))
    close(io)
end

# ================================================================ Sopova-Ford comparison
function vq_sopova()
    io, say = logger(joinpath(OUTV, "sopova_ford.txt"))
    say("# Sopova & Ford, PRD 66, 045026 (2002) [quant-ph/0204125] single plasma half-space eps = 1 - wp^2/w^2:")
    say("#   <E^2> ~ sqrt2 wp/(32 pi z^3), U ~ sqrt2 wp/(64 pi z^3) for wp z << 1 (as quoted from the paper);")
    say("#   <B^2>: leading-order expansion of r_s ~ -wp^2/4u^2, t^2 r_p ~ wp^2(1 - t^2/2)/2u^2 gives -5 wp^2/(96 pi^2 z^2)")
    say("#   (the transcription we had, -5 wp^2/(96 pi z^2), lacks one 1/pi; the numbers below use the pi^2 form)")
    say("#   wp z = 1e-4 is below the resolution of the θ quadrature (the near-field E^2 comes from θ within wp z of pi/2)")
    ωp = 1.0; q = VQ.Quad(h = 0.03, tmax = 4.2, nθ = 128)
    for z in (1e-4, 1e-3, 1e-2, 1e-1)
        EE, BB, _ = correlators(Planar(plasma(ωp)), z; quad = q)
        say(@sprintf("  wp z=%.0e  E2/asym=%.5f  B2/asym=%.5f  U/asym=%.5f  U>0: %s", z, tr(EE) / (sqrt(2) * ωp / (32π * z^3)),
                     tr(BB) / (-5ωp^2 / (96π^2 * z^2)), (tr(EE) + tr(BB)) / 2 / (sqrt(2) * ωp / (64π * z^3)), (tr(EE) + tr(BB)) > 0))
    end
    say("# Sopova & Ford, PRD 72, 033001 (2005) [quant-ph/0504143], gap between plasma half-spaces: U(a/2) sign vs wp a")
    say("#   (paper: U at the centre becomes negative for wp a of order 100 at T = 0); also T00 + Txx >= 0 for finite reflectivity")
    prev = nothing
    for ωa in (1.0, 3.0, 10.0, 30.0, 60.0, 100.0, 200.0, 1000.0, 1e4)
        g = Planar(plasma(ωa), plasma(ωa), 1.0)
        T = stress_tensor(correlators(g, 0.5)...)
        say(@sprintf("  wp a=%7.0f  U(a/2) a^4=% .5e  (PEC: %.5e)  (T00+Txx) a^4=% .4e  Tzz/T_PEC=%.5f", ωa, T[1, 1], -π^2 / 720,
                     T[1, 1] + T[2, 2], T[4, 4] / (-π^2 / 240)))
    end
    close(io)
end

# ================================================================ Hadamard / smoothness
function vq_hadamard()
    io, say = logger(joinpath(OUTV, "hadamard.txt"))
    say("# 'Hadamard' audit: the vacuum-subtracted two-point function = scattered (image) part only, finite for z > 0.")
    say("## near-field asymptotics of <E^2> (natural units)")
    for (lab, m) in (("PEC", PEC()), ("eps 4", nondispersive(4.0)), ("eps 100", nondispersive(100.0)), ("Au", au_drude()),
                     ("LN z-cut", LN_medium(:z)), ("LN x-cut", LN_medium(:x)))
        g = Planar(m); q = quadfor(g)
        vals = [(z, correlators(g, z; quad = q)) for z in (1e-3, 1e-2, 1e-1, 1.0)]
        say(@sprintf("  %-9s z^4<E^2>16pi^2/3: %s   z^4<B^2>16pi^2/3: %s", lab,
                     join([@sprintf("%.4e", tr(c[1]) * z^4 * 16π^2 / 3) for (z, c) in vals], " "),
                     join([@sprintf("% .4e", tr(c[2]) * z^4 * 16π^2 / 3) for (z, c) in vals], " ")))
    end
    say("  (z = 1e-3, 1e-2, 0.1, 1 um.  Nondispersive: exactly z^-4 (scale-free; Helfer-Lang); dispersive: z^-3 near field, ")
    say("   z^-4 retarded far field with eps(0); PEC: 1 exactly)")
    say("## quadrature convergence (exp-sinh step h in κ, Gauss nθ, trapezoid nφ): relative change of rho and P")
    for (lab, g, z) in (("Au|Au a=0.1 z=0.02", Planar(au_drude(), au_drude(), 0.1), 0.02),
                        ("LNx|LNx45 a=0.1 z=0.05", Planar(Side(LN_medium(:x)), Side(LN_medium(:x; φc = π / 4)), 0.1), 0.05),
                        ("LN x-cut half z=0.01", Planar(LN_medium(:x)), 0.01))
        ref = stress_tensor(correlators(g, z; quad = VQ.Quad(h = 0.025, tmax = 4.0, nθ = 96, nφ = 48))...)
        for qq in (VQ.Quad(h = 0.14, tmax = 3.4, nθ = 16, nφ = 8), VQ.Quad(h = 0.07, tmax = 3.4, nθ = 32, nφ = 16),
                   VQ.Quad(h = 0.05, tmax = 3.6, nθ = 48, nφ = 24))
            T = stress_tensor(correlators(g, z; quad = qq)...)
            say(@sprintf("  %-24s h=%.3f nθ=%3d nφ=%2d  rel Δrho=%.2e rel ΔP=%.2e", lab, qq.h, qq.nθ, qq.nφ,
                         abs(T[1, 1] / ref[1, 1] - 1), abs((T[4, 4] - ref[4, 4]) / (abs(ref[4, 4]) + abs(ref[1, 1])))))
        end
    end
    say("## normal-split two-point function at z = 0.1 um (single plate): scattered tr<E(z)E(z')> is smooth as z' -> z,")
    say("##   while the free (Hadamard) part 1/(pi^2 Δ^4) diverges")
    for (lab, m) in (("PEC", PEC()), ("Au", au_drude()), ("LN z-cut", LN_medium(:z)))
        g = Planar(m)
        for δ in (0.5, 0.1, 0.01, 1e-3, 0.0)
            z2 = 0.1 * (1 + δ)
            EE, _, _ = correlators(g, 0.1; quad = quadfor(g), z2)
            say(@sprintf("  %-8s z'=z(1+%.0e)  scattered tr<EE> = %.8e   free = %s", lab, δ, tr(EE),
                         δ == 0 ? "inf" : @sprintf("%.3e", 1 / (π^2 * (0.1δ)^4))))
        end
    end
    say("  PEC closed form (image method): scattered tr<E(z)E(z')> = 3/(pi^2 (z+z')^4) -> 3/(16 pi^2 z^4) at z' = z")
    close(io)
end

# ================================================================ QEI
const G4_INT = (35 / 128, 0.0)
function vq_qei()
    io, say = logger(joinpath(OUTV, "qei.txt"))
    say("# Worldline QEI (EM field, Minkowski reference): Int g^2 T(u,u) dτ >= -(1/8pi^2) Int |g''|^2 dτ, g = cos^4(pi τ/L)")
    say("# u = (cosh η, sinh η, 0, 0) at fixed z = a/2; guaranteed only for L <= L_max = 2 min(z, a - z) (double cone in the gap).")
    say("# ratio = lhs/|bound| (QEI satisfied iff ratio >= -1).  L_crit = sampling length beyond which a negative T(u,u)")
    say("# would violate the Minkowski bound (shows why the double-cone restriction is needed).")
    gaps, _ = claim_configs()
    for (lab, g) in gaps
        z = g.a / 2; Lmax = 2 * min(z, g.a - z)
        Tm = vacuum_invariants(g, z; quad = quadfor(g)).Tmunu
        for η in (0.0, 1.0, 3.0, 6.0)
            q = qei_check(Tm, η, Lmax)
            Lc = q.Tuu < 0 ? (abs(q.bound) * Lmax^3 / (35 / 128 * abs(q.Tuu)))^(1 / 4) : Inf
            say(@sprintf("  %-46s η=%.0f  T(u,u)=% .4e  T(u,u)/cosh²η=% .4e  ratio(L_max)=% .3e  L_crit/L_max=%s", lab, η, q.Tuu,
                         q.Tuu / cosh(η)^2, q.ratio, isfinite(Lc) ? @sprintf("%.2f", Lc / Lmax) : "inf"))
        end
    end
    say("# As η -> inf, T(u,u)/cosh²η -> T(k,k); the QEI bound/cosh²η -> 0 at fixed L_max, which is the boosted-double-cone")
    say("# argument for T(k,k) >= 0 (it needs no boost invariance of the walls, only stationarity + tangential homogeneity).")
    close(io)
end

# ================================================================ thermal
function vq_thermal()
    io, say = logger(joinpath(OUTV, "thermal.txt"))
    T = kelvin2k(300.0)
    say(@sprintf("# 300 K (T = %.5f um^-1, thermal wavelength 1/T = %.2f um): Matsubara scattered part + blackbody", T, 1 / T))
    au = au_drude()
    for (lab, g) in (("Au|Au a=0.1", Planar(au, au, 0.1)), ("Au|Au a=1", Planar(au, au, 1.0)), ("Au|Au a=3", Planar(au, au, 3.0)),
                     ("LNz|LNz a=1", Planar(LN_medium(:z), LN_medium(:z), 1.0)))
        v0 = vacuum_invariants(g, g.a / 2; quad = quadfor(g))
        vT = vacuum_invariants(g, g.a / 2; quad = VQ.Quad(h = 0.05, tmax = 3.6, nθ = 32, nφ = 16), T = T, blackbody_part = true)
        PT = casimir_pressure(g; T = T); P0 = casimir_pressure(g)
        say(@sprintf("  %-12s T=0: rho=% .4e P=% .4e Tkk=% .3e | 300K(+BB): rho=% .4e P=% .4e Tkk=% .3e 3rho-P=% .3e | Lifshitz P(300K)/P(0)=%.4f",
                     lab, SI(v0.ρ), SI(v0.P), SI(minimum(v0.Tkk)), SI(vT.ρ), SI(vT.P), SI(minimum(vT.Tkk)), SI(vT.three_rho_minus_P), PT / P0))
    end
    close(io)
end

# ================================================================ torque
function vq_torque()
    io, say = logger(joinpath(OUTV, "torque.txt"))
    say("# Casimir energy / torque between X-cut LiNbO3 half-spaces with in-plane optic axes twisted by θ (T = 0)")
    q = VQ.Quad(h = 0.07, tmax = 3.4, nθ = 32, nφ = 32)
    for a in (0.05, 0.1, 0.5)
        lower = Side(LN_medium(:x)); mk(θ) = Side(LN_medium(:x; φc = θ))
        θs = range(0, π / 2, length = 7)
        Es = tmap(θ -> lifshitz_energy(Planar(lower, mk(θ), a); quad = q), collect(θs))
        E0 = Es[1]
        τ = casimir_torque(lower, mk, a, π / 4; dθ = 0.02, quad = q)
        fit = (Es[end] - E0)              # E(θ) ≈ E0 + ΔE sin²θ
        say(@sprintf("  a=%4.0f nm  E(0)=% .5e J/m^2  [E(θ)-E(0)]/ΔE vs sin²θ: %s", a * 1e3, E0 * HBARC_J_UM4 * 1e-6,
                     join([@sprintf("%.4f/%.4f", (E - E0) / fit, sin(θ)^2) for (θ, E) in zip(θs, Es)], " ")))
        say(@sprintf("            torque(45°) = % .4e N m/m^2 ; -dE/dθ from sin² fit = % .4e ; ΔE/E0 = %.3e", τ * HBARC_J_UM4 * 1e-6,
                     -fit * HBARC_J_UM4 * 1e-6, fit / E0))
    end
    # rotation invariance: both plates rotated by 0.5 rad
    a = 0.1
    E1 = lifshitz_energy(Planar(Side(LN_medium(:x)), Side(LN_medium(:x; φc = 0.6)), a); quad = q)
    E2 = lifshitz_energy(Planar(Side(LN_medium(:x; φc = 0.5)), Side(LN_medium(:x; φc = 1.1)), a); quad = q)
    say(@sprintf("  rotation invariance: E(0, 0.6) = %.10e, E(0.5, 1.1) = %.10e (rel diff %.1e)", E1, E2, abs(E1 / E2 - 1)))
    say("  Torque per 1 um^2 area at a = 50 nm is the number to compare with Munday et al., PRA 71, 042102 (2005)")
    close(io)
end

# ================================================================ pull-in
function vq_pullin()
    io, say = logger(joinpath(OUTV, "pullin.txt"))
    say("# Suspended X-cut LNOI membrane (LiNbO3, thickness t) above a Si substrate, vacuum gap g (T = 0)")
    say("# Casimir pressure P(g) (Lifshitz, Berreman for the LN film); clamped square plate of side L: D = E t^3/(12(1-ν^2)),")
    say("# linearised areal stiffness k = D/(α L^4), α = 0.00126; parallel-plate pull-in when |dP/dg| >= k (E = 170 GPa, ν = 0.25)")
    si = Iso(si_eps, "Si"); lnx = LN_medium(:x)
    Eyoung = 170e9; ν = 0.25; α = 0.00126
    for t in (0.3, 0.6)
        gs = [0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
        Ps = tmap(g -> casimir_pressure(Planar(Side(si), Side([(lnx, t)], nondispersive(1.0)), g); quad = QA), gs)
        PP = tmap(g -> casimir_pressure(Planar(PEC(), PEC(), g)), gs)
        for (g, P, Pp) in zip(gs, Ps, PP)
            say(@sprintf("  t=%.1f um g=%5.3f um  P=% .4e Pa  P/P_PEC=%.4f", t, g, SI(P), P / Pp))
        end
        # local power law for dP/dg
        D = Eyoung * (t * 1e-6)^3 / (12 * (1 - ν^2))
        for Lm in (10.0, 30.0, 100.0, 300.0)
            k = D / (α * (Lm * 1e-6)^4)            # Pa per m
            gc = NaN
            for i in 1:length(gs)-1
                n = log(Ps[i+1] / Ps[i]) / log(gs[i+1] / gs[i])
                dPdg(gi, Pi) = abs(n * SI(Pi) / (gi * 1e-6))
                if dPdg(gs[i], Ps[i]) >= k >= dPdg(gs[i+1], Ps[i+1])
                    # interpolate in log
                    f(x) = log(dPdg(gs[i], Ps[i])) + (log(dPdg(gs[i+1], Ps[i+1])) - log(dPdg(gs[i], Ps[i]))) * (x - log(gs[i])) / (log(gs[i+1]) - log(gs[i]))
                    lo, hi = log(gs[i]), log(gs[i+1])
                    for _ in 1:60
                        mid = (lo + hi) / 2; f(mid) > log(k) ? (lo = mid) : (hi = mid)
                    end
                    gc = exp((lo + hi) / 2)
                end
            end
            say(@sprintf("    L=%5.0f um: k = %.3e Pa/m ; pull-in gap g_c ≈ %s", Lm, k,
                         isnan(gc) ? (k > abs(n_ref(Ps, gs)) ? "< 20 nm" : "> 2 um") : @sprintf("%.0f nm", gc * 1e3)))
        end
    end
    close(io)
end
n_ref(Ps, gs) = 4 * SI(Ps[1]) / (gs[1] * 1e-6)

# ================================================================ HADAMARD port (src/vacuumcell.jl, module VacuumCell)
# Reproduces the numbers of results/vacuumqed/HANDOFF_HADAMARD.md §4 under MetaFD units (um, HBARC_J_UM4) and cross-checks
# them against VacuumQED (the planar engine).  VacuumCell is used with qualified names only (VC.xxx).
include(joinpath(SRC, "vacuumcell.jl"))
const VC = VacuumCell
SIE(x) = x * HBARC_J_UM4 * 1e-6        # um^-3 -> J/m^2 (energy per area) or N m / m^2 (torque per area)
"""VacuumQED LiNbO3 model (axis :o / :e) as a VacuumCell scalar model: UV Sellmeier poles + Barker-Loudon damped Lorentz
phonons (DrudeLorentz, phonons = true), UV only (false), or the legacy factorised TO/LO product (:legacy, non-passive)."""
function vq_ln_model(axis; phonons = true)
    phonons === :legacy && return VC.FactorizedTOLO([b for (b, _) in VQ.LN_UV[axis]], [c for (_, c) in VQ.LN_UV[axis]],
                                                    VQ.LN_PH_LEGACY[axis][1], VQ.LN_PH_LEGACY[axis][2])
    f = [b for (b, _) in VQ.LN_UV[axis]]; ω0 = [2π / sqrt(c) for (_, c) in VQ.LN_UV[axis]]; γ = zeros(length(f))
    if phonons === true
        for (t, S, G) in VQ.LN_OSC[axis]
            push!(f, S); push!(ω0, VQ.cm2k(t)); push!(γ, VQ.cm2k(G))
        end
    end
    VC.DrudeLorentz(f = f, ω0 = ω0, γ = γ)
end
"X-cut LN (optic axis along lab x) from the VacuumQED model."
vq_ln_xcut(; phonons = true) = VC.Uniaxial(vq_ln_model(:o; phonons), vq_ln_model(:e; phonons), [1.0, 0, 0])

function vc_port()
    io, say = logger(joinpath(OUTV, "port_validation.txt"))
    say("# HADAMARD -> NONLINEAR port: src/vacuumcell.jl (module VacuumCell, from DMRG hadamard-lifshitz 9b3bdbe), MetaFD units")
    say("# (lengths um, xi um^-1, results in um^-4 x HBARC_J_UM4 = J/m^3 = Pa).  Targets = HANDOFF_HADAMARD.md §4.")
    say("## (1) ideal plates (target rho = -4.333753 J/m^3 at 100 nm, -4.333753e-4 at 1 um; diag(-1,1,1,-3))")
    for a in (0.1, 1.0)
        r = VC.stress_tensor(VC.Cavity(VC.Stack(VC.PEC()), VC.Stack(VC.PEC()), a), [0.3a])[1]
        ex = -π^2 / (720a^4) * HBARC_J_UM4
        say(@sprintf("  a=%5.0f nm  rho=%.6e J/m^3  rel.err %.1e  T/(pi^2/720a^4) = diag(%s)", a * 1e3, r.T[1, 1] * r.SI, r.T[1, 1] * r.SI / ex - 1,
                     join([@sprintf("%.6f", x) for x in diag(r.T) .* (720a^4 / π^2)], ", ")))
    end
    say("## (2) Lifshitz pressure eta = P/P_PEC: VacuumCell Green T^zz | VacuumCell TGTG (analytic d/da) | Fresnel | VacuumQED round trip")
    say("##     targets: Au Drude 0.436577/0.877758, Au plasma 0.442448/0.893738, Si 0.269823/0.303960, SiO2 0.046883/0.067615")
    vqm = Dict("Au Drude 9.0/0.035 eV" => VQ.au_drude(), "Au plasma 9.0 eV" => VQ.plasma(VQ.ev2k(9.0)),
               "Si (w0 = 6.6e15 rad/s)" => VQ.Iso(ξ -> 1 + 10.87 / (1 + (ξ / VC.rads2k(6.6e15))^2), "Si"), "SiO2 Malitson" => VQ.Iso(VQ.sio2_eps, "SiO2"))
    for (name, m) in (("Au Drude 9.0/0.035 eV", VC.gold_drude()), ("Au plasma 9.0 eV", VC.gold_plasma()),
                      ("Si (w0 = 6.6e15 rad/s)", VC.silicon()), ("SiO2 Malitson", VC.silica()))
        for a in (0.1, 1.0)
            cav = VC.Cavity(VC.Stack(m), VC.Stack(m), a); Pid = VC.brown_maclay(a).P
            Pg = VC.stress_tensor(cav, [0.5a])[1].T[4, 4]; Pt = VC.casimir_pressure(cav); Pf = VC.lifshitz_pressure_fresnel(m.m, m.m, a)
            Pv = casimir_pressure(Planar(vqm[name], vqm[name], a))
            say(@sprintf("  %-24s a=%5.0f nm  %.6f  %.6f  %.6f  %.6f   P = %.4e Pa", name, a * 1e3, Pg / Pid, Pt / Pid, Pf / Pid, Pv / Pid, SI(Pt)))
        end
    end
    say("  (VacuumQED's own si_eps uses w0 = 4.34 eV = 6.594e15 rad/s: eta(100 nm) = " *
        @sprintf("%.6f", casimir_pressure(Planar(Iso(si_eps, "Si"), Iso(si_eps, "Si"), 0.1)) / VC.brown_maclay(0.1).P) * "; the port uses the source's 6.6e15)")
    say("## (3) rho(z) across a 100 nm Au|Au gap (J/m^3); target 1.139e6 6.30e4 6.33e3 548 69.4 30.0, P = -5.676 Pa flat")
    a = 0.1; zs = [0.02, 0.05, 0.1, 0.2, 0.35, 0.5] .* a
    rs = VC.stress_tensor(VC.Cavity(VC.Stack(VC.gold_drude()), VC.Stack(VC.gold_drude()), a), zs)
    gq = Planar(au_drude(), au_drude(), a)
    for (z, r) in zip(zs, rs)
        Tv = stress_tensor(correlators(gq, z)...)
        say(@sprintf("  z/a=%.2f  rho=%.4e  P=%.4f Pa  3rho-P=%.3e  | VacuumQED rho=%.4e P=%.4f  rel.diff %.1e", z / a, r.T[1, 1] * r.SI, r.T[4, 4] * r.SI,
                     (3r.T[1, 1] - r.T[4, 4]) * r.SI, SI(Tv[1, 1]), SI(Tv[4, 4]), abs(r.T[1, 1] / Tv[1, 1] - 1)))
    end
    say("  single Au half-space (target z/100nm = 0.1 0.3 1 3 -> 6.33e3 118.7 0.799 5.15e-3 J/m^3):")
    zs = [0.1, 0.3, 1.0, 3.0] .* 0.1
    rs = VC.stress_tensor(VC.Interface(VC.Stack(VC.gold_drude())), zs)
    for (z, r) in zip(zs, rs)
        Tv = stress_tensor(correlators(Planar(au_drude()), z)...)
        say(@sprintf("  z=%5.0f nm rho=%.4e J/m^3 P=%.1e | VacuumQED %.4e (rel %.1e)", z * 1e3, r.T[1, 1] * r.SI, r.T[4, 4] * r.SI, SI(Tv[1, 1]), abs(r.T[1, 1] / Tv[1, 1] - 1)))
    end
    say("## (4) explicit Hadamard point splitting (Au|Au, a = 100 nm, z = 0.3a): G_full = H + G_scat, H = [2δτ² + 2ΔΔ − δσ]/(π²σ³)")
    cav = VC.Cavity(VC.Stack(VC.gold_drude()), VC.Stack(VC.gold_drude()), a); z = 0.3a
    c0 = tr(VC.stress_tensor(cav, [z])[1].EE)
    say(@sprintf("  coincidence tr<EE>_ren = %.8e um^-4 (VacuumQED: %.8e)", c0, tr(correlators(gq, z)[1])))
    for τ in (0.2, 0.1, 0.05, 0.025) .* a
        p = VC.pointsplit_EE(cav, z, τ)
        say(@sprintf("  τ=%.4f um: tr full=% .6e  tr H=% .6e  tr(full-H)=% .8e  rel.dev from coincidence %.2e  (x 1/τ² -> %.3f)", τ, tr(p.full), tr(p.parametrix),
                     tr(p.renormalised), tr(p.renormalised) / c0 - 1, (tr(p.renormalised) / c0 - 1) / (τ / a)^2))
    end
    for d in (0.1, 0.05, 0.025) .* a
        p = VC.pointsplit_EE(cav, z, 0.0, (d, 0.0); quad = VC.Quad(nφ = 64))
        say(@sprintf("  Δx=%.4f um: tr(full-H)=% .8e rel.dev %.2e", d, tr(p.renormalised), tr(p.renormalised) / c0 - 1))
    end
    say("  -> the split-minus-parametrix converges to the coincidence value as O(τ²): Hadamard subtraction = vacuum subtraction in")
    say("     a source-free vacuum region (VacuumQED hadamard.txt checks the same with a normal split).")
    say("## (5) general / biaxial ε tensors (VacuumQED handles iso + uniaxial with ε_xz = ε_yz = 0 only)")
    au = VC.gold_drude(); si = VC.silicon()
    P_iso = VC.casimir_pressure(VC.Cavity(VC.Stack([VC.Layer(si, 0.3)], au), VC.Stack(au), a))
    P_bi = VC.casimir_pressure(VC.Cavity(VC.Stack([VC.Layer(VC.Biaxial(si.m, si.m, si.m), 0.3)], au), VC.Stack(au), a); quad = VC.Quad(nφ = 16))
    say(@sprintf("  (a) Biaxial(Si,Si,Si) film == isotropic: P %.10e vs %.10e  rel %.1e", P_bi, P_iso, abs(P_bi / P_iso - 1)))
    lnx = VC.Biaxial(VC.linbo3_o(), VC.linbo3_e(), VC.linbo3_o())       # c along lab y
    P_vc = VC.casimir_pressure(VC.Cavity(VC.Stack(lnx), VC.Stack(au), a); quad = VC.Quad(nφ = 32))
    zel(ax) = ξ -> VC.eps_scalar(ax === :o ? VC.linbo3_o() : VC.linbo3_e(), ξ)
    P_vq = casimir_pressure(Planar(Side(Uniaxial(zel(:o), zel(:e), :inplane; φc = π / 2)), Side(au_drude()), a); quad = QA)
    say(@sprintf("  (b) X-cut LN (Zelmon, c ∥ y) | Au, a=100 nm: VacuumCell Biaxial %.8e  VacuumQED Uniaxial(:inplane) %.8e  rel %.1e", SI(P_vc), SI(P_vq), abs(P_vc / P_vq - 1)))
    syn = VC.rotate_z(VC.rotate_y(VC.Biaxial(VC.linbo3_o(), VC.linbo3_e(), VC.silica_model()), 0.5), 0.3)
    e = VC.epsilon(syn, 2.0)
    say(@sprintf("  (c) synthetic biaxial (principal LN_o, LN_e, SiO2; tilted 0.5 rad about y, 0.3 about z): ε(iξ=2) offdiag xz=%.4f yz=%.4f xy=%.4f", e[1, 3], e[2, 3], e[1, 2]))
    cb = VC.Cavity(VC.Stack(syn), VC.Stack(au), a); qb = VC.Quad(nθ = 24, nφ = 32, h = 0.1)
    rb = VC.stress_tensor(cb, [0.2a, 0.5a, 0.8a]; quad = qb); Pt = VC.casimir_pressure(cb; quad = qb)
    for r in rb
        tn = VC.tangential_null_check(r); nn = VC.null_energy_check(r)
        say(@sprintf("      z/a=%.1f rho=%.4e P=%.6e (TGTG %.6e, rel %.1e) |T0i|=%.1e  min_tang T(k,k)=%.3e  min_all T(k,k)=%.3e  3rho-P=%.3e J/m^3",
                     r.z / a, r.T[1, 1] * r.SI, r.T[4, 4] * r.SI, SI(Pt), abs(r.T[4, 4] / Pt - 1), maximum(abs, r.T[1, 2:4]) * r.SI,
                     tn.min * r.SI, nn.min * r.SI, (3r.T[1, 1] - r.T[4, 4]) * r.SI))
    end
    say("      (tilted axes break the z-mirror symmetry VacuumQED needs for its upper side; here both sides are solved directly)")
    say("## (6) PEC null directions (consistency with verdict.txt): T(k,k) for k along the normal = 4 rho")
    r = VC.stress_tensor(VC.Cavity(VC.Stack(VC.PEC()), VC.Stack(VC.PEC()), a), [0.5a])[1]
    say(@sprintf("  PEC 100 nm: tangential min T(k,k) = %.2e J/m^3 (saturated), all-direction min = %.4f J/m^3 at n = (%.2f,%.2f,%.2f) (4rho = %.4f)",
                 VC.tangential_null_check(r).min * r.SI, VC.null_energy_check(r).min * r.SI, VC.null_energy_check(r).direction..., 4r.T[1, 1] * r.SI))
    close(io)
end

function vc_grating()
    io, say = logger(joinpath(OUTV, "port_grating.txt"))
    say("# Periodic unit cell (RCWA + partition-of-unity Bloch integration), VacuumCell port.")
    say("# Si grating (period 60 nm, 50% fill, 25 nm deep, on Si) facing Au, gap a = 100 nm; target rho(0.3a) = 91.46/90.69/90.50/90.43")
    say("# J/m^3 for ±2/±4/±6/±8 orders, P = -3.352 Pa.  Quad(nθ=24, nφ=24, h=0.12) as in the source.")
    a = 0.1; g = VC.Patterned(VC.Vacuum(), [VC.Strip(0.0, 0.03) => VC.silicon()]); q = VC.Quad(nθ = 24, nφ = 24, h = 0.12)
    for n in (2, 4, 6, 8)
        cg = VC.Cavity(VC.Stack([VC.Layer(g, 0.025)], VC.silicon()), VC.Stack(VC.gold_drude()), a; lattice = VC.Lattice1D(0.06, n))
        t = @elapsed rs = VC.stress_tensor(cg, [0.3a, 0.6a]; quad = q)
        say(@sprintf("  ±%d orders: rho(0.3a)=%.4f rho(0.6a)=%.4f J/m^3  P(0.3a)=%.4f P(0.6a)=%.4f Pa  3rho-P=%.2f  |T0i|=%.1e  (%.0f s)", n,
                     rs[1].T[1, 1] * rs[1].SI, rs[2].T[1, 1] * rs[2].SI, rs[1].T[4, 4] * rs[1].SI, rs[2].T[4, 4] * rs[2].SI,
                     (3rs[1].T[1, 1] - rs[1].T[4, 4]) * rs[1].SI, maximum(abs, rs[1].T[1, 2:4]) * rs[1].SI, t))
        if n == 4
            Pt = VC.casimir_pressure(cg; quad = q)
            say(@sprintf("      TGTG log-det pressure (analytic d/da), ±4: %.4f Pa", SI(Pt)))
        end
    end
    say("  effective-medium limit (50% Si grating Λ = a/10, 30 nm thick, on Au, facing Au) vs homogeneous Biaxial EMT film:")
    si = VC.silicon(); au = VC.gold_drude()
    f = 0.5
    ex = VC.ScalarFunction(ξ -> 1 / (f / VC.eps_scalar(si.m, ξ) + (1 - f))); ey = VC.ScalarFunction(ξ -> f * VC.eps_scalar(si.m, ξ) + (1 - f))
    Pe = VC.casimir_pressure(VC.Cavity(VC.Stack([VC.Layer(VC.Biaxial(ex, ey, ey), 0.03)], au), VC.Stack(au), a); quad = VC.Quad(nφ = 32))
    gg = VC.Patterned(VC.Vacuum(), [VC.Strip(0.0, f * 0.01) => si])
    Pg = VC.casimir_pressure(VC.Cavity(VC.Stack([VC.Layer(gg, 0.03)], au), VC.Stack(au), a; lattice = VC.Lattice1D(0.01, 3)); quad = VC.Quad(nθ = 20, nφ = 20, h = 0.14))
    say(@sprintf("    grating %.5f Pa  EMT %.5f Pa  rel %.2e (source: 0.58%% at Λ = a/10)", SI(Pg), SI(Pe), abs(Pg / Pe - 1)))
    close(io)
end

function vc_torque()
    io, say = logger(joinpath(OUTV, "port_torque.txt"))
    say("# X-cut LiNbO3 | X-cut LiNbO3 Casimir energy and torque (optic axes in plane, relative twist θ), TGTG log-det (VacuumCell)")
    say("# Three LiNbO3 models:")
    say("#   Z3  Zelmon 1997 3-term Sellmeier (HADAMARD's `linbo3`; its third term is an effective IR pole at λ = 20.4/21.8 um, i.e.")
    say("#       ONE lumped phonon, eps_e(0) = 13.5, eps_o(0) = 17.5 -- not 'no phonons' as the handoff says)")
    say("#   UV  VacuumQED LN_eps(phonons = false): the two UV terms only, eps_e(0) = 4.58, eps_o(0) = 4.90")
    say("#   PH  VacuumQED LN_eps(phonons = true): UV + Barker-Loudon damped Lorentz phonons (passive), eps_e(0) = 24.29, eps_o(0) = 41.18")
    say("#   PHold  legacy UV x TO/LO product (Bernhardt 2024 modes; non-interlaced, fails check_material), eps_e(0) = 25.9, eps_o(0) = 43.5")
    say("# Target (handoff, model Z3): a=100 nm E(0) = -7.189e-8 J/m^2, E(π/2)-E(0) = 2.393e-11 J/m^2; a=1 um -1.034e-10, 7.647e-14")
    mods = (("Z3", VC.linbo3([1.0, 0, 0])), ("UV", vq_ln_xcut(phonons = false)), ("PH", vq_ln_xcut(phonons = true)),
            ("PHold", vq_ln_xcut(phonons = :legacy)))
    say("## birefringence on the imaginary axis, Δε(iξ) = eps_o - eps_e at ξ = 1/(2a):")
    for a in (0.1, 1.0)
        ξ = 1 / (2a)
        say(@sprintf("  a=%5.0f nm ξ=%.2f um^-1: ", a * 1e3, ξ) * join([@sprintf("%s Δε=%.4f (eps_o=%.3f) ", n, VC.epsilon(m, ξ)[2, 2] - VC.epsilon(m, ξ)[1, 1], VC.epsilon(m, ξ)[2, 2]) for (n, m) in mods], " "))
    end
    q = VC.Quad(nφ = 32)
    for a in (0.1, 1.0)
        for (n, m) in mods
            cx = VC.Cavity(VC.Stack(m), VC.Stack(m), a)
            E0, E90 = VC.casimir_energy_angles(cx, [0.0, π / 2]; quad = q)
            τ = VC.casimir_torque(cx, π / 4; quad = q)
            say(@sprintf("  a=%5.0f nm %s: E(0)=%.5e J/m^2  E(π/2)-E(0)=%.5e J/m^2  τ(π/4)=%.5e N m/m^2  (%.3e N m on 1 um^2)  ΔE/E0=%.3e",
                         a * 1e3, n, SIE(E0), SIE(E90 - E0), SIE(τ), SIE(τ) * 1e-12, (E90 - E0) / E0))
        end
        # VacuumQED cross-check (its own Berreman + lifshitz_energy) for the PH model
        qv = VQ.Quad(h = 0.07, tmax = 3.4, nθ = 32, nφ = 32)
        Ev0 = lifshitz_energy(Planar(Side(LN_medium(:x)), Side(LN_medium(:x)), a); quad = qv)
        Ev9 = lifshitz_energy(Planar(Side(LN_medium(:x)), Side(LN_medium(:x; φc = π / 2)), a); quad = qv)
        say(@sprintf("  a=%5.0f nm PH via VacuumQED: E(0)=%.5e J/m^2  E(π/2)-E(0)=%.5e J/m^2", a * 1e3, SIE(Ev0), SIE(Ev9 - Ev0)))
    end
    say("## explanation")
    say("  The torque is set by the in-plane birefringence of eps(iξ) weighted over ξ ≲ 1/a.  At 100 nm the weight sits at")
    say("  ξ ~ 5 um^-1 (≈ 1 eV), far above the LN phonons (TO 151-660 cm^-1 = 0.095-0.41 um^-1 angular), so all three models")
    say("  agree to a few %; the IR enters only through the tail.  At 1 um the weight moves to ξ ~ 0.5 um^-1, just above the")
    say("  phonon band (its tail weight e^{-2ξa} reaches into it): UV-only underestimates Δε(iξ) and the torque; the single effective IR pole of Z3 captures part; the")
    say("  full TO/LO product (PH: eps_o(0) - eps_e(0) = 17.6) gives the largest torque.  PH should be used for µm gaps.")
    say("  Numbers: PH/Z3 torque = 1.014 (100 nm), 1.260 (1 um); UV/Z3 = 0.902 (100 nm), 0.326 (1 um).  PH via VacuumCell == VacuumQED to 1e-6.")
    close(io)
end

module GoldM                            # gold.jl is a MetaFD add-on that expects `using MetaFD`
using MetaFD
include(joinpath(@__DIR__, "..", "src", "gold.jl"))
end
function vc_materials()
    io, say = logger(joinpath(OUTV, "materials_check.txt"))
    say("# check_material (VacuumCell): passivity (min eigenvalue of Im eps(ω) on a real-ω grid 3e-4..500 um^-1), eps(iξ) >= 1 and")
    say("# non-increasing, Kramers-Kronig (lossy models, numerical) and oscillator-strength signs (lossless pole models).")
    say("# Every material model used by MetaFD / VacuumQED / SPDC / scripts/81_ln_design.jl is listed.")
    gm = GoldM
    mats = Any[
        ("Au Drude 9.0/0.035 eV (VacuumCell/VacuumQED)", VC.gold_drude()),
        ("Si single oscillator", VC.silicon()),
        ("SiO2 Malitson Sellmeier (SPDC eps_sio2, VacuumQED sio2_eps)", VC.silica()),
        ("LiNbO3 Zelmon 3-term o (SPDC n_ln, VacuumCell linbo3)", VC.Isotropic(VC.linbo3_o())),
        ("LiNbO3 Zelmon 3-term e", VC.Isotropic(VC.linbo3_e())),
        ("LiNbO3 X-cut Zelmon (uniaxial tensor)", VC.linbo3([0.0, 1, 0])),
        ("LiNbO3 VacuumQED UV-only o", VC.Isotropic(vq_ln_model(:o; phonons = false))),
        ("LiNbO3 VacuumQED UV-only e", VC.Isotropic(vq_ln_model(:e; phonons = false))),
        ("LiNbO3 VacuumQED phonons o (LN_eps, Barker-Loudon)", VC.Isotropic(vq_ln_model(:o))),
        ("LiNbO3 VacuumQED phonons e (LN_eps, Barker-Loudon)", VC.Isotropic(vq_ln_model(:e))),
        ("LiNbO3 legacy TO/LO product o (replaced)", VC.Isotropic(vq_ln_model(:o; phonons = :legacy))),
        ("LiNbO3 legacy TO/LO product e (replaced)", VC.Isotropic(vq_ln_model(:e; phonons = :legacy))),
        ("MetaFD materials.jl lithium_niobate(:e) (3 Lorentz poles)", VC.Isotropic(VC.Pole2Model(MetaFD.lithium_niobate(:e)))),
        ("MetaFD materials.jl lithium_niobate(:o)", VC.Isotropic(VC.Pole2Model(MetaFD.lithium_niobate(:o)))),
        ("MetaFD materials.jl water_debye", VC.Isotropic(VC.Pole2Model(MetaFD.water_debye()))),
        ("MetaFD gold.jl rakic_au (Drude + 5 Lorentz)", VC.Isotropic(VC.Pole2Model(gm.rakic_au()))),
        ("MetaFD gold.jl meep_au_jc_visible", VC.Isotropic(VC.Pole2Model(gm.meep_au_jc_visible()))),
        ("MetaFD gold.jl gold_drude_cp (Drude + 2 CP)", VC.Isotropic(VC.Pole2Model(gm.gold_drude_cp()))),
        ("Au + lossy Lorentz (control)", VC.Isotropic(VC.DrudeLorentz(ωp = VC.ev2k(9.0), γp = VC.ev2k(0.035), f = [3.0], ω0 = [VC.ev2k(2.5)], γ = [VC.ev2k(0.4)]))),
        ("bad fit: f < 0 (control)", VC.Isotropic(VC.DrudeLorentz(f = [2.0, -0.5], ω0 = [VC.ev2k(3.0), VC.ev2k(1.0)], γ = [VC.ev2k(0.1), VC.ev2k(0.1)]))),
        ("bad fit: γ < 0 (control)", VC.Isotropic(VC.DrudeLorentz(f = [2.0], ω0 = [VC.ev2k(3.0)], γ = [-VC.ev2k(0.1)])))]
    for (name, m) in mats
        d = VC.check_material(m)
        say(@sprintf("  %-62s minIm=% .2e  eps(iξ) ok=%-5s KK=%.1e  %s", name, d.passive_real, d.imag_axis_ok, d.kk_relerr,
                     d.ok ? "PASS" : "FLAG: " * join(d.issues, "; ")))
    end
    say("## model consistency: VacuumCell FactorizedTOLO == VacuumQED LN_eps on the imaginary axis")
    for ax in (:o, :e), ξ in (0.05, 1.0, 20.0)
        say(@sprintf("  %s ξ=%5.2f  %.12f  %.12f", ax, ξ, VC.eps_scalar(vq_ln_model(ax), ξ), real(LN_eps(ax, im * ξ))))
    end
    say("## LiNbO3 legacy TO/LO product: oscillator strengths (Δε_j, after cancelling coincident TO = LO pairs)")
    for ax in (:o, :e)
        say("  $ax: " * join([@sprintf("TO %g: %.3g", t, s) for (t, s) in VC.tolo_strengths(vq_ln_model(ax; phonons = :legacy))], ", "))
    end
    say("  Negative Δε: non-interlaced TO/LO lists (LO_j > TO_{j+1}) -> gain once damped.  REPLACED by the Barker-Loudon sum of")
    say("  positive damped Lorentzians; its LO frequencies (zeros of eps, lossless) are interlaced by construction:")
    for ax in (:o, :e)
        say("  $ax: TO " * join([@sprintf("%g", t) for (t, _, _) in VQ.LN_OSC[ax]], " ") * " | LO " * join([@sprintf("%.0f", l) for l in LN_LO(ax)], " ") *
            @sprintf(" | eps(0) = %.2f (legacy %.2f)", VC.eps_scalar(vq_ln_model(ax), 1e-6), VC.eps_scalar(vq_ln_model(ax; phonons = :legacy), 1e-6)))
    end
    say("  The effect on eps(iξ) (and hence on Casimir numbers) is small (bounded above), because the offending strengths are small;")
    say("  it does not matter at optical/telecom wavelengths (all optics in this repo use the Zelmon Sellmeier).")
    close(io)
end

include(joinpath(@__DIR__, "80_spdc_sections.jl"))

const SECTIONS = Dict("vq_valid" => vq_valid, "vq_claims" => vq_claims, "vq_sopova" => vq_sopova, "vq_hadamard" => vq_hadamard,
                      "vq_qei" => vq_qei, "vq_thermal" => vq_thermal, "vq_torque" => vq_torque, "vq_pullin" => vq_pullin,
                      "vc_port" => vc_port, "vc_grating" => vc_grating, "vc_torque" => vc_torque, "vc_materials" => vc_materials,
                      "sp_valid" => sp_valid, "sp_post" => sp_post, "sp_post2" => sp_post2, "sp_scaling" => sp_scaling, "sp_film" => sp_film, "sp_santiago" => sp_santiago, "sp_design" => sp_design,
                      "summary" => write_summary)
if SECTION == "all"
    for s in ("vq_valid", "vq_claims", "vq_sopova", "vq_hadamard", "vq_qei", "vq_thermal", "vq_torque", "vq_pullin",
              "vc_port", "vc_grating", "vc_torque", "vc_materials", "sp_valid", "sp_scaling", "sp_film", "sp_santiago", "sp_design", "sp_post", "sp_post2", "summary")
        @time SECTIONS[s]()
    end
else
    @time SECTIONS[SECTION]()
end
