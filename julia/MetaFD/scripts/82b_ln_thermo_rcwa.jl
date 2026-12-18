# Thermo-optic resonance sensitivity of the two LN designs by RCWA (used by scripts/82_ln_phonon.jl thermal).
#   julia -t 8 --project=. scripts/82b_ln_thermo_rcwa.jl
# Reuses the structures and the SHG reciprocity spectrum of scripts/81_ln_design.jl (included with a no-op section).
# For each design: SHG peak λr (y-pol FF, all channels) for n_e -> n_e + δ, n_o -> n_o + δ, n_SiO2 -> n_SiO2 + δ (δ = 1e-3);
# dλr/dn per index -> results/ln_phonon/thermo_rcwa.txt
empty!(ARGS); push!(ARGS, "none")
include(joinpath(@__DIR__, "81_ln_design.jl"))
const OUTP = joinpath(@__DIR__, "..", "results", "ln_phonon"); mkpath(OUTP)
function thermo_rcwa()
    io, say = logger(joinpath(OUTP, "thermo_rcwa.txt"))
    say("# dλr/dn of the quasi-BIC SHG resonance (RCWA M = 15, SHG all channels, peak-refined), δ = 1e-3 per index")
    δ = 1e-3; M = 15
    rec = recommended()
    eps_e(d) = λ -> (e = eps_ln_xcut(λ); (e[1], (sqrt(e[2]) + d)^2, e[3]))
    eps_o(d) = λ -> (e = eps_ln_xcut(λ); ((sqrt(e[1]) + d)^2, e[2], (sqrt(e[3]) + d)^2))
    sio2(d) = λ -> (e = (sqrt(eps_sio2(λ)[1]) + d)^2; (e, e, e))
    for (lab, mk) in (("recommended dimer α=$(rec.α) (Q≈2260)", sub -> dimer_structure(rec.Λ, 0.3, 0.3, 0.7, rec.α; sub = sub)),
                      ("SPDC-best dimer α=0.1 (Q≈5650)", sub -> dimer_structure(BEST_DIMER.Λ, 0.3, 0.3, 0.7, 0.1; sub = sub)))
        S0 = mk(eps_sio2); o = orders_for(S0, M)
        function peak(S)
            λ, r = refined_spectrum(x -> shg_eff(S, o, x, χ252; M)[1], 1.546, 1.554; nc = 33, nf = 41, levels = 7)
            (λ[argmax(r)], fwhm_of(λ, r))
        end
        l0, fw0 = peak(S0)
        le, _ = peak(with_ln(S0, eps_e(δ)))
        lo, _ = peak(with_ln(S0, eps_o(δ)))
        ls, _ = peak(mk(sio2(δ)))
        say(@sprintf("## %s: λr = %.6f um, FWHM(η) = %.4f nm", lab, l0, fw0))
        say(@sprintf("  dλr/dn_e = %.2f nm  dλr/dn_o = %.2f nm  dλr/dn_SiO2 = %.2f nm  (per unit index)", (le - l0) * 1e3 / δ, (lo - l0) * 1e3 / δ, (ls - l0) * 1e3 / δ))
    end
    close(io)
end
@time thermo_rcwa()
