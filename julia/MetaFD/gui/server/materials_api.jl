# Materials page: dispersion n(λ), k(λ) of the optical models used by the RCWA conversion (SR.material_eps), the LiNbO3 χ2
# tensor in the lab frame, and the passivity / causality audit (VacuumCell.check_material) of the same models.
#
#   POST /api/materials/dispersion {structure?, materials?: [...], lo, hi, n}  -> per material: λ, n and k along x, y, z
#   POST /api/materials/chi2       {structure?}                                 -> χ_ijk (pm/V, lab), contracted d_il
#   POST /api/materials/check      {structure?, materials?}                     -> check_material verdicts + model consistency

"Material names used by a structure (superstrate, substrate, layers), first occurrence order."
function used_materials(s)
    v = Any[get(s, "superstrate", "air")]
    for L in get(s, "layers", Any[]); push!(v, get(L, "material", "LiNbO3")); end
    push!(v, get(s, "substrate", "SiO2"))
    out = Any[]; seen = Set{String}()
    for m in v
        k = JSON.json(m); k in seen && continue; push!(seen, k); push!(out, m)
    end
    out
end
mat_label(m) = m isa AbstractDict ? (haskey(m, "n") ? "n = $(m["n"])" : "ε = $(m["eps"])") : string(m)

const MAT_MODEL_INFO = Dict(
    "air" => "vacuum, ε = 1", "sio2" => "fused silica, Malitson (1965) Sellmeier",
    "linbo3" => "congruent LiNbO3, Zelmon (1997) Sellmeier, uniaxial (no on the two axes ⟂ c, ne along c)",
    "si" => "Si single lossless oscillator (VacuumCell.silicon; ω0 = 6.6e15 rad/s): real Si absorbs below 1.1 µm (k ≈ 0.008 at 775 nm), not modelled",
    "sin" => "Si3N4, Luke et al. (2015) Sellmeier", "tio2" => "TiO2 rutile ordinary ray, DeVore (1951) (ALD amorphous films are ~5% lower)",
    "au" => "Au Drude, ωp = 9.0 eV, γ = 35 meV (VacuumCell.gold_drude); no interband terms (poor below 600 nm)",
    "ito" => "ITO generic Drude: ε∞ = 3.91, ωp = 1.93 eV, γ = 0.11 eV (ENZ ≈ 1.27 µm); film-dependent, approximate")

"VacuumCell model of the same material (for check_material); loss_Q proxy for LN as in scripts/81_ln_design.jl (audit)."
function vc_model(m, s)
    if m isa AbstractDict
        haskey(m, "n") && return VC.Isotropic(VC.ConstantEps(Float64(m["n"])^2))
        e = m["eps"]; v = e isa AbstractVector ? Float64.(real.(e)) : fill(Float64(real(e)), 3)
        return VC.Biaxial(VC.ConstantEps(v[1]), VC.ConstantEps(v[2]), VC.ConstantEps(v[3]))
    end
    n = lowercase(string(m))
    n in ("air", "vacuum") && return VC.Vacuum()
    n in ("sio2", "silica", "glass") && return VC.silica()
    if n in ("linbo3", "ln", "lithium niobate")
        ax = SR.caxis_index(s); axis = [ax == 1 ? 1.0 : 0.0, ax == 2 ? 1.0 : 0.0, ax == 3 ? 1.0 : 0.0]
        Q = get(s, "loss_Q", nothing)
        if Q isa Number && isfinite(Q) && Q > 0
            Qm = Float64(Q)
            lossy(f) = VC.ScalarFunction(ξ -> VC.eps_scalar(f, ξ), ω -> VC.eps_scalar_real(f, ω) * (1 + im / Qm))
            return VC.Uniaxial(lossy(VC.linbo3_o()), lossy(VC.linbo3_e()), axis)
        end
        return VC.linbo3(axis)
    end
    n == "si" && return VC.silicon()
    n in ("sin", "si3n4") && return VC.Isotropic(VC.Sellmeier([3.0249, 40314.0], [0.1353406^2, 1239.842^2]))
    n == "tio2" && return VC.Isotropic(VC.Sellmeier([0.2441 / 0.0803], [0.0803]; A = 5.913 - 0.2441 / 0.0803))
    n in ("au", "gold") && return VC.gold_drude()
    n == "ito" && return VC.Isotropic(VC.DrudeLorentz(εinf = 3.91, ωp = VC.ev2k(1.93), γp = VC.ev2k(0.11)))
    error("no VacuumCell model for $(m)")
end

function mats_from(b)
    s = as_structure(b)
    ms = b !== nothing && get(b, "materials", nothing) isa AbstractVector ? b["materials"] : used_materials(s)
    s, ms
end

route!("POST", "/api/materials/dispersion", function (q, b)
    s, ms = mats_from(b)
    lo = getnum(b, "lo", 0.4; lo = 0.2, hi = 20); hi = getnum(b, "hi", 2.0; lo = 0.25, hi = 30); n = getint(b, "n", 161; lo = 5, hi = 2000)
    λs = collect(range(lo, hi, length = n))
    out = Any[]
    for m in ms
        f = try SR.material_eps(m, s) catch e; push!(out, Dict("name" => mat_label(m), "error" => sprint(showerror, e))); continue end
        N = [sqrt.(collect(f(λ))) for λ in λs]
        rec = Dict{String,Any}("name" => mat_label(m), "lambda" => λs,
                               "info" => get(MAT_MODEL_INFO, lowercase(mat_label(m)), "constant"))
        for (k, ax) in enumerate(("x", "y", "z"))
            rec["n_" * ax] = [real(v[k]) for v in N]; rec["k_" * ax] = [imag(v[k]) for v in N]
        end
        λf = Float64(s["source"]["lambda_um"])
        rec["at_ff"] = [sqrt(c) for c in f(λf)]; rec["at_sh"] = [sqrt(c) for c in f(λf / 2)]
        push!(out, rec)
    end
    Dict("materials" => out, "lambda_ff" => s["source"]["lambda_um"], "loss_Q" => get(s, "loss_Q", nothing))
end)

route!("POST", "/api/materials/chi2", function (q, b)
    s = as_structure(b)
    χ = SR.chi2_lab(s)
    voigt = ((1, 1), (2, 2), (3, 3), (2, 3), (1, 3), (1, 2))
    d = [χ[i, voigt[l]...] / 2 for i in 1:3, l in 1:6]
    Dict("chi" => [[[χ[i, j, k] for k in 1:3] for j in 1:3] for i in 1:3], "d" => [d[i, :] for i in 1:3],
         "c_axis" => get(get(s, "crystal", Dict()), "c_axis", "y"), "crystal" => get(s, "crystal", Dict()),
         "kleinman" => all(abs(χ[i, j, k] - χ[j, i, k]) < 1e-12 for i in 1:3, j in 1:3, k in 1:3),
         "notes" => ["χ = 2d (pm/V), point group 3m, Kleinman symmetry (d15 = d24 = d31, d21 = d16 = -d22).",
                     "Lab frame: x, y in plane, z = depth. c_axis = y is SPDC.chi2_ln_lab (X-cut: crystal (X, Y, Z) = lab (z, x, y))."])
end)

const CHECK_CACHE = LRU(64)
route!("POST", "/api/materials/check", function (q, b)
    s, ms = mats_from(b)
    s0 = s
    s2 = deepcopy(s0); s2["loss_Q"] = nothing
    if get(s0, "loss_Q", nothing) isa Number && any(SR.is_ln, ms)     # also audit the lossless optical model next to the proxy
        ms = vcat(Any[m for m in ms], Any[Dict("__lossless_ln" => true)])
    end
    out = tmap(ms) do m0
        lossless = m0 isa AbstractDict && haskey(m0, "__lossless_ln")
        m = lossless ? "LiNbO3" : m0
        sc = lossless ? s2 : s0
        key = struct_key("chk", m, SR.caxis_index(sc), get(sc, "loss_Q", nothing))
        r, _ = lru_get!(CHECK_CACHE, key, function ()
            try
                vm = vc_model(m, sc)
                d = VC.check_material(vm)
                # consistency of the RCWA model with the VacuumCell model on the real axis (0.5-2 µm)
                f = SR.material_eps(m, sc)
                err = 0.0
                for λ in (0.5, 0.775, 1.0, 1.55, 2.0)
                    e1 = collect(f(λ)); e2 = diag(VC.epsilon_real(vm, 2π / λ))
                    err = max(err, maximum(abs.(e1 .- e2) ./ abs.(e2)))
                end
                Dict("name" => mat_label(m) * (lossless ? " (lossless Zelmon, optics model)" : SR.is_ln(m) && get(sc, "loss_Q", nothing) isa Number ? " (with loss_Q proxy)" : ""), "ok" => d.ok, "passive_real" => d.passive_real, "imag_axis_ok" => d.imag_axis_ok,
                     "kk_relerr" => d.kk_relerr, "kk_note" => d.kk_note, "issues" => d.issues, "consistency_relerr" => err)
            catch e
                Dict("name" => mat_label(m), "ok" => false, "error" => sprint(showerror, e))
            end
        end)
        r
    end
    Dict("checks" => out, "notes" => ["VacuumCell.check_material: passivity (Im ε ≥ 0 on the real axis), ε(iξ) real, ≥ 1 and non-increasing, Kramers–Kronig (lossy) or oscillator strengths ≥ 0 (lossless poles).",
                                      "consistency_relerr: max |ε_RCWA − ε_VacuumCell| / |ε| over λ = 0.5–2 µm (the optics and the audit use the same model).",
                                      "The loss_Q proxy (Im ε = Re ε / Q at every ω) fails KK by construction; it is a design-only loss cap (scripts/81_ln_design.jl audit)."])
end)
