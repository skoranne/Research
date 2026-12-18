# Solver-invariants page: routes /api/invariants/*.
#   POST /api/invariants/cell      {structure, orders, zs, quad}  cell-averaged ρ̄(z), P̄(z) in the vacuum region Ω above the
#                                  structure's unit cell (VacuumCell RCWA + partition-of-unity Bloch sum), tangential T(k,k),
#                                  3ρ̄ − P̄, QEI margin (VQ.qei_check, L = 2z), normal-direction T(k,k) as information
#   POST /api/invariants/reference {orders}  HADAMARD Si-grating | gap | Au reference (results/vacuumqed/port_grating.txt)
#   POST /api/invariants/materials {structure}  check_material (passivity, imaginary axis, Kramers–Kronig) for every material
#                                  of the structure + deliberately broken demo fits; Im ε(ω) and ε(iξ) curves
#   GET  /api/invariants/jobs      solver jobs whose result.json has an "invariants" block; solvers that declare it
#   GET  /api/invariants/job?id=   re-check the invariants block of one job result
# The invariants (what a vacuum-region solver output must satisfy; Brown–Maclay / Lifshitz / Ford–Roman–Fewster):
#   tangential NEC  T(k,k) = ρ + P_t ∓ 2 T0t ≥ 0  for null k ∥ the plates          (test)
#   3ρ̄ ≥ P̄                                                                          (test; follows from the above + tracelessness)
#   worldline QEI  ∫g² T(u,u) ≥ −(1/8π²)∫|g''|²  for L ≤ 2·dist(boundary)            (test)
#   normal-direction T(k,k) = ρ + P_zz ∓ 2T0z                                        (INFORMATION: −17.3 J/m³ for PEC at 100 nm)
#   ρ ≥ 0                                                                            (only outside an isolated half-space)

const INV_GRATING_REF = Dict(2 => (91.4621, -3.3598), 4 => (90.6915, -3.3542), 6 => (90.5039, -3.3527), 8 => (90.4302, -3.3522))

"Corrected LiNbO3 phonon model (UV Sellmeier poles + Barker–Loudon damped oscillators) as a VacuumCell scalar model."
function inv_ln_model(axis; phonons = true)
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
inv_axis(s) = (c = lowercase(string(get(get(s, "crystal", Dict()), "c_axis", "y"))); c == "x" ? [1.0, 0, 0] : c == "z" ? [0.0, 0, 1] : [0.0, 1, 0])

"VacuumCell material for a structure material name (ln = :zelmon | :phonon)."
function inv_vc_material(m, s; ln = :zelmon)
    if m isa AbstractDict
        haskey(m, "n") && return VC.Isotropic(VC.ConstantEps(Float64(m["n"])^2))
        e = m["eps"]; return VC.Isotropic(VC.ConstantEps(Float64(e isa AbstractVector ? e[1] : e)))
    end
    n = lowercase(string(m))
    n in ("air", "vacuum") && return VC.Vacuum()
    n in ("linbo3", "ln") && return ln === :phonon ? VC.Uniaxial(inv_ln_model(:o), inv_ln_model(:e), inv_axis(s)) : VC.linbo3(inv_axis(s))
    n == "sio2" && return VC.silica()
    n == "si" && return VC.silicon()
    n == "au" && return VC.gold_drude()
    n == "sin" && return VC.Isotropic(VC.Sellmeier([3.0249, 40314.0], [0.1353406^2, 1239.842^2]))
    n == "tio2" && return VC.Isotropic(VC.Sellmeier([3.040], [0.0803]; A = 2.873))
    n == "ito" && return VC.Isotropic(VC.DrudeLorentz(εinf = 3.91, ωp = VC.ev2k(1.93), γp = VC.ev2k(0.11)))
    n == "pec" && return VC.PEC()
    throw(ApiError(400, "no VacuumCell model for material $(m)"))
end

"(Stack, Lattice, notes) of the structure's unit cell (layers from Ω outward = document order)."
function inv_stack(s, n::Int; ln = :zelmon)
    notes = String[]
    p = get(s, "pattern", Dict()); pt = string(get(p, "type", "none"))
    P = get(p, "period_um", [1.0, 1.0]); Λx = Float64(P[1]); Λy = Float64(length(P) > 1 ? P[2] : P[1])
    sup = inv_vc_material(get(s, "superstrate", "air"), s; ln)
    sup isa VC.Vacuum || push!(notes, "superstrate is not vacuum; Ω is still taken as vacuum")
    layers = VC.Layer[]; lat = VC.Lattice(); done = false
    for L in get(s, "layers", Any[])
        t = Float64(L["thickness_um"]); mat = inv_vc_material(L["material"], s; ln)
        if !done && get(L, "patterned", false) && pt in ("grating", "dimer_grating", "pillar_array", "nanodisk_array", "metalens")
            done = true
            e = clamp(Float64(get(p, "etch_um", t)), 0, t)
            regs = if pt == "grating"
                w = Float64(get(p, "fill", 0.5)) * Λx; [VC.Strip(Λx / 2 - w / 2, w) => mat]
            elseif pt == "dimer_grating"
                f = Float64(get(p, "fill", 0.7)); α = Float64(get(p, "alpha", 0.15)); w1 = f * Λx / 2; w2 = f * (1 - α) * Λx / 2
                [VC.Strip(Λx / 4 - w1 / 2, w1) => mat, VC.Strip(3Λx / 4 - w2 / 2, w2) => mat]
            else
                w = Float64(get(p, "w_um", 0.4)); d = pt == "nanodisk_array" ? w : Float64(get(p, "d_um", w))
                circ = pt == "nanodisk_array" || string(get(p, "shape", "square")) in ("circle", "ellipse")
                circ && abs(w - d) > 1e-9 && push!(notes, "ellipse approximated by a disk of the mean diameter")
                [circ ? VC.Disk(Λx / 2, Λy / 2, (w + d) / 4) => mat : VC.Rect(Λx / 2, Λy / 2, w, d) => mat]
            end
            twoD = !(pt in ("grating", "dimer_grating"))
            twoD && n > 2 && (n = 2; push!(notes, "2D cells capped at ±2 orders per axis for interactive use"))
            lat = twoD ? VC.Lattice2D(Λx, Λy, n, n) : VC.Lattice1D(Λx, n)
            e > 0 && push!(layers, VC.Layer(VC.Patterned(sup isa VC.Vacuum ? VC.Vacuum() : sup, regs; grid = twoD ? 128 : 1024), e))
            t - e > 1e-9 && push!(layers, VC.Layer(mat, t - e))
            pt == "metalens" && push!(notes, "metalens: one pillar of width w_um as the periodic cell (local periodic approximation)")
        else
            push!(layers, VC.Layer(mat, t))
        end
    end
    isempty(get(s, "sheets", Any[])) || push!(notes, "2D conductive sheets ignored by the vacuum audit")
    VC.Stack(layers, inv_vc_material(get(s, "substrate", "SiO2"), s; ln)), lat, notes
end

"Checks on one 4x4 T^{μν} (J/m³) at height z (µm): tangential NEC, 3ρ − P, QEI, normal null (info)."
function inv_checks(T::AbstractMatrix, z; tol = 1e-8, L = 2z)
    sc = max(maximum(abs, T), 1e-300)
    tang = minimum(T[1, 1] + 2 * (T[1, 2] * cos(φ) + T[1, 3] * sin(φ)) + (cos(φ)^2 * T[2, 2] + 2sin(φ) * cos(φ) * T[2, 3] + sin(φ)^2 * T[3, 3])
                   for φ in range(0, 2π, length = 721)[1:end-1])
    tr3 = 3T[1, 1] - T[4, 4]
    nplus = T[1, 1] + T[4, 4] + 2T[1, 4]; nminus = T[1, 1] + T[4, 4] - 2T[1, 4]
    Tn = T ./ VQ.HBARC_J_UM4                                      # back to µm⁻⁴ for the QEI (bound in µm⁻⁴·µm)
    qe = [VQ.qei_check(Tn, η, L) for η in (0.0, 1.0, 3.0)]
    qmin = minimum(x.ratio for x in qe)
    tr = T[1, 1] - T[2, 2] - T[3, 3] - T[4, 4]                  # EM stress tensor is traceless: ρ = P_xx + P_yy + P_zz
    Dict("trace" => tr, "traceless_ok" => abs(tr) <= 1e-6 * sc,
         "tangential_min" => tang, "tangential_ok" => tang >= -tol * sc, "three_rho_minus_P" => tr3, "three_rho_ok" => tr3 >= -tol * sc,
         "qei_ratio_min" => qmin, "qei_ok" => qmin >= -1, "qei_L_um" => L,
         "normal_plus" => nplus, "normal_minus" => nminus, "normal_min" => min(nplus, nminus), "rho_nonneg" => T[1, 1] >= -tol * sc)
end

"""Vacuum-subtraction diagnostic for an isolated surface: the renormalised ρ(z) above it must decay with distance
(z⁻³ non-retarded … z⁻⁴ retarded). A missing or partial subtraction leaves a z-independent offset: log-log slope ≈ 0."""
function inv_decay_check(zs, ρs; slope_max = -2.0)
    k = sortperm(zs); z = zs[k]; ρ = ρs[k]
    length(z) >= 2 || return Dict("slope" => nothing, "decays" => true, "note" => "needs ≥ 2 heights")
    (ρ[end] == 0 || ρ[end-1] == 0 || sign(ρ[end]) != sign(ρ[end-1])) && return Dict("slope" => nothing, "decays" => abs(ρ[end]) <= abs(ρ[1]), "note" => "sign change")
    sl = (log(abs(ρ[end])) - log(abs(ρ[end-1]))) / (log(z[end]) - log(z[end-1]))
    Dict("slope" => sl, "decays" => sl <= slope_max, "note" => "log-log slope of ρ between the two largest heights; ≤ $(slope_max) required")
end

function inv_cell(b)
    s = sp_req_structure(b)
    n = getint(b, "orders", 2; lo = 0, hi = 8)
    zs = haskey(b, "zs") ? sp_guard(() -> Float64.(b["zs"]), "zs") : [0.05, 0.1, 0.2]
    (1 <= length(zs) <= 12 && all(isfinite, zs)) || throw(ApiError(400, "zs: 1 to 12 finite heights"))
    all(>(0), zs) || throw(ApiError(400, "heights must be > 0 (Ω above the top surface)"))
    ln = getstr(b, "ln_model", "zelmon") == "phonon" ? :phonon : :zelmon
    st, lat, notes = sp_guard(() -> inv_stack(s, n; ln), "structure")
    acc = getstr(b, "quad", "fast")
    q = acc == "accurate" ? VC.Quad(nθ = 20, nφ = 24, h = 0.12) : VC.Quad(nθ = 16, nφ = 16, h = 0.15)
    t = @elapsed rs = VC.stress_tensor(VC.Interface(st; lattice = lat), zs; quad = q)
    rows = Any[]
    for r in rs
        T = r.T .* r.SI
        c = inv_checks(T, r.z)
        push!(rows, merge(c, Dict("z" => r.z, "rho" => T[1, 1], "P" => T[4, 4], "P1" => T[2, 2], "P2" => T[3, 3],
                                  "T0i" => T[1, 2:4], "imag_residual" => r.imag_residual,
                                  "all_null_min" => VC.null_energy_check(r).min * r.SI)))
    end
    # planar volume-average analogue through the VacuumQED engine (flags exactly as vacuum_invariants returns them)
    planar = try
        low, _ = vac_from_structure(s)
        g = VQ.Planar(vac_side(low))
        qq = VQ.Quad(h = 0.1, tmax = 3.4, nθ = 24, nφ = 8)
        [begin v = VQ.vacuum_invariants(g, z; quad = qq)
             Dict("z" => z, "rho" => v.ρ * VQ.HBARC_J_UM4, "P" => v.P * VQ.HBARC_J_UM4,
                  "flags" => Dict(string(k) => getfield(v.flags, k) for k in keys(v.flags)))
         end for z in zs]
    catch e
        [Dict("error" => sprint(showerror, e))]
    end
    Dict("rows" => rows, "orders" => n, "lattice" => isinf(lat.Λx) ? "planar" : isinf(lat.Λy) ? "1D Λ=$(lat.Λx)" : "2D $(lat.Λx)×$(lat.Λy)",
         "seconds" => t, "notes" => notes, "planar" => planar, "ln_model" => string(ln),
         "decay" => inv_decay_check([r["z"] for r in rows], [r["rho"] for r in rows]),
         "all_pass" => all(r -> r["tangential_ok"] && r["three_rho_ok"] && r["qei_ok"] && r["traceless_ok"], rows))
end

function inv_reference(b)
    (b isa AbstractDict && haskey(b, "orders")) || throw(ApiError(400, "reference needs \"orders\" (2, 4, 6 or 8)"))
    n = getint(b, "orders", 2; lo = 1, hi = 8)
    a = 0.1; g = VC.Patterned(VC.Vacuum(), [VC.Strip(0.0, 0.03) => VC.silicon()]); q = VC.Quad(nθ = 24, nφ = 24, h = 0.12)
    cg = VC.Cavity(VC.Stack([VC.Layer(g, 0.025)], VC.silicon()), VC.Stack(VC.gold_drude()), a; lattice = VC.Lattice1D(0.06, n))
    t = @elapsed rs = VC.stress_tensor(cg, [0.3a, 0.6a]; quad = q)
    ρ = rs[1].T[1, 1] * rs[1].SI; P = rs[1].T[4, 4] * rs[1].SI
    ref = get(INV_GRATING_REF, n, nothing)
    rows = [merge(inv_checks(r.T .* r.SI, r.z; L = 2min(r.z, a - r.z)), Dict("z" => r.z, "rho" => r.T[1, 1] * r.SI, "P" => r.T[4, 4] * r.SI)) for r in rs]
    Dict("orders" => n, "rho_03a" => ρ, "P" => P, "P_06a" => rs[2].T[4, 4] * rs[2].SI, "seconds" => t, "rows" => rows,
         "ref" => ref === nothing ? nothing : Dict("rho" => ref[1], "P" => ref[2], "rho_relerr" => abs(ρ / ref[1] - 1), "P_relerr" => abs(P / ref[2] - 1)),
         "ref_table" => [Dict("orders" => k, "rho" => v[1], "P" => v[2]) for (k, v) in sort(collect(INV_GRATING_REF))],
         "description" => "Si grating (Λ = 60 nm, 50% fill, 25 nm deep, on Si) facing Au (Drude), gap a = 100 nm; ρ̄ at z = 0.3a; targets from the HADAMARD study (results/vacuumqed/port_grating.txt; converged ±8: ρ̄ 90.43 J/m³, P̄ −3.352 Pa)")
end

# ---------------------------------------------------------------- materials audit
function inv_model_curves(mat)
    ωs = exp10.(range(-2.5, 1.7, length = 240)); ξs = exp10.(range(-2.5, 1.7, length = 60))
    sc = VC._scalars(mat)
    comps = [let m = p; Dict("im" => [imag(VC.eps_scalar_real(m, ω)) for ω in ωs], "re" => [real(VC.eps_scalar_real(m, ω)) for ω in ωs],
                              "imag_axis" => [VC.eps_scalar(m, ξ) for ξ in ξs],
                              "kk" => (VC._lossless(m) || (m isa VC.ScalarFunction && m.real === nothing)) ? nothing :
                                      [VC.kk_imag_axis(m, ξ; rtol = 1e-6) + VC._kk_offset(m) for ξ in ξs[1:10:end]]) end for p in unique(sc)]
    Dict("omega" => ωs, "xi" => ξs, "xi_kk" => ξs[1:10:end], "components" => comps, "omega_unit" => "µm⁻¹ (ω = 2π/λ[µm]; wavenumber ν̃ = ω·1e4/(2π) cm⁻¹)")
end
function inv_check_one(label, mat; role = "")
    t = @elapsed d = VC.check_material(mat)
    Dict("label" => label, "role" => role, "ok" => d.ok, "issues" => d.issues, "passive_real" => d.passive_real, "imag_axis_ok" => d.imag_axis_ok,
         "kk_relerr" => d.kk_relerr, "kk_note" => d.kk_note, "seconds" => t, "curves" => inv_model_curves(mat))
end
function inv_materials(b)
    s = sp_req_structure(b)
    used = Any[get(s, "superstrate", "air"), get(s, "substrate", "SiO2")]
    for L in get(s, "layers", Any[]); push!(used, L["material"]); end
    seen = Set{String}(); rows = Any[]
    for m in used
        k = JSON.json(m); k in seen && continue; push!(seen, k)
        lowercase(string(m)) in ("air", "vacuum") && continue
        try
            push!(rows, inv_check_one(m isa AbstractDict ? k : string(m) * (lowercase(string(m)) in ("linbo3", "ln") ? " (Zelmon, optics model)" : ""),
                                      inv_vc_material(m, s); role = "structure"))
            lowercase(string(m)) in ("linbo3", "ln") &&
                push!(rows, inv_check_one("LiNbO3 corrected phonon model (UV + Barker–Loudon oscillators, vacuum model)", inv_vc_material(m, s; ln = :phonon); role = "structure (vacuum)"))
        catch e
            push!(rows, Dict("label" => string(m), "ok" => false, "issues" => [sprint(showerror, e)], "role" => "structure"))
        end
    end
    lossy = VC.ScalarFunction(ξ -> VC.eps_scalar(VC.linbo3_e(), ξ), ω -> VC.eps_scalar_real(VC.linbo3_e(), ω) * (1 + im / 2000))
    demos = [("LN e, LEGACY TO/LO product (Bernhardt 2024 modes, not interlaced) = VQ.LN_PH_LEGACY", VC.Isotropic(inv_ln_model(:e; phonons = :legacy))),
             ("LN o, LEGACY TO/LO product", VC.Isotropic(inv_ln_model(:o; phonons = :legacy))),
             ("gain pole: Lorentz oscillator with negative strength f = −0.5 at 600 cm⁻¹", VC.Isotropic(VC.DrudeLorentz(εinf = 2.0, f = [1.0, -0.5], ω0 = [VQ.cm2k(250), VQ.cm2k(600)], γ = [VQ.cm2k(20), VQ.cm2k(30)]))),
             ("acausal damping: Lorentz γ < 0", VC.Isotropic(VC.DrudeLorentz(εinf = 2.0, f = [1.0], ω0 = [VQ.cm2k(400)], γ = [-VQ.cm2k(20)]))),
             ("constant-loss proxy ε_e(1 + i/2000) (KK-inconsistent by construction)", VC.Isotropic(lossy))]
    append!(rows, sp_tmap(((lab, m),) -> inv_check_one(lab, m; role = "demo (deliberately broken)"), demos))
    Dict("rows" => rows,
         "explain" => ["passive_real: min eigenvalue of (ε − ε†)/2i over real ω (must be ≥ 0; < 0 = gain)",
                       "imag_axis_ok: ε(iξ) real symmetric, eigenvalues ≥ 1 and non-increasing in ξ (KK + passivity)",
                       "KK: ε(iξ) − ε∞ = (2/π)∫ ω Im ε(ω)/(ω² + ξ²) dω for lossy models; lossless poles are checked through their oscillator strengths",
                       "a violation in Ω-region invariants usually traces back to one of these (or to a vacuum-subtraction / UV-regularisation bug)"])
end

# ---------------------------------------------------------------- job results
function inv_jobs()
    out = Any[]
    for j in all_jobs()
        p = joinpath(JOBS_DIR, j["id"], "result.json")
        isfile(p) || continue
        r = try JSON.parsefile(p) catch; nothing end
        r isa AbstractDict || continue
        push!(out, Dict("id" => j["id"], "solver" => get(j, "solver", "?"), "label" => get(j, "label", ""), "state" => get(j, "state", "?"),
                        "has_invariants" => haskey(r, "invariants") && r["invariants"] !== nothing))
    end
    prov = [Dict("name" => s["name"], "label" => s["label"]) for s in values(SOLVERS) if "invariants" in s["outputs"]]
    Dict("jobs" => out, "providers" => prov,
         "format" => Dict("invariants" => Dict("z_um" => "[...] heights in Ω above the top surface", "Tmunu_J_m3" => "[[4x4], ...] T^{μν} per z (index 1 = t), OR",
                                               "rho_J_m3" => "[...]", "P_Pa" => "[...] (= T^zz)", "P1_Pa / P2_Pa" => "[...] optional T^xx, T^yy",
                                               "T0i_J_m3" => "[[x,y,z], ...] optional Poynting / c", "gap_um" => "optional: finite gap a (QEI L = 2 min(z, a−z))")))
end
function inv_check_job(id)
    r = job_result(id)["result"]
    (r isa AbstractDict && haskey(r, "invariants")) || throw(ApiError(404, "job $(id) has no invariants block"))
    v = r["invariants"]; zs = Float64.(v["z_um"]); a = Float64(get(v, "gap_um", Inf))
    rows = Any[]
    for (k, z) in enumerate(zs)
        T = zeros(4, 4)
        if haskey(v, "Tmunu_J_m3")
            M = v["Tmunu_J_m3"][k]; T = [Float64(M[i][j]) for i in 1:4, j in 1:4]
        else
            T[1, 1] = v["rho_J_m3"][k]; T[4, 4] = v["P_Pa"][k]
            T[2, 2] = haskey(v, "P1_Pa") ? v["P1_Pa"][k] : (T[1, 1] - T[4, 4]) / 2      # tracelessness: P1 + P2 = ρ − P (P1 = P2 assumed)
            T[3, 3] = haskey(v, "P2_Pa") ? v["P2_Pa"][k] : T[1, 1] - T[4, 4] - T[2, 2]
            if haskey(v, "T0i_J_m3")
                T[1, 2:4] = Float64.(v["T0i_J_m3"][k]); T[2:4, 1] = T[1, 2:4]
            end
        end
        push!(rows, merge(inv_checks(T, z; L = 2min(z, a - z)), Dict("z" => z, "rho" => T[1, 1], "P" => T[4, 4])))
    end
    Dict("id" => id, "solver" => get(r, "solver", "?"), "rows" => rows, "all_pass" => all(x -> x["tangential_ok"] && x["three_rho_ok"] && x["qei_ok"], rows))
end

route!("POST", "/api/invariants/cell", (q, b) -> inv_cell(b))
route!("POST", "/api/invariants/reference", (q, b) -> inv_reference(b))
route!("POST", "/api/invariants/materials", (q, b) -> inv_materials(b))
route!("GET", "/api/invariants/jobs", q -> inv_jobs())
route!("GET", "/api/invariants/job", q -> inv_check_job(get(q, "id", "")))
