# Cloaking-device designer (page 'cloak'): exact multilayer Mie theory of scattering-cancellation cloaks (Alù & Engheta 2005),
# mantle (metasurface) cloaks (Alù 2009) and the reduced-parameter transformation-optics cylinder cloak (Schurig et al. 2006,
# Cummer et al. 2006), all from src/cloak.jl (module Cloak, self-contained special functions).
#
#   POST /api/cloak/solve   spec -> σ(λ) bare vs cloaked (sca / abs / ext), per-order contributions, reduction, 10 dB band,
#                                   far-field pattern, near-field |E| maps (cylinder), sensitivity, numerical checks
#   POST /api/cloak/design  spec + {goal: "point" | "band", param?} -> quasi-static start, numerically optimised parameter,
#                                   then the full solve of the optimum
#   GET  /api/cloak/presets -> worked examples (guide chapter 01_cloak.md)
#
# Spec (lengths in µm; "unit" is display-only on the page):
#   {geometry: "cylinder" | "sphere", pol: "TM" | "TE" (cylinder; TM = E ∥ axis), kind: "shell" | "mantle" | "to_reduced" | "none",
#    lambda_um, band: [lo, hi], npts, eps_b,
#    core: {eps: [re, im] | "pec", radius_um}, shell: {material: "Ag" | "Au" | {eps:[re,im]} | {drude:[εinf, ωp_eV, γ_eV]}, radius_um},
#    mantle: {radius_um, X_ohm, R_ohm, dispersion: "inductive" | "capacitive" | "constant"},
#    to: {R2_um, loss_tan}, maps: bool, map_n}

include(joinpath(METAFD_ROOT, "src", "cloak.jl"))
const CK = Cloak

# ---------------------------------------------------------------- spec parsing (4xx on bad input)
function ck_eps(m, what)
    if m isa AbstractVector
        length(m) in (1, 2) && all(x -> x isa Number, m) || throw(ApiError(400, "$(what): eps must be [re, im]"))
        e = complex(Float64(m[1]), length(m) == 2 ? Float64(m[2]) : 0.0)
    elseif m isa Number
        e = complex(Float64(m))
    elseif m isa AbstractString && lowercase(m) == "pec"
        return :pec
    else
        throw(ApiError(400, "$(what): eps must be [re, im] or \"pec\""))
    end
    isfinite(e) || throw(ApiError(400, "$(what): eps not finite"))
    imag(e) < 0 && throw(ApiError(400, "$(what): Im ε < 0 is gain (e^{-iωt} convention: loss is Im ε > 0)"))
    abs(e) <= 1e4 || throw(ApiError(400, "$(what): |ε| > 1e4 (use \"pec\")"))
    e
end
function ck_material(m, what)
    if m isa AbstractString
        lowercase(m) in ("ag", "au", "silver", "gold") && return m
        lowercase(m) == "pec" && throw(ApiError(400, "$(what): a PEC shell blocks the core; use a PEC core instead"))
        throw(ApiError(400, "$(what): unknown material $(m) (Ag, Au, {eps:[re,im]}, {drude:[εinf, ωp_eV, γ_eV]})"))
    elseif m isa AbstractDict
        if haskey(m, "drude")
            d = m["drude"]
            (d isa AbstractVector && length(d) == 3 && all(x -> x isa Number, d)) || throw(ApiError(400, "$(what): drude = [εinf, ωp_eV, γ_eV]"))
            (d[2] > 0 && d[3] >= 0 && d[1] >= 1) || throw(ApiError(400, "$(what): drude needs εinf ≥ 1, ωp > 0, γ ≥ 0 (passive)"))
            return Dict("drude" => Float64.(d))
        end
        haskey(m, "eps") && return Dict("eps" => (e = ck_eps(m["eps"], what); e === :pec ? throw(ApiError(400, "$(what): PEC shell")) : [real(e), imag(e)]))
    elseif m isa AbstractVector || m isa Number
        e = ck_eps(m, what); e === :pec && throw(ApiError(400, "$(what): PEC shell"))
        return Dict("eps" => [real(e), imag(e)])
    end
    throw(ApiError(400, "$(what): material missing"))
end
ck_mat_eps(m, λ) = m isa AbstractDict && haskey(m, "eps") ? complex(m["eps"][1], m["eps"][2]) : CK.material_eps(m, λ)

function ck_spec(b)
    b isa AbstractDict || throw(ApiError(400, "body must be a JSON object (the cloak spec)"))
    geo = getstr(b, "geometry", "cylinder"); geo in ("cylinder", "sphere") || throw(ApiError(400, "geometry must be cylinder or sphere"))
    pol = getstr(b, "pol", "TM"); pol in ("TM", "TE") || throw(ApiError(400, "pol must be TM or TE"))
    kind = getstr(b, "kind", "shell"); kind in ("shell", "mantle", "to_reduced", "none") || throw(ApiError(400, "kind must be shell, mantle, to_reduced or none"))
    geo == "sphere" && kind in ("mantle", "to_reduced") && throw(ApiError(400, "$(kind) is implemented for the cylinder only"))
    kind == "to_reduced" && pol != "TM" && throw(ApiError(400, "the reduced TO cloak (Schurig 2006) is for E ∥ axis (TM) only"))
    λ = getnum(b, "lambda_um", 0.5; lo = 1e-4, hi = 1e7)
    band = get(b, "band", nothing)
    lo, hi = band isa AbstractVector && length(band) == 2 && all(x -> x isa Number, band) ? (Float64(band[1]), Float64(band[2])) : (0.8λ, 1.2λ)
    (0 < lo < hi && lo <= λ <= hi) || throw(ApiError(400, "band must be [lo, hi] with 0 < lo ≤ λ ≤ hi"))
    hi / lo <= 20 || throw(ApiError(400, "band wider than a factor 20"))
    npts = getint(b, "npts", 121; lo = 3, hi = 2001)
    εb = getnum(b, "eps_b", 1.0; lo = 0.05, hi = 100)
    core = get(b, "core", nothing); core isa AbstractDict || throw(ApiError(400, "core missing: {eps, radius_um}"))
    εc = ck_eps(get(core, "eps", [4.0, 0.0]), "core")
    a = getnum(core, "radius_um", 0.05; lo = 1e-6, hi = 1e7)
    geo == "sphere" && εc === :pec && throw(ApiError(400, "PEC sphere core not implemented; use a large |ε|"))
    kind == "to_reduced" && εc !== :pec && throw(ApiError(400, "the reduced TO cloak hides a PEC core (core.eps = \"pec\")"))
    sp = Dict{String,Any}("geometry" => geo, "pol" => pol, "kind" => kind, "lambda_um" => λ, "band" => (lo, hi), "npts" => npts,
                          "eps_b" => εb, "eps_core" => εc, "a" => a)
    if kind == "shell"
        sh = get(b, "shell", nothing); sh isa AbstractDict || throw(ApiError(400, "shell missing: {material, radius_um}"))
        sp["shell_mat"] = ck_material(get(sh, "material", nothing), "shell")
        rb = getnum(sh, "radius_um", 1.2a; lo = 0, hi = 1e7)
        rb > a * (1 + 1e-9) || throw(ApiError(400, "shell.radius_um must exceed the core radius"))
        rb <= 20a || throw(ApiError(400, "shell outer radius > 20 × core radius"))
        sp["b"] = rb
    elseif kind == "mantle"
        m = get(b, "mantle", nothing); m isa AbstractDict || throw(ApiError(400, "mantle missing: {radius_um, X_ohm}"))
        rm = getnum(m, "radius_um", a; lo = 0, hi = 1e7)
        rm >= a * (1 - 1e-12) || throw(ApiError(400, "mantle radius must be ≥ the core radius"))
        rm <= 20a || throw(ApiError(400, "mantle radius > 20 × core radius"))
        sp["b"] = rm
        sp["X"] = getnum(m, "X_ohm", 100.0; lo = -1e9, hi = 1e9)
        sp["R"] = getnum(m, "R_ohm", 0.0; lo = 0, hi = 1e9)
        sp["X"] == 0 && sp["R"] == 0 && throw(ApiError(400, "mantle Z_s = 0 is a PEC sheet; give X_ohm ≠ 0 or R_ohm > 0"))
        d = getstr(m, "dispersion", "inductive"); d in ("inductive", "capacitive", "constant") || throw(ApiError(400, "mantle.dispersion: inductive, capacitive or constant"))
        sp["disp"] = d
    elseif kind == "to_reduced"
        t = get(b, "to", Dict{String,Any}())
        R2 = getnum(t, "R2_um", 2a; lo = 0, hi = 1e7)
        R2 > a * (1 + 1e-6) || throw(ApiError(400, "to.R2_um must exceed the PEC radius"))
        R2 <= 20a || throw(ApiError(400, "to.R2_um > 20 × R1"))
        sp["b"] = R2
        sp["loss_tan"] = getnum(t, "loss_tan", 0.0; lo = 0, hi = 1)
        sp["ideal"] = get(t, "ideal", false) == true
    end
    Rout = get(sp, "b", a)
    kmax = 2π * sqrt(εb) / lo * Rout
    kmax <= 60 || throw(ApiError(400, "outer size parameter k·R = $(round(kmax, digits = 1)) > 60 at the short band edge: this designer is for sub-wavelength objects"))
    sp["maps"] = get(b, "maps", true) != false
    sp["map_n"] = getint(b, "map_n", 101; lo = 21, hi = 241)
    sp
end

# ---------------------------------------------------------------- one evaluation at λ
"Mantle sheet admittance (normalised to 1/η0, e^{-iωt}) at λ: Z = R − iX(λ), X(λ) = X0 (λ0/λ)^{±1} for an L or C sheet."
function ck_mantle_Y(sp, λ)
    X0 = sp["X"]; λ0 = sp["lambda_um"]
    X = sp["disp"] == "inductive" ? X0 * λ0 / λ : sp["disp"] == "capacitive" ? X0 * λ / λ0 : X0
    1 / (complex(sp["R"], -X) / CK.ETA0)
end

"Layers of the cloaked (cloak = true) or bare object at λ."
function ck_layers(sp, λ, cloak::Bool; scale_core = 1.0, scale_shell = 1.0)
    a = sp["a"] * scale_core
    εc = sp["eps_core"]
    if !cloak || sp["kind"] == "none"
        return [CK.CylLayer(a, εc)]
    end
    if sp["kind"] == "shell"
        t = (sp["b"] - sp["a"]) * scale_shell
        return [CK.CylLayer(a, εc), CK.CylLayer(a + t, ck_mat_eps(sp["shell_mat"], λ))]
    elseif sp["kind"] == "mantle"
        rm = sp["b"] - sp["a"] + a
        Y = ck_mantle_Y(sp, λ)
        rm <= a * (1 + 1e-12) && return [CK.CylLayer(a, εc; Ys = Y)]
        return [CK.CylLayer(a, εc), CK.CylLayer(rm, 1.0; Ys = Y)]
    end
    error("ck_layers: kind $(sp["kind"])")
end

"Scattering result at λ: (sca, ext, abs, orders = per-order σ (µm or µm²), c = coefficients) for bare/cloaked."
function ck_eval(sp, λ, cloak::Bool; nextra = 0, scale_core = 1.0, scale_shell = 1.0)
    k0 = 2π / λ; εb = sp["eps_b"]; kb = k0 * sqrt(εb)
    if sp["geometry"] == "sphere"
        a = sp["a"] * scale_core; εc = sp["eps_core"]
        radii, eps = if cloak && sp["kind"] == "shell"
            [a, a + (sp["b"] - sp["a"]) * scale_shell], [εc, ck_mat_eps(sp["shell_mat"], λ)]
        else
            [a], [εc]
        end
        N = CK.nmax_wiscombe(kb * radii[end]) + nextra
        A, B = CK.sph_coeffs(k0, radii, eps; eps_b = εb, nmax = N)
        x = CK.sph_cross(A, B, kb)
        ordE = [2π / kb^2 * (2n + 1) * abs2(A[n]) for n in 1:N]; ordM = [2π / kb^2 * (2n + 1) * abs2(B[n]) for n in 1:N]
        return (sca = x.sca, ext = x.ext, abs = x.abs, ordE = ordE, ordM = ordM, a = A, b = B, N = N)
    end
    pol = Symbol(sp["pol"])
    if cloak && sp["kind"] == "to_reduced"
        R2 = sp["b"]; N = CK.nmax_wiscombe(kb * R2) + nextra
        εb == 1 || throw(ApiError(400, "the TO cloak is designed for vacuum (eps_b = 1)"))
        c = CK.to_cyl_coeffs(k0, sp["a"] * scale_core, sp["a"] * scale_core + (R2 - sp["a"]) * scale_shell; nmax = N,
                             loss = sp["loss_tan"], ideal = sp["ideal"])
    else
        ly = ck_layers(sp, λ, cloak; scale_core, scale_shell)
        N = CK.nmax_wiscombe(kb * ly[end].r) + nextra
        c = CK.cyl_coeffs(k0, ly, pol; eps_b = εb, nmax = N)
    end
    x = CK.cyl_cross(c, kb)
    (sca = x.sca, ext = x.ext, abs = x.abs, ord = CK.cyl_order_sca(c, kb), c = c, N = N)
end

# ---------------------------------------------------------------- figures of merit
"Contiguous band around λ0 where the reduction (dB) ≥ thr, with linear interpolation of the edges; nothing if none."
function ck_band(λs, red, λ0, thr)
    i0 = argmin(abs.(λs .- λ0))
    red[i0] >= thr || return nothing
    il = i0; while il > 1 && red[il-1] >= thr; il -= 1; end
    ir = i0; while ir < length(λs) && red[ir+1] >= thr; ir += 1; end
    edge(i, j) = λs[i] + (thr - red[i]) / (red[j] - red[i]) * (λs[j] - λs[i])
    lo = il > 1 ? edge(il - 1, il) : λs[1]; hi = ir < length(λs) ? edge(ir, ir + 1) : λs[end]
    Dict("lo_um" => lo, "hi_um" => hi, "width_um" => hi - lo, "frac_pct" => 100 * (hi - lo) / λ0,
         "open_lo" => il == 1, "open_hi" => ir == length(λs))
end

"Quasi-static starting value of the design parameter (and its meaning) for the spec at λ0."
function ck_qs(sp)
    λ = sp["lambda_um"]; k0 = 2π / λ; εc = sp["eps_core"]; εb = sp["eps_b"]
    out = Dict{String,Any}()
    if sp["kind"] == "shell" && εc !== :pec
        εs = ck_mat_eps(sp["shell_mat"], λ)
        out["eps_shell"] = [real(εs), imag(εs)]
        γ = sp["geometry"] == "sphere" ? CK.qs_sph_shell_gamma(real(εc) / εb, real(εs) / εb) :
            CK.qs_cyl_shell_gamma(εc, εs, Symbol(sp["pol"]); eps_b = εb)
        out["gamma"] = γ
        out["radius_um"] = isfinite(γ) ? sp["a"] / γ : nothing
        out["formula"] = sp["geometry"] == "sphere" ? "γ³ = (ε_s−ε_b)(ε_c+2ε_s)/((ε_s−ε_c)(ε_b+2ε_s))  (Alù & Engheta 2005, eq. 9)" :
                         sp["pol"] == "TM" ? "γ² = (ε_s−ε_b)/(ε_s−ε_c)  (n = 0, E along the axis: volume-averaged polarisation = 0)" :
                                             "γ² = (ε_s−ε_b)(ε_s+ε_c)/((ε_s−ε_c)(ε_s+ε_b))  (n = 1 dipole, Alù & Engheta 2005, eq. 10)"
        isfinite(γ) || (out["note"] = "no quasi-static solution 0 < γ < 1 for these permittivities (need ε_s < ε_b; TE also needs ε_s < −ε_c or 0 < ε_s < ε_b)")
    elseif sp["kind"] == "mantle" && εc !== :pec
        εb == 1 || (out["note"] = "the closed-form X_s assumes vacuum outside")
        X = CK.qs_mantle_X(εc, sp["a"], sp["b"], k0, Symbol(sp["pol"]))
        out["X_ohm"] = X
        out["formula"] = sp["pol"] == "TM" ? "X_s = 2 η0 a_c / (k0 a² (ε−1))  (n = 0)" : "X_s = η0 (1 − γ² q)/(2 k0 a_c γ² q),  q = (ε−1)/(ε+1)  (n = 1)"
    end
    out
end

function ck_solve(sp)
    λ0 = sp["lambda_um"]; lo, hi = sp["band"]; n = sp["npts"]
    λs = collect(range(lo, hi, length = n))
    i0 = argmin(abs.(λs .- λ0)); λs[i0] = λ0
    rows = tmap(λs) do λ
        (ck_eval(sp, λ, false), ck_eval(sp, λ, true))
    end
    bare = [r[1] for r in rows]; cl = [r[2] for r in rows]
    red = [10 * log10(bare[i].sca / cl[i].sca) for i in eachindex(λs)]
    rede = [10 * log10(bare[i].ext / cl[i].ext) for i in eachindex(λs)]
    b0, c0 = rows[i0]
    sphere = sp["geometry"] == "sphere"
    Rgeo = sphere ? π * sp["a"]^2 : 2 * sp["a"]        # geometric cross section of the bare object (µm or µm²)
    kb0 = 2π / λ0 * sqrt(sp["eps_b"])
    out = Dict{String,Any}(
        "spec" => Dict("geometry" => sp["geometry"], "pol" => sp["pol"], "kind" => sp["kind"], "lambda_um" => λ0,
                       "a_um" => sp["a"], "b_um" => get(sp, "b", nothing), "eps_b" => sp["eps_b"]),
        "units" => sphere ? "µm² (cross section)" : "µm (scattering width per unit length)",
        "lambda_um" => λs,
        "bare" => Dict("sca" => [r.sca for r in bare], "abs" => [r.abs for r in bare], "ext" => [r.ext for r in bare]),
        "cloak" => Dict("sca" => [r.sca for r in cl], "abs" => [r.abs for r in cl], "ext" => [r.ext for r in cl]),
        "reduction_dB" => red, "ext_reduction_dB" => rede,
        "geo_um" => Rgeo)
    m = Dict{String,Any}(
        "sca_bare" => b0.sca, "sca_cloak" => c0.sca, "abs_cloak" => c0.abs, "ext_cloak" => c0.ext, "ext_bare" => b0.ext,
        "reduction_dB" => red[i0], "ext_reduction_dB" => rede[i0],
        "sca_bare_norm" => b0.sca / Rgeo, "sca_cloak_norm" => c0.sca / Rgeo,
        "sca_bare_over_lambda" => sphere ? b0.sca / λ0^2 : b0.sca / λ0, "sca_cloak_over_lambda" => sphere ? c0.sca / λ0^2 : c0.sca / λ0,
        "abs_over_bare_sca" => c0.abs / b0.sca, "N" => c0.N)
    bw = ck_band(λs, red, λ0, 10.0)
    m["band10"] = bw
    bw3 = ck_band(λs, red, λ0, 3.0); m["band3"] = bw3
    out["metrics"] = m
    # per-order contributions at λ0
    if sphere
        out["orders"] = Dict("n" => collect(1:max(b0.N, c0.N)), "bare_E" => pad(b0.ordE, c0.N), "bare_M" => pad(b0.ordM, c0.N),
                             "cloak_E" => pad(c0.ordE, b0.N), "cloak_M" => pad(c0.ordM, b0.N))
        # per-order vs λ (first 3 electric + magnetic)
        out["orders_vs_lambda"] = Dict("E$(k)" => [k <= length(r.ordE) ? r.ordE[k] : 0.0 for r in cl] for k in 1:3)
        merge!(out["orders_vs_lambda"], Dict("M$(k)" => [k <= length(r.ordM) ? r.ordM[k] : 0.0 for r in cl] for k in 1:2))
    else
        Nm = max(length(b0.ord), length(c0.ord))
        out["orders"] = Dict("n" => collect(0:Nm-1), "bare" => pad(b0.ord, Nm), "cloak" => pad(c0.ord, Nm))
        out["orders_vs_lambda"] = Dict("n$(k)" => [k + 1 <= length(r.ord) ? r.ord[k+1] : 0.0 for r in cl] for k in 0:min(3, Nm - 1))
        φs = collect(range(0, 2π, length = 361))
        out["farfield"] = Dict("phi_deg" => rad2deg.(φs), "bare" => CK.cyl_farfield(b0.c, kb0, φs), "cloak" => CK.cyl_farfield(c0.c, kb0, φs))
    end
    # checks
    out["checks"] = ck_checks(sp, λ0, b0, c0)
    out["quasi_static"] = ck_qs(sp)
    # tolerance: core radius ±5 % (shell thickness fixed) and shell thickness ±5 %
    if sp["kind"] != "none"
        tol = Dict{String,Any}[]
        for (lab, sc, ss) in (("core radius −5 %", 0.95, 1.0), ("core radius +5 %", 1.05, 1.0),
                              ("shell / gap thickness −5 %", 1.0, 0.95), ("shell / gap thickness +5 %", 1.0, 1.05),
                              ("all radii −5 %", 0.95, 0.95), ("all radii +5 %", 1.05, 1.05))
            sp["kind"] == "mantle" && sp["b"] <= sp["a"] * (1 + 1e-12) && ss != 1.0 && sc == 1.0 && continue
            bb = ck_eval(sp, λ0, false; scale_core = sc); cc = ck_eval(sp, λ0, true; scale_core = sc, scale_shell = ss)
            push!(tol, Dict("case" => lab, "reduction_dB" => 10log10(bb.sca / cc.sca), "sca_cloak" => cc.sca))
        end
        out["tolerance"] = tol
    end
    # near-field maps (cylinder)
    if !sphere && sp["maps"]
        out["maps"] = ck_maps(sp, λ0, c0)
    end
    out["notes"] = ck_notes(sp)
    out
end
pad(v, n) = length(v) >= n ? v : vcat(v, zeros(n - length(v)))

function ck_notes(sp)
    n = String["Exact series solution (multilayer Mie / Lorenz–Mie for the cylinder at normal incidence); no discretisation. " *
               "Materials: isotropic, local; Ag/Au from the Rakić et al. (1998) Lorentz–Drude fits."]
    sp["geometry"] == "cylinder" && push!(n, "2D: σ is a scattering WIDTH (µm per unit length); reduction = 10 log10(σ_bare/σ_cloak) on σ_sca. Absorption in the shell is reported separately (σ_abs); a lossy cloak can lower σ_sca while σ_ext stays larger.")
    sp["kind"] == "mantle" && push!(n, "Mantle: an ideal, local, isotropic surface impedance Z_s = R + jX (e^{+jωt}); X ∝ ω (inductive sheet, e.g. meander / strips) or ∝ 1/ω (capacitive, e.g. patches). The real metasurface's own dispersion and spatial dispersion are not modelled.")
    sp["kind"] == "to_reduced" && push!(n, "Reduced TO cloak: μ_r = ((r−R1)/r)², μ_φ = 1, ε_z = (R2/(R2−R1))² (Schurig et al. 2006), solved EXACTLY for each order by integrating the separable radial ODE (RK4, 4000 graded steps) — a continuous, ideal medium. Not an FDTD; see the guide for why no full-wave grid solver was used.")
    n
end

function ck_checks(sp, λ0, b0, c0)
    out = Dict{String,Any}[]
    # convergence in the number of orders
    for (lab, cl, r) in (("bare", false, b0), ("cloaked", true, c0))
        r2 = ck_eval(sp, λ0, cl; nextra = 8)
        # relative to the BARE σ_sca: a near-perfect cloak (ideal TO, σ_sca → 0) must not turn round-off into a failure
        e = abs(r2.sca - r.sca) / b0.sca
        push!(out, Dict("check" => "series convergence ($(lab)): N = $(r.N) vs N + 8, |Δσ_sca|/σ_sca,bare", "value" => e,
                        "tol" => 1e-8, "ok" => e < 1e-8))
    end
    if sp["geometry"] == "cylinder" && !(sp["kind"] == "to_reduced")
        k0 = 2π / λ0
        for (lab, cl, r) in (("bare", false, b0), ("cloaked", true, c0))
            ly = ck_layers(sp, λ0, cl)
            f = CK.cyl_flux_check(k0, ly, Symbol(sp["pol"]), r.c; eps_b = sp["eps_b"], Rm = 1.3 * ly[end].r, nφ = 4 * length(r.c) + 64)
            e = abs(f.ext - r.ext) / max(r.ext, 1e-300)
            push!(out, Dict("check" => "optical theorem ($(lab)): σ_ext = −(4/k)Re Σc_n vs Poynting flux (σ_sca + σ_abs)",
                            "value" => e, "tol" => 1e-9, "ok" => e < 1e-9))
            es = abs(f.sca - r.sca) / r.sca
            push!(out, Dict("check" => "σ_sca series vs scattered-field flux ($(lab))", "value" => es, "tol" => 1e-9, "ok" => es < 1e-9))
        end
    end
    lossless = (sp["eps_core"] === :pec || imag(sp["eps_core"]) == 0) &&
               (sp["kind"] != "shell" || imag(ck_mat_eps(sp["shell_mat"], λ0)) == 0) &&
               (sp["kind"] != "mantle" || sp["R"] == 0) && (sp["kind"] != "to_reduced" || sp["loss_tan"] == 0)
    if lossless
        for (lab, r) in (("bare", b0), ("cloaked", c0))
            e = abs(r.abs) / b0.sca
            push!(out, Dict("check" => "energy conservation, lossless ($(lab)): |σ_abs|/σ_sca,bare", "value" => e, "tol" => 1e-8, "ok" => e < 1e-8))
        end
    else
        push!(out, Dict("check" => "passivity: σ_abs ≥ 0 (cloaked)", "value" => c0.abs, "tol" => 0, "ok" => c0.abs >= -1e-12 * c0.ext))
    end
    out
end

"Near-field |E| (TM: |Ez|; TE: |E_in-plane|) of the bare and cloaked object, total and scattered, on a square grid."
function ck_maps(sp, λ0, c0)
    k0 = 2π / λ0; pol = Symbol(sp["pol"]); n = sp["map_n"]
    R = get(sp, "b", sp["a"])
    L = max(2.5R, 0.6λ0 / sqrt(sp["eps_b"]))
    xs = collect(range(-L, L, length = n))
    function one(cloak)
        if cloak && sp["kind"] == "to_reduced"
            # outside-only map from the exact c_n (interior of the graded shell masked)
            ψ = zeros(ComplexF64, n, n); ψs = zeros(ComplexF64, n, n)
            kb = k0
            N = length(c0.c) - 1
            for j in 1:n, i in 1:n
                r = hypot(xs[i], xs[j]); φ = atan(xs[j], xs[i])
                if r <= R
                    ψ[i, j] = NaN; ψs[i, j] = NaN; continue
                end
                J = CK.besselj_seq(N + 1, kb * r); H = CK.hankel1_seq(N + 1, kb * r)
                s = 0.0im; t = 0.0im
                for m in -N:N
                    am = abs(m); sg = m < 0 && isodd(am) ? -1 : 1
                    e = CK.ipow(m) * cis(m * φ) * sg
                    t += e * J[am+1]; s += e * c0.c[am+1] * H[am+1]
                end
                ψ[i, j] = t + s; ψs[i, j] = s
            end
            return abs.(ψ), abs.(ψs)
        end
        ly = ck_layers(sp, λ0, cloak)
        tot = CK.cyl_field(k0, ly, pol, xs, xs; eps_b = sp["eps_b"])
        sca = CK.cyl_field(k0, ly, pol, xs, xs; eps_b = sp["eps_b"], scattered = true)
        if pol === :TM
            A = abs.(tot[1]); S = abs.(sca[1])
        else
            A = sqrt.(abs2.(tot[2]) .+ abs2.(tot[3])); S = sqrt.(abs2.(sca[2]) .+ abs2.(sca[3]))
        end
        # inside the object the "scattered" map shows the total field minus the incident one is not defined: mask
        for j in 1:n, i in 1:n
            hypot(xs[i], xs[j]) <= ly[end].r && (S[i, j] = NaN)
            ly[1].eps === :pec && hypot(xs[i], xs[j]) <= ly[1].r && (A[i, j] = NaN)
        end
        A, S
    end
    rs = tmap([false, true]) do cl
        one(cl)
    end
    flat(M) = [isfinite(v) ? Float32(round(v, sigdigits = 4)) : nothing for v in vec(M)]   # row-major: x fastest, y rows
    Dict("x_um" => [xs[1], xs[end]], "n" => n, "radii_um" => vcat([sp["a"]], haskey(sp, "b") ? [sp["b"]] : Float64[]),
         "quantity" => pol === :TM ? "|Ez|" : "|E| (in-plane)",
         "bare_total" => flat(rs[1][1]), "bare_scat" => flat(rs[1][2]), "cloak_total" => flat(rs[2][1]), "cloak_scat" => flat(rs[2][2]),
         "scat_max_bare" => maximum(filter(isfinite, rs[1][2])), "scat_max_cloak" => maximum(filter(isfinite, rs[2][2])))
end

# ---------------------------------------------------------------- optimisation
"Golden-section minimisation of f on [lo, hi] after a coarse scan (robust to the multi-modal σ(b) curves)."
function ck_minimize(f, lo, hi; nscan = 81, tol = 1e-7)
    xs = collect(range(lo, hi, length = nscan))
    vs = tmap(f, xs)
    i = argmin(vs)
    a = xs[max(1, i - 1)]; b = xs[min(nscan, i + 1)]
    g = (sqrt(5) - 1) / 2
    c = b - g * (b - a); d = a + g * (b - a); fc = f(c); fd = f(d)
    while abs(b - a) > tol * max(abs(a), abs(b), 1e-12)
        if fc < fd
            b = d; d = c; fd = fc; c = b - g * (b - a); fc = f(c)
        else
            a = c; c = d; fc = fd; d = a + g * (b - a); fd = f(d)
        end
    end
    x = (a + b) / 2
    x, f(x)
end

function ck_design(sp, goal)
    λ0 = sp["lambda_um"]; lo, hi = sp["band"]
    kind = sp["kind"]
    kind in ("shell", "mantle") || throw(ApiError(400, "design optimises kind = shell (outer radius) or mantle (X_s)"))
    qs = ck_qs(sp)
    λb = goal == "band" ? collect(range(lo, hi, length = 21)) : [λ0]
    objective(s) = begin
        v = 0.0
        for λ in λb
            v += ck_eval(s, λ, true).sca / ck_eval(s, λ, false).sca
        end
        v / length(λb)
    end
    if kind == "shell"
        a = sp["a"]
        x, v = ck_minimize(r -> objective(merge(sp, Dict("b" => r))), a * 1.001, a * 3.0)
        param = Dict("name" => "shell outer radius", "key" => "shell.radius_um", "value" => x, "unit" => "µm",
                     "qs" => get(qs, "radius_um", nothing), "thickness_um" => x - a, "gamma" => a / x)
        sp2 = merge(sp, Dict("b" => x))
    else
        X0 = get(qs, "X_ohm", 100.0)
        X0 = isfinite(X0) && X0 != 0 ? X0 : 100.0
        # search on a log scale around the quasi-static value, both signs if needed
        f(u) = objective(merge(sp, Dict("X" => sign(X0) * exp(u))))
        u, v = ck_minimize(f, log(abs(X0)) - 3, log(abs(X0)) + 3; nscan = 121)
        x = sign(X0) * exp(u)
        param = Dict("name" => "mantle reactance X_s (at λ0)", "key" => "mantle.X_ohm", "value" => x, "unit" => "Ω", "qs" => qs["X_ohm"])
        sp2 = merge(sp, Dict("X" => x))
    end
    r = ck_solve(sp2)
    merge(r, Dict("design" => merge(param, Dict("goal" => goal, "objective" => v,
                                                  "objective_dB" => -10log10(v), "band_um" => goal == "band" ? [lo, hi] : [λ0, λ0]))))
end

# ---------------------------------------------------------------- presets (the worked designs of the guide)
const CK_PRESETS = [
    Dict("id" => "ag_tm", "label" => "Ag-shell cloak of an ε = 4 rod (λ0 = 500 nm, D = λ/5, E along axis)",
         "spec" => Dict("geometry" => "cylinder", "pol" => "TM", "kind" => "shell", "lambda_um" => 0.5, "band" => [0.4, 0.7], "npts" => 151,
                        "core" => Dict("eps" => [4.0, 0.0], "radius_um" => 0.05), "shell" => Dict("material" => "Ag", "radius_um" => 0.0615))),
    Dict("id" => "mantle_mw", "label" => "Mantle cloak of an ε = 3 rod (3 GHz, D = λ/5, E along axis, inductive sheet)",
         "spec" => Dict("geometry" => "cylinder", "pol" => "TM", "kind" => "mantle", "lambda_um" => 99930.8, "band" => [79944.6, 119916.9], "npts" => 121,
                        "core" => Dict("eps" => [3.0, 0.0], "radius_um" => 9993.08),
                        "mantle" => Dict("radius_um" => 11000.0, "X_ohm" => 487.0, "R_ohm" => 0.0, "dispersion" => "inductive"))),
    Dict("id" => "ae_sphere", "label" => "Alù & Engheta 2005, Fig. 8: ε = 10 sphere of radius λ0/5 with an ε = 0.1 cover (a_c = 1.12 a)",
         "spec" => Dict("geometry" => "sphere", "kind" => "shell", "lambda_um" => 1.0, "band" => [0.8, 1.25], "npts" => 91,
                        "core" => Dict("eps" => [10.0, 0.0], "radius_um" => 0.2), "shell" => Dict("material" => Dict("eps" => [0.1, 0.0]), "radius_um" => 0.224))),
    Dict("id" => "to_cummer", "label" => "Reduced TO cloak, Cummer et al. 2006 (2 GHz, PEC Ø 0.2 m, cloak Ø 0.4 m)",
         "spec" => Dict("geometry" => "cylinder", "pol" => "TM", "kind" => "to_reduced", "lambda_um" => 149896.229, "band" => [119916.98, 179875.47], "npts" => 61,
                        "core" => Dict("eps" => "pec", "radius_um" => 100000.0), "to" => Dict("R2_um" => 200000.0, "loss_tan" => 0.0))),
]

route!("GET", "/api/cloak/presets", q -> Dict("presets" => CK_PRESETS))
route!("POST", "/api/cloak/solve", function (q, b)
    sp = ck_spec(b)
    t0 = time()
    r = physics(() -> ck_solve(sp))
    r["timing_s"] = time() - t0
    r
end)
route!("POST", "/api/cloak/design", function (q, b)
    sp = ck_spec(b)
    goal = getstr(b, "goal", "point"); goal in ("point", "band") || throw(ApiError(400, "goal must be point or band"))
    t0 = time()
    r = physics(() -> ck_design(sp, goal))
    r["timing_s"] = time() - t0
    r
end)
