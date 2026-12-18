# Vacuum QED page (planar Lifshitz / point-split Green function, src/vacuumqed.jl = VQ): routes /api/vacuum/*.
#   GET  /api/vacuum/cases                         canonical geometries + the material keys understood here
#   POST /api/vacuum/geometry {case | geometry | structure, upper, a}   resolved stack description (what will be computed)
#   POST /api/vacuum/profile  {..., nz, T_K, quad} ρ(z), P_zz, P_xx, P_yy, T(k,k) tangential (test) and normal (information),
#                                                  3ρ − P, flags of VQ.vacuum_invariants; Brown–Maclay / Boyer checks
#   POST /api/vacuum/pressure {..., amin, amax, n, T_K, k_N_m, area_um2, g0_um}   Lifshitz pressure vs gap, pull-in
#   POST /api/vacuum/torque   {a, phonons, angles}  Casimir energy / torque between twisted X-cut LN half-spaces
# Units: VQ works in µm and ħ = c = 1; stresses × VQ.HBARC_J_UM4 -> J/m³ = Pa; energies per area × HBARC_J_UM4·1e-6 -> J/m².
# Geometry JSON: {"lower": {"layers": [{"m": KEY, "t": µm}], "back": KEY}, "upper": same | null, "a": µm}
# Material KEY: "PEC" "PMC" "vacuum" "SiO2" "Si" "Au" "Au-plasma" "plasma:<ωp eV>" "eps:<value>" "SiN" "TiO2"
#               "LN-x[:φc°]" "LN-z" with optional suffix "/uv" (no phonons) or "/legacy" (non-interlaced TO/LO product)
#               (LN default = UV Sellmeier + Barker–Loudon damped oscillators, the corrected passive model).

const VAC_SI = VQ.HBARC_J_UM4
const VAC_CASES = [
    Dict("id" => "pec_pec", "label" => "PEC | gap | PEC (Brown–Maclay)", "geometry" => Dict("lower" => Dict("layers" => [], "back" => "PEC"), "upper" => Dict("layers" => [], "back" => "PEC"), "a" => 0.1)),
    Dict("id" => "pec_pmc", "label" => "PEC | gap | PMC (Boyer, −7/8)", "geometry" => Dict("lower" => Dict("layers" => [], "back" => "PEC"), "upper" => Dict("layers" => [], "back" => "PMC"), "a" => 0.1)),
    Dict("id" => "ln_ln", "label" => "LN X-cut | gap | LN X-cut", "geometry" => Dict("lower" => Dict("layers" => [], "back" => "LN-x:90"), "upper" => Dict("layers" => [], "back" => "LN-x:90"), "a" => 0.1)),
    Dict("id" => "au_au", "label" => "Au | gap | Au (Drude)", "geometry" => Dict("lower" => Dict("layers" => [], "back" => "Au"), "upper" => Dict("layers" => [], "back" => "Au"), "a" => 0.1)),
    Dict("id" => "lnfilm_au", "label" => "LN 0.3 µm on SiO2 | gap | Au mirror", "geometry" => Dict("lower" => Dict("layers" => [Dict("m" => "LN-x:90", "t" => 0.3)], "back" => "SiO2"), "upper" => Dict("layers" => [], "back" => "Au"), "a" => 0.2)),
    Dict("id" => "plasma", "label" => "plasma ωp a = 100 | gap | plasma (Sopova–Ford)", "geometry" => Dict("lower" => Dict("layers" => [], "back" => "plasma-k:1000"), "upper" => Dict("layers" => [], "back" => "plasma-k:1000"), "a" => 0.1))]

"Medium from a material key (see header)."
function vac_medium(key::AbstractString; frac = 1.0)
    k = strip(String(key)); base, mod = occursin('/', k) ? split(k, '/'; limit = 2) : (k, "")
    ph = mod == "uv" ? false : mod == "legacy" ? :legacy : true
    m = if base == "PEC"; VQ.PEC()
    elseif base == "PMC"; VQ.PMC()
    elseif base in ("vacuum", "air"); VQ.nondispersive(1.0)
    elseif base == "SiO2"; VQ.Iso(VQ.sio2_eps, "SiO2")
    elseif base == "Si"; VQ.Iso(VQ.si_eps, "Si")
    elseif base == "Au"; VQ.au_drude()
    elseif base == "Au-plasma"; VQ.plasma(VQ.ev2k(9.0))
    elseif startswith(base, "plasma-k:"); VQ.plasma(parse(Float64, base[10:end]))           # ωp in µm⁻¹
    elseif startswith(base, "plasma:"); VQ.plasma(VQ.ev2k(parse(Float64, base[8:end])))     # ωp in eV
    elseif startswith(base, "eps:"); VQ.nondispersive(parse(Float64, base[5:end]))
    elseif base == "SiN"; VQ.Iso(ξ -> 1 + 3.0249 / (1 + (ξ * 0.1353406 / 2π)^2) + 40314 / (1 + (ξ * 1239.842 / 2π)^2), "SiN (Luke)")
    elseif base == "TiO2"; VQ.Iso(ξ -> 2.873 + 3.040 / (1 + (ξ * sqrt(0.0803) / 2π)^2), "TiO2 (DeVore, single pole)")
    elseif startswith(base, "LN-z"); VQ.LN_medium(:z; phonons = ph)
    elseif startswith(base, "LN-x")
        φc = occursin(':', base) ? deg2rad(parse(Float64, split(base, ':')[2])) : π / 2
        VQ.LN_medium(:x; φc, phonons = ph)
    else
        throw(ApiError(400, "unknown vacuum material key \"$(key)\""))
    end
    frac >= 1 && return m
    (m isa VQ.PEC || m isa VQ.PMC) && throw(ApiError(400, "cannot volume-average a perfect conductor"))
    m isa VQ.Uniaxial && return VQ.Uniaxial(ξ -> frac * m.εo(ξ) + 1 - frac, ξ -> frac * m.εe(ξ) + 1 - frac, m.axis, m.φc, m.name * "×$(round(frac, digits = 3))")
    VQ.Iso(ξ -> frac * m.ε(ξ) + 1 - frac, m.name * "×$(round(frac, digits = 3))")
end
function vac_side(d)
    d === nothing && return nothing
    VQ.Side(Tuple{VQ.Medium,Float64}[(vac_medium(string(l["m"]); frac = Float64(get(l, "frac", 1.0))), Float64(l["t"])) for l in get(d, "layers", Any[])],
            vac_medium(string(get(d, "back", "vacuum"))))
end

"Structure document -> lower side of a planar vacuum problem (Ω above the superstrate side).  Patterned layers are replaced by a volume-average (Wiener) film."
function vac_from_structure(s)
    notes = String[]
    sup = lowercase(string(get(s, "superstrate", "air")))
    sup in ("air", "vacuum") || push!(notes, "superstrate is $(sup), not vacuum: Ω is taken as vacuum anyway")
    cax = lowercase(string(get(get(s, "crystal", Dict()), "c_axis", "y")))
    function key(m)
        m isa AbstractDict && return haskey(m, "n") ? "eps:$(Float64(m["n"])^2)" : "eps:$(Float64(m["eps"][1]))"
        n = lowercase(string(m))
        n in ("linbo3", "ln") && return cax == "z" ? "LN-z" : cax == "x" ? "LN-x:0" : "LN-x:90"
        n in ("air", "vacuum") && return "vacuum"
        n == "sio2" && return "SiO2"; n == "si" && return "Si"; n == "au" && return "Au"; n == "sin" && return "SiN"
        n == "tio2" && return "TiO2"
        push!(notes, "material $(m) has no imaginary-axis model here: treated as ε = 4"); "eps:4"
    end
    p = get(s, "pattern", Dict()); pt = string(get(p, "type", "none"))
    P = get(p, "period_um", [1.0, 1.0]); Λx = Float64(P[1]); Λy = Float64(length(P) > 1 ? P[2] : P[1])
    f = if pt == "grating"; Float64(get(p, "fill", 0.5))
    elseif pt == "dimer_grating"; Float64(get(p, "fill", 0.7)) * (2 - Float64(get(p, "alpha", 0.15))) / 2
    elseif pt in ("pillar_array", "nanodisk_array", "metalens")
        w = Float64(get(p, "w_um", 0.4)); d = pt == "nanodisk_array" ? w : Float64(get(p, "d_um", w))
        circ = pt == "nanodisk_array" || string(get(p, "shape", "square")) in ("circle", "ellipse")
        (circ ? π / 4 : 1.0) * w * d / (Λx * Λy)
    else; 1.0 end
    layers = Any[]; done = false
    for L in get(s, "layers", Any[])
        t = Float64(L["thickness_um"]); k = key(L["material"])
        if !done && get(L, "patterned", false) && f < 1
            done = true; e = clamp(Float64(get(p, "etch_um", t)), 0, t)
            e > 0 && push!(layers, Dict("m" => k, "t" => e, "frac" => f))
            t - e > 1e-9 && push!(layers, Dict("m" => k, "t" => t - e))
            push!(notes, "patterned layer ($(pt)) replaced by a volume-average film, LN fraction $(round(f, digits = 3)) (planar engine; the Invariants page does the real unit cell)")
        else
            push!(layers, Dict("m" => k, "t" => t))
        end
    end
    Dict("layers" => layers, "back" => key(get(s, "substrate", "SiO2"))), notes
end

"Resolve the request into (geometry JSON, Planar, label, notes)."
function vac_geometry(b)
    notes = String[]
    case = getstr(b, "case", "")
    bd = something(b, Dict{String,Any}())
    (!isempty(case) && case != "structure") || haskey(bd, "geometry") || haskey(bd, "structure") ||
        throw(ApiError(400, "request needs \"case\", \"geometry\" or \"structure\" (null = the default structure)"))
    g = if !isempty(case) && case != "structure"
        c = findfirst(x -> x["id"] == case, VAC_CASES); c === nothing && throw(ApiError(400, "unknown case $(case)"))
        deepcopy(VAC_CASES[c]["geometry"])
    elseif haskey(something(b, Dict()), "geometry")
        b["geometry"]
    else
        s = sp_req_structure(b)
        low, nt = sp_guard(() -> vac_from_structure(s), "structure"); append!(notes, nt)
        up = getstr(b, "upper", "none")
        Dict("lower" => low, "upper" => up == "none" ? nothing : up == "mirror" ? low : Dict("layers" => [], "back" => up), "a" => getnum(b, "a", 0.1; lo = 1e-3, hi = 100))
    end
    haskey(something(b, Dict()), "a") && (g["a"] = getnum(b, "a", 0.1; lo = 1e-3, hi = 100))
    g isa AbstractDict || throw(ApiError(400, "geometry must be an object"))
    lower, upper = sp_guard(() -> (vac_side(g["lower"]), vac_side(get(g, "upper", nothing))), "geometry")
    geom = upper === nothing ? VQ.Planar(lower) : VQ.Planar(lower, upper, sp_guard(() -> Float64(g["a"]), "gap a"))
    g, geom, notes
end
function vac_quad(b, geom)
    q = getstr(b, "quad", "fast")
    VQ.isotropic(geom) && return VQ.Quad()
    q == "accurate" ? VQ.Quad(h = 0.05, tmax = 3.6, nθ = 48, nφ = 24) : VQ.Quad(h = 0.1, tmax = 3.4, nθ = 24, nφ = 8)
end
vac_T(b) = (TK = getnum(b, "T_K", 0.0; lo = 0, hi = 2000); TK > 0 ? VQ.kelvin2k(TK) : 0.0)
function vac_tmap(f, xs)
    v = collect(xs); out = Vector{Any}(undef, length(v))
    Threads.@threads :dynamic for i in eachindex(v); out[i] = f(v[i]); end
    out
end

function vac_profile(b)
    g, geom, notes = vac_geometry(b)
    nz = getint(b, "nz", 15; lo = 2, hi = 60)
    T = vac_T(b); quad = vac_quad(b, geom); bb = get(something(b, Dict()), "blackbody", false) === true
    half = geom.upper === nothing
    a = geom.a
    zs = half ? exp10.(range(log10(getnum(b, "zmin", 0.02; lo = 1e-4, hi = 100)), log10(getnum(b, "zmax", 0.5; lo = 1e-3, hi = 1000)), length = nz)) :
                collect(range(0.08a, 0.92a, length = nz))
    t = @elapsed res = vac_tmap(z -> VQ.vacuum_invariants(geom, z; quad, T, blackbody_part = bb), zs)
    S = VAC_SI
    ρ = [r.ρ * S for r in res]; P = [r.P * S for r in res]
    T0z = [r.T0i[3] * S for r in res]
    out = Dict{String,Any}("z" => zs, "rho" => ρ, "P" => P, "P1" => [r.P1 * S for r in res], "P2" => [r.P2 * S for r in res],
        "Tkk_tan_min" => [minimum(r.Tkk) * S for r in res], "Tkk_tan" => [collect(r.Tkk) .* S for r in res],
        "Tkk_normal_plus" => ρ .+ P .- 2 .* T0z, "Tkk_normal_minus" => ρ .+ P .+ 2 .* T0z,
        "three_rho_minus_P" => [r.three_rho_minus_P * S for r in res], "dPdz" => [r.dPdz * S for r in res],
        "T0i_max" => [maximum(abs, r.T0i) * S for r in res],
        "flags" => [Dict(string(k) => getfield(r.flags, k) for k in keys(r.flags)) for r in res],
        "half_space" => half, "a" => half ? nothing : a, "geometry" => g, "notes" => notes, "seconds" => t, "T_um" => T,
        "units" => "J/m³ (= Pa)")
    # analytic checks
    if !half
        ρBM = -π^2 / (720a^4) * S; PBM = -π^2 / (240a^4) * S
        out["brown_maclay"] = Dict("rho" => ρBM, "P" => PBM, "P1" => -ρBM)
        lo, up = g["lower"]["back"], g["upper"]["back"]
        if isempty(g["lower"]["layers"]) && isempty(g["upper"]["layers"]) && T == 0
            if lo == "PEC" && up == "PEC"
                out["check"] = Dict("kind" => "Brown–Maclay", "rho_relerr" => maximum(abs.(ρ ./ ρBM .- 1)), "P_relerr" => maximum(abs.(P ./ PBM .- 1)),
                                    "normal_Tkk_over_4rho" => maximum(abs.(out["Tkk_normal_plus"] ./ (4 .* ρ) .- 1)),
                                    "normal_Tkk" => out["Tkk_normal_plus"][1])
            elseif Set([lo, up]) == Set(["PEC", "PMC"])
                out["check"] = Dict("kind" => "Boyer", "rho_ratio" => ρ[1] / ρBM, "P_ratio" => P[1] / PBM, "target" => -7 / 8,
                                    "relerr" => max(abs(ρ[1] / ρBM + 7 / 8), abs(P[1] / PBM + 7 / 8)) / (7 / 8))
            end
        end
    end
    out
end

"Power-law interpolation of |P| on a log grid."
function vac_interp(gs, Ps, x)
    lg = log.(gs); lp = log.(abs.(Ps))
    x <= gs[1] && return -exp(lp[1] + (lp[2] - lp[1]) / (lg[2] - lg[1]) * (log(x) - lg[1]))
    x >= gs[end] && return -exp(lp[end] + (lp[end] - lp[end-1]) / (lg[end] - lg[end-1]) * (log(x) - lg[end]))
    k = searchsortedlast(gs, x)
    sign(Ps[k]) * exp(lp[k] + (lp[k+1] - lp[k]) / (lg[k+1] - lg[k]) * (log(x) - lg[k]))
end
function vac_pressure(b)
    g, geom0, notes = vac_geometry(merge(something(b, Dict{String,Any}()), Dict{String,Any}("a" => 0.1)))
    geom0.upper === nothing && throw(ApiError(400, "pressure needs a gap: choose an upper body"))
    amin = getnum(b, "amin", 0.02; lo = 1e-3, hi = 100); amax = getnum(b, "amax", 2.0; lo = amin * 1.01, hi = 1000)
    n = getint(b, "n", 16; lo = 3, hi = 60); T = vac_T(b)
    gs = exp10.(range(log10(amin), log10(amax), length = n))
    quad = vac_quad(b, geom0)
    t = @elapsed P = vac_tmap(a -> VQ.casimir_pressure(VQ.Planar(geom0.lower, geom0.upper, a); quad, T) * VAC_SI, gs)
    P = Float64.(P); Pid = [-π^2 / (240a^4) * VAC_SI for a in gs]
    out = Dict{String,Any}("gap" => gs, "P" => P, "P_PEC" => Pid, "eta" => P ./ Pid, "seconds" => t, "notes" => notes, "geometry" => g)
    # pull-in of a plate of area A on a spring k at rest gap g0 (attractive P < 0)
    k = getnum(b, "k_N_m", 1.0; lo = 0, hi = 1e12); A = getnum(b, "area_um2", 1e4; lo = 0, hi = 1e12) * 1e-12
    g0 = getnum(b, "g0_um", 0.2; lo = amin, hi = amax)
    if k > 0 && all(<(0), P)
        xs = exp10.(range(log10(amin), log10(amax), length = 1500))
        F = [A * abs(vac_interp(gs, P, x)) for x in xs]               # N
        h = xs .+ F ./ k .* 1e6                                       # rest gap (µm) that has equilibrium at x
        dh = diff(h)
        i = findfirst(>(0), dh)                                      # h decreases below the pull-in point, increases above
        gstar = i === nothing ? nothing : xs[i]; g0star = i === nothing ? nothing : h[i]
        eq = nothing
        if g0star !== nothing && g0 > g0star
            j = findlast(x -> x <= g0, h[i:end]); eq = j === nothing ? nothing : xs[i+j-1]
        end
        out["pullin"] = Dict("k_N_m" => k, "area_m2" => A, "g0_um" => g0, "pullin_gap_um" => gstar, "critical_rest_gap_um" => g0star,
                             "equilibrium_gap_um" => eq, "collapses" => g0star !== nothing && g0 <= g0star,
                             "rule" => "rest gap g0 = g + A|P(g)|/k; stable while A|dP/dg| < k; pull-in at A|dP/dg| = k (for a pure g⁻⁴ law g* = 4/5 g0*)",
                             "curve_g" => xs[1:10:end], "curve_g0" => h[1:10:end])
    end
    out
end

"Twisted X-cut LN half-spaces: E(θ) − E(0) and torque −dE/dθ."
function vac_torque(b)
    (b isa AbstractDict && haskey(b, "a")) || throw(ApiError(400, "torque needs the gap \"a\" (µm)"))
    a = getnum(b, "a", 0.1; lo = 0.01, hi = 10)
    ph = getstr(b, "phonons", "barker"); phk = ph == "uv" ? false : ph == "legacy" ? :legacy : true
    nang = getint(b, "n_angles", 7; lo = 3, hi = 19)
    θs = collect(range(0, π / 2, length = nang))
    q = VQ.Quad(h = 0.1, tmax = 3.4, nθ = 24, nφ = 16)
    low = VQ.Side(VQ.LN_medium(:x; φc = 0.0, phonons = phk))
    t = @elapsed E = vac_tmap(θ -> VQ.lifshitz_energy(VQ.Planar(low, VQ.Side(VQ.LN_medium(:x; φc = θ, phonons = phk)), a); quad = q), θs)
    E = Float64.(E) .* VAC_SI .* 1e-6                                 # J/m²
    dE = E .- E[1]
    s2 = sin.(θs) .^ 2
    A = sum(dE .* s2) / sum(s2 .^ 2)
    resid = maximum(abs.(dE .- A .* s2)) / max(abs(A), 1e-300)
    Dict("theta_deg" => rad2deg.(θs), "E" => E, "dE" => dE, "fit_dE90" => A, "fit_resid" => resid,
         "torque" => -A .* sin.(2θs), "torque45" => -A, "a" => a, "phonons" => ph, "seconds" => t,
         "torque_on_1um2_45" => -A * 1e-12,
         "notes" => ["E(θ) fitted to E(0) + ΔE sin²θ; torque per area τ(θ) = −dE/dθ = −ΔE sin 2θ (N·m/m²); negative = toward alignment",
                     "reference (results/vacuumqed/torque.txt): |τ(45°)| ≈ 1.5e-10 N m/m² at 50 nm, 2.4e-11 at 100 nm, 4.3e-13 at 500 nm",
                     ph == "legacy" ? "legacy TO/LO product is NOT passive (check_material flags it); shown for comparison only" : ""])
end

route!("GET", "/api/vacuum/cases", q -> Dict("cases" => VAC_CASES, "materials" => ["PEC", "PMC", "vacuum", "SiO2", "Si", "Au", "Au-plasma", "plasma:<ωp eV>",
    "eps:<ε>", "SiN", "TiO2", "LN-x:<φc deg>", "LN-z", "LN-x:90/uv", "LN-x:90/legacy"]))
route!("POST", "/api/vacuum/geometry", (q, b) -> (r = vac_geometry(b); Dict("geometry" => r[1], "notes" => r[3], "half_space" => r[2].upper === nothing,
    "isotropic" => VQ.isotropic(r[2]))))
route!("POST", "/api/vacuum/profile", (q, b) -> vac_profile(b))
route!("POST", "/api/vacuum/pressure", (q, b) -> vac_pressure(b))
route!("POST", "/api/vacuum/torque", (q, b) -> vac_torque(b))
warmup!(() -> vac_profile(Dict("case" => "pec_pec", "nz" => 2)))
