# EUV multilayer-mirror designer (page 'euv', static/views/euv.js; guide chapter static/guide/03_euv_mirror.md).
#
# Physics (module EUVML below, no dependencies beyond LinearAlgebra / Random):
#  * Optical constants from the Henke / CXRO atomic scattering factors f1, f2 (gui/data/euv/*.nff, see the README there):
#        n = 1 − δ + iβ,   δ + ... = (r_e λ² / 2π) Σ_a n_a (f1_a, f2_a),   n_a = ρ N_A x_a / M (atoms per nm³)
#    (independent-atom approximation: no chemical / solid-state effects, no edge fine structure; e^{-iωt}, β > 0 absorbs).
#    f1, f2 are interpolated linearly in log E (f2 log-log); density ρ in g/cm³ (1 cm³ = 1e21 nm³).
#  * Planar multilayer reflectance for s (E_y) and p (H_y) by Parratt recursion; independently by 2×2 amplitude transfer
#    matrices (same rough interface model) and, for sharp interfaces, by the Abelès characteristic (E_t, H_t) matrix.
#    Interface roughness / interdiffusion σ: Névot–Croce r̃ = r exp(−2 k_z,a k_z,b σ²) (default) or Debye–Waller
#    r̃ = r exp(−2 k_z,a² σ²); transmission factor exp((k_z,a − k_z,b)² σ²/2) (Vidal & Vincent 1984). Roughness is a
#    specular-loss model only: diffuse scattering is not computed, so with σ > 0 the "absorbed" 1 − R − T includes it.
#  * Fields: |E|²(z) through the stack from the Parratt amplitudes (both polarisations; p has E_x and E_z), per-layer
#    absorption A_j = k0 Im ε_j ∫|E|² dz / cos θ (sharp interfaces) with R + T + ΣA_j = 1 as a check.
#  * Semi-infinite periodic stack: Bloch eigenvector of the period transfer matrix (R_∞, the N → ∞ limit).
#  * Modified Bragg law with refraction: m λ = 2 d cos θ sqrt(1 − 2 δ̄ / cos² θ), δ̄ = Σ (d_j/d) δ_j.
#  * Optimiser: grid + Nelder–Mead on (d, Γ = d_absorber / d) for the peak R at λ0 and the AOI.
# Units: nm, degrees.  Ambient vacuum.  Stack document (JSON, top -> bottom):
#   {"lambda_nm": 13.5, "theta_deg": 6, "pol": "u"|"s"|"p", "sigma_nm": 0.0, "roughness": "nc"|"dw",
#    "cap":    [{"material": "Ru", "d_nm": 2.0, "sigma_nm": 0.3?}, ...],
#    "period": [{"material": "Si", "d_nm": 4.14, "role": "spacer"}, {"material": "Mo", "d_nm": 2.76, "role": "absorber"}],
#    "N": 40, "substrate": "SiO2", "materials": {"aMoS2": {"formula": "MoS2", "density": 4.5}}}
# material = a library name, or {"formula", "density"} or {"n": [re, im]} inline.  "sigma_nm" of a layer is the roughness
# of the interface at its TOP; layers without one use the stack's "sigma_nm".
#
# Routes:
#   GET  /api/euv/materials?lambda_nm=13.5      library + δ, β at λ (+ CXRO reference values where tabulated)
#   POST /api/euv/constants {materials, lmin, lmax, n}   δ(λ), β(λ)
#   GET  /api/euv/presets                        reference and MoS2 designs of the guide
#   POST /api/euv/reflect {stack, ...scan opts}  R/T/A, R(λ), R(θ), FWHM, angular acceptance, |E|²(z), R(N), R_∞, checks
#   POST /api/euv/optimize {stack, Nopt?}        best d, Γ (peak R at λ0, θ0)
#   POST /api/euv/sensitivity {stack}            R vs σ, period error, Γ, random thickness errors (Monte Carlo, fixed seed)
#   POST /api/euv/compare {stacks: [...]}        metrics table of several designs
#   POST /api/euv/fdtd_params {stack}            job parameters for the independent FDTD check (solver euv_ml_fdtd)

module EUVML
using LinearAlgebra, Random

const R_E = 2.8179403262e-6          # classical electron radius (nm), CODATA 2018
const N_A = 6.02214076e23            # 1/mol
const HC_EVNM = 1239.841984          # h c (eV nm)
# standard atomic weights (IUPAC 2021, abridged)
const MASS = Dict("H" => 1.008, "Be" => 9.0122, "B" => 10.81, "C" => 12.011, "N" => 14.007, "O" => 15.999, "S" => 32.06,
                  "Si" => 28.085, "Y" => 88.906, "Zr" => 91.224, "Nb" => 92.906, "Mo" => 95.95, "Ru" => 101.07,
                  "Rh" => 102.906, "La" => 138.905, "Ta" => 180.948, "W" => 183.84, "Pt" => 195.084)
const DATA_DIR = Ref("")

struct ASF
    E::Vector{Float64}; f1::Vector{Float64}; f2::Vector{Float64}
end
const ASF_CACHE = Dict{String,ASF}()
const ASF_LOCK = ReentrantLock()

"Read a CXRO .nff table (E(eV) f1 f2; header / comment lines and f1 = -9999 rows skipped)."
function load_nff(path)
    E = Float64[]; f1 = Float64[]; f2 = Float64[]
    for ln in eachline(path)
        p = split(strip(ln))
        length(p) >= 3 || continue
        v = tryparse.(Float64, p[1:3])
        any(isnothing, v) && continue
        v[2] < -9000 && continue
        push!(E, v[1]); push!(f1, v[2]); push!(f2, v[3])
    end
    o = sortperm(E)
    ASF(E[o], f1[o], f2[o])
end
function asf(el::AbstractString)
    lock(ASF_LOCK) do
        get!(ASF_CACHE, el) do
            p = joinpath(DATA_DIR[], lowercase(el) * ".nff")
            isfile(p) || throw(ArgumentError("no Henke table for element $(el) in gui/data/euv"))
            load_nff(p)
        end
    end
end
"f1, f2 of element `el` at photon energy E (eV)."
function f1f2(el::AbstractString, E::Real)
    a = asf(el)
    (a.E[1] <= E <= a.E[end]) || throw(ArgumentError("E = $(E) eV outside the Henke table of $(el) ($(a.E[1])–$(a.E[end]) eV)"))
    i = clamp(searchsortedlast(a.E, E), 1, length(a.E) - 1)
    t = (log(E) - log(a.E[i])) / (log(a.E[i+1]) - log(a.E[i]))
    f1 = a.f1[i] + t * (a.f1[i+1] - a.f1[i])
    f2 = (a.f2[i] > 0 && a.f2[i+1] > 0) ? exp(log(a.f2[i]) + t * (log(a.f2[i+1]) - log(a.f2[i]))) : a.f2[i] + t * (a.f2[i+1] - a.f2[i])
    f1, f2
end

"Parse a chemical formula like MoS2, B4C, Si3N4, Mo0.5Si0.5 -> [(element, count)]."
function parse_formula(f::AbstractString)
    out = Tuple{String,Float64}[]
    pos = 1
    for m in eachmatch(r"([A-Z][a-z]?)(\d*\.?\d*)", f)
        m.offset == pos || throw(ArgumentError("cannot parse formula $(f)"))
        el = String(m[1]); haskey(MASS, el) || throw(ArgumentError("element $(el) has no atomic mass / Henke table here"))
        x = isempty(m[2]) ? 1.0 : something(tryparse(Float64, m[2]), -1.0)
        x > 0 || throw(ArgumentError("bad count in formula $(f)"))
        push!(out, (el, x)); pos = m.offset + length(m.match)
    end
    (pos == length(f) + 1 && !isempty(out)) || throw(ArgumentError("cannot parse formula $(f)"))
    out
end

"Number density of formula units (per nm³) for density ρ (g/cm³)."
formula_density(comp, ρ) = ρ / sum(MASS[e] * x for (e, x) in comp) * N_A * 1e-21

"Complex index n = 1 − δ + iβ of a compound (formula, density g/cm³) at λ (nm) from the Henke f1, f2."
function index_henke(formula::AbstractString, ρ::Real, λ::Real)
    ρ > 0 || throw(ArgumentError("density must be > 0 (g/cm³), got $(ρ)"))
    λ > 0 || throw(ArgumentError("λ must be > 0"))
    comp = parse_formula(formula)
    nf = formula_density(comp, ρ)
    E = HC_EVNM / λ
    s1 = 0.0; s2 = 0.0
    for (e, x) in comp
        f1, f2 = f1f2(e, E)
        s1 += x * f1; s2 += x * f2
    end
    pre = R_E * λ^2 / (2π) * nf
    δ = pre * s1; β = pre * s2
    complex(1 - δ, β)
end

# ---------------------------------------------------------------- material library
# (name, formula, density g/cm³, note).  Densities: bulk handbook values (CRC), as used by CXRO.
const LIBRARY = [
    ("Mo", "Mo", 10.22, "bulk Mo; sputtered films ≈ 10.0–10.2"),
    ("Si", "Si", 2.33, "crystalline Si; sputtered a-Si ≈ 2.2–2.3"),
    ("aSi", "Si", 2.20, "amorphous Si (sputtered, lower bound)"),
    ("MoS2", "MoS2", 5.06, "2H-MoS2 crystalline (5.06); sputtered amorphous MoSx is lower: see aMoS2"),
    ("aMoS2", "MoS2", 4.50, "amorphous / sputtered MoS2, nominal 4.5 g/cm³ (≈ 10 % below crystal; film-dependent)"),
    ("Ru", "Ru", 12.41, "bulk Ru (12.37–12.45 quoted)"),
    ("B4C", "B4C", 2.52, "boron carbide (diffusion barrier)"),
    ("C", "C", 2.20, "amorphous carbon (2.0–2.3)"),
    ("MoSi2", "MoSi2", 6.31, "molybdenum disilicide (Mo/Si interdiffusion layer)"),
    ("SiO2", "SiO2", 2.20, "fused silica / ULE-like substrate, native oxide"),
    ("Be", "Be", 1.848, "beryllium (Mo/Be mirrors near 11.3 nm)"),
    ("Nb", "Nb", 8.57, "niobium"),
    ("Y", "Y", 4.47, "yttrium"),
    ("Zr", "Zr", 6.51, "zirconium"),
    ("Rh", "Rh", 12.41, "rhodium"),
    ("La", "La", 6.15, "lanthanum"),
    ("Ta", "Ta", 16.65, "tantalum"),
    ("W", "W", 19.3, "tungsten"),
    ("Pt", "Pt", 21.45, "platinum"),
    ("S", "S", 2.07, "sulfur (α, orthorhombic)"),
    ("Si3N4", "Si3N4", 3.44, "silicon nitride"),
    ("RuO2", "RuO2", 6.97, "ruthenium dioxide (oxidised cap)"),
    ("MoO3", "MoO3", 4.69, "molybdenum trioxide (oxidised Mo)"),
]
const LIBMAP = Dict(l[1] => l for l in LIBRARY)

"Resolve a material spec (library name / {formula, density} / {n}) at λ. `extra` = stack-local definitions."
function material_n(spec, λ; extra = nothing)
    if spec isa AbstractString
        if extra !== nothing && haskey(extra, spec)
            return material_n(extra[spec], λ)
        end
        spec == "vacuum" && return 1.0 + 0.0im
        l = get(LIBMAP, spec, nothing)
        l === nothing && throw(ArgumentError("unknown material $(spec)"))
        return index_henke(l[2], l[3], λ)
    elseif spec isa AbstractDict
        if haskey(spec, "n")
            v = spec["n"]
            (v isa AbstractVector && length(v) == 2 && all(x -> x isa Real, v)) || throw(ArgumentError("n must be [re, im]"))
            v[2] >= 0 || throw(ArgumentError("Im n < 0 is gain (e^{-iωt} convention: β ≥ 0)"))
            return complex(Float64(v[1]), Float64(v[2]))
        end
        f = get(spec, "formula", nothing); ρ = get(spec, "density", nothing)
        (f isa AbstractString && ρ isa Real) || throw(ArgumentError("material needs a name, {formula, density} or {n}"))
        return index_henke(f, Float64(ρ), λ)
    end
    throw(ArgumentError("bad material spec $(repr(spec))"))
end

# ---------------------------------------------------------------- stack
"Resolved stack: media 1 = ambient, 2..L+1 layers, L+2 = substrate; σ[i] = roughness of interface i (media i | i+1)."
struct Stack
    n::Vector{ComplexF64}
    d::Vector{Float64}
    σ::Vector{Float64}
    name::Vector{String}
end
nlayers(s::Stack) = length(s.d)

kzof(n, k0, sθ) = (q = k0 * sqrt(complex(n^2 - sθ^2)); imag(q) < 0 || (imag(q) == 0 && real(q) < 0) ? -q : q)
qof(kz, n, pol) = pol === :s ? kz : kz / n^2
"Roughness factor of the reflection coefficient between media a and b."
function roughfac(model::Symbol, kza, kzb, σ)
    σ == 0 && return one(ComplexF64)
    model === :nc ? exp(-2 * kza * kzb * σ^2) : model === :dw ? exp(-2 * kza^2 * σ^2) :
        throw(ArgumentError("roughness model must be nc (Névot–Croce) or dw (Debye–Waller)"))
end
"Rough Fresnel coefficients (r̃_ab, t̃_ab) of interface i."
function fresnel(s::Stack, kz, q, i, model)
    r = (q[i] - q[i+1]) / (q[i] + q[i+1]); t = 2q[i] / (q[i] + q[i+1])
    σ = s.σ[i]
    σ == 0 && return r, t
    r * roughfac(model, kz[i], kz[i+1], σ), t * exp((kz[i] - kz[i+1])^2 * σ^2 / 2)
end

"Parratt recursion. Returns the reflection amplitude (E_y for s, H_y for p) and the ratios X[i] = a⁻/a⁺ at the top of each medium."
function parratt(s::Stack, λ, θ, pol::Symbol; model = :nc, Xbot = 0.0im)
    k0 = 2π / λ; sθ = sind(θ)
    kz = [kzof(n, k0, sθ) for n in s.n]
    q = [qof(kz[i], s.n[i], pol) for i in eachindex(s.n)]
    L = nlayers(s)
    X = Vector{ComplexF64}(undef, L + 2)
    X[L+2] = Xbot
    for i in L+1:-1:1
        r, _ = fresnel(s, kz, q, i, model)
        ρ = (r + X[i+1]) / (1 + r * X[i+1])           # ratio in medium i at its bottom
        X[i] = i == 1 ? ρ : ρ * exp(2im * kz[i] * s.d[i-1])
    end
    X[1], X, kz, q
end

"2×2 amplitude transfer matrix (independent of the recursion): r, t (field amplitudes), R, T."
function tmm(s::Stack, λ, θ, pol::Symbol; model = :nc)
    k0 = 2π / λ; sθ = sind(θ)
    kz = [kzof(n, k0, sθ) for n in s.n]
    q = [qof(kz[i], s.n[i], pol) for i in eachindex(s.n)]
    M = Matrix{ComplexF64}(I, 2, 2)
    L = nlayers(s)
    for i in 1:L+1
        r, t = fresnel(s, kz, q, i, model)
        M = M * ([1 r; r 1] ./ t)
        if i <= L
            φ = kz[i+1] * s.d[i]
            M = M * [exp(-im * φ) 0; 0 exp(im * φ)]
        end
    end
    r = M[2, 1] / M[1, 1]; t = 1 / M[1, 1]
    (r = r, t = t, R = abs2(r), T = real(q[end]) / real(q[1]) * abs2(t))
end

"Abelès characteristic matrix (sharp interfaces only): reflection amplitude of the same field quantity."
function abeles(s::Stack, λ, θ, pol::Symbol)
    k0 = 2π / λ; sθ = sind(θ)
    Y = [qof(kzof(n, k0, sθ), n, pol) for n in s.n]
    kz = [kzof(n, k0, sθ) for n in s.n]
    m = Matrix{ComplexF64}(I, 2, 2)
    for j in 1:nlayers(s)
        δ = kz[j+1] * s.d[j]; y = Y[j+1]
        m = m * [cos(δ) -im*sin(δ)/y; -im*y*sin(δ) cos(δ)]
    end
    y0 = Y[1]; ys = Y[end]
    num = y0 * m[1, 1] + y0 * ys * m[1, 2] - m[2, 1] - ys * m[2, 2]
    den = y0 * m[1, 1] + y0 * ys * m[1, 2] + m[2, 1] + ys * m[2, 2]
    num / den
end

"∫_0^d e^{c z} dz."
expint(c, d) = (x = c * d; abs(x) < 1e-8 ? d * (1 + x / 2) : (exp(x) - 1) / c)
"∫_0^d |a e^{ikz} + b e^{-ikz}|² dz."
function int_abs2(a, b, k, d)
    k1 = real(k); k2 = imag(k)
    real(abs2(a) * expint(-2k2, d) + abs2(b) * expint(2k2, d) + 2 * a * conj(b) * expint(2im * k1, d))
end

"""Down/up amplitudes (a⁺, a⁻) at the top of every medium (ambient: at the surface, a⁺ = 1), from the Parratt ratios.
Field quantity U = E_y (s) or H_y (p); incident |E| = 1."""
function amplitudes(s::Stack, λ, θ, pol::Symbol; model = :nc)
    r, X, kz, q = parratt(s, λ, θ, pol; model = model)
    L = nlayers(s)
    ap = Vector{ComplexF64}(undef, L + 2); am = similar(ap)
    ap[1] = 1; am[1] = r
    for i in 1:L+1
        abot = i == 1 ? ap[1] : ap[i] * exp(im * kz[i] * s.d[i-1])
        rr, t = fresnel(s, kz, q, i, model)
        ap[i+1] = t * abot / (1 + rr * X[i+1])
        am[i+1] = X[i+1] * ap[i+1]
    end
    ap, am, kz, q
end

"R, T, per-layer absorption (sharp-interface energy balance), for one polarisation."
function energy(s::Stack, λ, θ, pol::Symbol; model = :nc)
    k0 = 2π / λ; sθ = sind(θ)
    ap, am, kz, q = amplitudes(s, λ, θ, pol; model = model)
    L = nlayers(s)
    R = abs2(am[1])
    T = real(q[end]) / real(q[1]) * abs2(ap[end])
    A = zeros(L)
    for j in 1:L
        i = j + 1; ε = s.n[i]^2
        I = if pol === :s
            int_abs2(ap[i], am[i], kz[i], s.d[j])
        else
            abs2(kz[i] / (k0 * ε)) * int_abs2(ap[i], -am[i], kz[i], s.d[j]) +
                abs2(k0 * sθ / (k0 * ε)) * int_abs2(ap[i], am[i], kz[i], s.d[j])
        end
        A[j] = k0 * imag(ε) * I / real(kz[1] / k0)
    end
    (R = R, T = T, A = A)
end

"|E|²(z) samples (z = 0 at the top surface, z > 0 into the stack); z from -zabove to zmax."
function field_profile(s::Stack, λ, θ, pol::Symbol; model = :nc, zabove = 5.0, zmax = 80.0, npts = 1600)
    k0 = 2π / λ; sθ = sind(θ)
    ap, am, kz, q = amplitudes(s, λ, θ, pol; model = model)
    L = nlayers(s)
    tops = vcat(0.0, cumsum(s.d))                     # top of medium i+1 is tops[i]
    zs = collect(range(-zabove, zmax, length = npts))
    I = similar(zs)
    for (k, z) in enumerate(zs)
        i = z < 0 ? 1 : min(L + 2, searchsortedlast(tops, z) + 1)
        z0 = i == 1 ? 0.0 : tops[i-1]
        e⁺ = ap[i] * exp(im * kz[i] * (z - z0)); e⁻ = am[i] * exp(-im * kz[i] * (z - z0))
        I[k] = pol === :s ? abs2(e⁺ + e⁻) :
            (abs2(kz[i] / (k0 * s.n[i]^2)) * abs2(e⁺ - e⁻) + abs2(k0 * sθ / (k0 * s.n[i]^2)) * abs2(e⁺ + e⁻))
    end
    zs, I, tops
end

# ---------------------------------------------------------------- stack documents
getf(d, k, def) = (v = get(d, k, def); v isa Real ? Float64(v) : v === nothing ? def : throw(ArgumentError("$(k) must be a number")))
"Layer dicts (cap ++ N × period) from a stack document, with thickness overrides applied by `edit`."
function layer_list(doc)
    cap = get(doc, "cap", Any[]); per = get(doc, "period", Any[])
    (cap isa AbstractVector && per isa AbstractVector) || throw(ArgumentError("cap and period must be lists"))
    isempty(per) && throw(ArgumentError("period is empty"))
    N = get(doc, "N", 40)
    (N isa Real && isinteger(N) && 1 <= N <= 1000) || throw(ArgumentError("N must be an integer in 1..1000"))
    out = Any[]
    append!(out, cap)
    for _ in 1:Int(N); append!(out, per); end
    out
end

"Resolve a stack document at λ -> Stack. `sigma_override` sets every interface roughness."
function build(doc, λ; sigma_override = nothing, layers = nothing)
    extra = get(doc, "materials", nothing)
    extra === nothing || extra isa AbstractDict || throw(ArgumentError("materials must be an object"))
    σdef = getf(doc, "sigma_nm", 0.0)
    (0 <= σdef <= 5) || throw(ArgumentError("sigma_nm must be in [0, 5] nm"))
    ls = layers === nothing ? layer_list(doc) : layers
    cache = Dict{String,ComplexF64}()
    nof(m) = m isa AbstractString ? get!(() -> material_n(m, λ; extra = extra), cache, m) : material_n(m, λ; extra = extra)
    n = ComplexF64[1.0]; d = Float64[]; σ = Float64[]; nm = String["vacuum"]
    for l in ls
        l isa AbstractDict || throw(ArgumentError("each layer must be an object"))
        m = get(l, "material", nothing); m === nothing && throw(ArgumentError("layer without material"))
        t = getf(l, "d_nm", NaN)
        (isfinite(t) && 0 <= t <= 1000) || throw(ArgumentError("layer thickness d_nm must be in [0, 1000] nm"))
        sl = getf(l, "sigma_nm", σdef)
        (0 <= sl <= 5) || throw(ArgumentError("sigma_nm must be in [0, 5] nm"))
        push!(n, nof(m)); push!(d, t); push!(σ, sigma_override === nothing ? sl : sigma_override)
        push!(nm, m isa AbstractString ? m : get(m, "formula", "custom"))
    end
    sub = get(doc, "substrate", "SiO2")
    push!(n, nof(sub)); push!(nm, sub isa AbstractString ? sub : "custom")
    push!(σ, sigma_override === nothing ? getf(doc, "sigma_sub_nm", σdef) : sigma_override)
    Stack(n, d, σ, nm)
end

polsym(p) = p in ("s", :s) ? :s : p in ("p", :p) ? :p : p in ("u", :u, "unpolarised", "unpolarized") ? :u :
    throw(ArgumentError("pol must be s, p or u"))
modelsym(m) = m in ("nc", "nevot_croce", "Névot–Croce") ? :nc : m in ("dw", "debye_waller") ? :dw :
    throw(ArgumentError("roughness must be nc or dw"))

"Reflectance (s, p or unpolarised average) of a stack document at (λ, θ)."
function refl(doc, λ, θ, pol::Symbol; model = :nc, kw...)
    s = build(doc, λ; kw...)
    pol === :u && return (abs2(parratt(s, λ, θ, :s; model = model)[1]) + abs2(parratt(s, λ, θ, :p; model = model)[1])) / 2
    abs2(parratt(s, λ, θ, pol; model = model)[1])
end

"Semi-infinite periodic stack (N → ∞) under the cap: reflection amplitude from the Bloch eigenvector."
function r_infinite(doc, λ, θ, pol::Symbol; model = :nc)
    per = get(doc, "period", Any[])
    cap = get(doc, "cap", Any[])
    np = length(per)
    # media: ambient, cap..., period..., period[1] (next period top) as "substrate"
    d2 = Dict{String,Any}(doc); d2["N"] = 1; d2["substrate"] = per[1]["material"]
    s = build(d2, λ)
    # roughness of the interface period-last | next period first = σ of period[1]
    σdef = getf(doc, "sigma_nm", 0.0)
    s.σ[end] = getf(per[1], "sigma_nm", σdef)
    nc = length(cap)
    k0 = 2π / λ; sθ = sind(θ)
    kz = [kzof(n, k0, sθ) for n in s.n]
    q = [qof(kz[i], s.n[i], pol) for i in eachindex(s.n)]
    # period matrix from the top of period layer 1 (medium nc+2) to the top of the next period's layer 1
    M = Matrix{ComplexF64}(I, 2, 2)
    for j in 1:np
        i = nc + 1 + j                         # medium index of period layer j
        φ = kz[i] * s.d[nc+j]
        M = M * [exp(-im * φ) 0; 0 exp(im * φ)]
        r, t = fresnel(s, kz, q, i, model)
        M = M * ([1 r; r 1] ./ t)
    end
    ev = eigen(M)
    k = argmax(abs.(ev.values))              # a_top = M a_next, decaying Bloch mode: a_next = a_top / λ_max
    v = ev.vectors[:, k]
    Xtop = v[2] / v[1]
    # Parratt through the cap with the period-layer-1 medium as "substrate" carrying Xtop at its top
    scap = Stack(s.n[1:nc+2], s.d[1:nc], s.σ[1:nc+1], s.name[1:nc+2])
    parratt(scap, λ, θ, pol; model = model, Xbot = Xtop)[1]
end

"Mean δ weighted by thickness over one period, and the period d."
function period_delta(doc, λ)
    per = get(doc, "period", Any[])
    extra = get(doc, "materials", nothing)
    d = sum(getf(l, "d_nm", 0.0) for l in per)
    δ̄ = sum(getf(l, "d_nm", 0.0) * (1 - real(material_n(l["material"], λ; extra = extra))) for l in per) / d
    d, δ̄
end
"Modified Bragg law with refraction: λ_m = (2 d cos θ / m) sqrt(1 − 2δ̄/cos²θ)."
bragg_lambda(d, θ, δ̄; m = 1) = 2 * d * cosd(θ) * sqrt(1 - 2δ̄ / cosd(θ)^2) / m
"Self-consistent first-order Bragg wavelength (δ̄ evaluated at λ_B)."
function bragg_peak(doc, θ; λ0 = 13.5)
    λ = λ0
    for _ in 1:30
        d, δ̄ = period_delta(doc, λ)
        λn = bragg_lambda(d, θ, δ̄)
        abs(λn - λ) < 1e-10 && return λn
        λ = λn
    end
    λ
end
"Period d that puts the first-order Bragg peak at λ0 (δ̄ at λ0)."
function bragg_period(doc, λ0, θ)
    d, δ̄ = period_delta(doc, λ0)
    λ0 / (2 * cosd(θ) * sqrt(1 - 2δ̄ / cosd(θ)^2))
end

"Half-maximum width (and edges) of y(x) around index i0 by linear interpolation; edge = NaN if not crossed."
function halfwidth(x, y, i0; level = y[i0] / 2)
    lo = i0; while lo > 1 && y[lo] >= level; lo -= 1; end
    hi = i0; while hi < length(y) && y[hi] >= level; hi += 1; end
    xl = y[lo] >= level ? NaN : x[lo] + (level - y[lo]) / (y[lo+1] - y[lo]) * (x[lo+1] - x[lo])
    xr = y[hi] >= level ? NaN : x[hi-1] + (y[hi-1] - level) / (y[hi-1] - y[hi]) * (x[hi] - x[hi-1])
    xl, xr
end

# ---------------------------------------------------------------- design variables
"Copy of `doc` with the period rescaled to period d and absorber fraction Γ (roles: absorber / spacer / fixed)."
function with_dΓ(doc, d, Γ)
    per = [Dict{String,Any}(l) for l in doc["period"]]
    roles = [string(get(l, "role", "")) for l in per]
    ia = findall(==("absorber"), roles); is = findall(==("spacer"), roles)
    (length(ia) == 1 && length(is) == 1) || throw(ArgumentError("the period needs exactly one layer with role absorber and one with role spacer to vary d, Γ"))
    fixed = sum((getf(per[k], "d_nm", 0.0) for k in eachindex(per) if !(k in ia || k in is)); init = 0.0)
    da = Γ * d; ds = d - da - fixed
    (da > 0 && ds > 0) || return nothing
    per[ia[1]]["d_nm"] = da; per[is[1]]["d_nm"] = ds
    o = Dict{String,Any}(doc); o["period"] = per
    o
end
function dΓ_of(doc)
    per = doc["period"]
    d = sum(getf(l, "d_nm", 0.0) for l in per)
    ia = findfirst(l -> string(get(l, "role", "")) == "absorber", per)
    d, ia === nothing ? NaN : getf(per[ia], "d_nm", 0.0) / d
end

"Nelder–Mead maximiser of f on R² (simple, deterministic)."
function nelder_mead(f, x0, step; iters = 300, tol = 1e-12)
    pts = [x0, x0 .+ [step[1], 0.0], x0 .+ [0.0, step[2]]]
    vals = [f(p) for p in pts]
    hist = Any[]
    for it in 1:iters
        o = sortperm(vals; rev = true); pts = pts[o]; vals = vals[o]
        push!(hist, (pts[1], vals[1]))
        abs(vals[1] - vals[3]) < tol && maximum(abs.(pts[1] .- pts[3])) < 1e-7 && break
        c = (pts[1] .+ pts[2]) ./ 2
        xr = c .+ (c .- pts[3]); fr = f(xr)
        if fr > vals[1]
            xe = c .+ 2 .* (c .- pts[3]); fe = f(xe)
            fe > fr ? (pts[3] = xe; vals[3] = fe) : (pts[3] = xr; vals[3] = fr)
        elseif fr > vals[2]
            pts[3] = xr; vals[3] = fr
        else
            xc = c .+ 0.5 .* (pts[3] .- c); fc = f(xc)
            if fc > vals[3]
                pts[3] = xc; vals[3] = fc
            else
                for k in 2:3
                    pts[k] = pts[1] .+ 0.5 .* (pts[k] .- pts[1]); vals[k] = f(pts[k])
                end
            end
        end
    end
    o = argmax(vals)
    pts[o], vals[o], hist
end

"Maximise R(λ0, θ0) over (d, Γ): coarse grid around the Bragg period, then Nelder–Mead."
function optimize_dΓ(doc, λ0, θ0, pol; model = :nc)
    d0 = bragg_period(doc, λ0, θ0)
    f(x) = (o = with_dΓ(doc, x[1], x[2]); o === nothing ? -1.0 : refl(o, λ0, θ0, pol; model = model))
    best = ([d0, 0.4], -Inf)
    grid = Any[]
    for dd in range(0.94d0, 1.06d0, length = 25), Γ in range(0.15, 0.75, length = 25)
        v = f([dd, Γ]); push!(grid, (dd, Γ, v))
        v > best[2] && (best = ([dd, Γ], v))
    end
    x, v, hist = nelder_mead(f, best[1], [0.01d0, 0.02])
    (d = x[1], Γ = x[2], R = v, d_bragg = d0, grid = grid, iters = length(hist))
end
end # module EUVML

# ====================================================================== routes
const EM = EUVML
EM.DATA_DIR[] = joinpath(GUI_ROOT, "data", "euv")

"Run f, turning the physics module's ArgumentErrors / DomainErrors into 400s."
function euv_guard(f)
    try
        f()
    catch e
        e isa ApiError && rethrow()
        (e isa ArgumentError || e isa DomainError || e isa KeyError || e isa MethodError || e isa BoundsError || e isa InexactError) &&
            throw(ApiError(400, e isa ArgumentError ? e.msg : sprint(showerror, e)))
        rethrow()
    end
end

"CXRO reference δ, β at 13.5 nm (gui/data/euv/cxro_reference_13p5nm.txt): name => (density, δ, β)."
function cxro_reference()
    p = joinpath(EM.DATA_DIR[], "cxro_reference_13p5nm.txt")
    out = Dict{String,Any}()
    isfile(p) || return out
    cur = ""; ρ = 0.0
    for ln in eachline(p)
        m = match(r"^## (\S+) density (\S+)", ln)
        if m !== nothing
            cur = String(m[1]); ρ = parse(Float64, m[2]); continue
        end
        f = split(strip(ln))
        (length(f) == 3 && !isempty(cur)) || continue
        v = tryparse.(Float64, f)
        (any(isnothing, v) || abs(v[1] - 13.5) > 1e-6) && continue
        out[cur] = Dict("density" => ρ, "delta" => v[2], "beta" => v[3])
    end
    out
end

function euv_stack(b)
    b isa AbstractDict || throw(ApiError(400, "body must be an object"))
    s = get(b, "stack", nothing)
    s isa AbstractDict || throw(ApiError(400, "stack missing"))
    s
end
euv_λθ(s) = (getnum(s, "lambda_nm", 13.5; lo = 1.0, hi = 100.0), getnum(s, "theta_deg", 6.0; lo = 0.0, hi = 89.0))

route!("GET", "/api/euv/materials", q -> euv_guard() do
    λ = qnum(q, "lambda_nm", 13.5)
    (1 <= λ <= 100) || throw(ApiError(400, "lambda_nm outside [1, 100]"))
    ref = cxro_reference()
    rows = Any[]
    for (name, f, ρ, note) in EM.LIBRARY
        n = EM.index_henke(f, ρ, λ)
        r = Dict{String,Any}("name" => name, "formula" => f, "density" => ρ, "note" => note,
                             "delta" => 1 - real(n), "beta" => imag(n), "n_re" => real(n), "n_im" => imag(n))
        rk = name == "aSi" || name == "aMoS2" ? nothing : get(ref, f, nothing)
        if rk !== nothing && abs(λ - 13.5) < 1e-9 && abs(rk["density"] - ρ) < 1e-9
            r["cxro_delta"] = rk["delta"]; r["cxro_beta"] = rk["beta"]
            r["err_delta"] = (r["delta"] - rk["delta"]) / rk["delta"]; r["err_beta"] = (r["beta"] - rk["beta"]) / rk["beta"]
        end
        push!(rows, r)
    end
    Dict("lambda_nm" => λ, "materials" => rows,
         "source" => "Henke, Gullikson & Davis, At. Data Nucl. Data Tables 54, 181 (1993); CXRO tables (gui/data/euv/README.md)")
end)

route!("POST", "/api/euv/constants", (q, b) -> euv_guard() do
    b isa AbstractDict || throw(ApiError(400, "body must be an object"))
    mats = get(b, "materials", Any["Mo", "Si", "MoS2", "Ru"])
    (mats isa AbstractVector && 1 <= length(mats) <= 12) || throw(ApiError(400, "materials: list of 1..12"))
    lo = getnum(b, "lmin", 11.0; lo = 1.0, hi = 100.0); hi = getnum(b, "lmax", 15.0; lo = 1.0, hi = 100.0)
    lo < hi || throw(ApiError(400, "lmin must be < lmax"))
    n = getint(b, "n", 201; lo = 2, hi = 2001)
    λs = collect(range(lo, hi, length = n))
    Dict("lambda_nm" => λs, "series" => [begin
        ns = [EM.material_n(m, λ) for λ in λs]
        Dict("name" => m isa AbstractString ? m : string(get(m, "formula", "custom")), "delta" => 1 .- real.(ns), "beta" => imag.(ns))
    end for m in mats])
end)

# ---------------------------------------------------------------- presets (designs of the guide chapter)
euv_L(m, d; role = nothing, σ = nothing) = (x = Dict{String,Any}("material" => m, "d_nm" => d); role === nothing || (x["role"] = role); σ === nothing || (x["sigma_nm"] = σ); x)
function euv_presets()
    base(name, desc, cap, per; σ = 0.0, sub = "SiO2", N = 40) = Dict{String,Any}("name" => name, "description" => desc,
        "lambda_nm" => 13.5, "theta_deg" => 6.0, "pol" => "u", "roughness" => "nc", "sigma_nm" => σ, "N" => N,
        "cap" => cap, "period" => per, "substrate" => sub)
    Any[
        base("Mo/Si ideal (Ru cap)", "40 × [Si / Mo], d = 6.96 nm, Γ = 0.41 (optimised), sharp interfaces, 2 nm Ru cap",
             [euv_L("Ru", 2.0)], [euv_L("Si", 4.10; role = "spacer"), euv_L("Mo", 2.86; role = "absorber")]),
        base("Mo/Si realistic (MoSi2 interlayers, σ = 0.3 nm)",
             "Mo/Si with silicide interlayers 1.0 nm (Mo-on-Si) and 0.5 nm (Si-on-Mo) and σ = 0.3 nm: the as-deposited reference",
             [euv_L("Ru", 2.0)], [euv_L("Si", 3.32; role = "spacer"), euv_L("MoSi2", 0.5), euv_L("Mo", 2.15; role = "absorber"), euv_L("MoSi2", 1.0)];
             σ = 0.3),
        base("MoS2/Si (Ru cap)", "MoS2 replaces Mo as the absorber/reflector layer",
             [euv_L("Ru", 2.0)], [euv_L("Si", 3.86; role = "spacer"), euv_L("MoS2", 3.04; role = "absorber")]),
        base("Mo/MoS2/Si barriers (Ru cap)", "MoS2 diffusion barriers 0.4 nm (Mo-on-Si) and 0.25 nm (Si-on-Mo), the B4C thicknesses of Bajt et al.",
             [euv_L("Ru", 2.0)], [euv_L("Si", 3.82; role = "spacer"), euv_L("MoS2", 0.25), euv_L("Mo", 2.49; role = "absorber"), euv_L("MoS2", 0.4)]),
        base("Mo/B4C/Si barriers (Ru cap)", "B4C 0.4 / 0.25 nm barriers (Bajt et al. 2001), the industrial comparison for MoS2 barriers",
             [euv_L("Ru", 2.0)], [euv_L("Si", 3.81; role = "spacer"), euv_L("B4C", 0.25), euv_L("Mo", 2.49; role = "absorber"), euv_L("B4C", 0.4)]),
        base("MoS2/Si, N = 80 (Ru cap)", "MoS2/Si needs about twice the periods of Mo/Si to saturate",
             [euv_L("Ru", 2.0)], [euv_L("Si", 4.13; role = "spacer"), euv_L("MoS2", 2.74; role = "absorber")]; N = 80),
        base("Mo/MoS2 (MoS2 as spacer)", "MoS2 replacing Si as the spacer: a negative control (too absorbing for a spacer)",
             [euv_L("Ru", 2.0)], [euv_L("MoS2", 3.77; role = "spacer"), euv_L("Mo", 3.43; role = "absorber")]),
        base("Mo/Si with MoS2 cap", "Mo/Si with a 2 nm MoS2 cap in place of Ru",
             [euv_L("MoS2", 2.0)], [euv_L("Si", 4.10; role = "spacer"), euv_L("Mo", 2.85; role = "absorber")]),
    ]
end
route!("GET", "/api/euv/presets", q -> Dict("presets" => euv_presets()))

# ---------------------------------------------------------------- reflect
function euv_reflect(s; nl = 401, nθ = 181, lmin = nothing, lmax = nothing, θmax = 30.0, zmax = nothing, nmax = 120)
    λ0, θ0 = euv_λθ(s)
    pol = EM.polsym(getstr(s, "pol", "u")); model = EM.modelsym(getstr(s, "roughness", "nc"))
    st = EM.build(s, λ0)
    L = EM.nlayers(st)
    rs = EM.parratt(st, λ0, θ0, :s; model = model)[1]; rp = EM.parratt(st, λ0, θ0, :p; model = model)[1]
    Rpol(Rs, Rp) = pol === :s ? Rs : pol === :p ? Rp : (Rs + Rp) / 2
    ts = EM.tmm(st, λ0, θ0, :s; model = model); tp = EM.tmm(st, λ0, θ0, :p; model = model)
    sharp = all(==(0), st.σ)
    st0 = EM.build(s, λ0; sigma_override = 0.0)
    es = EM.energy(st0, λ0, θ0, :s); ep = EM.energy(st0, λ0, θ0, :p)
    checks = Dict{String,Any}(
        "parratt_vs_tmm" => max(abs(rs - ts.r), abs(rp - tp.r)),
        "parratt_vs_abeles_sharp" => max(abs(EM.parratt(st0, λ0, θ0, :s)[1] - EM.abeles(st0, λ0, θ0, :s)),
                                         abs(EM.parratt(st0, λ0, θ0, :p)[1] - EM.abeles(st0, λ0, θ0, :p))),
        "energy_balance_sharp" => max(abs(es.R + es.T + sum(es.A) - 1), abs(ep.R + ep.T + sum(ep.A) - 1)))
    # spectra
    d, δ̄ = EM.period_delta(s, λ0)
    λB = EM.bragg_peak(s, θ0; λ0 = λ0)
    lo = lmin === nothing ? λ0 - 1.5 : lmin; hi = lmax === nothing ? λ0 + 1.5 : lmax
    λs = collect(range(lo, hi, length = nl))
    Rλs = Float64[]; Rλp = Float64[]
    for λ in λs
        sλ = EM.build(s, λ)
        push!(Rλs, abs2(EM.parratt(sλ, λ, θ0, :s; model = model)[1])); push!(Rλp, abs2(EM.parratt(sλ, λ, θ0, :p; model = model)[1]))
    end
    Rλ = Rpol.(Rλs, Rλp)
    ip = argmax(Rλ)
    xl, xr = EM.halfwidth(λs, Rλ, ip)
    θs = collect(range(0.0, θmax, length = nθ))
    Rθs = [abs2(EM.parratt(st, λ0, θ, :s; model = model)[1]) for θ in θs]
    Rθp = [abs2(EM.parratt(st, λ0, θ, :p; model = model)[1]) for θ in θs]
    Rθ = Rpol.(Rθs, Rθp)
    i0 = argmin(abs.(θs .- θ0))
    θl, θr = EM.halfwidth(θs, Rθ, argmax(Rθ))
    # field profile (|E|² of the chosen polarisation; u = average of s and p intensities)
    zm = zmax === nothing ? min(sum(st.d), 80.0) : zmax
    zs, Is, tops = EM.field_profile(st, λ0, θ0, :s; model = model, zmax = zm)
    _, Ip, _ = EM.field_profile(st, λ0, θ0, :p; model = model, zmax = zm)
    Iz = pol === :s ? Is : pol === :p ? Ip : (Is .+ Ip) ./ 2
    bands = Any[]
    for j in 1:L
        tops[j] > zm && break
        push!(bands, Dict("z0" => tops[j], "z1" => tops[j+1], "material" => st.name[j+1]))
    end
    # R(N) and the N → ∞ limit
    N = Int(get(s, "N", 40))
    Ns = unique(round.(Int, range(1, max(nmax, 2N), length = 60)))
    RN = [EM.refl(merge(s, Dict("N" => n)), λ0, θ0, pol; model = model) for n in Ns]
    rinf = pol === :u ? (abs2(EM.r_infinite(s, λ0, θ0, :s; model = model)) + abs2(EM.r_infinite(s, λ0, θ0, :p; model = model))) / 2 :
           abs2(EM.r_infinite(s, λ0, θ0, pol; model = model))
    n99 = findfirst(n -> EM.refl(merge(s, Dict("N" => n)), λ0, θ0, pol; model = model) >= 0.99rinf, 1:1000)
    Rs0 = abs2(rs); Rp0 = abs2(rp)
    T0 = Rpol(ts.T, tp.T)
    dd, Γ = EM.dΓ_of(s)
    # per-layer absorption (sharp interfaces) of the top 2 periods + cap, grouped by material
    Apol = pol === :s ? es.A : pol === :p ? ep.A : (es.A .+ ep.A) ./ 2
    Amat = Dict{String,Float64}()
    for j in 1:L; Amat[st.name[j+1]] = get(Amat, st.name[j+1], 0.0) + Apol[j]; end
    Dict{String,Any}(
        "metrics" => Dict{String,Any}("R" => Rpol(Rs0, Rp0), "Rs" => Rs0, "Rp" => Rp0, "T" => T0, "A" => 1 - Rpol(Rs0, Rp0) - T0,
            "R_peak" => Rλ[ip], "lambda_peak_nm" => λs[ip], "fwhm_nm" => xr - xl, "lambda_half_lo" => xl, "lambda_half_hi" => xr,
            "resolving_power" => λs[ip] / (xr - xl),
            "theta_half_lo_deg" => θl, "theta_half_hi_deg" => θr, "angular_fwhm_deg" => isnan(θl) ? θr : θr - θl,
            "R_theta0" => Rθ[i0], "period_nm" => d, "gamma" => Γ, "delta_bar" => δ̄, "lambda_bragg_nm" => λB,
            "R_inf" => rinf, "N" => N, "N99" => n99 === nothing ? nothing : n99,
            "rs_re" => real(rs), "rs_im" => imag(rs), "rp_re" => real(rp), "rp_im" => imag(rp),
            "absorbed_by_material_sharp" => Amat, "sharp" => sharp, "total_nm" => sum(st.d)),
        "checks" => checks,
        "spectrum" => Dict("lambda_nm" => λs, "R" => Rλ, "Rs" => Rλs, "Rp" => Rλp),
        "angular" => Dict("theta_deg" => θs, "R" => Rθ, "Rs" => Rθs, "Rp" => Rθp),
        "field" => Dict("z_nm" => zs, "I" => Iz, "bands" => bands),
        "vs_N" => Dict("N" => Ns, "R" => RN),
        "notes" => ["Henke/CXRO optical constants (independent-atom approximation; no chemical shifts or edge fine structure).",
                    "Roughness: $(model === :nc ? "Névot–Croce" : "Debye–Waller") factor on each interface's Fresnel r (specular loss only; with σ > 0, 1 − R − T includes the scattered light).",
                    "|E|² normalised to the incident wave (1 = incident intensity); z = 0 at the top surface; absorption by material is for sharp interfaces."])
end

route!("POST", "/api/euv/reflect", (q, b) -> euv_guard() do
    s = euv_stack(b)
    euv_reflect(s; nl = getint(b, "nl", 401; lo = 11, hi = 4001), nθ = getint(b, "ntheta", 181; lo = 11, hi = 2001),
                lmin = haskey(b, "lmin") ? getnum(b, "lmin", 12.0; lo = 1.0, hi = 100.0) : nothing,
                lmax = haskey(b, "lmax") ? getnum(b, "lmax", 15.0; lo = 1.0, hi = 100.0) : nothing,
                θmax = getnum(b, "theta_max", 30.0; lo = 1.0, hi = 89.0),
                zmax = haskey(b, "zmax") ? getnum(b, "zmax", 80.0; lo = 1.0, hi = 2000.0) : nothing)
end)

route!("POST", "/api/euv/optimize", (q, b) -> euv_guard() do
    s = euv_stack(b)
    λ0, θ0 = euv_λθ(s)
    pol = EM.polsym(getstr(s, "pol", "u")); model = EM.modelsym(getstr(s, "roughness", "nc"))
    d_in, Γ_in = EM.dΓ_of(s)
    R_in = EM.refl(s, λ0, θ0, pol; model = model)
    o = EM.optimize_dΓ(s, λ0, θ0, pol; model = model)
    best = EM.with_dΓ(s, o.d, o.Γ)
    Dict("d_nm" => o.d, "gamma" => o.Γ, "R" => o.R, "d_bragg_nm" => o.d_bragg, "iterations" => o.iters,
         "before" => Dict("d_nm" => d_in, "gamma" => Γ_in, "R" => R_in), "stack" => best,
         "grid" => Dict("d" => [g[1] for g in o.grid], "gamma" => [g[2] for g in o.grid], "R" => [g[3] for g in o.grid]))
end)

route!("POST", "/api/euv/sensitivity", (q, b) -> euv_guard() do
    s = euv_stack(b)
    λ0, θ0 = euv_λθ(s)
    pol = EM.polsym(getstr(s, "pol", "u")); model = EM.modelsym(getstr(s, "roughness", "nc"))
    nmc = getint(b, "nmc", 200; lo = 10, hi = 2000)
    σs = collect(0.0:0.05:1.0)
    Rσ = [EM.refl(s, λ0, θ0, pol; model = model, sigma_override = σ) for σ in σs]
    d, Γ = EM.dΓ_of(s)
    errs = collect(-2.0:0.1:2.0)
    per0 = s["period"]
    scaled(f) = (o = Dict{String,Any}(s); o["period"] = [merge(Dict{String,Any}(l), Dict("d_nm" => EM.getf(l, "d_nm", 0.0) * f)) for l in per0]; o)
    Rd = [EM.refl(scaled(1 + e / 100), λ0, θ0, pol; model = model) for e in errs]
    Γs = collect(0.15:0.025:0.75)
    RΓ = [(o = isnan(Γ) ? nothing : EM.with_dΓ(s, d, g); o === nothing ? NaN : EM.refl(o, λ0, θ0, pol; model = model)) for g in Γs]
    # Monte Carlo: independent Gaussian thickness errors on every layer of the stack (fixed seed => reproducible)
    rng = Random.MersenneTwister(20261217)
    base = EM.layer_list(s)
    mc = Any[]
    for τ in (0.05, 0.1, 0.2)
        Rk = Float64[]
        for _ in 1:nmc
            ls = [merge(Dict{String,Any}(l), Dict("d_nm" => max(0.0, EM.getf(l, "d_nm", 0.0) + τ * randn(rng)))) for l in base]
            st = EM.build(s, λ0; layers = ls)
            push!(Rk, pol === :u ? (abs2(EM.parratt(st, λ0, θ0, :s; model = model)[1]) + abs2(EM.parratt(st, λ0, θ0, :p; model = model)[1])) / 2 :
                                   abs2(EM.parratt(st, λ0, θ0, pol; model = model)[1]))
        end
        m = sum(Rk) / nmc
        push!(mc, Dict("tau_nm" => τ, "mean" => m, "std" => sqrt(sum(abs2, Rk .- m) / (nmc - 1)), "min" => minimum(Rk)))
    end
    R0 = EM.refl(s, λ0, θ0, pol; model = model)
    # thickness of the top cap layer
    caps = get(s, "cap", Any[])
    capscan = nothing
    if !isempty(caps)
        ts = collect(0.0:0.1:4.0)
        Rc = [(o = Dict{String,Any}(s); o["cap"] = vcat(Any[merge(Dict{String,Any}(caps[1]), Dict("d_nm" => t))], caps[2:end]);
               EM.refl(o, λ0, θ0, pol; model = model)) for t in ts]
        capscan = Dict("material" => string(caps[1]["material"]), "d_nm" => ts, "R" => Rc, "best_d_nm" => ts[argmax(Rc)], "best_R" => maximum(Rc))
    end
    # dR/dσ near the design σ and period tolerance for −1 % R (absolute) at λ0
    i1 = findall(r -> r >= R0 - 0.01, Rd)
    tol = isempty(i1) ? NaN : min(abs(errs[first(i1)]), abs(errs[last(i1)]))
    Dict("R0" => R0, "sigma" => Dict("sigma_nm" => σs, "R" => Rσ),
         "period_error" => Dict("pct" => errs, "R" => Rd, "tol_pct_1pt" => tol),
         "gamma" => Dict("gamma" => Γs, "R" => RΓ), "cap" => capscan, "monte_carlo" => mc, "nmc" => nmc, "seed" => 20261217)
end)

route!("POST", "/api/euv/compare", (q, b) -> euv_guard() do
    b isa AbstractDict || throw(ApiError(400, "body must be an object"))
    ss = get(b, "stacks", nothing)
    (ss isa AbstractVector && 1 <= length(ss) <= 12) || throw(ApiError(400, "stacks: list of 1..12 stack documents"))
    rows = Any[]
    for s in ss
        s isa AbstractDict || throw(ApiError(400, "each stack must be an object"))
        r = euv_reflect(s; nl = 401, nθ = 181, θmax = 30.0)
        m = r["metrics"]
        λ0, θ0 = euv_λθ(s)
        model = EM.modelsym(getstr(s, "roughness", "nc")); pol = EM.polsym(getstr(s, "pol", "u"))
        R03 = EM.refl(s, λ0, θ0, pol; model = model, sigma_override = 0.3)
        push!(rows, Dict("name" => getstr(s, "name", "stack"), "R" => m["R"], "R_peak" => m["R_peak"], "lambda_peak_nm" => m["lambda_peak_nm"],
                         "fwhm_nm" => m["fwhm_nm"], "theta_half_hi_deg" => m["theta_half_hi_deg"], "R_inf" => m["R_inf"], "N99" => m["N99"],
                         "period_nm" => m["period_nm"], "gamma" => m["gamma"], "R_sigma03" => R03, "checks" => r["checks"]))
    end
    Dict("rows" => rows)
end)

route!("POST", "/api/euv/fdtd_params", (q, b) -> euv_guard() do
    s = euv_stack(b)
    λ0, θ0 = euv_λθ(s)
    st = EM.build(s, λ0; sigma_override = 0.0)
    rs = EM.parratt(st, λ0, θ0, :s)[1]; rp = EM.parratt(st, λ0, θ0, :p)[1]
    hs = get(b, "h_nm", Any[0.5, 0.25])
    (hs isa AbstractVector && 1 <= length(hs) <= 4 && all(h -> h isa Real && 0.05 <= h <= 1.0, hs)) || throw(ApiError(400, "h_nm: list of 1..4 grid steps in [0.05, 1] nm"))
    Dict("lambda_nm" => λ0, "theta_deg" => θ0,
         "layers" => [[real(st.n[i+1]), imag(st.n[i+1]), st.d[i]] for i in 1:EM.nlayers(st)],
         "names" => st.name[2:end-1], "n_sub" => [real(st.n[end]), imag(st.n[end])], "h_nm" => hs,
         "parratt" => Dict("rs" => [real(rs), imag(rs)], "rp" => [real(rp), imag(rp)], "Rs" => abs2(rs), "Rp" => abs2(rp)),
         "note" => "sharp interfaces (σ = 0): the FDTD grids every layer; roughness is not representable in the FDTD model")
end)

warmup!(() -> euv_reflect(euv_presets()[1]; nl = 21, nθ = 11))
