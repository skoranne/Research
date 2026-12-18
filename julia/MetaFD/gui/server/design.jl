# Structure document -> RCWA model (shared by every MetaFD Studio page and by job runners).
#
# The conversion itself lives in jobs/lib/structure_rcwa.jl (module StructureRCWA, alias SR here) so that job runners can
# include the very same file:  include(joinpath(GUI_ROOT, "jobs", "lib", "structure_rcwa.jl")); using .StructureRCWA
#   SR.to_rcwa(structure)      -> (S::SP.Structure, orders)
#   SR.rcwa_model(structure)   -> (S, o, M, dim, χ, λ, pol, θ, φ, side, notes, nl_t, ptype)
#   SR.material_eps(name, s)   -> λ -> (εxx, εyy, εzz)       SR.chi2_lab(s) -> χ (pm/V, lab frame)
#   SR.shg_eff(S, o, λ, χ; M, pol, side_in, θ, φ)  -> (η/I cm²/W, channels)   (validated reciprocity route)
#   SR.order_flux(sol)         -> (R, T, per-order lists)
# Server-side helpers defined here and used by wave.jl / metalens_api.jl / doe.jl:
#   struct_key(x...)  stable SHA-1 cache key of JSON-able values;  lru_get!(cache, key, f) small LRU cache.
#   as_structure(b)   structure from a request body (falls back to DEFAULT_STRUCTURE), deep-copied, typed Dict.

include(joinpath(GUI_ROOT, "jobs", "lib", "structure_rcwa.jl"))
using .StructureRCWA
const SR = StructureRCWA

# In-process RCWA runs many small dense eigenproblems inside Threads.@threads loops; a multithreaded BLAS inside Julia
# threads is ~25x slower here (measured: 64 threaded SHG evaluations 110 s with 8 BLAS threads vs 3.7 s with 1).
BLAS.set_num_threads(1)

"""
Concurrent SPDC/RCWA evaluations in one process are reproducible: threaded == serial bit for bit (gui/test/t_determinism.jl).
They were not until 2026-12: material closures of StructureRCWA.material_eps (lossy LiNbO3, Si, SiN, TiO2, Au, ITO) and the
per-λ closure of wave_spectrum assigned to a variable of their enclosing function, which Julia captures as ONE shared
Core.Box, so concurrent calls overwrote each other's ε / η (up to ~20 % on the quasi-BIC line; serial runs were exact).
Physics maps therefore run on Julia threads by default; MS_THREADED_PHYSICS=0 forces serial evaluation (debugging).
BLAS stays single-threaded, set once above at load time (never change it while other threads may be inside BLAS).
"""
const THREADED_PHYSICS = get(ENV, "MS_THREADED_PHYSICS", "1") != "0"

"Map in input order: threaded by default, serial with MS_THREADED_PHYSICS=0 (see THREADED_PHYSICS)."
function tmap(f, xs; threaded = THREADED_PHYSICS)
    v = collect(xs)
    out = Vector{Any}(undef, length(v))
    if threaded
        Threads.@threads :dynamic for i in eachindex(v)
            out[i] = f(v[i])
        end
    else
        for i in eachindex(v); out[i] = f(v[i]); end
    end
    out
end
"Serialises in-process physics across concurrent HTTP requests / DOE runs only with MS_THREADED_PHYSICS=0."
const PHYS_LOCK = ReentrantLock()
physics(f) = THREADED_PHYSICS ? f() : lock(f, PHYS_LOCK)

struct_key(x...) =bytes2hex(sha1(JSON.json(Any[x...])))

mutable struct LRU
    max::Int
    d::Dict{String,Any}
    order::Vector{String}
    lock::ReentrantLock
end
LRU(n) = LRU(n, Dict{String,Any}(), String[], ReentrantLock())
"Cached f() under key (thread-safe; f runs outside the lock, so two concurrent misses may both compute)."
function lru_get!(c::LRU, key::String, f)
    hit = lock(c.lock) do
        haskey(c.d, key) || return nothing
        filter!(!=(key), c.order); push!(c.order, key)
        Some(c.d[key])
    end
    hit === nothing || return (something(hit), true)
    v = f()
    lock(c.lock) do
        c.d[key] = v; filter!(!=(key), c.order); push!(c.order, key)
        while length(c.order) > c.max
            delete!(c.d, popfirst!(c.order))
        end
    end
    (v, false)
end

"""Deep-copied, validated structure (Dict{String,Any}) from a body {structure: ...}. A missing structure is a 400 (no
silent fallback, so an empty request never starts a computation); every out-of-range field is a 400 with a message."""
function as_structure(b)
    s = b isa AbstractDict ? get(b, "structure", nothing) : nothing
    s === nothing && throw(ApiError(400, "structure missing (send {\"structure\": {...}}, see gui/SCHEMA.md)"))
    s isa AbstractDict || throw(ApiError(400, "structure must be an object"))
    s = JSON.parse(JSON.json(s))
    validate_structure!(s)
    s
end

_isnum(v) = v isa Real && !(v isa Bool) && isfinite(v)
function _need(d, k, what; lo = -Inf, hi = Inf, optional = false, open_lo = false)
    v = get(d, k, nothing)
    if v === nothing
        optional && return nothing
        throw(ApiError(400, "$(what): $(k) missing"))
    end
    _isnum(v) || throw(ApiError(400, "$(what): $(k) = $(repr(v)) is not a finite number"))
    ok = (open_lo ? v > lo : v >= lo) && v <= hi
    ok || throw(ApiError(400, "$(what): $(k) = $(v) is outside $(open_lo ? "(" : "[")$(lo), $(hi)]"))
    Float64(v)
end
function _mat_ok(m, s, what)
    try
        SR.material_eps(m, s)(1.0)
    catch e
        throw(ApiError(400, "$(what): " * (e isa ErrorException ? e.msg : sprint(showerror, e))))
    end
end
const PATTERN_TYPES = ("none", "grating", "dimer_grating", "pillar_array", "nanodisk_array", "metalens", "sheet")

"Range checks of a structure document (throws ApiError(400, ...)); fills harmless defaults for missing optional blocks."
function validate_structure!(s)
    src = get(s, "source", nothing)
    src isa AbstractDict || throw(ApiError(400, "structure.source missing"))
    _need(src, "lambda_um", "source"; lo = 0.05, hi = 100)
    _need(src, "theta_deg", "source"; lo = 0, hi = 89, optional = true)
    _need(src, "phi_deg", "source"; lo = -360, hi = 360, optional = true)
    _need(src, "intensity_W_cm2", "source"; lo = 0, hi = 1e16, optional = true)
    string(get(src, "pol", "y")) in ("x", "y", "s", "p") || throw(ApiError(400, "source.pol must be x, y, s or p"))
    string(get(src, "side", "top")) in ("top", "bottom") || throw(ApiError(400, "source.side must be top or bottom"))
    haskey(s, "crystal") && !(s["crystal"] isa AbstractDict) && throw(ApiError(400, "crystal must be an object"))
    cr = get(s, "crystal", Dict{String,Any}())
    string(get(cr, "c_axis", "y")) in ("x", "y", "z") || throw(ApiError(400, "crystal.c_axis must be x, y or z"))
    for k in ("d33_pm_V", "d31_pm_V", "d22_pm_V"); _need(cr, k, "crystal"; lo = -1e4, hi = 1e4, optional = true); end
    Q = get(s, "loss_Q", nothing)
    Q === nothing || (_isnum(Q) && Q > 0) || throw(ApiError(400, "loss_Q must be a positive number or null"))
    _mat_ok(get(s, "superstrate", "air"), s, "superstrate")
    _mat_ok(get(s, "substrate", "SiO2"), s, "substrate")
    ls = get(s, "layers", nothing)
    (ls isa AbstractVector && !isempty(ls)) || throw(ApiError(400, "structure.layers must be a non-empty list"))
    length(ls) <= 64 || throw(ApiError(400, "at most 64 layers"))
    for (i, L) in enumerate(ls)
        L isa AbstractDict || throw(ApiError(400, "layer $(i) must be an object"))
        _need(L, "thickness_um", "layer $(i)"; lo = 0, hi = 100, open_lo = true)
        _mat_ok(get(L, "material", "LiNbO3"), s, "layer $(i) material")
    end
    p = get(s, "pattern", Dict{String,Any}("type" => "none"))
    p isa AbstractDict || throw(ApiError(400, "pattern must be an object"))
    s["pattern"] = p
    t = string(get(p, "type", "none"))
    t in PATTERN_TYPES || throw(ApiError(400, "pattern.type must be one of $(join(PATTERN_TYPES, ", "))"))
    if SR.pattern_dim(t) > 0
        P = get(p, "period_um", nothing)
        Pv = P isa AbstractVector ? P : [P]
        (!isempty(Pv) && all(x -> _isnum(x) && 0.01 <= x <= 100, Pv)) || throw(ApiError(400, "pattern.period_um must be numbers in [0.01, 100] µm"))
        _need(p, "etch_um", "pattern"; lo = 0, hi = 100, optional = true)
        t in ("grating", "dimer_grating") && _need(p, "fill", "pattern"; lo = 0, hi = 1)
        t == "dimer_grating" && _need(p, "alpha", "pattern"; lo = 0, hi = 1)
        if t in ("pillar_array", "nanodisk_array", "metalens")
            _need(p, "w_um", "pattern"; lo = 0, hi = 100, open_lo = true)
            _need(p, "d_um", "pattern"; lo = 0, hi = 100, open_lo = true, optional = true)
        end
    end
    for (i, sh) in enumerate(get(s, "sheets", Any[]))
        sh isa AbstractDict || throw(ApiError(400, "sheet $(i) must be an object"))
        _need(sh, "sigma_S", "sheet $(i)"; lo = -1, hi = 1, optional = true)
        _need(sh, "z_index", "sheet $(i)"; lo = 0, hi = 64, optional = true)
    end
    rc = get(s, "rcwa", nothing)
    rc isa AbstractDict && _need(rc, "M", "rcwa"; lo = 0, hi = 40, optional = true)
    s
end

"""RCWA model of a validated structure with conversion errors as 400s and a cost cap: at most 401 Fourier orders
(1D M ≤ 200, 2D M ≤ 10), beyond which an in-process request would run for minutes."""
function checked_model(s; M = nothing)
    m = try
        SR.rcwa_model(s; M)
    catch e
        e isa ApiError && rethrow()
        throw(ApiError(400, "structure does not convert to an RCWA model: " * (e isa ErrorException ? e.msg : sprint(showerror, e))))
    end
    length(m.o) <= 401 || throw(ApiError(400, "M = $(m.M) gives $(length(m.o)) Fourier orders (limit 401 in-process); use a solver job"))
    m
end

"Short description of the RCWA model a structure converts to (for the structure page and other agents' runners)."
function rcwa_summary(s)
    m = checked_model(s)
    λ = m.λ
    lay = [Dict("d_um" => L.d, "eps_bg" => L.bg(λ), "nonlinear" => L.bg_nl,
                "blocks" => [Dict("x" => [b.x1, b.x2], "y" => [b.y1, b.y2], "eps" => b.mat(λ), "nonlinear" => b.nl) for b in L.blocks])
           for L in m.S.layers]
    Dict("dim" => m.dim, "Lx" => m.S.Lx, "Ly" => m.S.Ly, "M" => m.M, "orders" => length(m.o), "layers" => lay,
         "eps_sup" => m.S.sup(λ), "eps_sub" => m.S.sub(λ), "pol" => [real(c) for c in m.pol], "side" => string(m.side),
         "chi2_pm_V" => [[[m.χ[i, j, k] for k in 1:3] for j in 1:3] for i in 1:3], "nl_thickness_um" => m.nl_t, "notes" => m.notes,
         "pattern" => m.ptype)
end

route!("GET", "/api/design/materials", q -> Dict("materials" => SR.MATERIAL_NAMES))
route!("POST", "/api/design/rcwa", (q, b) -> rcwa_summary(as_structure(b)))
