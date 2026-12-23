# OCSCAD: a JSON-driven designer for optical circuit switches on a finite projective plane.
# Add-on file (not part of the MetaFD module); needs src/pgocs.jl included first:
#     include("../src/pgocs.jl"); include("../src/ocs_cad.jl"); using .PGOCS, .OCSCAD
#
# It plays the role a network-on-chip generator plays for wires: a specification in JSON goes in, a design in JSON
# comes out (the plane, the netlist of ports / hubs / long-haul waveguides, the routing table, the floorplan, the loss
# statistics and a verdict against the targets), and connection requests in JSON are compiled into element programs.
#
#   spec    "pg-ocs-spec/1"      what to build: port count, architecture choices or "auto", technology numbers, targets
#   design  "pg-ocs-design/1"    what was built (written by `design`)
#   request "pg-ocs-request/1"   {"connections": [[input, output], ...]}
#   program "pg-ocs-program/1"   per connection: hub, selector branches and tree bits, hub terminals, loss
#
# The JSON reader / writer below is self-contained (the core project has no JSON dependency).
module OCSCAD
using Printf, Statistics
using ..PGOCS
import ..PGOCS: point_of, member_of, terminal, path_lengths, path_il, clog2, element_il

export json_parse, json_string, default_spec, budget_of, design, fabric_of, route_request, fabric_tikz, fabric_svg, heated_elements,
       plane_tikz, torus_tikz, dget, SPEC_FORMAT, DESIGN_FORMAT, REQUEST_FORMAT, PROGRAM_FORMAT

const SPEC_FORMAT = "pg-ocs-spec/1"
const DESIGN_FORMAT = "pg-ocs-design/1"
const REQUEST_FORMAT = "pg-ocs-request/1"
const PROGRAM_FORMAT = "pg-ocs-program/1"

# ------------------------------------------------------------------ JSON
"An object whose keys keep their order when written."
const Obj = Vector{Pair{String,Any}}
obj(ps::Pair...) = Obj([String(k) => v for (k, v) in ps])

"""
    json_parse(text) -> Dict{String,Any} / Vector{Any} / String / Int / Float64 / Bool / nothing

Strict JSON (RFC 8259) reader: objects, arrays, strings with escapes, numbers, true, false, null. Numbers without
fraction or exponent become `Int`. Throws `ArgumentError` with the character position on malformed input.
"""
function json_parse(text::AbstractString)
    cs = collect(text); n = length(cs); pos = Ref(1)
    fail(msg) = throw(ArgumentError("JSON: $msg at character $(pos[])"))
    ws() = (while pos[] <= n && cs[pos[]] in (' ', '\t', '\n', '\r'); pos[] += 1; end)
    function str()
        pos[] += 1; io = IOBuffer()
        while true
            pos[] <= n || fail("unterminated string")
            c = cs[pos[]]; pos[] += 1
            c == '"' && break
            if c == '\\'
                pos[] <= n || fail("unterminated escape")
                e = cs[pos[]]; pos[] += 1
                if e == 'u'
                    pos[] + 3 <= n || fail("short \\u escape")
                    v = tryparse(UInt16, String(cs[pos[]:pos[]+3]); base = 16); v === nothing && fail("bad \\u escape")
                    print(io, Char(v)); pos[] += 4
                else
                    m = findfirst(==(e), "\"\\/bfnrt"); m === nothing && fail("bad escape \\$e")
                    print(io, "\"\\/\b\f\n\r\t"[m])
                end
            else
                c < ' ' && fail("control character in string")
                print(io, c)
            end
        end
        String(take!(io))
    end
    function num()
        a = pos[]
        while pos[] <= n && cs[pos[]] in "+-0123456789.eE"; pos[] += 1; end
        t = String(cs[a:pos[]-1])
        v = any(c -> c in ".eE", t) ? tryparse(Float64, t) : tryparse(Int, t)
        v === nothing && (pos[] = a; fail("bad number '$t'"))
        v
    end
    function lit(word, val)
        pos[] + length(word) - 1 <= n && String(cs[pos[]:pos[]+length(word)-1]) == word || fail("unexpected token")
        pos[] += length(word); val
    end
    function value()
        ws(); pos[] <= n || fail("unexpected end")
        c = cs[pos[]]
        if c == '{'
            d = Dict{String,Any}(); pos[] += 1; ws()
            pos[] <= n && cs[pos[]] == '}' && (pos[] += 1; return d)
            while true
                ws(); (pos[] <= n && cs[pos[]] == '"') || fail("object key expected")
                k = str(); ws(); (pos[] <= n && cs[pos[]] == ':') || fail("':' expected"); pos[] += 1
                haskey(d, k) && fail("duplicate key \"$k\"")
                d[k] = value(); ws(); pos[] <= n || fail("unterminated object")
                cs[pos[]] == ',' ? (pos[] += 1) : cs[pos[]] == '}' ? (pos[] += 1; break) : fail("',' or '}' expected")
            end
            d
        elseif c == '['
            a = Any[]; pos[] += 1; ws()
            pos[] <= n && cs[pos[]] == ']' && (pos[] += 1; return a)
            while true
                push!(a, value()); ws(); pos[] <= n || fail("unterminated array")
                cs[pos[]] == ',' ? (pos[] += 1) : cs[pos[]] == ']' ? (pos[] += 1; break) : fail("',' or ']' expected")
            end
            a
        elseif c == '"'
            str()
        elseif c == 't'
            lit("true", true)
        elseif c == 'f'
            lit("false", false)
        elseif c == 'n'
            lit("null", nothing)
        elseif c == '-' || isdigit(c)
            num()
        else
            fail("unexpected character '$c'")
        end
    end
    v = value(); ws()
    pos[] > n || fail("trailing characters")
    v
end

json_escape(s::AbstractString) = sprint() do io
    for c in s
        c == '"' ? print(io, "\\\"") : c == '\\' ? print(io, "\\\\") : c == '\n' ? print(io, "\\n") : c == '\t' ? print(io, "\\t") :
        c == '\r' ? print(io, "\\r") : c < ' ' ? @printf(io, "\\u%04x", UInt16(c)) : print(io, c)
    end
end
json_scalar(x::Nothing) = "null"
json_scalar(x::Bool) = x ? "true" : "false"
json_scalar(x::Integer) = string(x)
json_scalar(x::AbstractFloat) = isfinite(x) ? (x == round(x) && abs(x) < 1e15 ? @sprintf("%.1f", x) : string(round(x; sigdigits = 7))) : "null"
json_scalar(x::Symbol) = json_scalar(String(x))
json_scalar(x::AbstractString) = "\"" * json_escape(x) * "\""
isflat(x) = x isa Union{Nothing,Bool,Real,AbstractString,Symbol}
function json_write(io::IO, x, ind::Int, lvl::Int)
    pad = " "^(ind * (lvl + 1)); padc = " "^(ind * lvl)
    if isflat(x)
        print(io, json_scalar(x))
    elseif x isa Obj || x isa AbstractDict
        ps = x isa Obj ? x : sort!(collect(pairs(x)); by = first)
        isempty(ps) && return print(io, "{}")
        println(io, "{")
        for (j, (k, v)) in enumerate(ps)
            print(io, pad, json_scalar(String(k)), ": "); json_write(io, v, ind, lvl + 1)
            println(io, j < length(ps) ? "," : "")
        end
        print(io, padc, "}")
    elseif x isa Union{AbstractVector,Tuple}
        if all(isflat, x)
            print(io, "[", join((json_scalar(e) for e in x), ", "), "]")
        else
            println(io, "[")
            for (j, e) in enumerate(x)
                print(io, pad)
                e isa Union{AbstractVector,Tuple} && all(isflat, e) ? print(io, "[", join((json_scalar(v) for v in e), ", "), "]") :
                json_write(io, e, ind, lvl + 1)
                println(io, j < length(x) ? "," : "")
            end
            print(io, padc, "]")
        end
    else
        throw(ArgumentError("json_string: cannot write a $(typeof(x))"))
    end
end
"JSON text of `x`. `Obj` (a vector of `String => value` pairs) keeps its key order, a `Dict` is written with sorted keys."
json_string(x; indent::Int = 2) = sprint(io -> (json_write(io, x, indent, 0); println(io)))

# ------------------------------------------------------------------ specification
const TECH_KEYS = ("il_fiber_dB" => :il_fiber, "il_stage_dB" => :il_mzi, "il_crossing_hub_dB" => :il_x_hub,
                   "il_crossing_longhaul_dB" => :il_x_long, "il_transition_dB" => :il_via, "transitions_per_path" => :n_via,
                   "alpha_switch_dB_per_cm" => :alpha_dev, "alpha_routing_dB_per_cm" => :alpha_long,
                   "stage_length_um" => :l_stage, "element_width_um" => :w_cell, "fill" => :fill)

"""
    default_spec(ports = 136; name) -> Dict

A complete specification with the numbers of results/pg_ocs (Si switches, two SiN routing layers 1.2 um apart,
Palomar's targets). Every field may be edited; `"auto"` lets the designer choose.
"""
default_spec(ports::Integer = 136; name::AbstractString = "palomar-class-$(ports)") = Dict{String,Any}(
    "format" => SPEC_FORMAT, "name" => name, "ports" => Int(ports), "objective" => "il_max",
    "architecture" => Dict{String,Any}("family" => "projective-plane", "q" => "auto", "ports_per_point" => "auto", "hub" => "auto",
                                       "q_candidates" => Any[2, 3, 4, 5, 7, 8, 9, 11, 13], "max_overbuild" => 1.4,
                                       "layout_search" => "full"),
    "technology" => Dict{String,Any}("il_fiber_dB" => 1.0, "il_stage_dB" => 0.1707, "il_crossing_hub_dB" => 0.0003,
                                     "il_crossing_longhaul_dB" => 0.0003, "il_transition_dB" => 0.075, "transitions_per_path" => 12,
                                     "alpha_switch_dB_per_cm" => 1.5, "alpha_routing_dB_per_cm" => 0.2, "stage_length_um" => 400.0,
                                     "element_width_um" => 25.0, "fill" => 0.5, "coupler_reflection_dB" => -47.9,
                                     "couplers_per_stage" => 2),
    "targets" => Dict{String,Any}("il_max_dB" => 2.0, "return_loss_dB" => -38.0, "reticle_mm2" => 858.0))

"`Budget` from the `technology` object of a specification (missing keys keep the `Budget` defaults)."
function budget_of(tech::AbstractDict)
    known = Set(first.(TECH_KEYS))
    push!(known, "coupler_reflection_dB", "couplers_per_stage", "coupler_kappa", "coupler_excess_dB", "element_floor_dB", "idle_elements", "heater_power_mW")
    for k in keys(tech)
        k in known || throw(ArgumentError("technology: unknown key \"$k\""))
    end
    kw = Dict{Symbol,Any}()
    for (k, f) in TECH_KEYS
        haskey(tech, k) || continue
        v = tech[k]; v isa Real || throw(ArgumentError("technology.$k must be a number"))
        v >= 0 || throw(ArgumentError("technology.$k must not be negative"))
        kw[f] = f == :n_via ? Int(v) : Float64(v)
    end
    get(kw, :fill, 0.5) > 0 || throw(ArgumentError("technology.fill must be positive"))
    Budget(; kw...)
end

"""
    elements_of_tech(tech) -> Vector{ElementModel} or nothing

Switch-element models, one per wavelength, when the technology gives `coupler_kappa` (a number or one value per
wavelength), with optional `coupler_excess_dB` (same shape) and `element_floor_dB` (default -35). `ElementModel` rests
idle elements in the heated state (arm phase pi), which leaks only the floor; `"idle_elements": "unheated"` exchanges
the two states, so that idle elements take no power and leak (1 - 2 kappa)^2.
"""
function elements_of_tech(tech)
    haskey(tech, "coupler_kappa") || return nothing
    k = tech["coupler_kappa"]; ks = k isa AbstractVector ? Float64.(k) : [Float64(k)]
    e = get(tech, "coupler_excess_dB", 0.0); es = e isa AbstractVector ? Float64.(e) : fill(Float64(e), length(ks))
    length(es) == length(ks) || throw(ArgumentError("technology.coupler_excess_dB must have one value per coupler_kappa"))
    fl = Float64(get(tech, "element_floor_dB", -35.0)); idle = get(tech, "idle_elements", "heated")
    idle in ("heated", "unheated") || throw(ArgumentError("technology.idle_elements must be \"heated\" or \"unheated\""))
    Es = [ElementModel(a; il_dc_dB = b, floor_dB = fl) for (a, b) in zip(ks, es)]
    idle == "heated" ? Es : [ElementModel((E.t[2], E.t[1]), (E.leak[2], E.leak[1])) for E in Es]     # the resting state is the one without heater power
end
"""
    heated_elements(F, a, b) -> number of elements of the connection a -> b that need heater power

For `idle_elements = "unheated"`: the heated elements are those whose state bit is 1, the ones in the binary
expansions of the two selector branches and the two hub terminals; idle elements take no power.
"""
heated_elements(F::Fabric, a::Integer, b::Integer) = (r = route(F, a, b); count_ones(r[2]) + count_ones(r[3]) + count_ones(r[4]) + count_ones(r[5]))
"Loss matrix: the stage model of the budget, or, with element models and switch-and-select hubs, the worst wavelength of the state-dependent loss."
loss_matrix(F::Fabric, B::Budget, Es) = (Es === nothing || F.hub != :sas) ? il_matrix(F, B) :
                                        reduce((x, y) -> max.(x, y), [il_matrix(F, B, E) for E in Es])

const POL_KEYS = ("il_pbs_te_dB", "il_pbs_tm_dB", "leak_te_dB", "leak_tm_dB", "il_rotator_dB", "cascade", "cascade_te")
"Polarisation-diversity numbers of a specification (`polarisation` object), or nothing."
function polarisation_of(spec)
    haskey(spec, "polarisation") || return nothing
    p = spec["polarisation"]
    for k in keys(p); k in POL_KEYS || throw(ArgumentError("polarisation: unknown key \"$k\"")); end
    for k in POL_KEYS[1:5]; haskey(p, k) || throw(ArgumentError("polarisation needs \"$k\"")); end
    polarisation_diversity(0.0; il_pbs_te = p["il_pbs_te_dB"], il_pbs_tm = p["il_pbs_tm_dB"], leak_te_dB = p["leak_te_dB"],
                           leak_tm_dB = p["leak_tm_dB"], il_rot = p["il_rotator_dB"], cascade = Int(get(p, "cascade", 1)),
                           cascade_te = Int(get(p, "cascade_te", get(p, "cascade", 1))))
end

function candidates(arch::AbstractDict, ports::Int)
    get(arch, "family", "projective-plane") == "projective-plane" ||
        throw(ArgumentError("architecture.family must be \"projective-plane\""))
    qv = get(arch, "q", "auto"); gv = get(arch, "ports_per_point", "auto"); hv = get(arch, "hub", "auto")
    qs = qv == "auto" ? Int.(get(arch, "q_candidates", Any[2, 3, 4, 5, 7, 8, 9, 11, 13])) : [Int(qv)]
    hubs = hv == "auto" ? [:sas, :xbar] : [Symbol(hv)]
    all(h -> h in (:sas, :xbar), hubs) || throw(ArgumentError("architecture.hub must be \"auto\", \"sas\" or \"xbar\""))
    over = Float64(get(arch, "max_overbuild", 1.4))
    out = Tuple{Int,Int,Symbol}[]
    for q in qs
        n = q^2 + q + 1
        g = gv == "auto" ? cld(ports, n) : Int(gv)
        n * g >= ports || throw(ArgumentError("PG(2,$q) with $g port(s) per point has only $(n * g) ports, $ports requested"))
        for h in hubs; push!(out, (q, g, h)); end
    end
    if qv == "auto" && gv == "auto"
        keep = filter(c -> (c[1]^2 + c[1] + 1) * c[2] <= over * ports, out)
        out = isempty(keep) ? (m = minimum(c -> (c[1]^2 + c[1] + 1) * c[2], out); filter(c -> (c[1]^2 + c[1] + 1) * c[2] == m, out)) : keep
    end
    out
end

r4(x) = round(Float64(x); digits = 4)

# ------------------------------------------------------------------ design
"""
    design(spec; log = nothing) -> Obj

Design the switch described by a `pg-ocs-spec/1` specification. For every candidate (q, ports per point, hub type)
and layout the fibre-to-fibre loss of all connections is evaluated on the block floorplan; the best `ports` inputs
and outputs are kept; the candidate with the best objective (`il_max`, `il_mean` or `elements`) is returned as a
`pg-ocs-design/1` object with its netlist, routing table, floorplan, loss statistics and the verdict on the targets.
"""
function design(spec::AbstractDict; log = nothing)
    get(spec, "format", "") == SPEC_FORMAT || throw(ArgumentError("specification format must be \"$SPEC_FORMAT\""))
    haskey(spec, "ports") || throw(ArgumentError("specification needs \"ports\""))
    ports = spec["ports"]; (ports isa Integer && ports >= 2) || throw(ArgumentError("\"ports\" must be an integer >= 2"))
    arch = get(spec, "architecture", Dict{String,Any}()); tech = get(spec, "technology", Dict{String,Any}())
    targ = get(spec, "targets", Dict{String,Any}())
    objective = get(spec, "objective", "il_max")
    objective in ("il_max", "il_mean", "elements") || throw(ArgumentError("objective must be il_max, il_mean or elements"))
    B = budget_of(tech); Es = elements_of_tech(tech); pol = polarisation_of(spec)
    full = get(arch, "layout_search", "full") == "full"
    best = nothing; table = Any[]; layouts = Dict{Int,Vector{NTuple{2,Int}}}()
    for (q, g, hub) in candidates(arch, Int(ports))
        lay = get!(layouts, q) do
            full ? unique([(1, 0), (F1 = optimise_layout(q; objective = :max); (F1.t, F1.c)),
                           (F2 = optimise_layout(q; objective = :sum); (F2.t, F2.c))]) : [(1, 0)]
        end
        cb = nothing
        for (t, c) in lay
            F = Fabric(q; g = g, hub = hub, t = t, c = c)
            IL = loss_matrix(F, B, Es); rows, cols = downselect(IL, Int(ports)); S = IL[rows, cols]
            el = element_counts(F).total
            score = objective == "il_max" ? (maximum(S), mean(S)) : objective == "il_mean" ? (mean(S), maximum(S)) : (Float64(el), maximum(S))
            (cb === nothing || score < cb.score) && (cb = (F = F, rows = rows, cols = cols, S = S, score = score, el = el))
        end
        push!(table, obj("q" => q, "ports_per_point" => g, "hub" => String(hub), "ports_built" => cb.F.N, "hub_size" => cb.F.H,
                         "il_max_dB" => r4(maximum(cb.S)), "il_mean_dB" => r4(mean(cb.S)), "elements" => cb.el,
                         "chip_side_mm" => r4(footprint(cb.F, B).side_mm)))
        log === nothing || log(@sprintf("  PG(2,%d) g=%d %-4s  N=%3d  IL max %.2f mean %.2f dB  %d elements", q, g, hub, cb.F.N, maximum(cb.S),
                                        mean(cb.S), cb.el))
        (best === nothing || cb.score < best.score) && (best = cb)
    end
    F = best.F; S = best.S; P = F.P; q = P.q; fp = footprint(F, B); ec = element_counts(F)
    # worst connection and its breakdown
    ia, ib = Tuple(argmax(S)); a = best.rows[ia]; b = best.cols[ib]; m = path_metrics(F, a, b); ld, ll = path_lengths(F, B, m)
    worst = obj("input" => a, "output" => b, "hub" => route(F, a, b)[1], "stages" => m[1], "crossings_hub" => m[2],
                "crossings_longhaul" => m[3], "transitions" => B.n_via, "length_switch_cm" => r4(ld), "length_routing_cm" => r4(ll),
                "breakdown_dB" => obj("facets" => r4(2B.il_fiber),
                                      "stages" => r4((Es === nothing || F.hub != :sas) ? m[1] * B.il_mzi : maximum(element_il(F, E, a, b) for E in Es)),
                                      "crossings" => r4(m[2] * B.il_x_hub + m[3] * B.il_x_long), "transitions" => r4(B.n_via * B.il_via),
                                      "propagation_switch" => r4(ld * B.alpha_dev), "propagation_routing" => r4(ll * B.alpha_long)))
    v = sort(vec(S)); nb = 24; lo = floor(v[1] * 10) / 10; hi = ceil(v[end] * 10) / 10; hi == lo && (hi = lo + 0.1)
    edges = [lo + (hi - lo) * j / nb for j in 0:nb]
    counts = [count(x -> edges[j] <= x < edges[j+1] || (j == nb && x == edges[end]), v) for j in 1:nb]
    loss = obj("connections" => length(v), "il_min_dB" => r4(v[1]), "il_median_dB" => r4(median(v)), "il_mean_dB" => r4(mean(v)),
               "il_p95_dB" => r4(quantile(v, 0.95)), "il_max_dB" => r4(v[end]),
               "histogram" => obj("edges_dB" => r4.(edges), "counts" => counts), "worst_connection" => worst)
    # return loss from the coupler reflections along a path
    rl = nothing
    if haskey(tech, "coupler_reflection_dB")
        nc = Int(get(tech, "couplers_per_stage", 2)) * maximum(path_metrics(F, x, y)[1] for x in best.rows, y in best.cols)
        Rc = Float64(tech["coupler_reflection_dB"])
        rl = obj("couplers_per_path" => nc, "coupler_reflection_dB" => Rc, "incoherent_sum_dB" => r4(Rc + 10log10(nc)),
                 "coherent_worst_dB" => r4(Rc + 20log10(nc)), "note" => "on-chip couplers only, before round-trip loss; facets not modelled")
    end
    # crosstalk from the element leaks (switch-and-select hubs with an element model)
    xt = nothing
    if Es !== nothing && F.hub == :sas
        w = -Inf; c = -Inf
        for E in Es
            pw, x = worst_crosstalk(F, E, best.rows, best.cols; restarts = 3, sweeps = 1, seed = 7)
            w = max(w, x); c = max(c, crosstalk(F, pw, E).worst_coherent_dB)
        end
        xt = obj("worst_found_dB" => r4(w), "in_phase_worst_dB" => r4(c), "element_floor_dB" => Float64(get(tech, "element_floor_dB", -35.0)),
                 "note" => "element leaks followed through every waveguide; search over permutations, a lower bound on the worst case; crossings not included")
    end
    # heater power, when idle elements rest unheated: only the heated elements of the connections draw power
    ht = nothing
    if haskey(tech, "heater_power_mW")
        get(tech, "idle_elements", "heated") == "unheated" || throw(ArgumentError("technology.heater_power_mW needs \"idle_elements\": \"unheated\""))
        F.hub == :sas || throw(ArgumentError("technology.heater_power_mW needs switch-and-select hubs"))
        P1 = Float64(tech["heater_power_mW"]); nh = [heated_elements(F, a, b) for a in best.rows, b in best.cols]
        bound = sum(maximum(nh; dims = 2))                                       # every input on its most expensive output (not a permutation: an upper bound)
        ht = obj("power_per_element_mW" => P1, "heated_per_connection_mean" => r4(mean(nh)), "heated_per_connection_max" => maximum(nh),
                 "mean_W" => r4(Int(ports) * mean(nh) * P1 * 1e-3), "bound_W" => r4(bound * P1 * 1e-3),
                 "note" => "mean over all connections of the used ports; the bound takes the most expensive output of every input")
    end
    # polarisation diversity: two fabrics
    ilv = v[end] + (pol === nothing ? 0.0 : max(pol.il_te, pol.il_tm)); area = (pol === nothing ? 1 : 2) * fp.area_mm2
    polo = pol === nothing ? nothing :
           obj("fabrics" => 2, "added_loss_te_dB" => r4(pol.il_te), "added_loss_tm_dB" => r4(pol.il_tm), "pdl_dB" => r4(pol.pdl),
               "wrong_fabric_light_dB" => r4(max(pol.wrong_path_te_dB, pol.wrong_path_tm_dB)), "il_max_dB" => r4(ilv), "area_mm2" => r4(area),
               "elements" => 2 * ec.total)
    # verdict
    verdict = Any[]
    haskey(targ, "il_max_dB") && push!(verdict, obj("target" => "il_max_dB", "limit" => targ["il_max_dB"], "value" => r4(ilv),
                                                    "met" => ilv <= targ["il_max_dB"]))
    haskey(targ, "reticle_mm2") && push!(verdict, obj("target" => "reticle_mm2", "limit" => targ["reticle_mm2"], "value" => r4(area),
                                                      "met" => area <= targ["reticle_mm2"]))
    if haskey(targ, "crosstalk_dB")
        xt === nothing ? push!(verdict, obj("target" => "crosstalk_dB", "limit" => targ["crosstalk_dB"], "value" => nothing, "met" => false,
                                            "note" => "no coupler_kappa in the technology (or crossbar hubs): not evaluated")) :
        push!(verdict, obj("target" => "crosstalk_dB", "limit" => targ["crosstalk_dB"], "value" => xt[1].second,
                           "met" => xt[1].second <= targ["crosstalk_dB"], "note" => "element leaks only; a lower bound on the worst case"))
    end
    if haskey(targ, "pdl_dB")
        pol === nothing ? push!(verdict, obj("target" => "pdl_dB", "limit" => targ["pdl_dB"], "value" => nothing, "met" => false,
                                             "note" => "no polarisation object: the switch handles one polarisation only")) :
        push!(verdict, obj("target" => "pdl_dB", "limit" => targ["pdl_dB"], "value" => r4(pol.pdl), "met" => pol.pdl <= targ["pdl_dB"]))
    end
    if haskey(targ, "heater_power_W")
        ht === nothing ? push!(verdict, obj("target" => "heater_power_W", "limit" => targ["heater_power_W"], "value" => nothing, "met" => false,
                                            "note" => "no heater_power_mW in the technology: not evaluated")) :
        push!(verdict, obj("target" => "heater_power_W", "limit" => targ["heater_power_W"], "value" => ht[5].second, "met" => ht[5].second <= targ["heater_power_W"],
                           "note" => "upper bound over all settings"))
    end
    if haskey(targ, "return_loss_dB")
        rl === nothing ? push!(verdict, obj("target" => "return_loss_dB", "limit" => targ["return_loss_dB"], "value" => nothing, "met" => false,
                                            "note" => "no coupler_reflection_dB in the technology: not evaluated")) :
        push!(verdict, obj("target" => "return_loss_dB", "limit" => targ["return_loss_dB"], "value" => rl[3].second,
                           "met" => rl[4].second <= targ["return_loss_dB"],
                           "note" => "value = incoherent sum; met only if the coherent worst case is below the limit"))
    end
    points = [obj("id" => i, "ports" => collect(i * F.g + 1:(i + 1) * F.g), "hubs" => [F.branch[i+1, r] for r in 1:q+1]) for i in 0:P.n-1]
    hubs = [obj("id" => k, "position" => F.lpos[k+1], "points" => points_on_line(P, k)) for k in 0:P.n-1]
    links = [[p, r, F.branch[point_of(F, p)+1, r+1], terminal(F, F.branch[point_of(F, p)+1, r+1], p), F.xlong[p, r+1]]
             for p in 1:F.N for r in 0:q]
    obj("format" => DESIGN_FORMAT, "name" => get(spec, "name", "ocs"), "ports" => Int(ports), "objective" => objective,
        "plane" => obj("q" => q, "points" => P.n, "lines" => P.n, "points_per_line" => q + 1, "difference_set" => P.D),
        "fabric" => obj("ports_per_point" => F.g, "ports_built" => F.N, "spare_ports" => F.N - Int(ports), "hub" => String(F.hub),
                        "hub_size" => F.H, "hubs" => P.n, "layout" => obj("t" => F.t, "c" => F.c), "strict_sense_nonblocking" => true,
                        "selector_tree_depth" => clog2(q + 1), "hub_tree_depth" => F.hub == :sas ? clog2(F.H) : 0,
                        "elements" => obj("selectors" => ec.selectors, "per_hub" => ec.hub_each, "total" => ec.total),
                        "longhaul_waveguides" => ec.longhaul),
        "used_ports" => obj("inputs" => best.rows, "outputs" => best.cols),
        "netlist" => obj("points" => points, "hubs" => hubs, "longhaul_link_columns" => ["port", "branch", "hub", "hub_terminal", "crossings"],
                         "longhaul_links" => links, "note" => "input side; the output side is the mirror image with the same table"),
        "routing" => obj("rule" => "point(port) = (port-1) div g; for points i != j: delta = (i-j) mod n, (d1,d2) = difference_pairs[delta], hub = (i-d1) mod n; " *
                                   "for i == j any hub through i; hub terminal = rank of the point on the hub (points sorted) * g + (port-1) mod g",
                         "difference_pair_columns" => ["delta", "d1", "d2"],
                         "difference_pairs" => [[d, P.dpair[d]...] for d in 1:P.n-1]),
        "technology" => vcat(Obj([k => getfield(B, f) for (k, f) in TECH_KEYS]),
                             Obj([k => tech[k] for k in ("coupler_kappa", "coupler_excess_dB", "element_floor_dB", "idle_elements", "heater_power_mW") if haskey(tech, k)])),
        "floorplan" => obj("area_mm2" => r4(fp.area_mm2), "side_mm" => r4(fp.side_mm), "hub_side_mm" => r4(fp.hub_side_mm),
                           "note" => "block estimate from the element count; not a routed layout"),
        "loss" => loss, "return_loss" => rl, "crosstalk" => xt, "heaters" => ht, "polarisation" => polo, "targets" => verdict, "meets_targets" => !isempty(verdict) && all(t -> t[4].second, verdict),
        "candidates" => table)
end

"Rebuild the `Fabric` of a design object (as returned by `design` or read back with `json_parse`)."
function fabric_of(d)
    dget(d, "format") == DESIGN_FORMAT || throw(ArgumentError("design format must be \"$DESIGN_FORMAT\""))
    pl = dget(d, "plane"); fa = dget(d, "fabric"); lay = dget(fa, "layout")
    F = Fabric(Int(dget(pl, "q")); g = Int(dget(fa, "ports_per_point")), hub = Symbol(dget(fa, "hub")), t = Int(dget(lay, "t")),
               c = Int(dget(lay, "c")))
    F.P.D == Int.(dget(pl, "difference_set")) ||
        throw(ArgumentError("design: difference set does not match this version of the plane construction"))
    F
end
"Field `k` of a design object, whether it is the `Obj` returned by `design` or a `Dict` read back from JSON."
function dget(o, k)
    o isa Obj || return o[k]
    j = findfirst(p -> p.first == k, o); j === nothing && throw(KeyError(k))
    o[j].second
end

"Bits (most significant first) that steer a binary tree of `depth` levels to leaf `r`."
tree_bits(r::Integer, depth::Integer) = depth == 0 ? "" : string(r; base = 2, pad = depth)

"""
    route_request(design, request) -> Obj

Compile a `pg-ocs-request/1` object (`"connections": [[input, output], ...]`, ports from `used_ports`) into a
`pg-ocs-program/1` object: for each connection the hub, the selector branches with their tree bits, the hub
terminals and the loss; the program is traced before it is returned (`"verified"`).
"""
function route_request(d, req::AbstractDict)
    get(req, "format", "") == REQUEST_FORMAT || throw(ArgumentError("request format must be \"$REQUEST_FORMAT\""))
    F = fabric_of(d); tech = Dict{String,Any}(String(k) => v for (k, v) in pairs(Dict(dget(d, "technology"))))
    B = budget_of(tech); Es = elements_of_tech(tech); IL = loss_matrix(F, B, Es)
    used = dget(d, "used_ports"); ins = Set(Int.(dget(used, "inputs"))); outs = Set(Int.(dget(used, "outputs")))
    perm = zeros(Int, F.N); rows = Any[]
    for c in get(req, "connections", Any[])
        (c isa AbstractVector && length(c) == 2 && all(x -> x isa Integer, c)) || throw(ArgumentError("a connection is [input, output]"))
        a, b = Int(c[1]), Int(c[2])
        a in ins || throw(ArgumentError("input $a is not a used input port of this design"))
        b in outs || throw(ArgumentError("output $b is not a used output port of this design"))
        perm[a] == 0 || throw(ArgumentError("input $a is requested twice"))
        perm[a] = b
    end
    pr = compile(F, perm)                                   # throws if an output is requested twice
    ds = clog2(F.P.q + 1); dh = F.hub == :sas ? clog2(F.H) : 0
    for a in 1:F.N
        b = perm[a]; b == 0 && continue
        k, ri, ro, ti, to = route(F, a, b)
        push!(rows, obj("input" => a, "output" => b, "hub" => k, "input_branch" => ri, "input_tree_bits" => tree_bits(ri, ds),
                        "hub_in" => ti, "hub_out" => to, "hub_demux_bits" => tree_bits(to, dh), "hub_mux_bits" => tree_bits(ti, dh),
                        "output_branch" => ro, "output_tree_bits" => tree_bits(ro, ds), "il_dB" => r4(IL[a, b])))
    end
    bk = buckets(F, perm)
    obj("format" => PROGRAM_FORMAT, "design" => dget(d, "name"), "connections" => rows, "verified" => verify(F, pr, perm),
        "hubs_in_use" => count(k -> any(>=(0), @view pr.hub[k, :]), 1:F.P.n),
        "buckets" => [obj("d1" => k[1], "d2" => k[2], "inputs" => v) for (k, v) in sort!(collect(bk); by = first)])
end

# ------------------------------------------------------------------ pictures
"Geometry of the three-column fabric picture: (y of point i, y of hub k) for a drawing of height `hgt`."
function fabric_geometry(F::Fabric, hgt)
    n = F.P.n; dy = hgt / (n - 1)
    [hgt - i * dy for i in 0:n-1], [hgt - F.lpos[k+1] * dy for k in 0:n-1]
end

"""
    fabric_tikz(F; highlight = (a, b), height = 9.0, width = 10.0) -> String

TikZ picture (a `tikzpicture` environment) of the fabric: the input point groups on the left, the hubs in the
middle, the output point groups on the right, every incidence as a line, and the route of the connection
`highlight` with all waveguides of its input point and of its hub emphasised.
"""
function fabric_tikz(F::Fabric; highlight = (1, F.N), height = 9.0, width = 10.0)
    P = F.P; n = P.n; yp, yh = fabric_geometry(F, height); xi = 0.0; xh = width / 2; xo = width
    a, b = highlight; i = point_of(F, a); j = point_of(F, b); k = route(F, a, b)[1]
    io = IOBuffer(); f(x) = @sprintf("%.3f", x)
    println(io, "\\begin{tikzpicture}[x=1cm,y=1cm,line cap=round]")
    println(io, "  % generated by OCSCAD.fabric_tikz: PG(2,$(P.q)), $(F.g) port(s) per point, connection $a -> $b through hub $k")
    for (x0, x1, side) in ((xi, xh, :in), (xh, xo, :out))
        print(io, "  \\draw[black!28,line width=0.15pt]")
        for p in 0:n-1, kk in lines_through(P, p)
            side == :in ? print(io, " (", f(x0 + 0.12), ",", f(yp[p+1]), ")--(", f(x1 - 0.2), ",", f(yh[kk+1]), ")") :
                          print(io, " (", f(x0 + 0.2), ",", f(yh[kk+1]), ")--(", f(x1 - 0.12), ",", f(yp[p+1]), ")")
        end
        println(io, ";")
    end
    print(io, "  \\draw[blue!55,line width=0.5pt]")                       # all hubs of the input point, all outputs of the hub
    for kk in lines_through(P, i); print(io, " (", f(xi + 0.12), ",", f(yp[i+1]), ")--(", f(xh - 0.2), ",", f(yh[kk+1]), ")"); end
    for p in points_on_line(P, k); print(io, " (", f(xh + 0.2), ",", f(yh[k+1]), ")--(", f(xo - 0.12), ",", f(yp[p+1]), ")"); end
    println(io, ";")
    println(io, "  \\draw[red!80!black,line width=1.3pt] (", f(xi + 0.12), ",", f(yp[i+1]), ")--(", f(xh - 0.2), ",", f(yh[k+1]), ") (",
            f(xh + 0.2), ",", f(yh[k+1]), ")--(", f(xo - 0.12), ",", f(yp[j+1]), ");")
    for p in 0:n-1
        println(io, "  \\fill[", p == i ? "red!80!black" : "black", "] (", f(xi), ",", f(yp[p+1]), ") circle (0.055);",
                " \\fill[", p == j ? "red!80!black" : "black", "] (", f(xo), ",", f(yp[p+1]), ") circle (0.055);")
    end
    for kk in 0:n-1
        println(io, "  \\filldraw[fill=", kk == k ? "red!25" : "black!10", ",draw=black,line width=0.3pt] (", f(xh - 0.2), ",", f(yh[kk+1] - 0.09),
                ") rectangle (", f(xh + 0.2), ",", f(yh[kk+1] + 0.09), ");")
    end
    lab(x, y, anchor, t) = println(io, "  \\node[anchor=", anchor, ",font=\\scriptsize] at (", f(x), ",", f(y), ") {", t, "};")
    lab(xi - 0.15, yp[i+1], "east", "\$P_{$i}\$"); lab(xo + 0.15, yp[j+1], "west", "\$P_{$j}\$"); yh[k+1] > height / 2 ? lab(xh + 0.3, yh[k+1], "west", "\$L_{$k}\$") : lab(xh, yh[k+1] - 0.2, "north", "\$L_{$k}\$")
    lab(xi, height + 0.55, "south", "$(n) input groups \$\\times\$ $(F.g) fibres")
    lab(xh, height + 0.55, "south", "$(n) hubs, $(F.H)\$\\times\$$(F.H)")
    lab(xo, height + 0.55, "south", "$(n) output groups \$\\times\$ $(F.g) fibres")
    println(io, "\\end{tikzpicture}")
    String(take!(io))
end

"""
    fabric_svg(F; highlight = (a, b), width = 680, height = 560) -> String

The same picture as `fabric_tikz` as a standalone SVG document.
"""
function fabric_svg(F::Fabric; highlight = (1, F.N), width = 680, height = 560)
    P = F.P; n = P.n; top = 46.0; hgt = height - top - 24.0
    yp, yh = fabric_geometry(F, hgt); Y(v) = top + (hgt - v)
    xi = 90.0; xh = width / 2; xo = width - 90.0
    a, b = highlight; i = point_of(F, a); j = point_of(F, b); k = route(F, a, b)[1]
    io = IOBuffer(); f(x) = @sprintf("%.1f", x)
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 $width $height\" font-family=\"sans-serif\" font-size=\"12\">")
    print(io, "<path fill=\"none\" stroke=\"#8a8a8a\" stroke-opacity=\"0.45\" stroke-width=\"0.5\" d=\"")
    for p in 0:n-1, kk in lines_through(P, p)
        print(io, "M", f(xi + 5), " ", f(Y(yp[p+1])), "L", f(xh - 12), " ", f(Y(yh[kk+1])), "M", f(xh + 12), " ", f(Y(yh[kk+1])), "L", f(xo - 5), " ", f(Y(yp[p+1])))
    end
    println(io, "\"/>")
    print(io, "<path fill=\"none\" stroke=\"#3b6fd4\" stroke-width=\"1.2\" d=\"")
    for kk in lines_through(P, i); print(io, "M", f(xi + 5), " ", f(Y(yp[i+1])), "L", f(xh - 12), " ", f(Y(yh[kk+1]))); end
    for p in points_on_line(P, k); print(io, "M", f(xh + 12), " ", f(Y(yh[k+1])), "L", f(xo - 5), " ", f(Y(yp[p+1]))); end
    println(io, "\"/>")
    println(io, "<path fill=\"none\" stroke=\"#c0392b\" stroke-width=\"3\" d=\"M", f(xi + 5), " ", f(Y(yp[i+1])), "L", f(xh - 12), " ", f(Y(yh[k+1])),
            "M", f(xh + 12), " ", f(Y(yh[k+1])), "L", f(xo - 5), " ", f(Y(yp[j+1])), "\"/>")
    for p in 0:n-1
        println(io, "<circle cx=\"", f(xi), "\" cy=\"", f(Y(yp[p+1])), "\" r=\"3.2\" fill=\"", p == i ? "#c0392b" : "#555", "\"/>",
                "<circle cx=\"", f(xo), "\" cy=\"", f(Y(yp[p+1])), "\" r=\"3.2\" fill=\"", p == j ? "#c0392b" : "#555", "\"/>")
    end
    for kk in 0:n-1
        println(io, "<rect x=\"", f(xh - 12), "\" y=\"", f(Y(yh[kk+1]) - 5), "\" width=\"24\" height=\"10\" rx=\"2\" fill=\"", kk == k ? "#f3b4ab" : "#d9d9d9",
                "\" stroke=\"#555\" stroke-width=\"0.6\"/>")
    end
    t(x, y, anchor, s) = println(io, "<text x=\"", f(x), "\" y=\"", f(y), "\" text-anchor=\"", anchor, "\" fill=\"#333\">", s, "</text>")
    t(xi, 22, "middle", "$(n) input groups × $(F.g) fibres"); t(xh, 22, "middle", "$(n) hubs, $(F.H) × $(F.H)")
    t(xo, 22, "middle", "$(n) output groups × $(F.g) fibres")
    t(xi - 10, Y(yp[i+1]) + 4, "end", "point $i"); t(xo + 10, Y(yp[j+1]) + 4, "start", "point $j"); t(xh + 18, Y(yh[k+1]) + 4, "start", "hub $k")
    println(io, "</svg>")
    String(take!(io))
end

"""
    plane_tikz(P; lines = (0, 1), radius = 3.0) -> String

TikZ picture of the cyclic plane: the n points on a circle (point i at angle 360 i / n) and the chosen lines
k + D drawn as closed polygons; the line k+1 is the line k rotated by one step (the Singer automorphism).
"""
function plane_tikz(P::Plane; lines = (0, 1), radius = 3.0)
    n = P.n; io = IOBuffer(); f(x) = @sprintf("%.3f", x)
    xy(i) = (radius * sind(360 * i / n), radius * cosd(360 * i / n))
    cols = ("red!80!black", "blue!70", "green!50!black", "orange!90!black")
    println(io, "\\begin{tikzpicture}[x=1cm,y=1cm,line join=round]")
    println(io, "  % generated by OCSCAD.plane_tikz: PG(2,$(P.q)), D = $(P.D)")
    println(io, "  \\draw[black!30,line width=0.3pt] (0,0) circle (", f(radius), ");")
    for (m, k) in enumerate(lines)
        pts = points_on_line(P, k)
        print(io, "  \\draw[", cols[mod1(m, length(cols))], ",line width=", m == 1 ? "1.0pt" : "0.6pt", "]")
        for p in pts; x, y = xy(p); print(io, " (", f(x), ",", f(y), ")--"); end
        println(io, "cycle;")
    end
    on = Set(Iterators.flatten(points_on_line(P, k) for k in lines))
    for i in 0:n-1
        x, y = xy(i)
        println(io, "  \\fill[", i in on ? "black" : "black!45", "] (", f(x), ",", f(y), ") circle (", i in on ? "0.07" : "0.045", ");")
        (i in on || n <= 13) && println(io, "  \\node[font=\\scriptsize] at (", f(1.12x), ",", f(1.12y), ") {$i};")
    end
    println(io, "\\end{tikzpicture}")
    String(take!(io))
end

"""
    torus_tikz(P; lines = (0, 1), cell = 0.95) -> String

TikZ picture of the plane on its torus Z_a x Z_b (n = a b, the two smallest coprime factors that give n): the cell
in row r, column c holds the residue i with i = r (mod a), i = c (mod b). The points of the chosen lines are
marked; line k + 1 is line k moved one step along the diagonal. For a square order the rows are Baer subplanes.
"""
function torus_tikz(P::Plane; lines = (0, 1), cell = 0.95)
    dims = torus_dims(P.n); length(dims) >= 2 || throw(ArgumentError("n = $(P.n) is a prime power: the plane lives on a ring, not a torus"))
    a = dims[1]; b = P.n ÷ a; gcd(a, b) == 1 || throw(ArgumentError("torus_tikz: no coprime splitting of n = $(P.n)"))
    io = IOBuffer(); f(x) = @sprintf("%.3f", x)
    cols = ("red!80!black", "blue!70", "green!50!black")
    println(io, "\\begin{tikzpicture}[x=$(cell)cm,y=$(cell)cm]")
    println(io, "  % generated by OCSCAD.torus_tikz: PG(2,$(P.q)) on the torus Z_$(a) x Z_$(b), D = $(P.D)")
    for r in 0:a-1
        println(io, "  \\fill[", isodd(r) ? "black!6" : "black!12", "] (-0.5,", f(-r - 0.5), ") rectangle (", f(b - 0.5), ",", f(-r + 0.5), ");")
        println(io, "  \\node[anchor=east,font=\\scriptsize] at (-0.6,", f(-r), ") {\$i\\equiv $(r)\$};")
    end
    for c in 0:b-1; println(io, "  \\node[font=\\scriptsize] at (", f(c), ",0.85) {$(c)};"); end
    on = Dict{Int,Int}()
    for (m, k) in enumerate(lines), p in points_on_line(P, k); haskey(on, p) || (on[p] = m); end
    for i in 0:P.n-1
        x = mod(i, b); y = -mod(i, a)
        if haskey(on, i)
            println(io, "  \\node[circle,fill=", cols[mod1(on[i], 3)], ",text=white,inner sep=1.2pt,font=\\scriptsize] at (", f(x), ",", f(y), ") {$(i)};")
        else
            println(io, "  \\node[font=\\tiny,text=black!55] at (", f(x), ",", f(y), ") {$(i)};")
        end
    end
    println(io, "  \\node[font=\\scriptsize,anchor=south] at (", f((b - 1) / 2), ",1.15) {\$i \\bmod $(b)\$};")
    println(io, "\\end{tikzpicture}")
    String(take!(io))
end

end # module
