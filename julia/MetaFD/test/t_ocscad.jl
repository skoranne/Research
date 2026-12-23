# OCS CAD (src/ocs_cad.jl, add-on module OCSCAD on top of PGOCS): JSON reader / writer, specification -> design,
# design -> element programs, pictures. References: round trips, an independent recomputation of the loss statistics
# from the rebuilt fabric, and the documented routing rule applied to the JSON tables alone.
addon("pgocs.jl"); addon("ocs_cad.jl")
using Random, Statistics
const CAD = OCSCAD

"Hub of the connection a -> b computed from the design JSON only (the rule printed in design.routing.rule)."
function cad_rule_hub(d, a, b)
    g = d["fabric"]["ports_per_point"]; n = d["plane"]["points"]
    i = (a - 1) ÷ g; j = (b - 1) ÷ g
    i == j && return nothing
    row = d["routing"]["difference_pairs"][mod(i - j, n)]
    mod(i - row[2], n)
end

@testset "ocscad: JSON reader and writer" begin
    x = Dict{String,Any}("a" => 1, "b" => -2.5, "c" => "q\"uo\\te\n\ttab é", "d" => Any[true, false, nothing], "e" => Dict{String,Any}(),
                         "f" => Any[Any[1, 2], Any[3, 4.5e-3]], "g" => Any[], "h" => Any[Dict{String,Any}("k" => Any[1])])
    @test CAD.json_parse(CAD.json_string(x)) == x
    @test CAD.json_parse(" [1, 2.0, 1e3, -7, \"\\u0041\\/\"] ") == Any[1, 2.0, 1000.0, -7, "A/"]
    @test CAD.json_parse("3") isa Int && CAD.json_parse("3.0") isa Float64 && CAD.json_parse("null") === nothing
    @test CAD.json_string(CAD.obj("z" => 1, "a" => [1.5, 2])) == "{\n  \"z\": 1,\n  \"a\": [1.5, 2.0]\n}\n"      # Obj keeps key order
    @test CAD.json_string(Dict("z" => 1, "a" => 2)) == "{\n  \"a\": 2,\n  \"z\": 1\n}\n"                         # Dict is sorted
    for bad in ("{", "[1,]", "{\"a\":1,}", "[1] 2", "{\"a\":1,\"a\":2}", "tru", "\"abc", "[1 2]", "{a:1}", "01x", "\"\\q\"", "")
        @test_throws ArgumentError CAD.json_parse(bad)
    end
    @test_throws ArgumentError CAD.json_string(Dict("a" => 1 + 2im))
end

@testset "ocscad: specification checks" begin
    s = CAD.default_spec(136)
    @test s["format"] == CAD.SPEC_FORMAT && CAD.json_parse(CAD.json_string(s)) == s
    B = CAD.budget_of(s["technology"])
    @test (B.il_fiber, B.il_mzi, B.il_x_long, B.il_via, B.n_via, B.alpha_long, B.l_stage, B.w_cell, B.fill) ==
          (1.0, 0.1707, 0.0003, 0.075, 12, 0.2, 400.0, 25.0, 0.5)
    @test CAD.budget_of(Dict{String,Any}()) == PGOCS.Budget()
    @test_throws ArgumentError CAD.budget_of(Dict{String,Any}("il_fibre_dB" => 1.0))           # misspelt key is not ignored
    @test_throws ArgumentError CAD.budget_of(Dict{String,Any}("il_stage_dB" => -0.1))
    @test_throws ArgumentError CAD.budget_of(Dict{String,Any}("fill" => 0))
    for (k, v) in ("format" => "x", "ports" => 1, "ports" => 2.5, "objective" => "cost")
        t = CAD.default_spec(12); t["architecture"]["layout_search"] = "fast"; t[k] = v
        @test_throws ArgumentError CAD.design(t)
    end
    t = CAD.default_spec(12); delete!(t, "ports"); @test_throws ArgumentError CAD.design(t)
    t = CAD.default_spec(40); t["architecture"]["q"] = 2; t["architecture"]["ports_per_point"] = 3      # 21 ports < 40
    @test_throws ArgumentError CAD.design(t)
    t = CAD.default_spec(12); t["architecture"]["hub"] = "benes"; @test_throws ArgumentError CAD.design(t)
end

@testset "ocscad: design, verdict, JSON round trip, routing rule, programs" begin
    spec = CAD.default_spec(12; name = "t12"); spec["architecture"]["q_candidates"] = Any[2, 3]
    spec["targets"] = Dict{String,Any}("il_max_dB" => 20.0, "reticle_mm2" => 858.0, "return_loss_dB" => -10.0)
    d0 = CAD.design(spec)
    d = CAD.json_parse(CAD.json_string(d0))                         # everything below uses the JSON text only
    @test d["format"] == CAD.DESIGN_FORMAT && d["name"] == "t12" && d["ports"] == 12
    @test length(d["candidates"]) == 4                              # q in (2, 3) x hub in (sas, xbar)
    @test d["fabric"]["ports_built"] >= 12 && d["fabric"]["spare_ports"] == d["fabric"]["ports_built"] - 12
    @test length(d["used_ports"]["inputs"]) == 12 && allunique(d["used_ports"]["inputs"]) && length(d["used_ports"]["outputs"]) == 12
    F = CAD.fabric_of(d); q = F.P.q; n = F.P.n
    @test (F.P.q, F.g, String(F.hub), F.t, F.c) == (d["plane"]["q"], d["fabric"]["ports_per_point"], d["fabric"]["hub"],
                                                   d["fabric"]["layout"]["t"], d["fabric"]["layout"]["c"])
    @test d["plane"]["difference_set"] == F.P.D && PGOCS.is_perfect_difference_set(Int.(d["plane"]["difference_set"]), n)
    # loss statistics recomputed from the rebuilt fabric
    B = CAD.budget_of(Dict{String,Any}(d["technology"]))
    S = PGOCS.il_matrix(F, B)[d["used_ports"]["inputs"], d["used_ports"]["outputs"]]
    @test d["loss"]["il_max_dB"] ≈ maximum(S) atol = 1e-4
    @test d["loss"]["il_mean_dB"] ≈ mean(S) atol = 1e-4
    @test d["loss"]["il_min_dB"] ≈ minimum(S) atol = 1e-4
    @test sum(d["loss"]["histogram"]["counts"]) == 144 == d["loss"]["connections"]
    w = d["loss"]["worst_connection"]
    @test S[findfirst(==(w["input"]), d["used_ports"]["inputs"]), findfirst(==(w["output"]), d["used_ports"]["outputs"])] ≈ maximum(S)
    @test sum(values(w["breakdown_dB"])) ≈ maximum(S) atol = 1e-3
    best = argmin(c -> (c["il_max_dB"], c["il_mean_dB"]), d["candidates"])                 # objective il_max: the table's best row won
    @test (best["q"], best["hub"]) == (q, d["fabric"]["hub"])
    @test best["il_max_dB"] ≈ d["loss"]["il_max_dB"] atol = 1e-4
    # verdict: generous limits are met, the real ones are not
    @test d["meets_targets"] && all(t -> t["met"], d["targets"]) && length(d["targets"]) == 3
    spec2 = deepcopy(spec); spec2["targets"]["il_max_dB"] = 2.0; d2 = CAD.json_parse(CAD.json_string(CAD.design(spec2)))
    @test !d2["meets_targets"] && !only(t for t in d2["targets"] if t["target"] == "il_max_dB")["met"]
    @test d2["loss"]["il_max_dB"] == d["loss"]["il_max_dB"]
    rl = d["return_loss"]; nc = rl["couplers_per_path"]
    @test rl["incoherent_sum_dB"] ≈ -47.9 + 10log10(nc) atol = 1e-4
    @test rl["coherent_worst_dB"] ≈ -47.9 + 20log10(nc) atol = 1e-4
    spec3 = deepcopy(spec); spec3["targets"]["return_loss_dB"] = -38.0                      # -47.9 dB x many couplers: not met
    @test !CAD.json_parse(CAD.json_string(CAD.design(spec3)))["meets_targets"]
    spec4 = deepcopy(spec); delete!(spec4["technology"], "coupler_reflection_dB")           # not evaluated counts as not met
    d4 = CAD.design(spec4); @test CAD.dget(d4, "return_loss") === nothing && !CAD.dget(d4, "meets_targets")
    # netlist
    @test length(d["netlist"]["points"]) == n == length(d["netlist"]["hubs"])
    @test all(length(p["hubs"]) == q + 1 && length(p["ports"]) == F.g for p in d["netlist"]["points"])
    @test all(length(h["points"]) == q + 1 for h in d["netlist"]["hubs"])
    @test all(p["id"] in d["netlist"]["hubs"][k+1]["points"] for p in d["netlist"]["points"] for k in p["hubs"])
    L = d["netlist"]["longhaul_links"]
    @test length(L) == F.N * (q + 1) && allunique([(l[3], l[4]) for l in L])                # every hub terminal is dedicated
    @test all(l[5] == F.xlong[l[1], l[2]+1] for l in L)
    # the routing rule of the JSON reproduces the compiler for every pair of different points
    @test all(cad_rule_hub(d, a, b) == PGOCS.route(F, a, b)[1] for a in 1:F.N, b in 1:F.N if (a - 1) ÷ F.g != (b - 1) ÷ F.g)
    # programs
    rng = MersenneTwister(5); ins = shuffle(rng, d["used_ports"]["inputs"]); outs = shuffle(rng, d["used_ports"]["outputs"])
    req = Dict{String,Any}("format" => CAD.REQUEST_FORMAT, "connections" => Any[Any[a, b] for (a, b) in zip(ins, outs)])
    pr = CAD.json_parse(CAD.json_string(CAD.route_request(d, CAD.json_parse(CAD.json_string(req)))))
    @test pr["format"] == CAD.PROGRAM_FORMAT && pr["verified"] && length(pr["connections"]) == 12
    ds = d["fabric"]["selector_tree_depth"]; dh = d["fabric"]["hub_tree_depth"]
    for c in pr["connections"]
        k, ri, ro, ti, to = PGOCS.route(F, c["input"], c["output"])
        @test (c["hub"], c["input_branch"], c["output_branch"], c["hub_in"], c["hub_out"]) == (k, ri, ro, ti, to)
        @test parse(Int, c["input_tree_bits"]; base = 2) == ri && length(c["input_tree_bits"]) == ds == PGOCS.clog2(q + 1)
        @test length(c["hub_demux_bits"]) == dh && (dh == 0 || parse(Int, c["hub_demux_bits"]; base = 2) == to)
        @test c["il_dB"] ≈ PGOCS.path_il(F, B, c["input"], c["output"]) atol = 1e-4
    end
    @test sort(reduce(vcat, [b["inputs"] for b in pr["buckets"]])) == sort(ins)
    unused = first(setdiff(1:F.N, d["used_ports"]["inputs"]))
    for bad in (Any[Any[unused, outs[1]]], Any[Any[ins[1], outs[1]], Any[ins[1], outs[2]]], Any[Any[ins[1], outs[1]], Any[ins[2], outs[1]]],
                Any[Any[ins[1]]], Any[Any[ins[1], 1.5]])
        @test_throws ArgumentError CAD.route_request(d, Dict{String,Any}("format" => CAD.REQUEST_FORMAT, "connections" => bad))
    end
    @test_throws ArgumentError CAD.route_request(d, Dict{String,Any}("connections" => Any[]))
    @test isempty(CAD.route_request(d, Dict{String,Any}("format" => CAD.REQUEST_FORMAT, "connections" => Any[]))[3].second)
    dbad = deepcopy(d); dbad["plane"]["difference_set"] = Any[0, 1, 2]; @test_throws ArgumentError CAD.fabric_of(dbad)
    # explicit architecture and the other objectives
    s5 = CAD.default_spec(20; name = "t20"); s5["architecture"]["q"] = 3; s5["architecture"]["ports_per_point"] = 2
    s5["architecture"]["hub"] = "xbar"; s5["architecture"]["layout_search"] = "fast"
    d5 = CAD.design(s5); f5 = CAD.dget(d5, "fabric")
    @test (CAD.dget(CAD.dget(d5, "plane"), "q"), CAD.dget(f5, "ports_per_point"), CAD.dget(f5, "hub"), CAD.dget(f5, "ports_built")) == (3, 2, "xbar", 26)
    @test CAD.dget(CAD.dget(f5, "layout"), "t") == 1 && CAD.dget(CAD.dget(f5, "layout"), "c") == 0
    s6 = deepcopy(spec); s6["objective"] = "elements"; d6 = CAD.design(s6)
    @test CAD.dget(CAD.dget(CAD.dget(d6, "fabric"), "elements"), "total") == minimum(c -> CAD.dget(c, "elements"), CAD.dget(d6, "candidates"))
end

@testset "ocscad: pictures" begin
    F = PGOCS.Fabric(3; g = 2); n = 13
    t = CAD.fabric_tikz(F; highlight = (1, 20))
    @test startswith(t, "\\begin{tikzpicture}") && endswith(t, "\\end{tikzpicture}\n")
    gray = filter(l -> occursin("black!28", l), split(t, '\n'))
    @test length(gray) == 2 && all(count("--", l) == n * 4 for l in gray)                  # every incidence once per side
    @test occursin("L_{$(PGOCS.route(F, 1, 20)[1])}", t) && occursin("P_{0}", t) && occursin("P_{9}", t)
    s = CAD.fabric_svg(F; highlight = (1, 20))
    @test startswith(s, "<svg") && endswith(s, "</svg>\n") && count("<circle", s) == 2n && count("<rect", s) == n
    p = CAD.plane_tikz(PGOCS.Plane(2); lines = (0, 1, 2))
    @test count("cycle;", p) == 3 && count("\\fill", p) == 7
end

@testset "ocscad: element model, crosstalk and polarisation in the specification" begin
    spec = CAD.default_spec(12; name = "x12"); spec["architecture"]["q"] = 3; spec["architecture"]["hub"] = "sas"
    spec["architecture"]["layout_search"] = "fast"
    t = spec["technology"]; t["coupler_kappa"] = Any[0.42, 0.5, 0.58]; t["coupler_excess_dB"] = Any[0.01, 0.02, 0.01]; t["element_floor_dB"] = -30.0
    spec["polarisation"] = Dict{String,Any}("il_pbs_te_dB" => 0.1, "il_pbs_tm_dB" => 0.2, "leak_te_dB" => -15.0, "leak_tm_dB" => -20.0,
                                           "il_rotator_dB" => 0.3, "cascade" => 2)
    spec["targets"] = Dict{String,Any}("il_max_dB" => 100.0, "reticle_mm2" => 1e6, "crosstalk_dB" => -10.0, "pdl_dB" => 2.0)
    d = CAD.json_parse(CAD.json_string(CAD.design(spec)))
    F = CAD.fabric_of(d); B = CAD.budget_of(Dict{String,Any}(k => v for (k, v) in d["technology"] if !(k in ("coupler_kappa", "coupler_excess_dB", "element_floor_dB"))))
    Es = [PGOCS.ElementModel(k; il_dc_dB = e, floor_dB = -30.0) for (k, e) in zip((0.42, 0.5, 0.58), (0.01, 0.02, 0.01))]
    @test d["technology"]["coupler_kappa"] == [0.42, 0.5, 0.58] && d["technology"]["element_floor_dB"] == -30.0
    ins = Int.(d["used_ports"]["inputs"]); outs = Int.(d["used_ports"]["outputs"])
    S = reduce((x, y) -> max.(x, y), [PGOCS.il_matrix(F, B, E) for E in Es])[ins, outs]            # worst wavelength, by state
    @test d["loss"]["il_max_dB"] ≈ maximum(S) atol = 1e-4
    @test d["loss"]["il_max_dB"] < maximum(PGOCS.il_matrix(F, B)[ins, outs]) + 16 * 0.5          # not the stage model
    @test maximum(S) > maximum(PGOCS.il_matrix(F, B, Es[2])[ins, outs])                           # the band edge is worse than the centre
    x = d["crosstalk"]
    @test x["worst_found_dB"] ≈ maximum(PGOCS.worst_crosstalk(F, E, ins, outs; restarts = 3, sweeps = 1, seed = 7)[2] for E in Es) atol = 1e-4
    @test x["in_phase_worst_dB"] >= x["worst_found_dB"] && x["element_floor_dB"] == -30.0
    @test -60 < x["worst_found_dB"] < -15                          # second order in a -15.9 dB leak
    p = d["polarisation"]
    @test (p["fabrics"], p["added_loss_te_dB"], p["added_loss_tm_dB"], p["wrong_fabric_light_dB"]) == (2, 0.4, 1.4, -60.0) && p["pdl_dB"] ≈ 1.0
    @test p["il_max_dB"] ≈ d["loss"]["il_max_dB"] + 1.4 atol = 1e-4
    @test sum(values(d["loss"]["worst_connection"]["breakdown_dB"])) ≈ d["loss"]["il_max_dB"] atol = 2e-3    # the stage term is the element loss
    @test p["area_mm2"] ≈ 2 * d["floorplan"]["area_mm2"] atol = 1e-3
    @test p["elements"] == 2 * d["fabric"]["elements"]["total"]
    v = Dict(t["target"] => t for t in d["targets"])
    @test v["il_max_dB"]["value"] == p["il_max_dB"] && v["reticle_mm2"]["value"] == p["area_mm2"]   # the verdict uses both fabrics
    @test v["crosstalk_dB"]["value"] == x["worst_found_dB"] && v["crosstalk_dB"]["met"] && v["pdl_dB"]["met"] && d["meets_targets"]
    s2 = deepcopy(spec); s2["targets"]["crosstalk_dB"] = -80.0; @test !CAD.dget(CAD.design(s2), "meets_targets")
    s3 = deepcopy(spec); s3["targets"]["pdl_dB"] = 0.5; @test !CAD.dget(CAD.design(s3), "meets_targets")
    s4 = deepcopy(spec); delete!(s4, "polarisation"); d4 = CAD.design(s4)                           # one polarisation: the PDL target cannot be met
    @test CAD.dget(d4, "polarisation") === nothing && !CAD.dget(d4, "meets_targets")
    s5 = deepcopy(spec); delete!(s5["technology"], "coupler_kappa"); delete!(s5["technology"], "coupler_excess_dB"); d5 = CAD.design(s5)
    @test CAD.dget(d5, "crosstalk") === nothing && !CAD.dget(d5, "meets_targets")                   # crosstalk not evaluated counts as not met
    for bad in ("polarisation" => Dict{String,Any}("il_pbs_te_dB" => 0.1), "polarisation" => merge(spec["polarisation"], Dict{String,Any}("x" => 1)))
        s6 = deepcopy(spec); s6[bad.first] = bad.second; @test_throws ArgumentError CAD.design(s6)
    end
    s7 = deepcopy(spec); s7["technology"]["coupler_excess_dB"] = Any[0.01]; @test_throws ArgumentError CAD.design(s7)
    # idle elements at rest unheated (a thermo-optic switch cannot hold thousands of idle heaters on) and the heater power that follows
    s8 = deepcopy(spec); delete!(s8, "polarisation"); delete!(s8["targets"], "pdl_dB"); s8["technology"]["idle_elements"] = "unheated"; s8["technology"]["heater_power_mW"] = 40.0
    s8["targets"]["heater_power_W"] = 5.0; d8 = CAD.json_parse(CAD.json_string(CAD.design(s8))); F8 = CAD.fabric_of(d8)
    i8 = Int.(d8["used_ports"]["inputs"]); o8 = Int.(d8["used_ports"]["outputs"])
    U = [PGOCS.ElementModel((E.t[2], E.t[1]), (E.leak[2], E.leak[1])) for E in Es]
    @test d8["crosstalk"]["worst_found_dB"] ≈ maximum(PGOCS.worst_crosstalk(F8, E, i8, o8; restarts = 3, sweeps = 1, seed = 7)[2] for E in U) atol = 1e-4
    @test d8["crosstalk"]["worst_found_dB"] != CAD.dget(CAD.dget(d4, "crosstalk"), "worst_found_dB") && d8["technology"]["idle_elements"] == "unheated"
    nh = [CAD.heated_elements(F8, a, b) for a in i8, b in o8]; h8 = d8["heaters"]
    @test all(CAD.heated_elements(F8, a, b) == sum(count_ones, PGOCS.route(F8, a, b)[2:5]) for a in i8[1:3], b in o8)
    @test h8["mean_W"] ≈ 12 * sum(nh) / length(nh) * 0.04 atol = 1e-3
    @test h8["bound_W"] ≈ sum(maximum(nh; dims = 2)) * 0.04 atol = 1e-3
    @test h8["bound_W"] >= h8["mean_W"] && h8["heated_per_connection_max"] == maximum(nh)
    v8 = Dict(t["target"] => t for t in d8["targets"]); @test v8["heater_power_W"]["value"] == h8["bound_W"] && v8["heater_power_W"]["met"] == (h8["bound_W"] <= 5.0)
    s9 = deepcopy(s8); s9["targets"]["heater_power_W"] = 0.01; @test !CAD.dget(CAD.design(s9), "meets_targets")
    s10 = deepcopy(s8); delete!(s10["technology"], "heater_power_mW"); @test !CAD.dget(CAD.design(s10), "meets_targets")     # a power target without a heater power is not met
    @test CAD.dget(CAD.design(s10), "heaters") === nothing
    s11 = deepcopy(s8); s11["technology"]["idle_elements"] = "heated"; @test_throws ArgumentError CAD.design(s11)             # heater power of idle-heated elements is not modelled
    s12 = deepcopy(s8); s12["technology"]["idle_elements"] = "off"; @test_throws ArgumentError CAD.design(s12)
    # a compiled request reports the same state-dependent loss
    req = Dict{String,Any}("format" => CAD.REQUEST_FORMAT, "connections" => Any[Any[ins[1], outs[3]], Any[ins[2], outs[1]]])
    pr = CAD.route_request(d, req)
    @test CAD.dget(CAD.dget(pr, "connections")[1], "il_dB") ≈ S[1, 3] atol = 1e-4
end

@testset "ocscad: the plane on its torus (TikZ)" begin
    P = PGOCS.Plane(9); t = OCSCAD.torus_tikz(P; lines = (0, 1))
    @test startswith(t, "\\begin{tikzpicture}") && occursin("\\end{tikzpicture}", t)
    marked = [parse(Int, m.captures[1]) for m in eachmatch(r"text=white[^{]*\{(\d+)\};", t)]
    @test sort(marked) == sort(union(PGOCS.points_on_line(P, 0), PGOCS.points_on_line(P, 1)))          # 19 points: the two lines share one
    @test length(collect(eachmatch(r"\\node\[font=\\tiny", t))) == 91 - 19
    # the cell of residue 58 is row 58 mod 7 = 2, column 58 mod 13 = 6
    @test occursin("at (6.000,-2.000) {58};", t)
    @test_throws ArgumentError OCSCAD.torus_tikz(PGOCS.Plane(5))                                       # n = 31: a ring
end
