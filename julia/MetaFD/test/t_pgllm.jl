# LLM server on the projective plane (src/pg_llm.jl, add-on module PGLLM) and the thermal model of the phase shifter
# (src/pic_thermal.jl). References: the incidence axioms, a brute-force check of the schedule, the exact 1D
# solution of heat conduction in a uniform slab; goldens from results/pg_llm (scripts/89_pg_llm.jl).
addon("pgocs.jl"); addon("pg_llm.jl"); addon("ocs_cad.jl"); addon("pic_thermal.jl")
const LL = PGLLM

@testset "pgllm: shard moduli, conflict-free schedule, hand-over" begin
    @test [LL.shard_moduli(PGOCS.Plane(q)) for q in (4, 5, 7, 9, 16)] == [[3], Int[], [3], [7], [3, 7, 13]]
    for q in (4, 7, 9, 16)
        P = PGOCS.Plane(q); n = P.n
        for a in LL.shard_moduli(P)
            sh = LL.tdma_shifts(P, a)
            @test all(sh[t+1] in P.D && mod(sh[t+1], a) == t for t in 0:a-1)
            @test LL.schedule_check(P, a, sh)
            # brute force: every slot a bijection along incidences; module p serves shard p mod a to an engine that needs it
            for t in 0:a-1
                att = LL.slot_attachment(P, sh, t)
                @test sort(att) == collect(0:n-1) && all(att[k+1] in PGOCS.points_on_line(P, k) for k in 0:n-1)
                @test all(mod(att[k+1], a) == mod(k + t, a) for k in 0:n-1)
            end
        end
    end
    P = PGOCS.Plane(9)
    @test !LL.schedule_check(P, 7, [0, 57, 58, 80, 67, 19, 19])                      # a repeated shift: an engine misses a shard
    @test !LL.schedule_check(P, 7, [0, 1, 58, 80, 67, 19, 83])                       # 1 is not in D: not along incidences
    @test_throws ArgumentError LL.tdma_shifts(P, 13)                                  # D is not onto Z_13
    @test_throws ArgumentError LL.tdma_shifts(PGOCS.Plane(5), 31)
    @test all(LL.handoff_module(P, a, b) in intersect(PGOCS.points_on_line(P, a), PGOCS.points_on_line(P, b)) for a in 0:90 for b in a+1:90)
end

@testset "pgllm: server design, JSON front end" begin
    eng = (name = "e", weight_bytes = 123_580_152, weight_GBs = 77.25, state_GBs = 3.22, tok_s = 507.9)
    Es = [PGOCS.ElementModel(0.51; il_dc_dB = 0.015, floor_dB = -35.0)]
    d = LL.llm_server_design(9; engine = eng, fibre_gbps = 400.0, elements = Es, t_switch_us = 20.0)
    @test (d.engines, d.memory_modules, d.links_per_engine, d.shards, d.spare_links_per_engine) == (91, 91, 10, 7, 3)
    @test (d.lanes_weight, d.lanes_state) == (2, 1) && d.fibres == 91 * 10 * 3 && d.switch_elements == 2 * 91 * 9 * 3 && d.stages == 8
    @test d.slot_us ≈ 1e6 / (507.9 * 7) && d.guard_fraction ≈ 20 / d.slot_us
    @test d.weight_bytes_dedicated == 91 * 123_580_152 && d.weight_bytes_pooled == 91 * cld(123_580_152, 7) && d.saving_factor == 7
    @test d.weight_bytes_dedicated / d.weight_bytes_pooled ≈ 7 rtol = 1e-6
    @test 0.1 < d.switch_il_dB < 0.5 && d.crosstalk_dB < -50                         # eight elements of 0.03 dB; second order in a -34 dB leak
    @test isnan(LL.llm_server_design(9; engine = eng).switch_il_dB)                  # no element model: not evaluated
    @test LL.llm_server_design(4; engine = eng).shards == 3 && LL.llm_server_design(16; engine = eng).shards == 13
    @test_throws ArgumentError LL.llm_server_design(5; engine = eng)                 # PG(2,5) has no shard modulus
    # a shard plan from the engine's program: module p holds shard p mod 7, whatever its size (91 = 13 x 7 modules)
    sb = [4000, 400, 400, 400, 400, 400, 30]; dp = LL.llm_server_design(9; engine = eng, image_bytes = 4300, shard_bytes = sb)
    @test dp.weight_bytes_dedicated == 91 * 4300 && dp.weight_bytes_pooled == 13 * sum(sb) && dp.module_bytes == 4000
    @test dp.saving_factor ≈ 91 * 4300 / (13 * sum(sb)) && dp.saving_factor < 7
    @test LL.llm_server_design(9; engine = eng, image_bytes = 700, shard_bytes = fill(100, 7)).saving_factor ≈ 7      # equal shards: the full factor
    @test_throws ArgumentError LL.llm_server_design(9; engine = eng, shard_bytes = [1, 2, 3])
    alt = LL.any_to_any_alternative(d; il_dB = 2.0, t_switch_us = 10000.0)
    @test alt.ports == 273 && !alt.usable && LL.any_to_any_alternative(d; il_dB = 2.0, t_switch_us = 10.0).usable
    spec = Dict{String,Any}("format" => LL.SERVER_SPEC_FORMAT, "name" => "s", "q" => "auto", "fibre_gbps" => 400.0,
        "engine" => Dict{String,Any}("name" => "e", "weight_bytes" => 123_580_152, "weight_GBs" => 77.25, "state_GBs" => 3.22, "tok_s" => 507.9),
        "technology" => Dict{String,Any}("coupler_kappa" => Any[0.51], "coupler_excess_dB" => Any[0.015], "element_floor_dB" => -35.0, "t_switch_us" => 20.0, "p_pi_mW" => 13.5),
        "targets" => Dict{String,Any}("switch_il_dB" => 2.0, "crosstalk_dB" => -40.0, "guard_fraction" => 0.1))
    j = OCSCAD.json_parse(OCSCAD.json_string(LL.design_server(spec)))
    @test j["format"] == LL.SERVER_DESIGN_FORMAT && j["plane"]["q"] == 9                 # q = 16 saves more but spends 13 % of a slot switching
    @test j["plane"]["torus"] == [7, 13] && j["schedule"]["shards"] == 7 && j["schedule"]["checked"] && j["memory"]["saving_factor"] == 7
    @test j["meets_targets"] && length(j["targets"]) == 3 && j["switch"]["heater_mW_per_link_worst"] ≈ 2 * 3 * 13.5
    @test length(j["netlist"]["engines"]) == 91 && all(length(e["modules"]) == 10 for e in j["netlist"]["engines"])
    @test all(m["shard"] == m["id"] % 7 && length(m["engines"]) == 10 for m in j["netlist"]["modules"])
    @test all(e["id"] in j["netlist"]["modules"][p+1]["engines"] for e in j["netlist"]["engines"] for p in e["modules"])
    # the schedule of the JSON alone: every engine reads every shard once per token from a module on its own list
    sh = j["schedule"]["shifts"]
    @test all(sort([mod(mod(k + sh[t], 91), 7) for t in 1:7]) == collect(0:6) && all(mod(k + sh[t], 91) in j["netlist"]["engines"][k+1]["modules"] for t in 1:7) for k in 0:90)
    sp = deepcopy(spec); sp["engine"]["image_bytes"] = 4300; sp["engine"]["shard_bytes"] = Dict{String,Any}("7" => Any[4000, 400, 400, 400, 400, 400, 30])
    jp = OCSCAD.json_parse(OCSCAD.json_string(LL.design_server(sp)))["memory"]
    @test jp["weight_bytes_pooled"] == 13 * 6030 && jp["largest_module_bytes"] == 4000 && jp["shards_from_engine_program"] && 4.9 < jp["saving_factor"] < 5.0
    @test !j["memory"]["shards_from_engine_program"]
    s2 = deepcopy(spec); s2["targets"]["guard_fraction"] = 0.2; @test LL.design_server(s2)[4].second[1].second == 16     # a looser guard admits q = 16
    s3 = deepcopy(spec); s3["targets"]["switch_il_dB"] = 0.1; @test !OCSCAD.json_parse(OCSCAD.json_string(LL.design_server(s3)))["meets_targets"]
    s4 = deepcopy(spec); delete!(s4["technology"], "coupler_kappa"); delete!(s4["technology"], "coupler_excess_dB")
    @test !OCSCAD.json_parse(OCSCAD.json_string(LL.design_server(s4)))["meets_targets"]                               # loss not evaluated: not met
    for bad in ("format" => "x", "engine" => Dict{String,Any}("weight_bytes" => 1), "technology" => Dict{String,Any}("kappa" => 0.5), "q" => 5)
        s5 = deepcopy(spec); s5[bad.first] = bad.second; @test_throws ArgumentError LL.design_server(s5)
    end
end

@testset "pic_thermal: banded Cholesky, 1D slab, phase shifter" begin
    # banded Cholesky against a dense solve
    n = 12; kd = 3; A = zeros(n, n)
    for i in 1:n, j in max(1, i - kd):min(n, i + kd); A[i, j] = i == j ? 10.0 + i : -1.0 / (1 + abs(i - j)); end
    AB = zeros(kd + 1, n); for j in 1:n, i in max(1, j - kd):j; AB[kd+1+i-j, j] = A[i, j]; end
    b = collect(1.0:n); x = band_solve!(band_cholesky!(copy(AB), kd), kd, copy(b))
    @test x ≈ A \ b
    AB[kd+1, 5] = -1.0; @test_throws ArgumentError band_cholesky!(AB, kd)             # not positive definite
    # uniform slab heated over its whole width: T(y) = P' y / (k W) below the heater, exactly
    u = thermal_phase_shifter(; uniform = true, w_heat = 10.0, width = 10.0, w_core = 10.0, t_box = 2.0, t_core = 0.2, t_clad = 0.8, t_heat = 0.1, h = 0.05, t_end = 60e-6)
    @test u.R ≈ 2.1e-6 / (1.38 * 10e-6) rtol = 1e-6
    @test u.final_fraction > 0.999
    @test u.leak ≈ 2.075 / 2.1 rtol = 1e-6                                            # 1D: no lateral variation (the probe is one cell, at y = 2.075)
    @test 0.5 < u.tau_us / (1e6 * 4 * (3.1e-6)^2 * 1.64e6 / (π^2 * 1.38)) < 1.5       # the fundamental mode of the slab sets the scale
    r = thermal_phase_shifter(; h = 0.1)
    @test 8 < r.P_pi_mW < 25 && 3 < r.t_rise_us < 20 && r.settle99_us > r.t_rise_us > r.tau_us && r.leak < 1e-3
    @test r.P_pi_mW ≈ 1e3 * 1.31e-6 / (2 * 1.86e-4 * r.R)
    thin = thermal_phase_shifter(; h = 0.1, t_box = 1.0)
    @test thin.P_pi_mW > r.P_pi_mW && thin.t_rise_us < r.t_rise_us                    # a thinner buried oxide: more power, faster
    golden("pgllm", "thermal_P_pi_mW_h01" => r.P_pi_mW, "thermal_rise_us_h01" => r.t_rise_us; rtol = 1e-6)
end
