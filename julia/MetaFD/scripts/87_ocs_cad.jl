# OCS CAD: design an optical circuit switch on a projective plane from a JSON specification (src/ocs_cad.jl).
#   julia -t auto --project=. scripts/87_ocs_cad.jl COMMAND [args]
# COMMAND:
#   example [OUTDIR]                     write OUTDIR/spec.json: a 136-port Palomar-class specification whose technology
#                                        numbers come from results/pg_ocs/components.toml when that file exists
#   design  SPEC.json [OUTDIR]           design the switch: OUTDIR/design.json (netlist, routing table, floorplan, loss,
#                                        verdict), report.txt, fabric.svg, fabric.tikz, plane.tikz, il_histogram.dat
#   route   DESIGN.json REQUEST.json [OUT.json]   compile {"connections": [[input, output], ...]} into element programs
#   tex     DESIGN.json LATEXDIR         write the figure inputs of LaTeX/pg_ocs.tex (pgocs_*.tikz, data/pgocs_*.dat)
#   llm     [SPEC.json] [OUTDIR]         design an LLM server on the plane (pg-llm-server-spec/1 -> pg-llm-server/1): engines on
#                                        the lines, memory modules on the points, incidence switch, shard schedule; without a
#                                        specification the example of results/pg_llm/engines.json is written and designed
#   match   [OUTDIR]                     the specification with every on-chip part designed (two-tip facet, transitions,
#                                        1.4 um layer gap, element length; results of 86_pg_ocs.jl designed, match2), its
#                                        design, and a protocol compiled on it: does it match Palomar's 2 dB?
#   sp90    [trench|plain]               the all-nitride switch of scripts/86b_ocs_sp90.jl (results/ocs_sp90) as a specification:
#                                        one fabric for both polarisations, idle elements unheated, heater power against
#                                        Palomar's 108 W; design and protocol as for `match` (results/ocs_cad/sp90[_plain])
#   protocol DESIGN.json PROTOCOL.json [OUT.json]   compile an ocs-protocol/1 object (frames of connect / release / group
#                                        patterns) into an ocs-timeline/1 object (src/ocs_router.jl)
#   incidence                            configurations, character spectra, crossing bounds, multipliers, stage bound:
#                                        results/ocs_cad/incidence.txt
#   demo                                 example + design + a sample request + route + llm + tex, in results/ocs_cad/
# OUTDIR defaults to results/ocs_cad/<name>. The JSON formats are described in the header of src/ocs_cad.jl.
using Printf, Statistics, Random, TOML
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
include(joinpath(@__DIR__, "..", "src", "pg_llm.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_router.jl"))
using .PGOCS, .OCSCAD, .PGLLM, .OCSRouter
const ENGF = normpath(joinpath(@__DIR__, "..", "results", "pg_llm", "engines.json"))
const ROOT = normpath(joinpath(@__DIR__, ".."))
const COMPF = joinpath(ROOT, "results", "pg_ocs", "components.toml")
outdir(name) = joinpath(ROOT, "results", "ocs_cad", name)

"Specification with the FDTD component numbers of results/pg_ocs (1.2 um layer gap) when they are available."
function example_spec()
    spec = default_spec(136)
    if isfile(COMPF)
        C = TOML.parsefile(COMPF); t = spec["technology"]
        g = findfirst(v -> abs(v - 1.2) < 1e-9, C["x_sin_sin_gaps"])
        x = max(C["x_sin_sin_dB"][g], 1e-4)
        t["il_stage_dB"] = round(max(maximum(C["mzi_il_cross_dB"]), maximum(C["mzi_il_bar_dB"]), 0.15); digits = 4)
        t["il_crossing_hub_dB"] = round(x; digits = 5); t["il_crossing_longhaul_dB"] = round(x; digits = 5)
        t["coupler_reflection_dB"] = round(C["dc_R_dB"]; digits = 1)
        if haskey(C, "winc_kappa")                           # wavelength-insensitive coupler: state-dependent element loss, crosstalk
            t["coupler_kappa"] = round.(C["winc_kappa"]; digits = 4); t["coupler_excess_dB"] = round.(C["winc_excess_dB"]; digits = 4)
            t["element_floor_dB"] = -35.0; t["coupler_reflection_dB"] = round(C["winc_R_dB"]; digits = 1); t["couplers_per_stage"] = 2
            spec["targets"]["crosstalk_dB"] = -40.0
        end
        if haskey(C, "pbs_il_te_dB")                         # polarisation diversity: two fabrics
            spec["polarisation"] = Dict{String,Any}("il_pbs_te_dB" => round(C["pbs_il_te_dB"]; digits = 4), "il_pbs_tm_dB" => round(C["pbs_il_tm_dB"]; digits = 4),
                "leak_te_dB" => round(C["pbs_leak_te_dB"]; digits = 1), "leak_tm_dB" => round(C["pbs_leak_tm_dB"]; digits = 1), "il_rotator_dB" => 0.3,
                "cascade" => Int(get(C, "pol_cascade", 1)), "cascade_te" => Int(get(C, "pol_cascade_te", 1)))
            spec["targets"]["pdl_dB"] = 0.5
        end
    end
    spec
end

function cmd_example(dir)
    mkpath(dir); f = joinpath(dir, "spec.json")
    write(f, json_string(example_spec())); println("wrote ", f); f
end

function report(d)
    io = IOBuffer(); pl = dget(d, "plane"); fa = dget(d, "fabric"); lo = dget(d, "loss"); fp = dget(d, "floorplan"); w = dget(lo, "worst_connection")
    println(io, "design ", dget(d, "name"), ": ", dget(d, "ports"), " x ", dget(d, "ports"), " optical circuit switch on PG(2,", dget(pl, "q"), ")")
    println(io, "  plane: ", dget(pl, "points"), " points and lines, ", dget(pl, "points_per_line"), " points per line, difference set ", dget(pl, "difference_set"))
    println(io, "  fabric: ", dget(fa, "ports_per_point"), " port(s) per point, ", dget(fa, "ports_built"), " ports built (", dget(fa, "spare_ports"),
            " spare), ", dget(fa, "hubs"), " hubs of ", dget(fa, "hub_size"), " x ", dget(fa, "hub_size"), " (", dget(fa, "hub"), "), ",
            dget(dget(fa, "elements"), "total"), " switch elements, ", dget(fa, "longhaul_waveguides"), " long-haul waveguides")
    println(io, @sprintf("  floorplan: %.0f mm^2, %.1f mm square, hub blocks %.1f mm square", dget(fp, "area_mm2"), dget(fp, "side_mm"), dget(fp, "hub_side_mm")))
    println(io, @sprintf("  insertion loss over %d connections: min %.2f, median %.2f, mean %.2f, 95 %% %.2f, max %.2f dB", dget(lo, "connections"),
                         dget(lo, "il_min_dB"), dget(lo, "il_median_dB"), dget(lo, "il_mean_dB"), dget(lo, "il_p95_dB"), dget(lo, "il_max_dB")))
    b = dget(w, "breakdown_dB")
    println(io, @sprintf("  worst connection %d -> %d through hub %d: %d stages %.2f dB, %d crossings %.2f dB, %d transitions %.2f dB, propagation %.2f dB, facets %.2f dB",
                         dget(w, "input"), dget(w, "output"), dget(w, "hub"), dget(w, "stages"), dget(b, "stages"),
                         dget(w, "crossings_hub") + dget(w, "crossings_longhaul"), dget(b, "crossings"), dget(w, "transitions"), dget(b, "transitions"),
                         dget(b, "propagation_switch") + dget(b, "propagation_routing"), dget(b, "facets")))
    rl = dget(d, "return_loss")
    rl === nothing || println(io, @sprintf("  return loss (on-chip couplers): %d couplers at %.1f dB: %.1f dB incoherent, %.1f dB coherent worst case",
                                           dget(rl, "couplers_per_path"), dget(rl, "coupler_reflection_dB"), dget(rl, "incoherent_sum_dB"), dget(rl, "coherent_worst_dB")))
    xt = dget(d, "crosstalk")
    xt === nothing || println(io, @sprintf("  crosstalk (element leaks, floor %.0f dB): %.1f dB worst found, %.1f dB with the aggressors in phase", dget(xt, "element_floor_dB"),
                                           dget(xt, "worst_found_dB"), dget(xt, "in_phase_worst_dB")))
    ht = dget(d, "heaters")
    ht === nothing || println(io, @sprintf("  heaters (idle elements unheated, %.0f mW per heated element): %.1f heated per connection, %.0f W mean, %.0f W bound",
                                           dget(ht, "power_per_element_mW"), dget(ht, "heated_per_connection_mean"), dget(ht, "mean_W"), dget(ht, "bound_W")))
    po = dget(d, "polarisation")
    po === nothing || println(io, @sprintf("  polarisation diversity: 2 fabrics, +%.2f dB (TE) / +%.2f dB (TM), PDL %.2f dB, wrong-fabric light %.1f dB; worst loss %.2f dB; %.0f mm^2, %d elements",
                                           dget(po, "added_loss_te_dB"), dget(po, "added_loss_tm_dB"), dget(po, "pdl_dB"), dget(po, "wrong_fabric_light_dB"), dget(po, "il_max_dB"),
                                           dget(po, "area_mm2"), dget(po, "elements")))
    println(io, "  targets:")
    for t in dget(d, "targets")
        v = dget(t, "value")
        println(io, @sprintf("    %-16s limit %8.2f   value %8s   %s", dget(t, "target"), dget(t, "limit"), v === nothing ? "-" : @sprintf("%.2f", v),
                             dget(t, "met") ? "met" : "NOT met"))
    end
    println(io, "  meets all targets: ", dget(d, "meets_targets"))
    println(io, "  candidates evaluated:")
    println(io, "     q   g   hub    N    H   IL max  IL mean   elements   chip mm")
    for c in dget(d, "candidates")
        println(io, @sprintf("    %2d  %2d   %-4s %4d  %3d   %6.2f   %6.2f   %8d   %7.1f", dget(c, "q"), dget(c, "ports_per_point"), dget(c, "hub"),
                             dget(c, "ports_built"), dget(c, "hub_size"), dget(c, "il_max_dB"), dget(c, "il_mean_dB"), dget(c, "elements"), dget(c, "chip_side_mm")))
    end
    String(take!(io))
end

"Highlighted connection of the pictures: the worst connection of the design."
highlight(d) = (w = dget(dget(d, "loss"), "worst_connection"); (dget(w, "input"), dget(w, "output")))

function write_hist(f, d)
    h = dget(dget(d, "loss"), "histogram"); e = dget(h, "edges_dB"); c = dget(h, "counts")
    open(f, "w") do io
        println(io, "# il_dB(bin centre)  connections   (", dget(d, "name"), ")")
        for j in eachindex(c); @printf(io, "%.4f %d\n", (e[j] + e[j+1]) / 2, c[j]); end
    end
end

function cmd_design(specf, dir = nothing)
    spec = json_parse(read(specf, String))
    dir = dir === nothing ? outdir(get(spec, "name", "ocs")) : dir; mkpath(dir)
    t = @elapsed d = design(spec; log = println)
    F = fabric_of(d)
    write(joinpath(dir, "design.json"), json_string(d))
    write(joinpath(dir, "report.txt"), report(d))
    write(joinpath(dir, "fabric.svg"), fabric_svg(F; highlight = highlight(d)))
    write(joinpath(dir, "fabric.tikz"), fabric_tikz(F; highlight = highlight(d)))
    write(joinpath(dir, "plane.tikz"), plane_tikz(F.P))
    write_hist(joinpath(dir, "il_histogram.dat"), d)
    print(report(d)); @printf("[designed in %.1f s; files in %s]\n", t, dir)
    joinpath(dir, "design.json")
end

function cmd_route(designf, reqf, outf = nothing)
    d = json_parse(read(designf, String)); req = json_parse(read(reqf, String))
    pr = route_request(d, req)
    outf = outf === nothing ? joinpath(dirname(reqf), "program.json") : outf
    write(outf, json_string(pr))
    println("compiled ", length(dget(pr, "connections")), " connections, verified: ", dget(pr, "verified"), ", hubs in use: ", dget(pr, "hubs_in_use"),
            "; wrote ", outf)
    outf
end

"Figure inputs of LaTeX/pg_ocs.tex."
function cmd_tex(designf, texdir)
    d = json_parse(read(designf, String)); F = fabric_of(d); mkpath(joinpath(texdir, "data"))
    write(joinpath(texdir, "pgocs_fabric.tikz"), fabric_tikz(F; highlight = highlight(d), height = 10.5, width = 11.0))
    write(joinpath(texdir, "pgocs_plane.tikz"), plane_tikz(F.P; lines = (0, 1), radius = 2.6))
    write(joinpath(texdir, "pgocs_fano.tikz"), plane_tikz(Plane(2); lines = (0, 1, 2), radius = 1.5))
    write(joinpath(texdir, "pgocs_torus.tikz"), torus_tikz(Plane(9); lines = (0, 1), cell = 1.0))
    write_hist(joinpath(texdir, "data", "pgocs_hist.dat"), d)
    if isfile(COMPF)
        C = TOML.parsefile(COMPF)
        open(joinpath(texdir, "data", "pgocs_gap.dat"), "w") do io
            println(io, "# gap_um  loss_dB: SiN over SiN, SiN over Si   (results/pg_ocs/interlayer.txt, worst CWDM4 wavelength)")
            for (j, g) in enumerate(C["x_sin_sin_gaps"]); @printf(io, "%.2f %.6f %.6f\n", g, C["x_sin_sin_dB"][j], max(C["x_sin_si_dB"][j], 1e-5)); end
        end
        open(joinpath(texdir, "data", "pgocs_dc.dat"), "w") do io
            println(io, "# lambda_um  kappa  IL_cross_dB  IL_bar_dB   (results/pg_ocs/dc.txt)")
            for (j, l) in enumerate((1.271, 1.291, 1.311, 1.331)); @printf(io, "%.3f %.4f %.4f %.4f\n", l, C["dc_kappa"][j], C["mzi_il_cross_dB"][j], C["mzi_il_bar_dB"][j]); end
        end
    end
    isfile(COMPF) && (write_numbers(texdir, TOML.parsefile(COMPF)); write_numbers_llm(texdir, TOML.parsefile(COMPF)))
    println("wrote figure inputs in ", texdir)
end

"Numbers and table bodies of the later sections of LaTeX/pg_ocs.tex, from results/pg_ocs/components.toml."
function write_numbers(texdir, C)
    need = ("winc_kappa", "pbs_il_te_dB", "xt_winc_dB", "pol_il_te_dB", "ladder_a", "target_rows")
    all(k -> haskey(C, k), need) || (println("components.toml lacks the winc / pbs / xtalk / polar / beyond results: numbers not written"); return)
    f(x, d = 2) = @sprintf("%.*f", d, x)
    nums = Pair{String,String}[
        "NwincLa" => f(C["winc_design"][1], 1), "NwincLb" => f(C["winc_design"][2], 1), "NwincdL" => f(C["winc_design"][3], 3),
        "NwincA" => f(C["winc_design"][4], 3), "NwincSpread" => f(C["winc_spread"], 3), "NwincR" => f(C["winc_R_dB"], 1),
        "NwincExMax" => f(maximum(C["winc_excess_dB"]), 3), "NwincStageMax" => f(max(maximum(C["winc_mzi_il_cross_dB"]), maximum(C["winc_mzi_il_bar_dB"])), 3),
        "NwincLeakMax" => f(maximum(C["winc_mzi_xt_dB"]), 1),
        "NpbsGap" => f(C["pbs_gap"], 2), "NpbsL" => f(C["pbs_L"], 2), "NpbsIlTe" => f(C["pbs_il_te_dB"], 3), "NpbsIlTm" => f(C["pbs_il_tm_dB"], 3),
        "NpbsLeakTe" => f(C["pbs_leak_te_dB"], 1), "NpbsLeakTm" => f(C["pbs_leak_tm_dB"], 1), "NpbsR" => f(C["pbs_R_dB"], 1),
        "NpolCascade" => string(C["pol_cascade"]), "NpolCascadeTe" => string(C["pol_cascade_te"]), "NpolTe" => f(C["pol_il_te_dB"]), "NpolTm" => f(C["pol_il_tm_dB"]), "NpolPdl" => f(C["pol_pdl_dB"]),
        "NpolWrong" => f(C["pol_wrong_dB"], 1),
        "NxtDc" => f(C["xt_dc_dB"], 1), "NxtDcCoh" => f(C["xt_dc_coherent_dB"], 1), "NxtWinc" => f(C["xt_winc_dB"], 1),
        "NxtWincCoh" => f(C["xt_winc_coherent_dB"], 1), "NxtFloor" => f(C["xt_floor_dB"], 0), "NxtCrossReq" => f(C["xt_crossing_required_dB"], 1),
        "NxtLit" => f(C["xt_crossing_lit"], 0), "NelilDc" => f(C["elil_dc_max_dB"]), "NelilWinc" => f(C["elil_winc_max_dB"]),
        "NfdtdMax" => f(C["beyond_fdtd_il_max"]), "NfdtdPolMax" => f(C["beyond_fdtd_pol_il_max"]), "NtgtMax" => f(C["beyond_target_il_max"]),
        "NtgtMean" => f(C["beyond_target_il_mean"]), "NtgtPolMax" => f(C["beyond_target_pol_il_max"]), "NtgtQ" => string(C["beyond_target_design"][1]),
        "NtgtG" => string(C["beyond_target_design"][2]), "NtgtArea" => f(C["beyond_target_area_mm2"], 0),
        "NtgtFacets" => f(C["target_worst_terms"][1]), "NtgtElements" => f(C["target_worst_terms"][2]), "NtgtCross" => f(C["target_worst_terms"][3]),
        "NtgtTrans" => f(C["target_worst_terms"][4]), "NtgtProp" => f(C["target_worst_terms"][5]),
        "NretDc" => f(C["ret_dc_incoh_dB"], 1), "NretWinc" => f(C["ret_winc_incoh_dB"], 1)]
    open(joinpath(texdir, "pgocs_numbers.tex"), "w") do io
        println(io, "% written by scripts/87_ocs_cad.jl tex from results/pg_ocs/components.toml; do not edit")
        for (k, v) in nums; println(io, "\\newcommand{\\", k, "}{", v, "}"); end
    end
    row(io, cells) = println(io, join(cells, " & "), " \\\\")
    "Write a table body: the rows, then the closing rule (a rule after \\input in the .tex file is misplaced)."
    body(f, name) = open(io -> (f(io); println(io, "\\bottomrule")), joinpath(texdir, name), "w")
    lams = (1271, 1291, 1311, 1331)
    body("pgocs_tab_fits.tex") do io
        for (name, key) in (("quasi-TE", "te"), ("quasi-TM", "tm")), g in ("02", "03", "04")
            c1 = C["fit_$(key)_g$(g)_c1"]
            row(io, [name, "0." * g[2:2] * "0", [f(π / (2c), 1) for c in c1]...])
        end
    end
    body("pgocs_tab_winc.tex") do io
        for j in 1:4
            row(io, [string(lams[j]), f(C["dc_kappa"][j], 3), f(C["mzi_il_cross_dB"][j], 3), f(C["mzi_xt_dB"][j], 1), f(C["winc_kappa"][j], 3),
                     f(C["winc_mzi_il_cross_dB"][j], 3), f(C["winc_mzi_xt_dB"][j], 1)])
        end
    end
    body("pgocs_tab_xtalk.tex") do io
        for j in 1:4
            row(io, [string(lams[j]), f(C["leak_dc_lam_dB"][j], 1), f(C["xt_dc_lam_dB"][j], 1), f(C["xt_dc_coherent_lam_dB"][j], 1), f(C["leak_winc_lam_dB"][j], 1),
                     f(C["xt_winc_lam_dB"][j], 1), f(C["xt_winc_coherent_lam_dB"][j], 1)])
        end
    end
    body("pgocs_tab_ladder.tex") do io
        for (name, key) in (("every stage at its worst state (Sec.~\\ref{sec:results})", "ladder_a"), ("element loss by state, band-balanced coupler", "ladder_b"),
                            ("element loss by state, wavelength-insensitive coupler", "ladder_c"), ("the same with polarisation diversity (two fabrics)", "ladder_d"))
            row(io, [name, f.(C[key])...])
        end
    end
    body("pgocs_tab_target.tex") do io
        for r in C["target_rows"]
            row(io, [string(Int(r[1])), string(Int(r[2])), string(Int(r[3])), f(r[4]), f(r[5]), f(r[6]), f(r[7], 0)])
        end
    end
    body("pgocs_tab_modular.tex") do io
        for q in (3, 4, 5, 7, 8, 9, 11, 13, 16)
            a = modular_metrics(q, 136; il_hub = 2.0, il_selector = 0.5); b = modular_metrics(q, 136; il_hub = 2.0, il_selector = 1.0)
            row(io, [string(q), "\$1\\times$(q + 1)\$", string(a.ports), string(a.hubs), f(a.ports_per_hub, 1), f(a.il, 1), f(b.il, 1)])
        end
    end
end

"Numbers and table bodies of the capstone sections (torus, incidence switch, thermal, LLM server): results of scripts/89_pg_llm.jl."
function write_numbers_llm(texdir, C)
    need = ("thermal_sens_rows", "inc_rows", "llm_rows", "torus_floorplan_rows", "llm_q9_shifts")
    all(k -> haskey(C, k), need) || (println("components.toml lacks the results of scripts/89_pg_llm.jl: capstone numbers not written"); return)
    f(x, d = 2) = @sprintf("%.*f", d, x); i(x) = string(round(Int, x))
    th(x) = replace(i(x), r"(?<=\d)(?=(\d{3})+$)" => "\\,")          # 11246 -> 11\,246
    row(io, cells) = println(io, join(cells, " & "), " \\\\")
    body(g, name) = open(io -> (g(io); println(io, "\\bottomrule")), joinpath(texdir, name), "w")
    nums = Pair{String,String}[
        "NthPpi" => f(C["thermal_P_pi_mW"], 1), "NthRise" => f(C["thermal_rise_us"], 1), "NthSettle" => f(C["thermal_settle99_us"], 1), "NthTau" => f(C["thermal_tau_us"], 1),
        "NthR" => f(C["thermal_R_KmW"], 3), "NthNeighbour" => @sprintf("%.1f", 1e4 * C["thermal_neighbour"]), "NthSlab" => f(C["thermal_slab_R"], 4),
        "NincIl" => f(C["inc_q9_il_dB"]), "NincXt" => f(C["inc_q9_xt_dB"], 1), "NincEl" => th(C["inc_q9_elements"]), "NincPw" => i(C["inc_q9_power_mW"]),
        "NllmEngines" => i(C["llm_q9_engines"]), "NllmShards" => i(C["llm_q9_shards"]), "NllmSlot" => i(C["llm_q9_slot_us"]), "NllmGuard" => f(100 * C["llm_q9_guard"], 1),
        "NllmIl" => f(C["llm_q9_il_dB"]), "NllmXt" => f(C["llm_q9_xt_dB"], 1), "NllmElements" => th(C["llm_q9_elements"]), "NllmFibres" => th(C["llm_q9_fibres"]),
        "NllmPrivGB" => f(C["llm_q9_dedicated_MB"] / 1e3, 1), "NllmPoolGB" => f(C["llm_q9_pooled_MB"] / 1e3, 1), "NllmTok" => th(C["llm_q9_tok_s"]),
        "NllmSaving" => f(C["llm_q9_saving"], 1), "NengImageGB" => f(C["llm_engine_image_MB"] / 1e3), "NllmShardMinMB" => f(minimum(C["llm_q9_shard_MB"]), 0),
        "NllmShardMaxGB" => f(maximum(C["llm_q9_shard_MB"]) / 1e3), "NllmShifts" => join(C["llm_q9_shifts"], ",\\,"),
        "NengW" => f(C["llm_engine_weight_MB"], 1), "NengWGBs" => f(C["llm_engine_weight_GBs"], 1), "NengSGBs" => f(C["llm_engine_state_GBs"], 1),
        "NengTok" => i(C["llm_engine_tok_s"]), "NengStateMB" => f(C["llm_engine_state_MB"], 1), "NhbmRef" => i(C["llm_hbm_ref_GBs"]),
        "NengShare" => i(100 * (C["llm_engine_weight_GBs"] + C["llm_engine_state_GBs"]) / C["llm_hbm_ref_GBs"]),
        "NgdnTok" => th(C["llm_gdn_tok_s"]), "NgdnW" => i(1e3 * C["llm_gdn_weight_MB"]), "NgdnSlot" => f(C["llm_gdn_slot_us_q9"], 1)]
    if haskey(C, "beyond_gap_rows")
        g = C["beyond_gap_rows"][argmin([r[7] for r in C["beyond_gap_rows"]])]
        append!(nums, ["NgapUm" => f(g[1], 1), "NgapMax" => f(g[7]), "NgapMean" => f(g[6]), "NgapPol" => f(g[9]), "NgapCross" => i(g[8]),
                       "NgapX" => @sprintf("%.1f", 1e5 * C["x_sin_sin_ext_dB"][1]), "NgapSpread" => @sprintf("%.1f", 1e5 * maximum(C["x_sin_sin_ext_spread_dB"]))])
    end
    if haskey(C, "match_il") && haskey(C, "designed_il")
        t = C["match_terms"]; fd = C["match_facet_design"]; cnt = C["match_counts"]; dt = C["designed_terms"]
        append!(nums, ["NmMax" => f(C["match_il"][3]), "NmMean" => f(C["match_il"][2]), "NmMin" => f(C["match_il"][1]), "NmPol" => f(C["match_il_pol_max"]),
                       "NmFacets" => f(t[1]), "NmElements" => f(t[2]), "NmCross" => f(t[3]), "NmTrans" => f(t[4]), "NmProp" => f(t[5]), "NmArea" => i(C["match_area_mm2"]),
                       "NmFacet" => f(C["match_facet_dB"], 3), "NmFacetBest" => f(C["match_facet_best_dB"], 3), "NmTipW" => f(fd[1]), "NmTipS" => f(fd[2], 1), "NmMfd" => f(fd[3], 1),
                       "NmElem" => i(C["match_element_um"]), "NmCoupler" => f(C["match_coupler_um"], 1), "NmHeater" => i(C["match_heater_um"]), "NmDT" => i(C["match_heater_dT_K"]),
                       "NmSi" => f(cnt[3]), "NmSiN" => f(cnt[4]), "NmNcross" => th(cnt[2]),
                       "NdFacet" => f(C["designed_facet_dB"], 3), "NdFacetTip" => f(C["designed_facet_tip_um"]), "NdThin" => f(C["designed_thin_facet_dB"], 3),
                       "NdThinHop" => f(C["designed_thin_hop_dB"], 3), "NdSiSin" => f(C["designed_si_sin_dB"], 3), "NdSiTip" => f(C["designed_si_sin_design"][1]),
                       "NdSiL" => i(C["designed_si_sin_design"][2]), "NdHop" => f(C["designed_sin_hop_dB"], 3), "NdHopTip" => f(C["designed_sin_hop_design"][1]),
                       "NdHopL" => i(C["designed_sin_hop_design"][2]), "NdSinSin" => f(C["designed_sin_sin_dB"], 3), "NdMax" => f(C["designed_il"][3]),
                       "NdLcMin" => f(minimum(C["trans_direct_Lc_um"]) / 1e3), "NdLcMax" => f(maximum(C["trans_direct_Lc_um"]) / 1e3),
                       "NdChkA" => f(C["trans_check_diff_dB"][1], 3), "NdChkB" => f(C["trans_check_diff_dB"][2], 3), "NdChkR" => f(C["trans_check_R_dB"][2], 1)])
        body("pgocs_tab_check.tex") do io
            for (k, name) in enumerate(("SiN \\(\\to\\) SiN, gap \\(0.45\\um\\), tip \\(0.30\\um\\), \\(100\\um\\)", "Si \\(\\to\\) SiN, gap \\(0.20\\um\\), tip \\(0.10\\um\\), \\(40\\um\\)"))
                row(io, [name, "expansion", [f(x, 3) for x in C["trans_check_eme_dB"][k]]...]); row(io, ["", "FDTD", [f(x, 3) for x in C["trans_check_fdtd_dB"][k]]...])
            end
        end
        body("pgocs_tab_sens.tex") do io
            for r in C["match_sens"]; row(io, [f(r[1], 1), [(x <= 2 ? "\\textbf{" * f(x) * "}" : f(x)) for x in r[2:end]]...]); end
        end
        body("pgocs_tab_planes.tex") do io
            for q in (2, 3, 4, 5, 7, 9, 13)
                Cq = plane_config(q); b = expansion_bounds(Cq.n, Cq.base)
                row(io, [string(q), string(Cq.n), f(b.lambda, 3), f(b.bisection, 0), th(b.crossings_spectral), th(b.crossings_lemma), th(levi_drawing_crossings(Cq)),
                         join(first.(multipliers(Cq.n, Cq.base)), ", ")])
            end
        end
        body("pgocs_tab_configs.tex") do io
            for (n, base) in ((31, [0, 1, 3, 8, 12, 18]), (136, [0, 1, 3]), (136, [0, 1, 3, 7]), (136, [0, 1, 3, 7, 12, 20]), (136, [0, 1, 3, 7, 12, 20, 30, 44]))
                Cq = cyclic_config(n, base); pp = config_params(Cq)
                row(io, [string(n), "\\(\\{" * join(base, ",") * "\\}\\)", string(pp.k), string(pp.deficiency), string(config_diameter(Cq)), f(expansion_bounds(n, base).lambda, 2)])
            end
        end
    end
    gp = joinpath(dirname(ENGF), "gdn_pool.json")              # RTL co-simulation of the GDN server (bsc_julia run_gdn_pool.jl), copied
    if isfile(gp)
        G = json_parse(read(gp, String))
        append!(nums, ["NcoEngines" => i(G["engines"]), "NcoTok" => i(G["tokens_per_engine"]), "NcoLogits" => th(G["engines"] * G["tokens_per_engine"] * 64),
                       "NcoDiff" => i(G["logit_tokens_differing"]), "NcoX" => i(G["unknown_logits"]), "NcoConf" => i(G["module_conflicts"]),
                       "NcoNoFibre" => i(G["attachments_without_fibre"]), "NcoCtl" => i(G["controller_clocks_per_guard"]), "NcoGuard" => th(G["guard_clocks"]),
                       "NcoSlot" => i(G["slot_clocks"]), "NcoTokClk" => th(G["token_clocks"]), "NcoControl" => i(G["control_tokens_differing"]),
                       "NcoSaving" => f(G["private_words"] / G["pooled_words"]), "NcoPriv" => th(G["tokens_per_s_private"]), "NcoPool" => th(G["tokens_per_s_pooled"]),
                       "NcoSlow" => f(G["tokens_per_s_private"] / G["tokens_per_s_pooled"], 1)])
    end
    open(joinpath(texdir, "pgocs_numbers_llm.tex"), "w") do io
        println(io, "% written by scripts/87_ocs_cad.jl tex from results/pg_ocs/components.toml (scripts/89_pg_llm.jl); do not edit")
        for (k, v) in nums; println(io, "\\newcommand{\\", k, "}{", v, "}"); end
    end
    body("pgocs_tab_torus.tex") do io
        for q in (4, 7, 9, 13, 16)
            P = Plane(q); mods = shard_moduli(P); r = isqrt(q)
            baer = r^2 == q ? "\$$(q - r + 1)\$ subplanes \$\\PG(2,$(r))\$ of \$$(q + r + 1)\$ points" : "--"
            row(io, [string(q), string(P.n), "\$" * join(torus_dims(P.n), "\\times ") * "\$", join(mods, ", "), baer])
        end
    end
    body("pgocs_tab_torusfp.tex") do io
        for r in C["torus_floorplan_rows"]
            row(io, [i(r[1]), i(r[2]), f(r[3], 0), i(r[4]), f(r[5], 0), i(r[6]), f(r[7]), f(r[8]), f(r[9]), f(r[10])])
        end
    end
    body("pgocs_tab_thermal.tex") do io
        for r in C["thermal_sens_rows"]; row(io, [f(r[1], 1), f(r[2], 1), f(r[3], 1), f(r[4], 1), f(r[5], 1)]); end
    end
    body("pgocs_tab_incidence.tex") do io
        for r in C["inc_rows"]; row(io, [i(r[1]), i(r[2]), th(r[3]), th(r[4]), i(r[5]), f(r[6]), f(r[7], 1), i(r[8])]); end
    end
    body("pgocs_tab_llm.tex") do io
        for r in C["llm_rows"]
            row(io, [i(r[1]), i(r[2]), i(r[3]), i(r[4]), i(r[5]), f(r[6], 1), th(r[7]), th(r[8]), f(r[9]), f(r[10], 1), f(r[11] / 1e3, 1), f(r[12] / 1e3, 1), f(r[11] / r[12], 1) * "\$\\times\$"])
        end
    end
end

"Specification of the LLM server for the first engine of results/pg_llm/engines.json and the components of results/pg_ocs."
function example_llm_spec()
    isfile(ENGF) || error("$(ENGF) is missing (written by bsc_julia examples/llm/ocs_pool/run_ocs_pool.jl)")
    e = json_parse(read(ENGF, String))["engines"][1]
    spec = Dict{String,Any}("format" => SERVER_SPEC_FORMAT, "name" => "pg-llm-server", "q" => "auto", "q_candidates" => Any[4, 7, 9, 13, 16], "fibre_gbps" => 400.0,
        "engine" => Dict{String,Any}("name" => e["name"], "weight_bytes" => e["weight_bytes"], "weight_GBs" => round(e["weight_GBs"]; digits = 4),
                                     "state_GBs" => round(e["state_GBs"]; digits = 4), "tok_s" => round(e["tok_s"]; digits = 2),
                                     "image_bytes" => e["image_bytes"], "shard_bytes" => e["shard_bytes"]),
        "technology" => Dict{String,Any}("element_floor_dB" => -35.0, "t_switch_us" => 20.0),
        "targets" => Dict{String,Any}("switch_il_dB" => 2.0, "crosstalk_dB" => -40.0, "guard_fraction" => 0.1))
    if isfile(COMPF)
        C = TOML.parsefile(COMPF); t = spec["technology"]
        haskey(C, "winc_kappa") && (t["coupler_kappa"] = round.(C["winc_kappa"]; digits = 4); t["coupler_excess_dB"] = round.(C["winc_excess_dB"]; digits = 4))
        haskey(C, "thermal_settle99_us") && (t["t_switch_us"] = round(C["thermal_settle99_us"]; digits = 1); t["p_pi_mW"] = round(C["thermal_P_pi_mW"]; digits = 1))
    end
    spec
end

function llm_report(d)
    io = IOBuffer(); pl = dget(d, "plane"); sv = dget(d, "server"); sc = dget(d, "schedule"); sw = dget(d, "switch"); me = dget(d, "memory"); en = dget(d, "engine")
    println(io, "LLM server ", dget(d, "name"), " on PG(2,", dget(pl, "q"), "): engine = line, memory module = point")
    println(io, @sprintf("  engine %s: weights %.2f MB, weight stream %.2f GB/s, state %.2f GB/s, %.1f tokens/s", dget(en, "name"), dget(en, "weight_bytes") / 1e6,
                         dget(en, "weight_GBs"), dget(en, "state_GBs"), dget(en, "tok_s")))
    println(io, "  ", dget(sv, "engines"), " engines and ", dget(sv, "memory_modules"), " memory modules on the torus ", join(dget(pl, "torus"), " x "), "; ",
            dget(sv, "links_per_engine"), " links per engine, ", dget(sv, "fibres_per_link_weights"), " + ", dget(sv, "fibres_per_link_state"), " fibres per link; ",
            dget(sv, "fibres"), " fibres, ", dget(sv, "switch_elements"), " switch elements, ", dget(sv, "selector_stages"), " selector stages on a path")
    println(io, "  schedule: ", dget(sc, "shards"), " shards and slots per token, slot ", dget(sc, "slot_us"), " us, shifts ", dget(sc, "shifts"), "; checked: ", dget(sc, "checked"))
    println(io, "  switch: loss ", dget(sw, "il_dB"), " dB, crosstalk ", dget(sw, "crosstalk_dB"), " dB, settling ", dget(sw, "t_switch_us"), " us (", round(100 * dget(sw, "guard_fraction"); digits = 1),
            " % of a slot), heater power per link at worst ", dget(sw, "heater_mW_per_link_worst"), " mW")
    println(io, @sprintf("  weight memory: %.1f MB pooled against %.1f MB as private copies: %.2f times less; the largest module holds %.2f MB; a module streams %.1f GB/s",
                         dget(me, "weight_bytes_pooled") / 1e6, dget(me, "weight_bytes_private_copies") / 1e6, dget(me, "saving_factor"), dget(me, "largest_module_bytes") / 1e6,
                         dget(me, "module_GBs")))
    for t in dget(d, "targets")
        println(io, "    target ", rpad(dget(t, "target"), 16), " limit ", dget(t, "limit"), "  value ", dget(t, "value"), "  ", dget(t, "met") ? "met" : "NOT met")
    end
    println(io, "  meets all targets: ", dget(d, "meets_targets"))
    String(take!(io))
end

function cmd_llm(specf = nothing, dir = nothing)
    dir = dir === nothing ? outdir("pg_llm_server") : dir; mkpath(dir)
    spec = specf === nothing ? example_llm_spec() : json_parse(read(specf, String))
    specf === nothing && write(joinpath(dir, "spec.json"), json_string(spec))
    d = design_server(spec)
    write(joinpath(dir, "server.json"), json_string(d)); write(joinpath(dir, "report.txt"), llm_report(d))
    P = Plane(dget(dget(d, "plane"), "q"))
    length(torus_dims(P.n)) >= 2 && write(joinpath(dir, "torus.tikz"), torus_tikz(P))
    print(llm_report(d)); println("[files in ", dir, "]")
    joinpath(dir, "server.json")
end

"Loss matrix, used ports and switching time of a design object."
function design_context(d)
    F = fabric_of(d); tech = Dict{String,Any}(String(k) => v for (k, v) in pairs(Dict(dget(d, "technology"))))
    IL = OCSCAD.loss_matrix(F, budget_of(tech), OCSCAD.elements_of_tech(tech)); used = dget(d, "used_ports")
    ts = isfile(COMPF) ? get(TOML.parsefile(COMPF), "thermal_settle99_us", nothing) : nothing
    F, IL, Int.(dget(used, "inputs")), Int.(dget(used, "outputs")), ts
end

function cmd_protocol(designf, protof, outf = nothing)
    d = json_parse(read(designf, String)); F, IL, ins, outs, ts = design_context(d)
    tl = compile_protocol(F, json_parse(read(protof, String)); loss = IL, ports_in = ins, ports_out = outs, t_switch_us = ts)
    outf = outf === nothing ? joinpath(dirname(protof), "timeline.json") : outf
    write(outf, json_string(tl)); s = dget(tl, "summary")
    println("compiled ", dget(s, "frames"), " frames: ", dget(s, "circuits_set"), " circuits set, ", dget(s, "circuits_cleared"), " cleared, at most ", dget(s, "circuits_peak"),
            " up at once, none rearranged; worst loss ", dget(s, "il_max_dB"), " dB; every state traced: ", dget(s, "verified"), "; wrote ", outf)
    tl
end

"The specification with the parts designed in results/pg_ocs (designed.txt, match2.txt) in place of assumptions."
function match_spec()
    C = TOML.parsefile(COMPF); haskey(C, "match_facet_dB") || error("run scripts/86_pg_ocs.jl designed and match2 first")
    spec = default_spec(136; name = "pg-ocs-match2"); t = spec["technology"]
    x = max(C["x_sin_sin_ext_dB"][1], 1e-4)
    t["il_fiber_dB"] = round(C["match_facet_dB"]; digits = 4); t["il_crossing_hub_dB"] = round(x; digits = 5); t["il_crossing_longhaul_dB"] = round(x; digits = 5)
    t["il_transition_dB"] = round(C["match_via_dB"]; digits = 4); t["transitions_per_path"] = 12
    t["alpha_switch_dB_per_cm"] = 0.5; t["alpha_routing_dB_per_cm"] = 0.02
    t["stage_length_um"] = C["match_element_um"]; t["element_width_um"] = 20.0; t["fill"] = 0.6
    t["il_stage_dB"] = round(max(maximum(C["winc_mzi_il_cross_dB"]), maximum(C["winc_mzi_il_bar_dB"])); digits = 4)
    t["coupler_kappa"] = round.(C["winc_kappa"]; digits = 4); t["coupler_excess_dB"] = round.(C["winc_excess_dB"]; digits = 4); t["element_floor_dB"] = -35.0
    t["coupler_reflection_dB"] = round(C["winc_R_dB"]; digits = 1); t["couplers_per_stage"] = 2
    spec["targets"]["crosstalk_dB"] = -40.0
    spec["notes"] = Any["one polarisation (polarisation-maintaining links); waveguide losses 0.5 dB/cm (Si) and 0.02 dB/cm (SiN) are process assumptions",
                        "facet: mode overlap of a two-tip coupler to a 2 um fibre mode; transitions: eigenmode expansion checked by 2D FDTD; layer gap 1.4 um"]
    spec
end

"""
Specification of the all-nitride switch (scripts/86b_ocs_sp90.jl, results/ocs_sp90): one fabric for both polarisations.
The designer takes one number per part, so every part is entered with the worse of its two polarisations and the
element models of both polarisations at all wavelengths; the result is an upper bound of the budget of ocs_sp90.
`trenches` selects the heater of the phase shifter (with or without isolation trenches).
"""
function sp90_spec(; trenches::Bool = true)
    f = joinpath(ROOT, "results", "ocs_sp90", "keys_budget.toml"); isfile(f) || error("run scripts/86b_ocs_sp90.jl budget first")
    K = TOML.parsefile(f); T = TOML.parsefile(joinpath(ROOT, "results", "ocs_sp90", "keys_thermal.toml")); Fc = TOML.parsefile(joinpath(ROOT, "results", "ocs_sp90", "keys_facet.toml"))
    spec = default_spec(136; name = trenches ? "pg-ocs-sp90" : "pg-ocs-sp90-plain"); t = spec["technology"]
    x = max(K["x_te_counted_dB"], K["x_tm_counted_dB"])
    t["il_fiber_dB"] = round(max(Fc["facet_te_dB"], Fc["facet_tm_dB"]); digits = 4); t["il_crossing_hub_dB"] = round(x; digits = 5); t["il_crossing_longhaul_dB"] = round(x; digits = 5)
    t["il_transition_dB"] = round(max(K["via_te_dB"], K["via_tm_dB"]); digits = 4); t["transitions_per_path"] = 6
    t["alpha_switch_dB_per_cm"] = 0.05; t["alpha_routing_dB_per_cm"] = 0.05
    t["stage_length_um"] = K["element_um"]; t["element_width_um"] = 20.0; t["fill"] = 0.6
    t["coupler_kappa"] = round.(vcat(K["kappa_te"], K["kappa_tm"]); digits = 4); t["coupler_excess_dB"] = round.(vcat(K["excess_te_dB"], K["excess_tm_dB"]); digits = 4)
    t["il_stage_dB"] = round(maximum(t["coupler_excess_dB"]) * 2; digits = 4); t["element_floor_dB"] = -35.0; t["idle_elements"] = "unheated"
    t["heater_power_mW"] = round(T[trenches ? "heat_P_pi_trench_mW" : "heat_P_pi_plain_mW"]; digits = 1)
    t["coupler_reflection_dB"] = round(K["coupler_R_dB"]; digits = 1); t["couplers_per_stage"] = 2
    spec["targets"]["crosstalk_dB"] = -40.0; spec["targets"]["heater_power_W"] = 108.0
    spec["notes"] = Any["all-nitride (SkyWater SP90 class), one fabric for both polarisations: every part is entered with the worse polarisation; core 0.6 x 0.5 um, O band",
                        "every dimension is an assumption (SkyWater publishes none); waveguide loss 0.05 dB/cm assumed; 2D effective-index FDTD, semi-vectorial facet overlap",
                        trenches ? "phase shifter with isolation trenches (an assumption beyond the heaters SkyWater lists)" : "phase shifter without trenches"]
    spec
end

function cmd_sp90(which = "trench")
    dir = outdir(which == "plain" ? "sp90_plain" : "sp90"); mkpath(dir)
    write(joinpath(dir, "spec.json"), json_string(sp90_spec(; trenches = which != "plain")))
    cmd_match(dir; spec_written = true)
end

function cmd_match(dir = nothing; spec_written::Bool = false)
    dir = dir === nothing ? outdir("match2") : dir; mkpath(dir)
    spec_written || write(joinpath(dir, "spec.json"), json_string(match_spec()))
    df = cmd_design(joinpath(dir, "spec.json"), dir); d = json_parse(read(df, String)); F, IL, ins, outs, ts = design_context(d)
    write(joinpath(dir, "protocol.json"), json_string(example_protocol(F; ports_in = ins, ports_out = outs, slot_us = 1000.0)))
    cmd_protocol(df, joinpath(dir, "protocol.json"))
    write(joinpath(dir, "symmetry.json"), json_string(symmetry_report(F)))
    rr = round_robin(F); wl = 0.0; np = 0; okall = true; inset = Set(ins); outset = Set(outs)      # the all-to-all schedule on the used ports
    for (dd, ee) in rr
        pm = group_round(F; d = dd, e = ee); for a in 1:F.N; (a in inset && pm[a] in outset) || (pm[a] = 0); end
        okall &= verify(F, compile(F, pm), pm)
        for a in 1:F.N; pm[a] == 0 || (np += 1; wl = max(wl, IL[a, pm[a]])); end
    end
    msg = string("all-to-all schedule (translations of Z_", F.P.n, " x Z_", F.g, "): ", length(rr), " rounds, ", np, " circuits among the used ports, every round traced: ", okall,
                 @sprintf("; worst loss %.4f dB", wl))
    write(joinpath(dir, "roundrobin.txt"), msg * "\n"); println(msg)
    df
end

function cmd_incidence(f = joinpath(ROOT, "results", "ocs_cad", "incidence.txt"))
    io = open(f, "w"); say(a...) = (s = string(a...); println(s); println(io, s))
    say("Incidence structures for the switch (src/ocs_router.jl). A cyclic configuration C_n(B) has the points Z_n and the lines k + B.")
    say("\n1. Planes: character spectrum |chi_j(D)|^2 (flat = q exactly for a perfect difference set), second eigenvalue of the incidence graph,")
    say("   bounds on the crossings of ANY drawing of the incidence graph, and the crossings of the two-column drawing")
    say("    q     n   spectrum min .. max   lambda   bisection >=   crossings >= (spectral)   >= (crossing lemma)   two-column drawing   multipliers")
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13)
        C = plane_config(q); sp = character_spectrum(C.n, C.base); b = expansion_bounds(C.n, C.base)
        say(@sprintf("   %2d   %3d    %8.4f .. %8.4f   %5.3f     %7.1f            %8.0f              %8.0f             %9d      %s", q, C.n, minimum(sp), maximum(sp), b.lambda,
                     b.bisection, b.crossings_spectral, b.crossings_lemma, levi_drawing_crossings(C), string(first.(multipliers(C.n, C.base)))))
    end
    say("   The bounds prove that crossings cannot be designed away; they are far below the drawing, so they do not prove the drawing optimal.")
    say("\n2. Configurations that are not planes (Gruenbaum's (n_k)): fewer links per point, but most pairs of points need a chain of lines")
    say("    n    base block                     k   points not collinear with a point   longest route (lines)   girth   lambda")
    for (n, base) in ((31, [0, 1, 3, 8, 12, 18]), (136, [0, 1, 3]), (136, [0, 1, 3, 7]), (136, [0, 1, 3, 7, 12]), (136, [0, 1, 3, 7, 12, 20]), (136, [0, 1, 3, 7, 12, 20, 30, 44]),
                      (183, singer_difference_set(13)))
        C = cyclic_config(n, base); p = config_params(C)
        say(@sprintf("   %3d   %-29s %2d              %3d                          %2d                %d     %.3f", n, string(base[1:min(end, 8)]) * (length(base) > 8 ? "..." : ""), p.k,
                     p.deficiency, config_diameter(C), levi_girth(C), expansion_bounds(n, base).lambda))
    end
    say("   Every extra line on a route is another hub and another pair of selector trees, so a switch that must stay near 2 dB needs a linear")
    say("   space: every pair of points on one line. PG(2,5) with five ports per point is the one the designer selects for 136 ports.")
    say("\n3. Stages. The longest path of ANY single-path fabric of 1 x 2 elements with N ports has at least ceil(2 log2 N) stages (the mean over")
    say("   all connections is at least 2 log2 N). With complete trees, fewest stages over all admissible 2-(v,k,1) parameters:")
    for N in (64, 128, 136, 256, 512)
        st, ds = linear_space_stage_minimum(N)
        say(@sprintf("   N = %3d: bound %2d; complete trees %2d (%d parameter sets)", N, stage_lower_bound(N), st, length(ds)))
    end
    F = Fabric(5; g = 5); say("   PG(2,5) with five ports per point: ", 2 * PGOCS.clog2(6) + 2 * PGOCS.clog2(F.H), " stages for N = 136: the fewest with complete trees, one above the bound for any fabric.")
    say("\n4. Group-generated schedules on PG(2,5) x 5 (155 ports): the translations (d, e) of Z_31 x Z_5")
    rr = round_robin(F); seen = zeros(Int, F.N, F.N); ld = Set{Int}()
    for (d, e) in rr
        pm = group_round(F; d = d, e = e); verify(F, compile(F, pm), pm) || error("round ($d, $e) failed")
        for a in 1:F.N; seen[a, pm[a]] += 1; end
        d != 0 && union!(ld, hub_load(F, pm))
    end
    say("   ", length(rr), " rounds; every ordered pair of distinct ports connected exactly once: ", all(seen[a, b] == (a == b ? 0 : 1) for a in 1:F.N, b in 1:F.N),
        "; circuits per hub in the rounds with d != 0: ", sort(collect(ld)), " (every hub carries g = 5)")
    s = symmetry_report(F)
    say("   automorphisms used: ", dget(s, "translations"), " translations x multipliers ", dget(s, "multipliers"), "; one hub design, one selector design and ", dget(s, "link_classes"),
        " link classes describe ", dget(dget(s, "instances"), "hubs"), " hubs, ", dget(dget(s, "instances"), "selectors"), " selectors and ", dget(dget(s, "instances"), "links"), " links")
    close(io); println("wrote ", f)
end

function cmd_demo()
    dir = outdir("palomar136")
    df = cmd_design(cmd_example(dir), dir)
    d = json_parse(read(df, String)); used = dget(d, "used_ports")
    rng = MersenneTwister(2208); ins = shuffle(rng, Int.(dget(used, "inputs")))[1:8]; outs = shuffle(rng, Int.(dget(used, "outputs")))[1:8]
    reqf = joinpath(dir, "request.json")
    write(reqf, json_string(Dict{String,Any}("format" => REQUEST_FORMAT, "connections" => [[a, b] for (a, b) in zip(ins, outs)])))
    cmd_route(df, reqf)
    cmd_llm()
    cmd_tex(df, normpath(joinpath(ROOT, "..", "..", "LaTeX")))
end

if abspath(PROGRAM_FILE) == @__FILE__
    c = isempty(ARGS) ? "demo" : ARGS[1]; a = ARGS[2:end]
    c == "example" ? cmd_example(isempty(a) ? outdir("palomar136") : a[1]) :
    c == "design" ? cmd_design(a...) :
    c == "route" ? cmd_route(a...) :
    c == "tex" ? cmd_tex(a...) :
    c == "llm" ? cmd_llm(a...) :
    c == "match" ? cmd_match(a...) :
    c == "sp90" ? cmd_sp90(a...) :
    c == "protocol" ? cmd_protocol(a...) :
    c == "incidence" ? cmd_incidence(a...) :
    c == "demo" ? cmd_demo() : error("unknown command $c; see the header of this script")
end
