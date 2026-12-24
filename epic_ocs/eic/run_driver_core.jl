#!/usr/bin/env julia
# Control core of the driver die (ocs_driver_core.jl): RTL and checks, then the SKY130 flow of JuliaXLS.
#
#   julia -t auto --project=$HOME/GITHUB/bsc_julia run_driver_core.jl [rtl | flow | sta | all] [--out DIR] [--period NS]
#
#   rtl    generate the module, run the checks against the model and replay them on the Verilog; writes DIR/rtl
#   flow   JuliaXLS flow (gui/flows/juliaxls_flow.jl) on SKYWATER130; writes DIR/flow
#   sta    timing of the final layout with the clock tree propagated; writes DIR/flow/timing_propagated.txt
# DIR defaults to ~/OSS_DOWNLOADS/juliaxls_experiments/ocs_driver_core.
import JSON
using JuliaXLS, Printf
const REPO = normpath(joinpath(dirname(pathof(JuliaXLS)), ".."))
function args()
    st = String[]; out = joinpath(get(ENV, "JULIAXLS_EXP_OUT", joinpath(homedir(), "OSS_DOWNLOADS", "juliaxls_experiments")), "ocs_driver_core"); per = 20.0; i = 1
    while i <= length(ARGS)
        a = ARGS[i]
        a == "--out" ? (out = abspath(ARGS[i+=1])) : a == "--period" ? (per = parse(Float64, ARGS[i+=1])) : push!(st, a)
        i += 1
    end
    isempty(st) && push!(st, "rtl"); "all" in st && (st = ["rtl", "flow", "sta"])
    st, out, per
end
const STAGES, OUT, PERIOD = args()
const TOP = "ocs_driver_core"

if "rtl" in STAGES
    include(joinpath(@__DIR__, "ocs_driver_core.jl"))
    t = @elapsed r = juliaxls_design(joinpath(OUT, "rtl"); period_ns = PERIOD)
    println("== ", r.top, ": ", countlines(r.verilog[1]), " lines of Verilog in ", r.verilog[1], " (", round(t; digits = 1), " s) ==")
    foreach(c -> println("  check: ", c), r.checks)
    open(io -> foreach(c -> println(io, c), r.checks), joinpath(@__DIR__, "driver_core_checks.txt"), "w")
    cp(joinpath(OUT, "rtl", "driver_cell_map.json"), joinpath(@__DIR__, "driver_cell_map.json"); force = true)
    cp(r.verilog[1], joinpath(@__DIR__, TOP * ".v"); force = true)
end
if "flow" in STAGES
    cfg = Dict("source" => joinpath(@__DIR__, "ocs_driver_core.jl"), "top" => TOP, "project_name" => TOP, "project_top" => TOP,
               "tech" => "SKYWATER130", "tech_json" => joinpath(REPO, "tech", "sky130_tech.json"), "period_ns" => PERIOD, "phase" => "all",
               "out_dir" => joinpath(OUT, "flow"), "clock_port" => "clk", "placer" => "eplace", "util" => 0.3, "route" => true, "fill" => true,
               "antenna_repair" => true, "antenna_margin" => 1.0, "antenna_passes" => 3, "dont_use" => "sky130_fd_sc_hd__a222oi_1", "lec" => false, "lean" => false,
               "hls_physical" => false, "hls_route_est" => "rsmt", "power_sae" => false, "dft" => false, "params" => Any[], "threads" => "auto", "start_from" => "synth")
    # The flow's safety check refuses Julia sources outside its repository (file access), so it starts at synthesis from the checked Verilog of stage rtl.
    isfile(joinpath(OUT, "rtl", TOP * ".v")) || error("run stage rtl first")
    cp(joinpath(OUT, "rtl", TOP * ".v"), joinpath(mkpath(joinpath(cfg["out_dir"], "rtl")), TOP * ".v"); force = true)
    mkpath(cfg["out_dir"]); cf = joinpath(cfg["out_dir"], "jxflow_config.json"); open(io -> JSON.print(io, cfg, 1), cf, "w")
    println("== flow: ", cf, " ==")
    run(Cmd(`$(Base.julia_cmd()) -t auto --project=$(REPO) $(joinpath(REPO, "gui", "flows", "juliaxls_flow.jl")) $cf`; dir = REPO))
end
if "sta" in STAGES
    PI = JuliaXLS.PhysicalImplementation; fl = joinpath(OUT, "flow")
    tech = PI.load_tech_spec(joinpath(REPO, "tech", "sky130_tech.json")); sdc = joinpath(fl, TOP * ".sdc")
    routed = first(f for f in (joinpath(fl, TOP * "_filled.def"), joinpath(fl, TOP * "_final.def")) if isfile(f))
    def = PI.parse_def(routed); lef = PI.load_tech_lefs(tech; dbu = def.dbu); rules = PI.parse_tech_routing_rules(tech, lef)
    grid = PI.build_native_routing_grid(def, rules); lib = PI.load_liberty_timing(tech)
    open(joinpath(fl, "timing_propagated.txt"), "w") do io
        for prop in (true, false)
            sta = PI.run_sta(def, lef, rules, grid, lib; clock_period_ns = PERIOD, sdc_path = sdc, propagated_clock = prop); h = sta.hold
            msg = @sprintf("%s clock: setup worst slack %.1f ps (clean %s); hold worst slack %.1f ps, %d of %d endpoints violating (clean %s); worst hold endpoint %s",
                           prop ? "propagated" : "ideal", sta.worst_slack_ps, sta.timing_clean, h.worst_slack_ps, h.endpoints_violating, h.endpoints_checked, h.clean,
                           isempty(h.critical_path) ? "-" : h.critical_path[end])
            println(msg); println(io, msg)
        end
    end
end
