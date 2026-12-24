#!/usr/bin/env julia
# The two compute tiles: RTL, check, SKY130 place and route.
#   julia -t 8 --project=$HOME/GITHUB/bsc_julia run_tiles.jl rtl | flow kaporin | flow gdn | flow tpu | sta kaporin | sta gdn
# Output: ~/OSS_DOWNLOADS/juliaxls_experiments/epic_chip (rtl, flow_kaporin, flow_gdn). The check is tile_check.jl.
import JSON
using JuliaXLS, Printf
const REPO = normpath(joinpath(dirname(pathof(JuliaXLS)), "..")); const EXP = joinpath(homedir(), "OSS_DOWNLOADS", "juliaxls_experiments")
const OUT = joinpath(EXP, "epic_chip"); const PERIOD = length(ARGS) > 1 && ARGS[2] == "tpu" ? 20.0 : 50.0
if ARGS[1] == "rtl"
    include(joinpath(@__DIR__, "tile_rtl.jl")); R = joinpath(EXP, "ocs_noc_chip", "flow", "rtl")            # the blocks as their own projects generated them
    for (b, f) in ((:kaporin, "kaporin/kaporin_core_hls.v"), (:gdn, "gdn/redwood_gdn_small_hls.v")); println(make_tile(b, mkpath(joinpath(OUT, "rtl")), joinpath(R, f))); end
    exit()
end
const TILE = ARGS[2] == "tpu" ? "tpu_tile" : "epic_tile_" * ARGS[2]; const FL = ARGS[1] == "sta" ? joinpath(OUT, "final_" * ARGS[2]) : joinpath(OUT, "flow_" * ARGS[2])      # final_*: the layout taken into the die
if ARGS[1] == "flow"
    cfg = Dict("source" => joinpath(@__DIR__, ARGS[2] == "tpu" ? "../tpu/tpu_rtl.jl" : "tile_rtl.jl"), "top" => TILE, "project_name" => TILE, "project_top" => TILE, "tech" => "SKYWATER130",
               "tech_json" => joinpath(REPO, "tech", "sky130_tech.json"), "period_ns" => PERIOD, "phase" => "all", "out_dir" => FL, "clock_port" => "clk",
               "placer" => "eplace", "util" => 0.35, "route" => true, "fill" => true, "antenna_repair" => true, "antenna_margin" => 1.0, "antenna_passes" => 4,
               "dont_use" => "sky130_fd_sc_hd__a222oi_1", "lec" => false, "lean" => false, "hls_physical" => false, "hls_route_est" => "rsmt",
               "power_sae" => false, "dft" => false, "params" => Any[], "threads" => "auto", "start_from" => "synth")
    cp(joinpath(OUT, "rtl", TILE * ".v"), joinpath(mkpath(joinpath(FL, "rtl")), TILE * ".v"); force = true)     # the flow starts from the checked Verilog
    cf = joinpath(FL, "jxflow_config.json"); open(io -> JSON.print(io, cfg, 1), cf, "w")
    run(Cmd(`$(Base.julia_cmd()) -t $(Threads.nthreads()) --project=$REPO $(joinpath(REPO, "gui", "flows", "juliaxls_flow.jl")) $cf`; dir = REPO))
elseif ARGS[1] == "sta"
    PI = JuliaXLS.PhysicalImplementation; tech = PI.load_tech_spec(joinpath(REPO, "tech", "sky130_tech.json"))
    def = PI.parse_def(joinpath(FL, TILE * "_filled.def")); lef = PI.load_tech_lefs(tech; dbu = def.dbu); rules = PI.parse_tech_routing_rules(tech, lef)
    grid = PI.build_native_routing_grid(def, rules); lib = PI.load_liberty_timing(tech)
    sta = PI.run_sta(def, lef, rules, grid, lib; clock_period_ns = PERIOD, sdc_path = joinpath(FL, TILE * ".sdc"), propagated_clock = true); h = sta.hold
    msg = @sprintf("%s, propagated clock, %.0f ns: setup worst slack %.1f ps (clean %s); hold worst slack %.1f ps, %d of %d endpoints violating", TILE, PERIOD,
                   sta.worst_slack_ps, sta.timing_clean, h.worst_slack_ps, h.endpoints_violating, h.endpoints_checked)
    println(msg); write(joinpath(FL, "timing_propagated.txt"), msg * "\n")
end
