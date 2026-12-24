#!/usr/bin/env julia
# The whole design from its JSON file:   julia run_capstone.jl [STAGE...]        (no stage = all, in this order)
#   rtl      tpu/ocs_tpu.json + Julia kernels -> JuliaXLS -> Verilog of the tile and of its optical clone, reference tests, planted faults
#   system   whole chip simulated: host, four tiles, driver core, drawn switch; controls; trace BF16 -> photons -> switch -> BF16
#   fdtd     couplers, crossing, corners, temperature, edge roughness, switch cell, multiplier, LiNbO3 harmonic (GPU host, see fdtd/gpu.sh), pictures, budget
#   place    SKY130 place and route of the tile with the JuliaXLS flow (about an hour or more)
#   dies     tile and host dies with output stages and receivers, DRC and trace
#   chip     photonic chip from the JSON (GDS), DRC, trace; the multiplier array; the assembled chip as one OASIS file
# Needs: Julia with bsc_julia (JuliaXLS), Icarus Verilog, KLayout, python3 with gdstk, the sky130A kit; XLS_BIN_DIR when the XLS tools are elsewhere.
const H = @__DIR__; const EXP = joinpath(homedir(), "OSS_DOWNLOADS", "juliaxls_experiments", "epic_chip"); const RTL = joinpath(EXP, "tpu"); const BJ = "--project=" * joinpath(homedir(), "GITHUB", "bsc_julia"); const MF = "--project=" * normpath(joinpath(H, "..", "julia", "MetaFD")); const J = Base.julia_cmd(); const KL = get(ENV, "KLAYOUT", "/Applications/KLayout/klayout.app/Contents/MacOS/klayout")
sh(c; dir = H) = (println("\n\$ ", join(c.exec[max(1, end - 3):end], " ")); run(Cmd(c; dir = dir))); par(cs...) = @sync for c in cs; @async sh(c); end
stage = Dict(
    "rtl" => () -> (mkpath(RTL); sh(`$J tpu/gen_tables.jl`); isdir(get(ENV, "XLS_BIN_DIR", "")) || @warn("XLS_BIN_DIR is not set: JuliaXLS has to find the XLS tools itself"); par(`$J $BJ tpu/tpu_rtl.jl $RTL electronic`, `$J $BJ tpu/tpu_rtl.jl $RTL optical`); par(`$J tpu/tile_test.jl $RTL electronic`, `$J tpu/tile_test.jl $RTL optical`); sh(`$J tpu/mutations_tpu.jl $RTL`)),
    "system" => () -> (par(`$J $BJ tpu/system_tpu.jl $RTL electronic`, `$J $BJ tpu/system_tpu.jl $RTL optical`); par(`$J $BJ tpu/trace_tpu.jl $RTL electronic`, `$J $BJ tpu/trace_tpu.jl $RTL optical`)),
    "fdtd" => () -> (sh(`fdtd/gpu.sh epic_fdtd.jl all`); sh(`fdtd/gpu.sh epic_cross2.jl`); sh(`fdtd/gpu.sh nonlinear.jl h=0.05,0.04,0.03,0.025 L=18`); cp(joinpath(H, "out", "fdtd", "crossing.json"), joinpath(H, "fdtd", "crossing.json"); force = true); sh(`$J $MF tpu/tpu_optics.jl`); sh(`$J $MF tpu/optical_energy.jl`); sh(`$J $MF fdtd/pictures.jl`);
        sh(`fdtd/gpu.sh dot_fdtd.jl tapscan`); sh(`fdtd/gpu.sh dot_fdtd.jl tap 16.12 17.87 20.06 22.83 26.68 32.61 43.63`); sh(`fdtd/gpu.sh dot_fdtd.jl cell`); foreach(((m, f),) -> (println("integrator, SPICE: $f"); run(pipeline(addenv(Cmd(`./run_int.sh`; dir = joinpath(H, "eic")), "MODE" => m), joinpath(H, "eic", f)))), (("", "pd_int_results.txt"), ("range", "pd_int_range.txt"), ("max", "pd_int_max.txt")));
        sh(`$J eic/int_table.jl`); sh(`python3 eic/gen_pd_int.py`); sh(`eic/check_cell.sh pd_int "s/^MI1 on x /MI1 on xr /"`); sh(`$J -t 8 tpu/dot_engine.jl`); sh(`$J tpu/dot_check.jl`)),
    "place" => () -> (mkpath(joinpath(EXP, "rtl")); cp(joinpath(RTL, "tpu_tile.v"), joinpath(EXP, "rtl", "tpu_tile.v"); force = true); sh(`$J -t 8 $BJ system/run_tiles.jl flow tpu`); fin = mkpath(joinpath(EXP, "final_tpu"));
        foreach(f -> cp(joinpath(EXP, "flow_tpu", f), joinpath(fin, f); force = true), ("tpu_tile_final.def", "tpu_tile_filled.def", "tpu_tile.oas", "tpu_tile.sdc")); par(`$J -t 4 $BJ system/run_tiles.jl sta tpu`, `$J -t 2 $BJ system/gate_check.jl tpu`, `$J -t 5 $BJ system/gate_check.jl tpu controls`)),
    "dies" => () -> (sh(`python3 eic/gen_tile_die.py - phy4 out/die_phy4.gds`); sh(`python3 eic/gen_tile_die.py $(joinpath(EXP, "final_tpu")) tpu_tile out/die_tpu.gds`); sh(`eic/check_tile_die.sh phy4 3`); sh(`eic/check_tile_die.sh tpu 4`)),
    "chip" => () -> (sh(`python3 gen_epic.py tpu/ocs_tpu.json`); sh(`./check_pic.sh tpu4`); sh(`python3 gen_optmul.py`); par(`$KL -b -r epic_assembly.rb -rd chip=out/tpu4_chip.json`, `$KL -b -r sp90v/sp90v.drc -rd input=$H/out/optmul.gds -rd output=$H/out/optmul.lyrdb`, `python3 write_oasis.py tpu4`, `python3 draw_epic.py tpu4`, `python3 draw_optmul.py`);
        sh(`python3 gen_dot.py 8`); par(`$KL -b -r sp90v/sp90v.drc -rd input=$H/out/dot8.gds -rd output=$H/out/dot8.lyrdb`, `$KL -b -r dot_paths.rb -rd input=out/dot8.gds -rd n=8`, `python3 draw_dot.py`)))
order = ["rtl", "system", "fdtd", "place", "dies", "chip"]; todo = isempty(ARGS) ? order : ARGS
for s in todo; haskey(stage, s) || error("unknown stage $s, stages are $(join(order, ", "))"); println("==== stage $s"); t = @elapsed stage[s](); println("==== stage $s done in $(round(Int, t)) s"); end
