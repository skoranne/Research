# Hardware Gates #4 & #5 Pure-Julia Verification:
#   Gate #4: Asynchronous Fiber-Buffered Distilled Palomar PG(2,5) OCS Reservoir (eliminating 118-166 ns waits & SiN spiral loss!)
#   Gate #5: Two-Tier Real-Time Decoder (Tier-1 Layered BP + Peeling -> Tier-2 Bitvector BP+OSD-2) + GF FDX Fusion 7nm ASIC Sizing!
# Usage: julia -t 8 --project=. scripts/122_gates45_fiberbuf_rtdecoder.jl
# Outputs: results/pramatra/gates45_fiber_rtdec.{txt,json}
using MetaFD, Printf, Random, Statistics
include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))
include(joinpath(@__DIR__, "..", "src", "pic2d.jl"))
include(joinpath(@__DIR__, "..", "src", "chip2d.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_thermal.jl"))
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_pdk.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu22.jl"))
include(joinpath(@__DIR__, "..", "src", "oneway.jl"))
include(joinpath(@__DIR__, "..", "src", "qpuqec.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu_scaleout256.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu_decoder_rt.jl"))
using .PICPDK, .QPUQEC, .QPUScaleOut256, .QPUDecoderRT

const PRA122 = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA122)
const PDK122 = joinpath(@__DIR__, "..", "pdk")

function main()
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout))
    J = Dict{String,Any}()

    # ==========================================================================
    # GATE #4: Asynchronous Pre-Generated Fiber-Buffered Distilled Palomar OCS Pool
    # ==========================================================================
    say("== GATE #4: Asynchronous Pre-Generated Fiber-Buffered Distilled Palomar PG(2,5) OCS Reservoir (round = 100 ns)")
    say("   code                  chips trk pool | mean_wait(p99)   timeout%  underflow% | fiber_age_mean  fib_loss   SiN_10ns_local")
    workloads = [
        ("Surface d=11 (16ch)",    surface(11),      4, 6),  # 16 chiplets, 4 trunks/chip -> 64 ports on 136-port Palomar OCS
        ("Bicycle [[108,8,10]]",   bicycle_108(),    8, 6),  # 14 chiplets, 8 trunks/chip -> 112 ports on 136-port Palomar OCS
        ("Bicycle [[144,12,12]]",  bicycle(12,6,12), 8, 6),  # 18 chiplets, 8 trunks/chip -> 144 ports (dual-trunk Palomar / MEMS)
        ("Bicycle [[144,12,12]]",  bicycle(12,6,12), 6, 8),  # 18 chiplets, 6 trunks/chip -> 108 ports (fits single 136-port Palomar!)
    ]
    g4_rows = Any[]
    for (nm, c, trk, pd) in workloads
        r = async_fiber_seam_sim(c; trunks = trk, pool_depth = pd, round_ns = 100.0, p_dist = 0.112, n_rounds = 1500, seed = 42)
        say(@sprintf("   %-21s  %2d   %2d   %2d  | %5.1f (%5.1f)ns   %5.1f%%    %6.2f%%   |   %6.1f ns     %.2e    %.2e",
            nm, r.chips, r.trunks, r.pool_depth, r.mean_wait_ns, r.p99_wait_ns, r.timeout_pct, r.underflow_pct,
            r.mean_fiber_age_ns, r.fiber_buffer_loss, r.sin_local_10ns_loss))
        push!(g4_rows, OCSCAD.obj("code" => nm, "chips" => r.chips, "trunks" => r.trunks, "pool_depth" => r.pool_depth,
            "mean_wait_ns" => r.mean_wait_ns, "p99_wait_ns" => r.p99_wait_ns, "timeout_pct" => r.timeout_pct,
            "underflow_pct" => r.underflow_pct, "mean_fiber_age_ns" => r.mean_fiber_age_ns,
            "fiber_buffer_loss" => r.fiber_buffer_loss, "sin_local_10ns_loss" => r.sin_local_10ns_loss))
    end
    J["gate4_async_fiber_ocs"] = g4_rows

    # ==========================================================================
    # GATE #5: Two-Tier Real-Time QEC Decoder + GF FDX Fusion 7nm FD-SOI ASIC Sizing
    # ==========================================================================
    say("== GATE #5: Two-Tier Real-Time QEC Decoder (Tier-1 Layered BP+Peeling -> Tier-2 BP+OSD-2) + GF FDX Fusion 7nm ASIC")
    pdk_fdx = load_pdk(joinpath(PDK122, "gf_fdx_fusion_beol_sin.json"))
    cmos = pdk_fdx.raw["wafer_substrate"]["cmos_fdsoi_3d_die"]
    say("   Target CMOS Die: $(cmos["node_class"]) ($(cmos["lithography"]), clk=$(cmos["decoder_clock_GHz"]) GHz, $(cmos["energy_per_op_pJ"]) pJ/op, $(cmos["ft_fmax_GHz"]) GHz RF)")
    say("   code                  fail(full->2T)   esc%   CPU_mean(full->2T us, speedup) | ASIC T1/T2(ns)  mean_ASIC  rho_1eng  rho_4eng  area(mm2)  pwr(mW)")
    g5_rows = Any[]
    for (nm, c, n_shots) in (
        ("Surface d=7 (7ch)",     surface(7),        500),
        ("Surface d=11 (16ch)",   surface(11),       400),
        ("Bicycle [[72,12,6]]",   bicycle(6, 6, 6),  500),
        ("Bicycle [[108,8,10]]",  bicycle_108(),     400),
        ("Bicycle [[144,12,12]]", bicycle(12, 6, 12), 300),
    )
        # Evaluate at Regime 2 (PNR + g^(2) + FDTD: p_2q_local = 2e-3, p_2q_seam = 1e-3, p_idle = 3e-4, p_meas = 1.5e-3)
        b = rt_decoder_benchmark(c; T = c.d, N = n_shots, p_2q_local = 2.0e-3, p_2q_seam = 1.0e-3, p_idle = 3.0e-4, p_meas = 1.5e-3, osd = 2, tier1_iters = 10, seed = 42)
        asic = fdx_fusion_decoder_asic_spec(b, cmos; round_ns = 100.0, n_parallel_engines = 4)
        say(@sprintf("   %-21s %.4f->%.4f %5.2f%%  %7.1f->%6.1f (%5.1fx) | %4.1f / %6.0f ns  %6.1f ns   %.3f     %.3f     %5.2f      %5.1f",
            nm, b.fail_full, b.fail_2tier, 100b.esc_frac, b.full_mean_us, b.twotier_mean_us, b.cpu_speedup,
            asic.t1_asic_ns, asic.t2_asic_ns, asic.mean_asic_ns, asic.rho_single_asic, asic.rho_pipelined,
            asic.area_mm2, asic.power_mW))
        push!(g5_rows, OCSCAD.obj("code" => nm, "chips" => b.chips, "n_det" => b.n_det, "n_edges" => b.n_edges,
            "fail_full" => b.fail_full, "fail_2tier" => b.fail_2tier, "esc_frac" => b.esc_frac,
            "full_mean_us" => b.full_mean_us, "twotier_mean_us" => b.twotier_mean_us, "cpu_speedup" => b.cpu_speedup,
            "t1_asic_ns" => asic.t1_asic_ns, "t2_asic_ns" => asic.t2_asic_ns, "mean_asic_ns" => asic.mean_asic_ns,
            "window_ns" => asic.window_ns, "rho_single_asic" => asic.rho_single_asic, "rho_pipelined_4" => asic.rho_pipelined,
            "p99_fits" => asic.p99_fits, "area_mm2" => asic.area_mm2, "power_mW" => asic.power_mW))
    end
    J["gate5_rt_decoder"] = g5_rows

    write(joinpath(PRA122, "gates45_fiber_rtdec.txt"), String(take!(io)))
    write(joinpath(PRA122, "gates45_fiber_rtdec.json"), OCSCAD.json_string(J))
    println("Wrote results/pramatra/gates45_fiber_rtdec.{txt,json}")
end
main()
