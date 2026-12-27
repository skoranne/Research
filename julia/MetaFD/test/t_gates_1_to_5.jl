# Unit tests for Hardware Gates #4 & #5 (Asynchronous Fiber-Buffered Palomar OCS + Two-Tier Real-Time QEC Decoder
# + GF FDX Fusion 7nm-class FD-SOI CMOS ASIC backlog closure).
using Test, MetaFD, Printf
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

@testset "Hardware Gates #4 & #5 — Async Fiber Buffer & Two-Tier Real-Time Decoder" begin
    @testset "Gate #4: Asynchronous Fiber-Buffered Palomar OCS eliminates timeouts" begin
        r = async_fiber_seam_sim(surface(7); trunks = 4, pool_depth = 6, round_ns = 100.0, p_dist = 0.112, n_rounds = 400, seed = 7)
        @test r.mean_wait_ns <= 3.0       # immediate buffer hits (~1 ns)!
        @test r.timeout_pct < 1.0         # zero/near-zero timeouts vs 87-100% on-demand!
        @test r.fiber_buffer_loss < 0.005 # <0.5% fiber buffer storage loss!
        @test r.sin_local_10ns_loss < 0.02
    end

    @testset "Gate #5: Tier-1 fast BP + peeling satisfies exact syndrome & two-tier achieves rho_ASIC < 1" begin
        c7 = surface(7)
        dem = build_circuit_dem(c7, 5; p_2q_local = 2e-3, p_2q_seam = 1e-3, p_idle = 3e-4, p_meas = 1.5e-3)
        # Zero syndrome converges in 0 iterations
        ok0, h0, it0 = decode_tier1_fast(dem.ch, dem.at, dem.prior, falses(dem.n_det))
        @test ok0 && !any(h0) && it0 == 0
        # Inject a single-edge fault and verify Tier-1 finds an exact valid syndrome match!
        syn1 = falses(dem.n_det)
        for d in dem.at[1]; syn1[d] = !syn1[d]; end
        ok1, h1, _ = decode_tier1_fast(dem.ch, dem.at, dem.prior, syn1; max_iters = 10)
        @test ok1
        # Verify H * h1 == syn1 strictly!
        for i in 1:dem.n_det
            @test isodd(count(j -> h1[j], dem.ch[i])) == syn1[i]
        end
        # Benchmark two-tier on Surface d=7: low escalation, CPU speedup, and GF FDX Fusion 7nm ASIC rho < 1!
        b = rt_decoder_benchmark(c7; T = 7, N = 200, p_2q_local = 2e-3, p_2q_seam = 1e-3, osd = 2, seed = 19)
        @test b.esc_frac < 0.10
        @test abs(b.fail_2tier - b.fail_full) <= 0.02
        pdk = load_pdk(joinpath(@__DIR__, "..", "pdk", "gf_fdx_fusion_beol_sin.json"))
        asic = fdx_fusion_decoder_asic_spec(b, pdk.raw["wafer_substrate"]["cmos_fdsoi_3d_die"]; round_ns = 100.0, n_parallel_engines = 4)
        @test asic.rho_pipelined < 0.25 # >4x real-time margin below Terhal backlog wall!
        @test asic.p99_fits
        @test asic.area_mm2 < 25.0      # fits easily inside 5x5 mm PIC die footprint!
    end
end
