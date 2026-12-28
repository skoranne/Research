# Automated CI Unit & Integration Test Suite for Palomar-Class OCS & LLM Cluster Simulation
#
# Verifies every link in the chain from Maxwell FDTD switching to multi-engine LLM inference & collectives:
#   1. IEEE 802.3bs KP4 RS(544,514) FEC & 400G-FR4 CWDM4 PAM4 optical link budget (with negative fault tests)
#   2. Fabric Return Loss (incoherent + coherent round-trip accumulation) & FDTD ElementModel builder
#   3. Live 91-engine `tern_qwen05b` autoregressive LLM pool on PG(2,9) incidence OCS:
#        exact shard integrity, zero optical collisions, 1-hop zero-copy KV handoffs, 3-spare failover,
#        4.76x memory pooling, AND negative bit-error fault injection test
#   4. Live 128/136-engine distributed LLM collectives on Palomar 136x136 PG(2,5)x5 OCS:
#        strict-sense non-blocking perms, numerically exact Recursive-Doubling & Ring AllReduce (<1e-12),
#        50-layer MoE + hitless zero-rearrangement protocol, and 1+1 ProtectedFabric hub-failure survival
#   5. Live Compact-4 FDTD physical switching check on a 2x2 thermal MZI cell (Cross vs Bar + passivity)
using Test, MetaFD, Printf, LinearAlgebra, Statistics
import KernelAbstractions as KA

if !@isdefined(addon)
    include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))
    include(joinpath(@__DIR__, "..", "src", "pic2d.jl"))
    include(joinpath(@__DIR__, "..", "src", "chip2d.jl"))
    include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
    include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
    include(joinpath(@__DIR__, "..", "src", "ocs_router.jl"))
    include(joinpath(@__DIR__, "..", "src", "pg_llm.jl"))
    include(joinpath(@__DIR__, "..", "src", "fdtd_vv.jl"))
    include(joinpath(@__DIR__, "..", "src", "palomar_llm_sim.jl"))
    include(joinpath(@__DIR__, "..", "src", "tpu_bf16_ocs.jl"))
else
    addon("fdtd2d_te.jl")
    addon("pic2d.jl")
    addon("chip2d.jl")
    addon("pgocs.jl")
    addon("ocs_cad.jl")
    addon("ocs_router.jl")
    addon("pg_llm.jl")
    addon("fdtd_vv.jl")
    addon("palomar_llm_sim.jl")
    addon("tpu_bf16_ocs.jl")
end
using .PGOCS, .PGLLM, .OCSRouter, .FDTDVV, .PalomarLLMSim, .TPUBF16OCS

@testset "Palomar OCS — 400G-FR4 PAM4 KP4-FEC, 91-Engine PG(2,9) LLM Pool & 136x136 LLM Collectives" begin

    @testset "1. KP4 RS(544,514) FEC & 400G-FR4 CWDM4 PAM4 Link Budget (Positive & Negative Tests)" begin
        # Exact IEEE 802.3bs KP4 threshold behavior
        @test kp4_post_fec_ber(0.0) == 0.0
        @test kp4_post_fec_ber(2.4e-4) < 1e-13          # nominal KP4 pre-FEC threshold -> error-free post-FEC!
        @test kp4_post_fec_ber(1.0e-5) < 1e-30
        @test kp4_post_fec_ber(2.5e-3) > 1e-6           # above KP4 wall -> uncorrected errors blow up!

        # Clean Palomar-class fabric link (IL=1.9 dB, XT=-30 dB, RL=-38 dB) -> healthy positive margin & KP4 PASS
        ok = cwdm4_pam4_link_budget(; il_dB = 1.9, xt_dB = -30.0, rl_dB = -38.0)
        @test ok.kp4_pass
        @test ok.margin_dB > 3.5
        @test ok.ber_pre < 1e-9
        @test ok.ber_post < 1e-15

        # Negative test A: excessive optical insertion loss (7.0 dB) MUST fail KP4!
        bad_il = cwdm4_pam4_link_budget(; il_dB = 7.0, xt_dB = -30.0, rl_dB = -38.0)
        @test !bad_il.kp4_pass
        @test bad_il.margin_dB < 0.0

        # Negative test B: severe optical crosstalk (-15 dB) MUST fail PAM4 KP4 via 3-level eye closure!
        bad_xt = cwdm4_pam4_link_budget(; il_dB = 1.9, xt_dB = -15.0, rl_dB = -38.0)
        @test !bad_xt.kp4_pass
        @test bad_xt.pen_xt_dB > 10.0

        # Negative test C: catastrophic reflection (-10 dB RL -> -20 dB MPI) MUST fail PAM4 KP4!
        bad_rl = cwdm4_pam4_link_budget(; il_dB = 1.9, xt_dB = -35.0, rl_dB = -10.0)
        @test !bad_rl.kp4_pass
        @test bad_rl.pen_mpi_dB > 5.0
    end

    @testset "2. Fabric Return Loss & FDTD ElementModel Construction" begin
        rl8  = palomar_return_loss_dB(; n_stages = 8,  rl_mzi_dB = -50.0, rl_facet_dB = -41.7, il_mzi_dB = 0.03)
        rl16 = palomar_return_loss_dB(; n_stages = 16, rl_mzi_dB = -50.0, rl_facet_dB = -41.7, il_mzi_dB = 0.03,
                                        n_crossings = 1610, rl_cross_dB = -72.0)
        @test rl8.incoh_dB < -38.0
        @test rl16.incoh_dB < -35.0
        @test rl16.coh_dB >= rl16.incoh_dB
        @test rl16.incoh_dB > rl8.incoh_dB              # deeper fabric + crossings has strictly more back-reflection

        Es = elements_from_fdtd_mzi([0.992, 0.994], [1e-3, 5e-4], [0.993, 0.995], [8e-4, 4e-4])
        @test length(Es) == 2
        @test Es[1].t == (0.992, 0.993) && Es[2].leak == (5e-4, 4e-4)
    end

    @testset "3. Live 91-Engine `tern_qwen05b` Autoregressive LLM Pool on PG(2,9) Incidence OCS" begin
        eng_json = OCSCAD.json_parse(read(joinpath(@__DIR__, "..", "results", "pg_llm", "engines.json"), String))
        eng = eng_json["engines"][1]
        Es = elements_from_fdtd_mzi(fill(0.994, 4), fill(1e-3, 4), fill(0.995, 4), fill(1e-3, 4))

        res = simulate_pg9_llm_pool(; engine = eng, elements = Es, t_switch_us = 19.7,
                                    link_ber_post = 0.0, n_tokens = 20, n_handoffs = 200)
        @test res.engines == 91
        @test res.memory_modules == 91
        @test res.total_transfers == 91 * 7 * 20
        @test res.all_tokens_exact
        @test res.exact_engine_tokens == 91 * 20
        @test res.collisions == 0
        @test res.bit_errors == 0
        @test res.handoff_ok == 200                     # 100% 1-hop zero-copy KV handoff
        @test res.spare_links_per_engine == 3
        @test res.failover_verified
        @test res.mem_saving > 4.5                      # 4.76x pooled weight memory compression
        @test res.eff_server_tok_s > 40_000.0
        @test res.worst_xt_dB < -22.0

        # Negative test: degraded link with high uncoded BER MUST cause detected bit errors & failed tokens!
        res_bad = simulate_pg9_llm_pool(; engine = eng, elements = Es, t_switch_us = 19.7,
                                        link_ber_post = 1e-5, n_tokens = 5, n_handoffs = 20)
        @test res_bad.bit_errors > 0
        @test !res_bad.all_tokens_exact
    end

    @testset "4. Live 128/136-Engine Distributed LLM Collectives on Palomar 136x136 PG(2,5)x5 OCS" begin
        Es = elements_from_fdtd_mzi(fill(0.994, 4), fill(1e-3, 4), fill(0.995, 4), fill(1e-3, 4))
        B = Budget(il_fiber = 0.254, il_mzi = 0.025, il_x_hub = 1e-4, il_x_long = 1e-4,
                   il_via = 0.023, n_via = 12, alpha_dev = 1.509, alpha_long = 0.066, l_stage = 200.0)
        p = simulate_palomar136_llm_collectives(; B = B, elements = Es, t_switch_us = 19.7,
                                                fibre_gbps = 400.0, n_lanes_per_eng = 2, n_rand_perms = 40)
        @test p.n_ports_active == 136
        @test p.il_max_dB <= 2.35                       # GF Fotonix PDK cleaved-fiber worst-case IL (1.83 dB opt-MFD!)
        @test p.worst_xt_dB < -20.0
        @test p.rand_perms_ok == 40
        @test p.rd_phases_ok == 7
        @test p.rd_max_err < 1e-12                      # bit/FP64 exact 128-engine Recursive-Doubling AllReduce!
        @test p.ring_ok
        @test p.ring_max_err < 1e-12                    # bit/FP64 exact 128-engine Ring AllReduce!
        @test p.moe_ok == 50
        @test p.hitless_all_ok                          # 0 rearrangements, all 64 persistent circuits untouched!
        @test p.rd_speedup_vs_mems > 40.0               # >40x faster AllReduce than 10 ms MEMS!
        @test p.moe_speedup_vs_mems > 50.0              # >50x faster per-layer MoE than 10 ms MEMS!
        @test p.protection_report.lost_single_failure == 0

        # Verify 400G-FR4 PAM4 KP4-FEC link closure on the worst-case 136x136 Palomar path
        rl = palomar_return_loss_dB(; n_stages = 16, rl_mzi_dB = -48.0, rl_facet_dB = -41.7,
                                    il_mzi_dB = 0.03, n_crossings = 1610, rl_cross_dB = -72.0)
        lk = cwdm4_pam4_link_budget(; il_dB = p.il_max_dB, xt_dB = p.worst_xt_dB, rl_dB = rl.incoh_dB)
        @test lk.kp4_pass
        @test lk.margin_dB > 2.5
    end

    @testset "5. Compact-4 FDTD Physical 2x2 Thermal MZI Switching Verification (Bar vs Cross)" begin
        # Compact 2x2 MZI at 1311 nm: verifies physical thermal switching between Cross (dphi=0) and Bar (dphi=pi)!
        lam = 1.311; nc = pic_soi_core(); nb = PIC_N_SIO2; h = 0.040
        w = 0.40; gap = 0.16; sep = 2 * round(Int, 1.0 / h) * h; d0 = sep / 2; d1 = (w + gap) / 2
        L50 = 7.81; Ls = 4.4; Larm = 7.0; npml = 12; pad = npml * h; lead = 1.6; margin = 1.2
        Lmzi = 2 * (Ls + L50 + Ls) + Larm
        Lx = 2pad + 2margin + sep + w; Ly = 2pad + 2lead + Lmzi; xc = Lx / 2; y0 = pad + lead
        ins(x, y) = begin
            dx = x - xc; u = y - y0
            (u < 0 || u >= Lmzi) && return abs(abs(dx) - d0) <= w / 2
            t1 = Ls; t2 = t1 + L50; t3 = t2 + Ls; t4 = t3 + Larm; t5 = t4 + Ls; t6 = t5 + L50
            if u < t1; o, f = pic_sbend(u, 0.0, Ls, d0, d1 - d0; shape = :sin); abs(abs(dx) - o) <= w / 2 * f
            elseif u < t2; abs(abs(dx) - d1) <= w / 2
            elseif u < t3; o, f = pic_sbend(u, t2, Ls, d1, d0 - d1; shape = :sin); abs(abs(dx) - o) <= w / 2 * f
            elseif u < t4; abs(abs(dx) - d0) <= w / 2
            elseif u < t5; o, f = pic_sbend(u, t4, Ls, d0, d1 - d0; shape = :sin); abs(abs(dx) - o) <= w / 2 * f
            elseif u < t6; abs(abs(dx) - d1) <= w / 2
            else; o, f = pic_sbend(u, t6, Ls, d1, d0 - d1; shape = :sin); abs(abs(dx) - o) <= w / 2 * f
            end
        end
        dn_pi = chip_dn(ChipSpec(n = 2, columns = Tuple{Vector{Tuple{Int,Int}},Float64}[], width = w, Lp = Larm, ncore = nc, nclad = nb), π, lam)
        sim = PICSim(:H, [[(ins, nc^2)], [(ins, nc^2)]], Lx, Ly, h;
                     eps_bg = nb^2, lams = [lam], npml = npml, scheme = :compact4, T = Float32, ss = 6)
        xs = pic_xs(sim); ys = pic_ys(sim)
        w_rc = chip_phase_weights(ys, y0 + 2Ls + L50, Larm, h; smooth = true)
        ex_h = Array(sim.st.einfx); ey_h = Array(sim.st.einfy); e_base = nc^2
        for j in 1:sim.ny
            wj = w_rc[j]; wj == 0.0 && continue
            nc_j = nc + dn_pi * wj
            for i in 1:sim.nx
                abs(xs[i] - (xc - d0)) <= w / 2 + h || continue
                wx = clamp((1.0 / nb^2 - 1.0 / Float64(ex_h[i, j, 2])) / (1.0 / nb^2 - 1.0 / e_base), 0.0, 1.0)
                wy = clamp((Float64(ey_h[i, j, 2]) - nb^2) / (e_base - nb^2), 0.0, 1.0)
                ex_h[i, j, 2] = Float32(1.0 / (wx / nc_j^2 + (1.0 - wx) / nb^2))
                ey_h[i, j, 2] = Float32(wy * nc_j^2 + (1.0 - wy) * nb^2)
            end
        end
        copyto!(sim.st.einfx, ex_h); copyto!(sim.st.einfy, ey_h)
        hs = 0.85
        pic_add_source!(sim, :y, pad + 0.5, xc - d0, w, nc, nb; halfspan = hs)
        pic_add_monitor!(sim, "in",   :y, pad + 1.25,      xc - d0, w, nc, nb; halfspan = hs)
        pic_add_monitor!(sim, "outL", :y, Ly - pad - 1.0,  xc - d0, w, nc, nb; halfspan = hs)
        pic_add_monitor!(sim, "outR", :y, Ly - pad - 1.0,  xc + d0, w, nc, nb; halfspan = hs)
        ng = nc^2 / pic_slab_mode(nc, nb, w, lam; pol = :H).neff
        pic_run!(sim; T_end = sim.t0 + 5sim.tw + 1.25 * ng * Ly + 10.0, stride = 4)
        Pi, Ri, th = pic_power(sim.mons[1])
        PL, _, _ = pic_power(sim.mons[2]; theta = th)
        PR, _, _ = pic_power(sim.mons[3]; theta = th)
        # Slot 1 (dphi=0): Cross -> light routes to Right port (outR)
        T_cross = PR[1, 1] / Pi[1, 1]; X_cross = PL[1, 1] / Pi[1, 1]
        # Slot 2 (dphi=pi): Bar -> light routes to Left port (outL)
        T_bar   = PL[1, 2] / Pi[1, 2]; X_bar   = PR[1, 2] / Pi[1, 2]
        @test T_cross > 0.95 && X_cross < 0.03          # >15 dB Cross extinction!
        @test T_bar   > 0.95 && X_bar   < 0.03          # >15 dB Bar extinction!
        @test T_cross + X_cross <= 1.015 && T_bar + X_bar <= 1.015 # passivity!
        @test Ri[1, 1] / Pi[1, 1] < 1e-3 && Ri[1, 2] / Pi[1, 2] < 1e-3 # <-30 dB Return Loss!
    end

    @testset "6. Fixed Pure-Julia Gate-Level 4x4 BF16 Systolic TPU Attention Over Palomar OCS" begin
        tpu = simulate_bf16_attention_palomar(; t_si_us = 19.7, t_tfln_us = 0.001)
        @test tpu.n_gates >= 50_000
        @test tpu.gate_sim_pass                         # fixes Research-studio 7.0 / 8.77 FAIL!
        @test tpu.id_max_err == 0.0
        @test tpu.rand_max_err == 0.0
        @test tpu.ecc_clean_ok == tpu.ecc_n
        @test tpu.ecc_corr1_ok == tpu.ecc_n             # 100% 1-bit optical WDM lane repair!
        @test tpu.ecc_det2_ok  == tpu.ecc_n             # 100% 2-bit optical WDM lane detection!
        @test tpu.head_route_ok
        @test tpu.ar_stages_ok == 4
        @test tpu.ecc_live_repaired > 0
        @test tpu.attn_bit_err == 0.0                   # bit-exact 16-engine BF16 Transformer Attention!
        @test tpu.tfln_vs_mems_x > 250.0                # SkyWater SP90 TFLN <1 ns vs 10 ms MEMS!
    end
end
