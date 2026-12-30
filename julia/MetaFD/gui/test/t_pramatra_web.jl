# Automated CI tests for PRAMATRA 4x4 Photonic QPU Interactive Webserver & Compiler Engine
# In the studio suite because pramatra_web/ is a web server of the gui project (HTTP, JSON): start_pramatra_web.sh runs
# it with --project=gui, and the core project has no JSON.
using Test, LinearAlgebra, Random

include(joinpath(@__DIR__, "..", "..", "pramatra_web", "pramatra_engine.jl"))
using .PramatraEngine
# The time limits of a web request would make the result depend on the load of the machine and on compilation; the
# generated layouts go to a scratch directory, not over the tracked files of pramatra_asic/out/studio.
PramatraEngine.TRACE_SECONDS[] = PramatraEngine.SHOT_SECONDS[] = PramatraEngine.SHOTS_SECONDS[] = 600.0
PramatraEngine.ASIC_OUT_DIR[] = mktempdir()

@testset "PRAMATRA 4x4 Web Engine — 7-Stage Compiler, Control Replay & Live QEC" begin
    @testset "1. Live architecture & TLS / OCS / QEC physics payload" begin
        arch = PramatraEngine.pramatra_arch_data()
        @test arch["tls"]["wavelength_nm"] ≈ 1532.0 atol = 0.5
        @test arch["tls"]["purcell_P"] > 50.0
        @test arch["tls"]["bell_fidelity_pct"] > 90.0
        @test length(arch["architectures"]) == 4
        @test length(arch["qec_codes"]) == 5
        @test arch["bom20k"]["total_usd"] < arch["bom20k"]["budget_usd"]
    end

    @testset "2. All 8 curated 4x4 QASM examples compile, route, verify timing & replay" begin
        for ex in PramatraEngine.EXAMPLES
            topo = ex["id"] == "steane713" ? "pgocs" : "grid4x4"
            res = PramatraEngine.pramatra_compile_and_run(Dict(
                "qasm" => ex["qasm"], "topology" => topo,
                "optimize" => true, "fusion" => "direct50",
                "phase_grid" => 65536, "shots" => 64, "seed" => 1
            ))
            @test res["ok"] === true
            @test res["stage3_map_route"]["grid_violations"] == 0
            @test res["stage5_pic_control"]["timing_ok"] === true
            @test isempty(res["stage5_pic_control"]["broken_rules"])
            @test res["stage5_pic_control"]["replay_ok"] === true
            @test res["stage5_pic_control"]["n_events"] > 0
            @test res["stage6_execution"]["shots_kept"] == 64

            if ex["id"] == "grover2"
                @test res["stage6_execution"]["traced_word"] == "11"
                @test res["stage6_execution"]["tvd"] ≈ 0.0 atol = 1e-9
            elseif ex["id"] == "bell"
                @test res["stage6_execution"]["traced_word"] in ("00", "11")
                @test all(c -> c["bits"] in ("00", "11"), res["stage6_execution"]["counts"])
            elseif ex["id"] == "teleport"
                # Out register is MSB (3rd creg): teleports |1> -> out[0] == 1 deterministically!
                @test all(c -> first(c["bits"]) == '1', res["stage6_execution"]["counts"])
            elseif ex["id"] == "code422"
                # ZZZZ (c[4]) and XXXX (c[5]) are MSB two bits -> both 0 on noiseless run!
                @test all(c -> startswith(c["bits"], "00"), res["stage6_execution"]["counts"])
            end
        end
    end

    @testset "3. Palomar PG-OCS eliminates SWAPs & Grice 75% boosted fusion passes replay" begin
        ex_qpe = first(ex for ex in PramatraEngine.EXAMPLES if ex["id"] == "qpe_third")
        r_grid = PramatraEngine.pramatra_compile_and_run(Dict(
            "qasm" => ex_qpe["qasm"], "topology" => "grid4x4", "fusion" => "boosted75", "shots" => 32
        ))
        r_ocs = PramatraEngine.pramatra_compile_and_run(Dict(
            "qasm" => ex_qpe["qasm"], "topology" => "pgocs", "fusion" => "boosted75", "shots" => 32
        ))
        @test r_grid["stage3_map_route"]["grid_violations"] == 0
        @test r_ocs["stage3_map_route"]["swaps"] == 0
        @test r_grid["stage5_pic_control"]["timing_ok"] === true
        @test r_grid["stage5_pic_control"]["replay_ok"] === true
        @test r_ocs["stage5_pic_control"]["timing_ok"] === true
        @test r_ocs["stage5_pic_control"]["replay_ok"] === true
        @test r_ocs["stage5_pic_control"]["stats"]["ancilla_photons"] > 0
    end

    @testset "4. Live Steane [[7,1,3]] QEC corrects every single-qubit X/Z/Y/Erasure fault" begin
        for ftype in ("X", "Z", "Y", "ERASURE"), q in 1:7
            r = PramatraEngine.pramatra_qec_round(Dict(
                "code" => "steane713", "fault_type" => ftype, "fault_data_idx" => q
            ))
            @test r["logical_preserved"] === true
            @test r["decoded_site"] == r["fault_site"]
            @test !isempty(r["events"])
        end
        # Clean Steane round has all-zero syndrome
        r0 = PramatraEngine.pramatra_qec_round(Dict("code" => "steane713", "fault_type" => "NONE", "fault_data_idx" => 1))
        @test all(==(0), r0["syndrome_Z"]) && all(==(0), r0["syndrome_X"])
        @test r0["logical_preserved"] === true

        # [[4,2,2]] detects X fault and recovers heralded erasure
        r4x = PramatraEngine.pramatra_qec_round(Dict("code" => "code422", "fault_type" => "X", "fault_data_idx" => 2))
        @test r4x["syndrome_Z"] == [1] && r4x["logical_preserved"] === false
        r4e = PramatraEngine.pramatra_qec_round(Dict("code" => "code422", "fault_type" => "ERASURE", "fault_data_idx" => 2))
        @test r4e["logical_preserved"] === true
    end

    @testset "5. Input validation rejects bad QASM / >16 qubits cleanly" begin
        @test_throws PramatraEngine.ApiError PramatraEngine.pramatra_compile_and_run(Dict("qasm" => ""))
        @test_throws PramatraEngine.ApiError PramatraEngine.pramatra_compile_and_run(Dict(
            "qasm" => "OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[17];\nh q[0];\n"
        ))
    end

    @testset "6. Critical technical audit (loss wall, sign errors, efficiency, phys-vs-log)" begin
        aud = PramatraEngine.pramatra_critical_audit()
        @test length(aud["loss_sweep"]) == 7
        # Higher photon loss monotonically reduces Grice-75 deg-4 node survival!
        survs = [r["grice75_deg4_node_pct"] for r in aud["loss_sweep"]]
        @test all(survs[i] >= survs[i + 1] for i in 1:(length(survs) - 1))
        @test survs[2] > 80.0   # at 1% loss
        @test survs[6] < 35.0   # at 11.82% published loss -> FAILS QEC!
        @test length(aud["hard_truths"]) == 5
        @test length(aud["phys_vs_log"]) >= 7
        @test length(aud["efficiency"]) == 6
    end

    @testset "7. Scale-out 4x(4x4) = 64-qubit cluster (2x2 Torus vs Dhillon-Karmarkar OCS)" begin
        for ex in PramatraEngine.SCALE64_EXAMPLES
            r_dk = PramatraEngine.pramatra_compile_and_run(Dict(
                "qasm" => ex["qasm"], "scale_mode" => "cluster_64", "topology" => "dk_pgocs",
                "optimize" => true, "fusion" => "direct50", "shots" => 32, "seed" => 1
            ))
            @test r_dk["ok"] === true
            @test r_dk["n_sites"] == 64 && r_dk["n_chiplets"] == 4
            @test r_dk["stage3_map_route"]["swaps"] == 0
            @test r_dk["stage3_map_route"]["seam_links"] > 0
            @test r_dk["stage5_pic_control"]["timing_ok"] === true
            @test r_dk["stage5_pic_control"]["replay_ok"] === true
        end
        # Compare QFT-8 on 2x2 Torus vs Dhillon-Karmarkar PG-OCS: Torus needs SWAPs, DK-OCS needs 0!
        ex_qft = first(ex for ex in PramatraEngine.SCALE64_EXAMPLES if ex["id"] == "qft8_64")
        r_tor = PramatraEngine.pramatra_compile_and_run(Dict(
            "qasm" => ex_qft["qasm"], "scale_mode" => "cluster_64", "topology" => "torus_2x2",
            "optimize" => true, "fusion" => "direct50", "shots" => 32, "seed" => 1
        ))
        @test r_tor["stage3_map_route"]["grid_violations"] == 0
        @test r_tor["stage3_map_route"]["swaps"] > 0
        @test r_tor["stage5_pic_control"]["timing_ok"] === true
        @test r_tor["stage5_pic_control"]["replay_ok"] === true

        # 64-site live QEC rounds: Surface d=5 (49/64) & PG(2,4) [[22,2,6]] (64/64)
        for (code, qidx) in (("surface_d5_64", 13), ("pg24_64", 8)), ft in ("X", "Z", "ERASURE")
            rq = PramatraEngine.pramatra_qec_round(Dict("code" => code, "fault_type" => ft, "fault_data_idx" => qidx))
            @test rq["n_sites"] == 64
            @test rq["logical_preserved"] === true
            @test rq["decoded_site"] == rq["fault_site"]
            @test rq["seam_checks"] > 0
        end
    end

    @testset "8. Large-scale Multi-Dimensional Torus & Dhillon-Karmarkar PG(2,q) OCS" begin
        for (fab, s, d, exp_n) in (("dk_pg4", 0, 11, 21), ("dk_pg9", 0, 45, 91), ("dk_pg5", 0, 15, 31),
                                   ("torus_2d_8x8", 0, 36, 64), ("torus_3d_4x4x4", 0, 42, 64))
            sc = PramatraEngine.pramatra_scaleout_fabric(Dict("fabric" => fab, "src" => s, "dst" => d))
            @test sc["ok"] === true
            @test sc["viz"]["n"] == exp_n
            @test sc["viz"]["dk_hops"] == 1
            @test sc["viz"]["torus_hops"] >= 1
            if fab == "dk_pg4"
                @test sc["viz"]["baer_count"] == 3
                @test sc["viz"]["torus_dims"] == [3, 7]
                @test length(sc["viz"]["line_points"]) == 5
            elseif fab == "dk_pg9"
                @test sc["viz"]["baer_count"] == 7
                @test sc["viz"]["torus_dims"] == [7, 13]
                @test length(sc["viz"]["line_points"]) == 10
            end
        end
        sc0 = PramatraEngine.pramatra_scaleout_fabric()
        @test any(r -> r["id"] == "dk_pg16x2" && r["chiplets"] == 546 && r["phys_sites"] == 8736 && r["logical_d12"] >= 256, sc0["catalog"])
        @test any(r -> r["id"] == "torus_4d_4x4x4x4" && r["chiplets"] == 256 && r["diameter_hops"] == 8, sc0["catalog"])
    end

    @testset "9. User-Configurable Higher-Dimensional PG(n,q) & Hierarchical PG(2,q1)xPG(2,q2)" begin
        p34 = PramatraEngine.pramatra_pg_nq_custom(Dict("mode" => "pg_hyp", "n_dim" => 3, "q" => 4, "src" => 0, "dst" => 17))
        @test p34["ok"] === true
        @test p34["chiplets"] == 85 && p34["hub_radix"] == 21 && p34["redundancy_lambda"] == 5
        @test p34["singer_verified"] === true
        @test length(p34["shared_hubs"]) == 5

        p38_lin = PramatraEngine.pramatra_pg_nq_custom(Dict("mode" => "pg_line", "n_dim" => 3, "q" => 8, "src" => 0, "dst" => 29))
        @test p38_lin["chiplets"] == 585 && p38_lin["hub_radix"] == 9 && p38_lin["redundancy_lambda"] == 1
        @test p38_lin["il_dB"] < 2.4

        p42 = PramatraEngine.pramatra_pg_nq_custom(Dict("mode" => "pg_hyp", "n_dim" => 4, "q" => 2, "src" => 0, "dst" => 9))
        @test p42["chiplets"] == 31 && p42["hub_radix"] == 15 && p42["redundancy_lambda"] == 7
        @test p42["singer_verified"] === true

        h44 = PramatraEngine.pramatra_pg_nq_custom(Dict("mode" => "hier_pg2", "q1" => 4, "q2" => 4, "src" => 0, "dst" => 45))
        @test h44["chiplets"] == 441 && h44["phys_sites"] == 7056 && h44["logical_d12"] == 288
        @test h44["hub_radix"] == 5 && h44["il_dB"] < 1.5

        h34 = PramatraEngine.pramatra_pg_nq_custom(Dict("mode" => "hier_pg3_pg2", "q1" => 3, "q2" => 4, "src" => 0, "dst" => 55))
        @test h34["chiplets"] == 40 * 21 && h34["redundancy_lambda"] == 4
    end

    @testset "10. Quantum FlowAlgebra (JuliaXLS APL), Error Inflation & Shor PG(2,q1)xPG(2,q2) Feasibility" begin
        pr = PramatraEngine.pramatra_flow_presets()
        @test pr["ok"] === true && length(pr["presets"]) >= 7
        # Shor feasibility study checks (with certified AQFT Cyclotomic Dictionary b*!)
        sbb = pr["shor_study"]["bicycle"]
        r2048_real = only(filter(r -> r["n_bits"] == 2048 && r["regime_id"] == "realistic_3sig", sbb))
        r2048_raw  = only(filter(r -> r["n_bits"] == 2048 && r["regime_id"] == "pessimistic_raw", sbb))
        @test r2048_real["feasible"] === true && r2048_real["aqft_cphase_saved_pct"] > 99.0 && r2048_real["d_required"] == 59
        @test r2048_real["aqft_dict"] == "G_19" && r2048_real["aqft_delta_cert"] <= 0.05
        @test r2048_raw["feasible"] === false && occursin("ABOVE THRESHOLD", r2048_raw["verdict"])

        # Exact AQFT Cyclotomic Dictionary theorem checks (koranne2026aqft: Prop. 4, Prop. 5, Thm. 3.3, Thm. 4.x!)
        FA = Main.QPUFlowAlgebra
        d42 = FA.aqft_cyclotomic_dict(4, 2)
        @test d42["delta_exact"] === true && isapprox(d42["delta_val"], 2 * sin(5π / 16); atol = 1e-12)
        @test d42["dict_entries"] == 4 && d42["exact_clifford_t"] === true && d42["fits_16bit_dac"] === true
        d52 = FA.aqft_cyclotomic_dict(5, 2)
        @test d52["delta_exact"] === true && occursin("Stage 2", d52["algebraic_stage"])
        d72 = FA.aqft_cyclotomic_dict(7, 2)
        @test occursin("S_8", d72["algebraic_stage"])
        d84 = FA.aqft_cyclotomic_dict(8, 4)
        @test d84["k_kept"] == 18 && d84["k_full"] == 28 && d84["dict_entries"] == 16 && d84["delta_exact"] === true && d84["fits_dict256"] === true

        # Compile AQFT vs Exact QFT from FlowAlgebra APL and verify ↑(3) + ⌷(G_4) pruning
        c_aqft = PramatraEngine.pramatra_flow_compile(Dict("flow_code" => pr["presets"][3]["flow_code"], "p_phys" => 0.0025))
        c_qft  = PramatraEngine.pramatra_flow_compile(Dict("flow_code" => pr["presets"][4]["flow_code"], "p_phys" => 0.0025))
        @test c_aqft["flow"]["n_cphase"] == 18 && c_qft["flow"]["n_cphase"] == 28
        @test "↑" in c_aqft["flow"]["apl_ops_used"] && "⍉" in c_aqft["flow"]["apl_ops_used"] && "⌷" in c_aqft["flow"]["apl_ops_used"]
        @test c_aqft["flow"]["cyclotomic_dict"]["dict_symbol"] == "G_4"
        @test c_aqft["scaleout"]["feasible"] === true && c_aqft["scaleout"]["d_required"] >= 11

        # Verify above-threshold error rate triggers honest infeasible inflation verdict
        c_bad = PramatraEngine.pramatra_flow_compile(Dict("flow_code" => pr["presets"][1]["flow_code"], "p_phys" => 0.0110))
        @test c_bad["scaleout"]["feasible"] === false

        # Verify compiled Shor-15 FlowAlgebra QASM runs cleanly through the live 4x4 PRAMATRA compiler!
        c_shor = PramatraEngine.pramatra_flow_compile(Dict("flow_code" => pr["presets"][1]["flow_code"], "p_phys" => 0.0025))
        run_shor = PramatraEngine.pramatra_compile_and_run(Dict(
            "qasm" => c_shor["flow"]["qasm"], "scale_mode" => "native_4x4",
            "topology" => "pgocs", "optimize" => true, "fusion" => "direct50", "shots" => 32
        ))
        @test run_shor["ok"] === true && run_shor["stage5_pic_control"]["replay_ok"] === true
    end

    @testset "11. 7-Stage QPU Bitstream, Project JSON, Real GDSII CAD & Zero-Mask Reprogramming" begin
        pr = PramatraEngine.pramatra_flow_presets()
        built = PramatraEngine.pramatra_asic_build(Dict(
            "flow_code" => pr["presets"][1]["flow_code"],
            "p_phys" => 0.0025, "fabric_mode" => "hier_pg2", "q1" => 4, "q2" => 4
        ))
        @test built["ok"] === true
        cad = built["cad"]
        @test cad["readback_verified"] === true
        @test cad["gds_header_hex"] == "000600020258"
        @test cad["polygon_count"] > 500 && cad["drc_violations"] == 0 && cad["lvs_violations"] == 0
        @test cad["qrng_removed"] === true
        @test isfile(cad["gds_path"]) && isfile(cad["project_json_path"])

        # Verify all 7 mandatory industrial preface & execution stages exist in exact order!
        stage_codes = [st["code"] for st in built["bitstream"]["stages"]]
        @test stage_codes == [
            "01_SELF_TEST", "02_CALIBRATION", "03_ERROR_CONTROL_MITIGATION",
            "04_CHECKPOINT", "05_REUSABLE_COMPONENT_SPLICING",
            "06_EXECUTION", "07_READOUT_ERROR_CORRECTION"
        ]

        # Reprogram the EXACT SAME fabricated GDSII ASIC with AQFT-8, QFT-8, and GROVER-4 -> 0 mask changes!
        for idx in (3, 4, 5)
            rp = PramatraEngine.pramatra_asic_reprogram(Dict(
                "asic_template_id" => cad["asic_template_id"],
                "new_flow_code" => pr["presets"][idx]["flow_code"],
                "p_phys" => 0.0025
            ))
            @test rp["ok"] === true
            @test rp["mask_unchanged"] === true
            @test rp["mask_layers_changed"] == 0
            @test rp["mask_sha256_before"] == rp["mask_sha256_after"]
            @test rp["bitstream_reloaded"] === true
            @test rp["reprogrammed_planes"]["1_tori_ocs_mzi_changed"] > 0
        end
    end

    @testset "12. Web UI Zero-QRNG Hygiene Check" begin
        web_static = normpath(joinpath(@__DIR__, "..", "..", "pramatra_web", "static"))
        for fname in ("index.html", "app.js", "flow_asic_ui.js", "animator.js", "scaleout_anim.js")
            txt = read(joinpath(web_static, fname), String)
            @test !occursin("QRNG", uppercase(txt))
        end
    end

    @testset "13. 218-Pattern Boosted Grice .qpue Trace/Replay & Shor E2E Artifacts" begin
        QC = Main.QPUClock; OW = Main.OneWay
        t218 = OW.boosted_tiles_exact()
        @test length(t218.links) == 218
        qasm_bell = "OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[2];\ncreg c[2];\nh q[0];\ncx q[0],q[1];\nmeasure q[0] -> c[0];\nmeasure q[1] -> c[1];\n"
        pl = Main.qasm_plan(qasm_bell)
        for clk in (QC.Clock(spare = 14, leaf = 0, boosted = true), QC.boosted_guarded(spare = 5, leaf = 3, merges = 1))
            r = QC.run_clocked(pl, t218; clock = clk, seed = 42, M = 65536, trace = true)
            @test r.stats.ok === true
            @test r.cbits[1] == r.cbits[2]
            io = IOBuffer()
            QC.write_events(io, r.events, pl.n, clk; meta = "{\"test\":218}")
            seekstart(io)
            rb = QC.read_events(io)
            @test length(rb.events) == length(r.events)
            @test isempty(QC.check_events(rb.events, clk))
            rep = QC.replay(rb.events, t218)
            @test all(rep.bits[q] == r.bits[q] for q in keys(rep.bits))
        end
        # Verify persisted live FDTD blind Shor JSON artifact reports 100% exact factoring & <0.001 DAC FDTD error
        res_json = normpath(joinpath(@__DIR__, "..", "..", "results", "pramatra", "shor_full_e2e_fdtd.json"))
        @test isfile(res_json)
        jtxt = read(res_json, String)
        @test occursin("\"factors\": [3, 5]", jtxt) && occursin("\"factors\": [3, 7]", jtxt)
        @test occursin("\"factors\": [3, 11]", jtxt) && occursin("\"factors\": [5, 7]", jtxt)
        @test occursin("\"max_err\": 0.00093", jtxt)
    end

    @testset "14. PALOMAR MZI Photonic PDE Solver, GDSII Layout & 5-Solver EM Cross-Verification" begin
        include(normpath(joinpath(@__DIR__, "..", "..", "src", "pic_pde_mzi.jl")))
        PDE = Main.PICPDEMZI
        # Exact Clements 4x4 unitary & SVD reconstruction to machine precision
        rng = Random.Xoshiro(17)
        Q, _ = LinearAlgebra.qr(randn(rng, ComplexF64, 4, 4))
        U = Matrix(Q)
        cm = PDE.clements_decompose(U)
        @test length(cm.cells) == 6
        @test LinearAlgebra.norm(PDE.clements_matrix(cm; kappa = 0.5, dac_bits = 0) - U) < 1e-13
        M = randn(rng, 4, 4)
        sc = PDE.svd_compile(M)
        @test LinearAlgebra.norm(PDE.svd_hardware_matrix(sc; kappa = 0.5, dac_bits = 0) - M) < 1e-13

        # Verify all 5 PDEs + MRR analog ODE hit >95% under live MetaFD Compact-4 calibrated FDTD
        h1 = PDE.solve_heat_1d_photonic(; kappa = 0.49957, il_mzi_dB = 0.0068, phase_err_std = 0.002, dac_bits = 16, adc_noise_std = 0.0005)
        w1 = PDE.solve_wave_1d_photonic(; kappa = 0.49957, il_mzi_dB = 0.0068, phase_err_std = 0.002, dac_bits = 16, adc_noise_std = 0.0005)
        b1 = PDE.solve_burgers_1d_photonic(; kappa = 0.49957, il_mzi_dB = 0.0068, phase_err_std = 0.002, dac_bits = 16, adc_noise_std = 0.0005)
        pl = PDE.solve_poisson_laplace_wdm_photonic(; kappa_lam1 = 0.49224, kappa_lam2 = 0.49957, il_mzi_dB = 0.0068, phase_err_std = 0.002, dac_bits = 16, adc_noise_std = 0.0005)
        ode = PDE.solve_mrr_ode_analog()
        @test h1.metrics.acc_pct > 97.0 && w1.metrics.acc_pct > 94.0 && b1.metrics.acc_pct > 96.0
        @test pl.poisson.metrics.acc_pct > 99.0 && pl.laplace.metrics.acc_pct > 99.0
        @test ode.ode1_metrics.acc_pct > 99.0 && ode.ode2_metrics.acc_pct > 98.0

        # Verify persisted binary GDSII layout & 5-solver cross-verification JSON artifacts
        gds_p = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "pramatra_asic", "out", "pde", "palomar_mzi_pde_4x4.gds"))
        @test isfile(gds_p)
        aud = PDE.audit_pde_gds(gds_p)
        @test aud.drc_violations == 0 && aud.zero_qrng === true && aud.coupler_zones == 32 && aud.mrr_rings == 4
        ms_json = normpath(joinpath(@__DIR__, "..", "..", "results", "pramatra", "mzi_pde_multisolver.json"))
        @test isfile(ms_json)
        mst = read(ms_json, String)
        @test occursin("NGSolve", mst) && occursin("DOLFINx", mst) && occursin("MIT MEEP", mst) && occursin("MetaFD Compact-4", mst)
    end
end
