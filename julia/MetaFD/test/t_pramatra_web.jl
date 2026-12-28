# Automated CI tests for PRAMATRA 4x4 Photonic QPU Interactive Webserver & Compiler Engine
using Test

include(joinpath(@__DIR__, "..", "pramatra_web", "pramatra_engine.jl"))
using .PramatraEngine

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
end
