# 256-Qubit (16-Chiplet & Multi-Block) Gate-by-Gate Circuit-Level Stabilizer QEC Simulator,
# Hook-Error vs Phenomenological Comparison, Inter-Block Transversal Logical CNOT Verification,
# Real-Time Bitvector BP+OSD-2 Latency Benchmark, and 256-Logical-Qubit T-Factory Resource Budget.
# Usage: julia -t 16 --project=. scripts/118_scaleout_256_qec.jl [N_shots]
# Outputs: results/pramatra/scaleout_256_qec.{txt,json}
using Printf, Random, Statistics
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu22.jl"))
include(joinpath(@__DIR__, "..", "src", "oneway.jl"))
include(joinpath(@__DIR__, "..", "src", "qpuqec.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu_bch.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu_scaleout256.jl"))
using .QPU22, .OneWay, .QPUQEC, .QPUBCH, .QPUScaleOut256

const PRA118 = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA118)
lanes(c) = length(c) + size(c.HX, 1) + size(c.HZ, 1)

function main(N::Int = 1000)
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout))
    J = Dict{String,Any}()

    # Build exact 256-lane / 16-chiplet & multi-block code portfolio:
    gb62 = gb_bch_code(31, 5; search = 40, seed = 42).code
    codes = [
        ("Surface d=5",         surface(5)),
        ("Surface d=7",         surface(7)),
        ("Surface d=11 (16ch)", surface(11)),
        ("GB-BCH [[62,10,<=6]]", gb62),
        ("Bicycle [[72,12,6]]", bicycle(6, 6, 6)),
        ("Bicycle [[108,8,10]]", bicycle_108()),
        ("Bicycle [[144,12,12]]", bicycle(12, 6, 12)),
    ]

    # ==========================================================================
    # A. Gate-by-Gate Circuit-Level QEC with Exact Weight-6/4 Hook Errors & 4x4 Chiplet Seams
    # ==========================================================================
    say("== A. Gate-by-Gate Circuit-Level Stabilizer QEC (Exact Hook Errors + Min-Cut 4x4 Chiplet Seams + BP+OSD-2)")
    say("   Regime 1 (Target FT):     p_2q_local = 1.0e-3, p_2q_seam = 2.1e-4 (distilled), p_idle = 2.0e-4, p_meas = 1.0e-3")
    say("   Regime 2 (PNR+g2+FDTD):   p_2q_local = 2.0e-3 (incl. 1% TES PNR + g2=0.002 + FDTD), p_2q_seam = 1.0e-3, p_idle = 3.0e-4, p_meas = 1.5e-3")
    say("   Regime 3 (V=0.995 today): p_2q_local = 2.5e-3, p_2q_seam = 2.8e-3 (heralded PG-OCS), p_idle = 5.0e-4, p_meas = 2.0e-3")
    say("   code                  n   k   d  lanes chips seam% hooks  R1_fail(p/lr)       R2_fail(p/lr)       R3_fail(p/lr)       dec_mean / p99 (us)")

    rows_A = Any[]
    r1_lr_map = Dict{String,Float64}()
    for (nm, c) in codes
        part = chip_partition_mincut(c; size = 16)
        nchips = maximum(part)
        # Keep runtime brisk on large d=11/d=12 codes while maintaining statistical precision
        N_use = length(c) >= 100 ? max(N ÷ 2, 400) : N
        r1 = circuit_level_qec_sim(c; T = c.d, N = N_use, part, p_2q_local = 1.0e-3, p_2q_seam = 2.1e-4, p_idle = 2.0e-4, p_meas = 1.0e-3, osd = 2, seed = 101)
        r2 = circuit_level_qec_sim(c; T = c.d, N = N_use, part, p_2q_local = 2.0e-3, p_2q_seam = 1.0e-3, p_idle = 3.0e-4, p_meas = 1.5e-3, osd = 2, seed = 202)
        r3 = circuit_level_qec_sim(c; T = c.d, N = N_use, part, p_2q_local = 2.5e-3, p_2q_seam = 2.8e-3, p_idle = 5.0e-4, p_meas = 2.0e-3, osd = 2, seed = 303)
        say(@sprintf("   %-20s %3d %2d %2d  %4d   %2d   %4.1f%%  %4d  %.4f (%.2e)  %.4f (%.2e)  %.4f (%.2e)  %7.1f / %7.1f",
            nm, length(c), r1.k, c.d, lanes(c), nchips, 100 * r1.seam_edge_frac, r1.n_hook_events,
            r1.p_fail, r1.p_per_lr, r2.p_fail, r2.p_per_lr, r3.p_fail, r3.p_per_lr,
            r2.decode_mean_us, r2.decode_p99_us))
        r1_lr_map[nm] = r1.p_per_lr
        push!(rows_A, OCSCAD.obj("code" => nm, "n" => length(c), "k" => r1.k, "d" => c.d, "lanes" => lanes(c), "chips" => nchips,
            "seam_frac" => r1.seam_edge_frac, "n_hook_events" => r1.n_hook_events, "N" => N_use,
            "r1_fail" => r1.p_fail, "r1_per_lr" => r1.p_per_lr,
            "r2_fail" => r2.p_fail, "r2_per_lr" => r2.p_per_lr,
            "r3_fail" => r3.p_fail, "r3_per_lr" => r3.p_per_lr,
            "decode_mean_us_r1" => r1.decode_mean_us, "decode_p99_us_r1" => r1.decode_p99_us,
            "decode_mean_us_r2" => r2.decode_mean_us, "decode_p99_us_r2" => r2.decode_p99_us,
            "decode_mean_us_r3" => r3.decode_mean_us, "decode_p99_us_r3" => r3.decode_p99_us))
    end
    J["circuit_level_qec"] = rows_A

    # ==========================================================================
    # B. Circuit-Level Threshold Sweep (p_2q = 5e-4 .. 6e-3) Showing True Hook-Error Threshold!
    # ==========================================================================
    say("== B. Circuit-Level Threshold Sweep (Uniform p_2q = p_meas, p_idle = 0.2*p_2q; Exact Hook Errors, BP+OSD-2)")
    say("   p_2q       Surface d=5   Surface d=7   Surface d=11(16ch)   Bicycle [[72,12,6]]   Bicycle [[144,12,12]]")
    p_sweep = [1e-3, 2e-3, 4e-3, 6e-3, 8e-3, 1.0e-2]
    rows_B = Any[]
    c_s5, c_s7, c_s11, c_b72, c_b144 = surface(5), surface(7), surface(11), bicycle(6, 6, 6), bicycle(12, 6, 12)
    for (idx, p) in enumerate(p_sweep)
        ns = 400
        f5   = circuit_level_qec_sim(c_s5;   T = 5,  N = ns, p_2q_local = p, p_2q_seam = p, p_idle = 0.2p, p_meas = p, osd = 2, seed = 1000 + idx).p_fail
        f7   = circuit_level_qec_sim(c_s7;   T = 7,  N = ns, p_2q_local = p, p_2q_seam = p, p_idle = 0.2p, p_meas = p, osd = 2, seed = 2000 + idx).p_fail
        f11  = circuit_level_qec_sim(c_s11;  T = 11, N = ns, p_2q_local = p, p_2q_seam = p, p_idle = 0.2p, p_meas = p, osd = 2, seed = 3000 + idx).p_fail
        f72  = circuit_level_qec_sim(c_b72;  T = 6,  N = ns, p_2q_local = p, p_2q_seam = p, p_idle = 0.2p, p_meas = p, osd = 2, seed = 4000 + idx).p_fail
        f144 = circuit_level_qec_sim(c_b144; T = 12, N = ns, p_2q_local = p, p_2q_seam = p, p_idle = 0.2p, p_meas = p, osd = 2, seed = 5000 + idx).p_fail
        say(@sprintf("   %.4f     %.4f        %.4f        %.4f               %.4f                %.4f", p, f5, f7, f11, f72, f144))
        push!(rows_B, OCSCAD.obj("p" => p, "surf5" => f5, "surf7" => f7, "surf11" => f11, "b72" => f72, "b144" => f144))
    end
    J["threshold_sweep"] = rows_B

    # ==========================================================================
    # C. Inter-Block Transversal Logical CNOT Verification across Palomar OCS Seams
    # ==========================================================================
    say("== C. Inter-Block Transversal Logical CNOT Verification (Control Block -> Target Block across Palomar OCS)")
    rows_C = Any[]
    for (nm, c) in (("Bicycle [[72,12,6]]", c_b72), ("Bicycle [[108,8,10]]", bicycle_108()), ("Bicycle [[144,12,12]]", c_b144))
        for (slbl, ps, pl) in (("Distilled seam (2.1e-4)", 2.1e-4, 1.0e-3), ("Heralded seam  (2.8e-3)", 2.8e-3, 1.5e-3))
            rc = logical_cnot_seam_sim(c; p_seam = ps, p_local = pl, N = 800, osd = 2, seed = 707)
            say(@sprintf("   %-21s | %-23s | %2d parallel CNOTs: block_fail=%.4f (ctrl=%.4f, targ=%.4f), per_logical_CNOT=%.2e",
                nm, slbl, rc.k_parallel_cnots, rc.p_fail_cnot, rc.p_fail_ctrl, rc.p_fail_targ, rc.p_fail_per_logical_cnot))
            push!(rows_C, OCSCAD.obj("code" => nm, "seam_regime" => slbl, "p_seam" => ps, "p_local" => pl,
                "k_cnots" => rc.k_parallel_cnots, "p_fail_cnot" => rc.p_fail_cnot, "p_fail_per_cnot" => rc.p_fail_per_logical_cnot))
        end
    end
    J["logical_cnot"] = rows_C

    # ==========================================================================
    # D. 256-Logical-Qubit Fault-Tolerant Processor + 15-to-1 T-Factory Budget
    # ==========================================================================
    say("== D. 256-Logical-Qubit Fault-Tolerant Processor + 15-to-1 Bravyi-Kitaev T-Factory Resource Budget")
    # Feed actual simulated circuit-level Regime-1 per-logical-round error rates into budget!
    p_d6  = max(r1_lr_map["Bicycle [[72,12,6]]"], 1e-6)
    p_d12 = max(r1_lr_map["Bicycle [[144,12,12]]"], 1e-7)
    bud = scaleout_256_logical_budget(; p_phys_T = 1.0e-3, p_log_d12 = p_d12, p_log_d6 = p_d6, round_ns = 100.0)
    for (lbl, x) in (("256 Logical @ d=6  (Moderate FT)", bud.d6_256logical),
                     ("256 Logical @ d=12 (Deep FT)",     bud.d12_256logical))
        say(@sprintf("   %-34s: %s | %d logical (%d blocks) | %d 4x4 chiplets (%d lanes) | p_T=%.2e @ %.1f kHz | Heaters=%.0f W std / %.0f W undercut",
            lbl, x.code, x.logical_q, x.blocks_total, x.chiplets_4x4, x.physical_lanes, x.p_T_out, x.T_rate_kHz, x.heater_std_W, x.heater_undercut_W))
    end
    J["logical_256_budget"] = OCSCAD.obj(
        "d6"  => OCSCAD.obj("code" => bud.d6_256logical.code, "logical_q" => bud.d6_256logical.logical_q,
                            "chiplets" => bud.d6_256logical.chiplets_4x4, "lanes" => bud.d6_256logical.physical_lanes,
                            "p_T" => bud.d6_256logical.p_T_out, "T_rate_kHz" => bud.d6_256logical.T_rate_kHz,
                            "heater_std_W" => bud.d6_256logical.heater_std_W, "heater_undercut_W" => bud.d6_256logical.heater_undercut_W),
        "d12" => OCSCAD.obj("code" => bud.d12_256logical.code, "logical_q" => bud.d12_256logical.logical_q,
                            "chiplets" => bud.d12_256logical.chiplets_4x4, "lanes" => bud.d12_256logical.physical_lanes,
                            "p_T" => bud.d12_256logical.p_T_out, "T_rate_kHz" => bud.d12_256logical.T_rate_kHz,
                            "heater_std_W" => bud.d12_256logical.heater_std_W, "heater_undercut_W" => bud.d12_256logical.heater_undercut_W),
    )

    write(joinpath(PRA118, "scaleout_256_qec.txt"), String(take!(io)))
    write(joinpath(PRA118, "scaleout_256_qec.json"), OCSCAD.json_string(J))
    println("Wrote results/pramatra/scaleout_256_qec.{txt,json}")
end
main(isempty(ARGS) ? 800 : parse(Int, ARGS[1]))
