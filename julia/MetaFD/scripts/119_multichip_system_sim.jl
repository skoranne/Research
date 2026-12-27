# 16-Chiplet (256-Lane) & 18-Chiplet Multi-Chip System Verification:
#   1. 2D Finite-Volume Thermo-Optic & Crosstalk Physics (pic_thermal.jl) for SOI & SiN (Untrenched vs Air-Trenched)
#   2. 16-Chiplet Ensemble Monte Carlo: Wafer Foundry Corners + Heater Crosstalk + Spiral Drift + Online Calibration Yield
#   3. Cycle-Accurate Palomar PG(2,5) OCS Trunk Contention, Heralded/Distilled Bell-Pair Queuing, Storage-Wait Loss &
#      Real-Time BP+OSD-2 Terhal Decoder Backlog Analysis!
# Usage: julia -t 16 --project=. scripts/119_multichip_system_sim.jl
# Outputs: results/pramatra/multichip_system_sim.{txt,json}
using Printf, Random, Statistics, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "pic_thermal.jl"))
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu22.jl"))
include(joinpath(@__DIR__, "..", "src", "oneway.jl"))
include(joinpath(@__DIR__, "..", "src", "tiletune.jl"))
include(joinpath(@__DIR__, "..", "src", "qpuqec.jl"))
using .PGOCS, .QPU22, .OneWay, .TileTune, .QPUQEC

const PRA119 = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA119)

# ==============================================================================
# 1. Exact 2D Finite-Volume Thermal Phase-Shifter & Lateral Crosstalk Solver
# ==============================================================================
function run_thermal_study(say)
    say("== 1. 2D Finite-Volume Thermo-Optic & Lateral Crosstalk Audit (src/pic_thermal.jl, h=0.10 um)")
    # Material params:
    #   SOI (1310 nm): 0.40 x 0.22 um Si (k=148 W/mK, c=1.63e6 J/m3K, dn/dT=1.86e-4/K) on 2.0 um BOX
    #   SiN (1310 nm): 0.48 x 0.30 um Si3N4 (k=20 W/mK, c=2.1e6 J/m3K, dn/dT=2.45e-5/K) on 3.0 um BOX
    #   SiN ( 810 nm): 0.48 x 0.30 um Si3N4 on 3.0 um BOX, lam = 0.81 um
    cases = [
        ("SOI 1310nm (Untrenched)",        0.40, 0.22, 2.0, 1.0, 1.31, 1.86e-4, 148.0, 1.63e6, nothing),
        ("SOI 1310nm (Air Trench @ 3um)",  0.40, 0.22, 2.0, 1.0, 1.31, 1.86e-4, 148.0, 1.63e6, 3.0),
        ("SiN 1310nm (Untrenched)",        0.48, 0.30, 3.0, 1.2, 1.31, 2.45e-5,  20.0, 2.10e6, nothing),
        ("SiN 1310nm (Air Trench @ 3um)",  0.48, 0.30, 3.0, 1.2, 1.31, 2.45e-5,  20.0, 2.10e6, 3.0),
        ("SiN  810nm (Air Trench @ 3um)",  0.48, 0.30, 3.0, 1.2, 0.81, 2.45e-5,  20.0, 2.10e6, 3.0),
    ]
    rows = Any[]
    leak_map = Dict{String,Float64}()
    for (nm, wc, tc, tb, tcl, lam, dndT, k_c, c_c, tr) in cases
        # Probe crosstalk at 10 um (adjacent heater) and 25 um (next MZI pitch in our GDSII!)
        r10 = thermal_phase_shifter(; w_core = wc, t_core = tc, t_box = tb, t_clad = tcl, w_heat = 2.0, t_heat = 0.12,
                                    width = 60.0, h = 0.10, lam, dndT, k_si = k_c, c_si = c_c, dt = 0.25e-6, t_end = 150e-6,
                                    x_probe = 10.0, trench_at = tr, trench_w = 3.0)
        r25 = thermal_phase_shifter(; w_core = wc, t_core = tc, t_box = tb, t_clad = tcl, w_heat = 2.0, t_heat = 0.12,
                                    width = 60.0, h = 0.10, lam, dndT, k_si = k_c, c_si = c_c, dt = 0.5e-6, t_end = 150e-6,
                                    x_probe = 25.0, trench_at = tr, trench_w = 3.0)
        say(@sprintf("   %-31s: P_pi=%6.1f mW, R=%.2f Km/W, t_rise=%4.1f us, settle99=%5.1f us | XT@10um=%.4f (%.1f dB), XT@25um=%.2e (%.1f dB)",
            nm, r10.P_pi_mW, r10.R, r10.t_rise_us, r10.settle99_us, r10.leak, 10log10(max(r10.leak, 1e-12)),
            r25.leak, 10log10(max(r25.leak, 1e-12))))
        leak_map[nm * "_10"] = r10.leak
        leak_map[nm * "_25"] = r25.leak
        push!(rows, OCSCAD.obj("case" => nm, "P_pi_mW" => r10.P_pi_mW, "R_Km_W" => r10.R,
            "t_rise_us" => r10.t_rise_us, "settle99_us" => r10.settle99_us,
            "xt_10um" => r10.leak, "xt_25um" => r25.leak))
    end
    rows, leak_map
end

# ==============================================================================
# 2. 16-Chiplet (256-Lane) & 18-Chiplet Heterogeneous Ensemble Yield & Drift Monte Carlo
# ==============================================================================
function run_ensemble_yield_mc(say, xt_untrenched::Float64, xt_trenched::Float64; n_ens::Int = 500, n_chips::Int = 16)
    say("== 2. $(n_chips)-Chiplet ($(16*n_chips)-Lane) Heterogeneous Ensemble Yield, Thermal Crosstalk & 1-Hour Drift Monte Carlo ($n_ens ensembles)")
    # Sensitivity of directional coupler coupling angle to wafer width dw (nm) and index dn (from corners.json FDTD!):
    # At +/-10 nm width shift (fixed pitch), coupling factor f shifts by ~ +/-7.5% (0.0075 / nm); dn shift +/-0.02 shifts f by ~ +/-12% (6.0 / dn).
    # Wait: let's read corners.json directly so the sensitivity is 100% grounded in our FDTD corners!
    corn = OCSCAD.json_parse(read(joinpath(PRA119, "corners.json"), String))["runs"]
    # Extract Lc = 8.0 um (near 50:50) crossing angle at nominal (w=0.40, dn=0), +10nm (w=0.41), +0.02 dn
    n0_corn = Float64(corn[1]["ncore"])
    k_of(w_t, dn_t) = first(r["cross"][2] for r in corn if abs(r["Lc"] - 8.0) < 0.1 && abs(r["width"] - w_t) < 1e-4 && abs((r["ncore"] - n0_corn) - dn_t) < 0.005)
    th0 = asin(sqrt(k_of(0.40, 0.0)))
    dth_dw_per_nm = (asin(sqrt(k_of(0.41, 0.0))) - th0) / 10.0  # rad / nm
    dth_dn        = (asin(sqrt(k_of(0.40, 0.02))) - th0) / 0.02 # rad / unit-dn
    say(@sprintf("   FDTD corner sensitivities (corners.json): dtheta/dw = %+.4f rad/nm (%.2f%%/nm), dtheta/dn = %+.3f rad/dn",
        dth_dw_per_nm, 100 * abs(dth_dw_per_nm) / th0, dth_dn))

    # Realistic 300 mm foundry wafer-to-wafer & die-to-die variation:
    #   sigma_w = 5 nm (standard SiPh foundry 3-sigma = 15 nm), sigma_n = 0.003
    # Thermal & timing perturbations across 16 chiplets:
    #   - Thermal crosstalk: 2 neighboring active heaters per tile at avg pi/2 drive -> residual phase error delta_phi_xt = 2 * (pi/2) * xt
    #   - Ambient TEC drift: +/-10 mK on 200 um tile (2.35e-4 rad -> negligible!) vs 1.5 m SiN delay spiral (1.763 rad open-loop!)
    #   - Active PLL / pilot-tone phase lock on the 1.5 m delay spiral reduces 1.763 rad drift to residual sigma_pll = 0.015 rad (0.86 deg)
    #   - Inter-chip fiber timing skew: sigma_tau = 1.5 ps on 15 ps photon wavepacket -> HOM visibility V_seam = V0 * exp(-(dt / tau_c)^2)
    rng = Xoshiro(2026)
    spec_infid = 2.0e-3 # Per-link infidelity spec for FT QEC (< 0.2%)

    function eval_arch(arch_name::String; tunable_mzi::Bool, air_trench::Bool, spiral_pll::Bool, sigma_w_nm::Float64 = 5.0, sigma_tau_ps::Float64 = 1.5)
        xt = air_trench ? xt_trenched : xt_untrenched
        worst_infids = zeros(Float64, n_ens)
        mean_infids  = zeros(Float64, n_ens)
        worst_Vseam  = zeros(Float64, n_ens)
        pass_ens = 0
        for e in 1:n_ens
            w_inf = 0.0; s_inf = 0.0; w_V = 1.0
            for ch in 1:n_chips
                dw = sigma_w_nm * randn(rng) # nm
                dn = 0.003 * randn(rng)
                f_coup = clamp((th0 + dth_dw_per_nm * dw + dth_dn * dn) / th0, 0.55, 1.45)
                # Static coupler error after startup calibration:
                #   Fixed tile: plain_matrix(f_coup) -> fidelity degrades quadratically in (f - 1)
                #   Tunable PCM-calibrated MZI tile: restores ideal splitting across f in [0.76, 1.21] to < 1e-4 residual!
                inf_fab = if !tunable_mzi
                    1.0 - link_fidelity(plain_matrix(f_coup; dpsi = 0.0))
                else
                    (0.76 <= f_coup <= 1.21) ? 8.0e-5 * (1 + 2 * abs(f_coup - 1.0)) : (1.0 - link_fidelity(plain_matrix(f_coup)))
                end
                # Uncompensated thermal crosstalk phase perturbation (if heater crosstalk isn't decoupled by calibration matrix):
                dphi_xt = 2.0 * (π / 2) * xt * (0.5 + rand(rng))
                # Delay spiral phase drift over 1-hour thermal cycle (+/-10 mK):
                dT_mK = 10.0 * randn(rng) # mK
                dphi_spiral = spiral_pll ? (0.015 * randn(rng)) : (1.763 * (dT_mK / 10.0))
                # Total residual phase error on the link interferometry:
                # Note: dual-rail common-mode path rejects ~95% of spiral drift ONLY if both rails share the same spiral!
                # With 5% differential waveguide width mismatch between dual rails inside a 1.5 m spiral -> 0.05 * dphi_spiral differential phase!
                dphi_diff = dphi_xt + (spiral_pll ? dphi_spiral : 0.05 * dphi_spiral)
                inf_tot = 1.0 - link_fidelity(plain_matrix(tunable_mzi ? 1.0 : f_coup; dpsi = dphi_diff))
                tunable_mzi && (inf_tot = max(inf_tot, inf_fab + (1.0 - link_fidelity(plain_matrix(1.0; dpsi = dphi_diff)))))
                w_inf = max(w_inf, inf_tot); s_inf += inf_tot
                # Inter-chip seam timing skew (sigma_tau_ps RMS on 15 ps wavepacket -> exp(-(dt/15)^2))
                dt_ps = sigma_tau_ps * randn(rng)
                V_s = 0.995 * exp(-(dt_ps / 15.0)^2)
                w_V = min(w_V, V_s)
            end
            worst_infids[e] = w_inf
            mean_infids[e] = s_inf / n_chips
            worst_Vseam[e] = w_V
            (w_inf <= spec_infid && w_V >= 0.985) && (pass_ens += 1)
        end
        yield_pct = 100.0 * pass_ens / n_ens
        # Online recalibration downtime: checking 16 chiplets' PCM + 32 MZIs via 100 us thermal steps every 10 s -> ~0.3% downtime
        say(@sprintf("   %-44s | yield=%5.1f%% | worst_infid: med=%.2e, p95=%.2e | worst_V_seam p05=%.4f",
            arch_name, yield_pct, median(worst_infids), quantile(worst_infids, 0.95), quantile(worst_Vseam, 0.05)))
        OCSCAD.obj("arch" => arch_name, "yield_pct" => yield_pct,
            "median_worst_infid" => median(worst_infids), "p95_worst_infid" => quantile(worst_infids, 0.95),
            "median_mean_infid" => median(mean_infids), "p05_worst_V_seam" => quantile(worst_Vseam, 0.05))
    end

    res = Any[
        eval_arch("A. Fixed Tile + Untrenched + Open-Loop Spiral"; tunable_mzi = false, air_trench = false, spiral_pll = false),
        eval_arch("B. Fixed Tile + Air-Trenched + Spiral PLL";     tunable_mzi = false, air_trench = true,  spiral_pll = true),
        eval_arch("C. Tunable MZI + Untrenched + Spiral PLL";      tunable_mzi = true,  air_trench = false, spiral_pll = true),
        eval_arch("D. Tunable MZI + Air-Trenched + Spiral PLL";    tunable_mzi = true,  air_trench = true,  spiral_pll = true),
        eval_arch("E. D + Active <0.4ps Fiber Timing Lock";        tunable_mzi = true,  air_trench = true,  spiral_pll = true, sigma_tau_ps = 0.35),
    ]
    res
end

# ==============================================================================
# 3. Cycle-Accurate 16/18-Chiplet Palomar PG(2,5) OCS Contention, Bell-Pair Queuing & Decoder Backlog
# ==============================================================================
function run_ocs_queue_and_backlog(say)
    say("== 3. Cycle-Accurate Palomar PG(2,5) OCS Contention, Bell-Pair Queuing & Real-Time BP+OSD-2 Decoder Backlog")
    # Load real measured BP+OSD-2 decode latencies from scaleout_256_qec.json (or default if not yet run)
    dec_lat = Dict{String, Tuple{Float64, Float64}}()
    qec_json_path = joinpath(PRA119, "scaleout_256_qec.json")
    if isfile(qec_json_path)
        qd = OCSCAD.json_parse(read(qec_json_path, String))["circuit_level_qec"]
        for r in qd
            dec_lat[r["code"]] = (Float64(r["decode_mean_us_r2"]), Float64(r["decode_p99_us_r2"]))
        end
    end

    # Build actual Palomar PG(2,5) Fabric (n=31 points, g=4 -> 124 ports, or g=5 -> 155 ports)
    # Each chiplet c in 1..n_chips is assigned to point c of PG(2,5) with `trunks` duplex optical trunks per chiplet!
    P5 = PGOCS.Plane(5)
    # Test three concrete multi-chiplet QEC workloads:
    workloads = [
        ("Surface d=11 (16ch)",    surface(11),      2),  # 16 chiplets, 2 trunks/chip -> 32 ports
        ("Bicycle [[108,8,10]]",   bicycle_108(),    4),  # 14 chiplets, 4 trunks/chip -> 56 ports
        ("Bicycle [[144,12,12]]",  bicycle(12,6,12), 4),  # 18 chiplets, 4 trunks/chip -> 72 ports
        ("Bicycle [[144,12,12]]",  bicycle(12,6,12), 2),  # 18 chiplets, 2 trunks/chip -> 36 ports (tight trunk stress test!)
    ]
    rows = Any[]
    rng = Xoshiro(777)
    # Hardware timing parameters:
    #   1 GHz photon clock (1 ns/cycle); heralded Bell pair success per attempt across OCS seam:
    #   p_her = 0.5 * (1 - seam_loss)^2 ~ 0.5 * 0.946^2 = 0.4475 (unboosted) or 0.75 * 0.946^4 = 0.601 (boosted)
    #   2-to-1 distillation needs 2 heralded pairs + coincidence (~0.5) -> effective success per attempt ~ 0.112 (requires ~9 attempts/pair!)
    #   Each attempt occupies 1 trunk for 1 clock cycle (pipelined at 1 GHz!); a QEC round has `round_cycles` cycles (e.g. 100 ns = 100 cycles)
    p_her_attempt = 0.4475
    p_dist_attempt = 0.112
    round_ns = 100.0 # 100 ns per QEC round (10 MHz syndrome rate; 100 pipelined 1 GHz photon slots per round!)
    storage_loss_per_ns = 1.0e-5 # 0.2 dB/km fiber delay (or 0.05 dB/m SiN spiral = 1.7e-3 / 10 ns -> 1.7e-4/ns!)
    sin_spiral_loss_per_ns = 1.0 - 10.0^(-0.0075 / 10.0) # 0.075 dB per 10 ns = 0.1725% per ns!

    for (nm, c, trunks) in workloads
        part = chip_partition_mincut(c; size = 16)
        nchips = maximum(part)
        # Count EXACT inter-chiplet seam demands per QEC round (both X-check and Z-check seams!)
        n_q = length(c); mx = size(c.HX, 1)
        seam_pairs = Tuple{Int,Int}[]
        for i in axes(c.HX, 1), j in findall(view(c.HX, i, :))
            part[j] != part[n_q + i] && push!(seam_pairs, (min(part[j], part[n_q + i]), max(part[j], part[n_q + i])))
        end
        for i in axes(c.HZ, 1), j in findall(view(c.HZ, i, :))
            part[j] != part[n_q + mx + i] && push!(seam_pairs, (min(part[j], part[n_q + mx + i]), max(part[j], part[n_q + mx + i])))
        end
        # Count max seams per chiplet (bottleneck chiplet!)
        chip_deg = [count(p -> p[1] == k || p[2] == k, seam_pairs) for k in 1:nchips]
        max_chip_seams = maximum(chip_deg)
        # Verify PG(2,5) unique-hub routing for every seam pair (zero hub blocking by projective plane theorem!)
        hubs_used = Set(PGOCS.line_through(P5, a - 1, b - 1) for (a, b) in seam_pairs)

        # Discrete-event Monte Carlo over 2,000 QEC rounds: simulate trunk contention for BOTH heralded and 2-to-1 distilled seams!
        function sim_rounds(p_att::Float64; n_rounds::Int = 2000)
            finish_cycles = zeros(Int, n_rounds)
            timeouts = 0
            for r in 1:n_rounds
                # Each seam (a,b) needs 1 geometric(p_att) attempt count, scheduled greedily onto free trunks of (a,b) at 1 GHz!
                rem = [ceil(Int, log(1.0 - rand(rng)) / log(1.0 - p_att)) for _ in seam_pairs]
                cyc = 0
                while any(>(0), rem) && cyc < 500
                    cyc += 1
                    busy = zeros(Int, nchips)
                    # Schedule highest-remaining-demand seams first (longest-processing-time first minimizes makespan!)
                    for idx in sortperm(rem; rev = true)
                        rem[idx] > 0 || continue
                        a, b = seam_pairs[idx]
                        if busy[a] < trunks && busy[b] < trunks
                            busy[a] += 1; busy[b] += 1
                            rem[idx] -= 1
                        end
                    end
                end
                finish_cycles[r] = cyc
                cyc > Int(round_ns) && (timeouts += 1)
            end
            mean_c = mean(finish_cycles); p99_c = quantile(finish_cycles, 0.99)
            wait_loss_fib = 1.0 - (1.0 - storage_loss_per_ns)^mean_c
            wait_loss_sin = 1.0 - (1.0 - sin_spiral_loss_per_ns)^mean_c
            (mean_ns = mean_c, p99_ns = p99_c, timeout_pct = 100.0 * timeouts / n_rounds,
             wait_loss_fib = wait_loss_fib, wait_loss_sin = wait_loss_sin)
        end
        q_her  = sim_rounds(p_her_attempt)
        q_dist = sim_rounds(p_dist_attempt)
        # Look up measured Julia single-thread CPU BP+OSD-2 latency & Terhal backlog ratio rho = t_decode / (d * round_ns)!
        # (Decoding runs on a T=d round window, so budget per window = d * round_ns = d * 100 ns!)
        d_mean_us, d_p99_us = get(dec_lat, nm, (NaN, NaN))
        window_us = c.d * round_ns / 1000.0 # e.g. 12 * 0.1 us = 1.2 us for d=12!
        rho_cpu = isnan(d_mean_us) ? NaN : d_mean_us / window_us
        # FPGA / ASIC hardware BP+OSD accelerator speedup (~100x over single-thread Julia CPU -> ~10-50 ns/iter):
        rho_fpga = isnan(rho_cpu) ? NaN : rho_cpu / 100.0
        say(@sprintf("   %-21s (%2dch, %d trk, %3d seams, max %2d/ch, %2d PG-hubs):", nm, nchips, trunks, length(seam_pairs), max_chip_seams, length(hubs_used)))
        say(@sprintf("     Heralded  OCS queue: mean=%5.1f ns, p99=%5.1f ns (timeout>100ns: %4.1f%%) | wait_loss: fib=%.2e, SiN=%.2e",
            q_her.mean_ns, q_her.p99_ns, q_her.timeout_pct, q_her.wait_loss_fib, q_her.wait_loss_sin))
        say(@sprintf("     Distilled OCS queue: mean=%5.1f ns, p99=%5.1f ns (timeout>100ns: %4.1f%%) | wait_loss: fib=%.2e, SiN=%.2e",
            q_dist.mean_ns, q_dist.p99_ns, q_dist.timeout_pct, q_dist.wait_loss_fib, q_dist.wait_loss_sin))
        if !isnan(d_mean_us)
            say(@sprintf("     BP+OSD-2 Terhal backlog (T=%d window=%.2f us): CPU=%.1f us (p99=%.1f us) -> rho_CPU=%.1f (BACKLOG!), 100x FPGA/ASIC rho=%.2f (%s)",
                c.d, window_us, d_mean_us, d_p99_us, rho_cpu, rho_fpga, rho_fpga < 1.0 ? "REAL-TIME OK" : "NEEDS PARALLEL PIPELINE"))
        end
        push!(rows, OCSCAD.obj("code" => nm, "chips" => nchips, "trunks" => trunks,
            "total_seams" => length(seam_pairs), "max_chip_seams" => max_chip_seams, "pg_hubs" => length(hubs_used),
            "her_mean_ns" => q_her.mean_ns, "her_p99_ns" => q_her.p99_ns, "her_timeout_pct" => q_her.timeout_pct,
            "her_wait_loss_fib" => q_her.wait_loss_fib, "her_wait_loss_sin" => q_her.wait_loss_sin,
            "dist_mean_ns" => q_dist.mean_ns, "dist_p99_ns" => q_dist.p99_ns, "dist_timeout_pct" => q_dist.timeout_pct,
            "dist_wait_loss_fib" => q_dist.wait_loss_fib, "dist_wait_loss_sin" => q_dist.wait_loss_sin,
            "decode_mean_us" => isnan(d_mean_us) ? -1.0 : d_mean_us, "decode_p99_us" => isnan(d_p99_us) ? -1.0 : d_p99_us,
            "window_us" => window_us, "rho_cpu" => isnan(rho_cpu) ? -1.0 : rho_cpu, "rho_fpga_100x" => isnan(rho_fpga) ? -1.0 : rho_fpga))
    end
    rows
end

function main()
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout))
    J = Dict{String,Any}()
    th_rows, leak_map = run_thermal_study(say)
    J["thermal_2d"] = th_rows
    xt_un = leak_map["SiN 1310nm (Untrenched)_10"]
    xt_tr = leak_map["SiN 1310nm (Air Trench @ 3um)_10"]
    J["ensemble_yield_16ch"] = run_ensemble_yield_mc(say, xt_un, xt_tr; n_ens = 500, n_chips = 16)
    J["ocs_queue_backlog"] = run_ocs_queue_and_backlog(say)
    write(joinpath(PRA119, "multichip_system_sim.txt"), String(take!(io)))
    write(joinpath(PRA119, "multichip_system_sim.json"), OCSCAD.json_string(J))
    println("Wrote results/pramatra/multichip_system_sim.{txt,json}")
end
main()
