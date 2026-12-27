# Theoretical & Numerical Study:
#   A. Quantum BCH Codes [[n, k, d]] (m = 3..7) & Dual-Containing Threshold delta_max(m)
#   B. Four Photonic-Adapted BCH Variations under PRAMATRA v2 Noise (bitvector BP+OSD-2):
#      1) Plain / Sparse-Dual Cyclic BCH (exposing the check-weight photonic bottleneck!)
#      2) Quasi-Cyclic Sparse-BCH Generalized Bicycle codes (GB-BCH, w_c = 6!)
#      3) Entanglement-Assisted Quantum BCH (EA-QBCH [[n, k, d; c]]) using PG-OCS distilled ebits!
#      4) Concatenated Steane-[[7,1,3]] (1 chiplet) x Outer BCH & Hypergraph Product HGP(BCH, BCH)
#   C. Extended Multi-Chip Palomar-Class PG(2,q) OCS Scale-Out (1 -> 9 -> 18 -> 64 -> 128 -> 512 chiplets = 8,192 lanes!)
#   D. Non-Cryogenic (300 K) PIC Implications & Split-Temperature Analysis (NO cryogenic waveguides!)
#   E. PRAMATRA Logical vs Physical Qubit Inventory & Committable 4-Phase Roadmap
# Usage: julia -t 4 --project=. scripts/114_bch_and_scaleout.jl [blocks] -> results/pramatra/bch_scaleout.{txt,json}
using Printf, Random
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
include(joinpath(@__DIR__, "..", "src", "qpuqec.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu_bch.jl"))
using .QPUQEC, .QPUBCH

const PRA114 = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA114)
lanes_of(c) = length(c) + size(c.HX, 1) + size(c.HZ, 1)
nt2obj(t) = OCSCAD.obj([String(k) => v for (k, v) in pairs(t)]...)

function main(Nblocks)
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout))
    J = Dict{String,Any}()

    # ---------------- A. Dual-Containing Quantum BCH Catalog (m = 3..7) ----------------
    say("== A. Exact GF(2^m) Primitive Binary BCH Codes: Dual-Containing (CSS) vs Entanglement-Assisted (EA-QBCH)")
    say("   m    n  delta  d_bch  k_cl  dual?   k_Q(CSS)  c_ebits  k_EA   w_raw  w_data  w_EA_tot   lanes/k_Q")
    bch_rows = Any[]
    for (m, deltas) in ((3, [3]), (4, [3, 5]), (5, [3, 5, 7]), (6, [3, 5, 7, 9]), (7, [3, 5, 7, 9, 11]))
        for d in deltas
            b = bch_generator(m, d)
            ea = ea_qbch_params(m, d)
            w_raw = b.wt_h
            lpk = b.dual_containing && b.k_quantum > 0 ? @sprintf("%6.2f", (b.n + 2b.r) / b.k_quantum) : "   -  "
            w_tot_s = "$(ea.w_check_total_range[1])..$(ea.w_check_total_range[2])"
            say(@sprintf("   %d  %3d   %2d     %2d    %3d   %-5s     %3d       %2d     %3d    %3d     %3d     %-8s   %s",
                m, b.n, d, b.d_bch, b.k_cl, b.dual_containing ? "YES" : "no",
                b.k_quantum, ea.c_ebits, ea.k_ea, w_raw, ea.w_check, w_tot_s, lpk))
            push!(bch_rows, OCSCAD.obj("m" => m, "n" => b.n, "delta" => d, "d_bch" => b.d_bch, "k_cl" => b.k_cl,
                "dual_containing" => b.dual_containing, "k_quantum" => b.k_quantum, "c_ebits" => ea.c_ebits,
                "k_ea" => ea.k_ea, "w_raw" => w_raw, "w_sparse" => ea.w_check,
                "w_ea_total_min" => ea.w_check_total_range[1], "w_ea_total_max" => ea.w_check_total_range[2], "r" => b.r))
        end
    end
    J["bch_catalog"] = bch_rows

    # ---------------- B. Photonic Simulation of Plain BCH vs Photonic BCH Variations ----------------
    say("\n== B. PRAMATRA v2 Photonic QEC Benchmark: Plain/Sparse BCH vs GB-BCH (w_c=6, verified X&Z upper bound d) vs HGP-BCH vs BB")
    say("   (loss=1%, deterministic-emitter boosted+OCS merges=1; m=1e-4 uses distilled seams, V=0.995 uses heralded seams since distillation is local-gate-limited!)")
    say("   family / code                   [[n,k,d]]    w_c  lanes  chips  fail(m=1e-4)  fail(V=0.995)  fail/log-rnd(V=0.995)  lanes/k")

    # Build exact codes:
    q7  = qbch_css(3, 3)   # Steane [[7,1,3]]
    q15 = qbch_css(4, 3)   # BCH [[15,7,3]]
    q31_5 = qbch_css(5, 5) # BCH [[31,11,5]]
    q31_7 = qbch_css(5, 7) # BCH [[31,1,7]]
    # Variation 2: Quasi-Cyclic Sparse-BCH Generalized Bicycle (w_c = 6!) sharing primitive BCH factor M_1(x)!
    gb30 = gb_bch_code(15, 4; search = 80, seed = 11)   # N=15, M_1(x) deg 4 -> [[30, >=8, d]] w_c=6!
    gb42 = gb_bch_code(21, 3; search = 80, seed = 12)   # N=21, M_1(x) deg 3 -> [[42, >=6, d]] w_c=6! (Fano-BCH!)
    gb62 = gb_bch_code(31, 5; search = 100, seed = 13)  # N=31, M_1(x) deg 5 -> [[62, >=10, d]] w_c=6!
    gb90 = gb_bch_code(45, 4; search = 80, seed = 14)   # N=45, M_1(x) deg 4 -> [[90, >=8, d]] w_c=6!
    # Variation 4: Hypergraph product of classical Hamming/BCH [7,4,3] x [7,4,3] -> [[58, 16, 3]] with w_c = 6!
    H7 = [1 0 1 1 1 0 0; 0 1 0 1 1 1 0; 0 0 1 0 1 1 1]  # classical [7,4,3] BCH(3,3) parity check (row wt 4, col wt <= 3)
    hgp58 = hgp_code(H7, H7; d_est = 3, name = "HGP(BCH7,BCH7) [[58,16,3]]")

    bench_list = [
        ("QBCH m=3 (Steane)",     q7.code,   q7.w_sparse),
        ("QBCH m=4 (sparse)",     q15.code,  q15.w_sparse),
        ("QBCH m=5 d=5 (sparse)", q31_5.code, q31_5.w_sparse),
        ("QBCH m=5 d=7 (sparse)", q31_7.code, q31_7.w_sparse),
        ("GB-BCH N=15 (w_c=6)",   gb30.code, 6),
        ("GB-BCH N=21 (w_c=6)",   gb42.code, 6),
        ("GB-BCH N=31 (w_c=6)",   gb62.code, 6),
        ("GB-BCH N=45 (w_c=6)",   gb90.code, 6),
        ("HGP(BCH7xBCH7)",        hgp58,     maximum(sum(hgp58.HX; dims = 2))),
        ("Bicycle [[72,12,6]]",   bicycle(6, 6, 6), 6),
        ("Bicycle [[144,12,12]]", bicycle(12, 6, 12), 6),
    ]
    sim_rows = Any[]
    for (label, c, wc) in bench_list
        p1 = chip_partition_mincut(c)
        nchips = maximum(p1); nlanes = lanes_of(c); k_ = k_logical(c); d_ = max(c.d, 2)
        nb = length(c) > 100 ? max(Nblocks ÷ 2, 400) : Nblocks
        # v2 boosted 75% PNR fusion + deterministic emitter (k=5, m=3, merges=1):
        # At m=1e-4, 2-to-1 distillation beats raw seam (2.08e-4 vs 2.8e-3); at V=0.995 (m=2.5e-3), heralded PG-OCS beats local-gate-limited distillation!
        f_tgt = logical_failure_noisy(c, 0.01, 1e-4; N = nb, k = 5, m = 3, p_succ = 0.75, fusion_photons = 4, merges_per_link = 1,
                                      T = d_, part = p1, seam_loss = 0.054, seam_sign = 0.0028, seam_mode = :distilled, osd = 2)
        f_v995 = logical_failure_noisy(c, 0.01, 0.0025; N = nb, k = 5, m = 3, p_succ = 0.75, fusion_photons = 4, merges_per_link = 1,
                                       T = d_, part = p1, seam_loss = 0.054, seam_sign = 0.0028, seam_mode = :heralded, osd = 2)
        per_kr = f_v995 / (k_ * d_)
        say(@sprintf("   %-24s [[%3d,%2d,%2d]] %3d  %5d  %4d     %.4f        %.4f            %.2e         %5.1f",
            label, length(c), k_, c.d, wc, nlanes, nchips, f_tgt, f_v995, per_kr, nlanes / k_))
        push!(sim_rows, OCSCAD.obj("label" => label, "n" => length(c), "k" => k_, "d" => c.d, "w_c" => wc,
            "lanes" => nlanes, "chips" => nchips, "fail_tgt" => f_tgt, "fail_v995" => f_v995,
            "fail_per_log_rnd" => per_kr, "lanes_per_k" => nlanes / k_))
    end
    J["bch_photonic_bench"] = sim_rows

    # Variation 4b: Concatenated Single-Chip Steane [[7,1,3]] x Outer Quantum BCH (noisy outer extraction + 2*r_out ancilla chiplets!)
    say("\n== B2. Concatenated Single-Chip Steane [[7,1,3]] (13 lanes/chip) x Outer Quantum BCH Code (including 2*r_out encoded ancilla chiplets & noisy outer syndrome extraction!)")
    f_st_tgt = logical_failure_noisy(q7.code, 0.01, 1e-4; N = Nblocks, k = 5, m = 3, p_succ = 0.75, fusion_photons = 4, merges_per_link = 1, T = 3, osd = 2)
    f_st_v995 = logical_failure_noisy(q7.code, 0.01, 0.0025; N = Nblocks, k = 5, m = 3, p_succ = 0.75, fusion_photons = 4, merges_per_link = 1, T = 3, osd = 2)
    say(@sprintf("   Inner 1-chip Steane [[7,1,3]] (T=3 round cycle): fail = %.4f @ m=1e-4; %.4f @ V=0.995", f_st_tgt, f_st_v995))
    concat_rows = Any[]
    for (nm, n_o, k_o, d_o, r_o, w_o) in (
            ("Steane x BCH [[15,7,3]]", 15, 7, 3, 4, 4),
            ("Steane x BCH [[31,11,5]]", 31, 11, 5, 10, 8),
            ("Steane x BCH [[63,39,5]]", 63, 39, 5, 12, 8),
            ("Steane x BCH [[63,27,7]]", 63, 27, 7, 18, 12))
        t_o = (d_o - 1) ÷ 2
        res_t = concat_bch_noisy_outer(f_st_tgt, n_o, r_o, w_o, t_o; p_seam = 2.08e-4)
        res_v = concat_bch_noisy_outer(f_st_v995, n_o, r_o, w_o, t_o; p_seam = 2.8e-3)
        f_id_t = concat_bch_failure(f_st_tgt, n_o, t_o)
        f_id_v = concat_bch_failure(f_st_v995, n_o, t_o)
        say(@sprintf("   %-26s: %3d chips (%d data+%d anc, %4d lanes) -> %2d log (d=%2d): P_noisy(m=1e-4)=%.2e, P_noisy(V=0.995)=%.2e (ideal-outer: %.2e / %.2e)",
            nm, res_t.total_chips, n_o, 2r_o, res_t.total_lanes, k_o, 3d_o, res_t.p_fail_realistic, res_v.p_fail_realistic, f_id_t, f_id_v))
        push!(concat_rows, OCSCAD.obj("name" => nm, "data_chips" => n_o, "chips" => res_t.total_chips, "lanes" => res_t.total_lanes, "k" => k_o, "d_eff" => 3d_o,
            "fail_tgt" => res_t.p_fail_realistic, "fail_v995" => res_v.p_fail_realistic,
            "fail_tgt_ideal_outer" => f_id_t, "fail_v995_ideal_outer" => f_id_v))
    end
    J["concat_bch"] = concat_rows

    # ---------------- C. Extended Palomar-Class PG(2,q) OCS Scale-Out Tiers ----------------
    say("\n== C. Extended Palomar-Class PG(2,q) OCS Multi-Chip Scale-Out (1 Chiplet -> 512 Chiplets / 8,192 Lanes)")
    sc = palomar_scaleout_tiers()
    say(@sprintf("   Distilled inter-chip Bell seam sign error (with m=1e-4 local gate floor): p_dist = %.2e (immune up to 37%% channel loss!)", sc.p_dist_seam))
    say("   tier                               chiplets  lanes  OCS ports  OCS dB  logical(d=3..6)  logical(d=12)  htr(std/uc)   footprint")
    for t in sc.tiers
        say(@sprintf("   %-34s    %3d    %4d     %3d      %4.2f        %3d             %3d      %6.1f/%5.1fW  %s",
            t.tier, t.chiplets, t.lanes, t.ocs_ports, t.ocs_loss_dB, t.logical_d3_6, t.logical_d12, t.pic_heater_W, t.pic_heater_undercut_W, t.rack_units))
    end
    J["palomar_tiers"] = [nt2obj(t) for t in sc.tiers]

    # ---------------- D. Non-Cryogenic (300 K) PIC Implications & Split-Temperature Analysis ----------------
    say("\n== D. Avoiding Cryogenic Waveguides: Quantitative Analysis of Non-Cryogenic (300 K) PIC Architectures")
    nc = non_cryo_pic_analysis()
    for a in nc.architectures
        say(@sprintf("   %-62s | PIC=%3dK Det=%3dK | chip-det=%5.2f%% e2e=%5.2f%% | cryo_wg=%-5s | FT=%-5s",
            a.name, a.pic_K, a.det_K, 100a.link_loss, 100a.e2e_loss, a.cryo_waveguide, a.ft_capable))
    end
    th = nc.thermo_optic
    say(@sprintf("   Thermo-optic stability (1310 nm, +-10 mK TEC): Si dn/dT=%.2e (%.4f rad/cm) vs Si3N4 dn/dT=%.2e (%.4f rad/cm, %.1fx stabler; %.2e rad/200um; %.3f rad over 1.5m/10ns spiral!)",
        th.dn_dT_Si, th.dphi_Si_1cm_10mK_rad, th.dn_dT_SiN, th.dphi_SiN_1cm_10mK_rad, th.stability_ratio, th.dphi_SiN_200um_tile_10mK_rad, th.dphi_SiN_150cm_10mK_rad))
    say(@sprintf("   64-chiplet SiN heater wall power (32 MZI/chip): std 75mW avg -> %.1f W @300K (%.0f W @4K cryo) | undercut 20mW avg -> %.1f W @300K (%.0f W @4K cryo)",
        th.wall_power_64chips_300K_W, th.wall_power_64chips_4K_W, th.wall_power_64chips_undercut_300K_W, th.wall_power_64chips_undercut_4K_W))
    J["non_cryo_pic"] = OCSCAD.obj(
        "architectures" => [nt2obj(a) for a in nc.architectures],
        "thermo_optic" => nt2obj(th),
        "fbqc_thresholds" => nt2obj(nc.fbqc_thresholds),
    )

    # ---------------- E. PRAMATRA Committable 4-Phase Roadmap ----------------
    say("\n== E. Committable PRAMATRA 4-Phase Roadmap (2027 - 2030+)")
    rm = pramatra_roadmap()
    for p in rm
        say(@sprintf("   %-28s | %-14s | %4d lanes | %-28s | %s", p.phase, p.budget, p.phys_lanes, p.logical_q, p.milestone))
    end
    J["roadmap"] = [nt2obj(p) for p in rm]

    write(joinpath(PRA114, "bch_scaleout.txt"), String(take!(io)))
    write(joinpath(PRA114, "bch_scaleout.json"), OCSCAD.json_string(J))
    println("Wrote results/pramatra/bch_scaleout.{txt,json}")
end

main(isempty(ARGS) ? 1000 : parse(Int, ARGS[1]))
