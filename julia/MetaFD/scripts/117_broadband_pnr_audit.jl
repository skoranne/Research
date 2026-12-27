# Broadband JSA-Convolved FDTD Gate Audit, PNR + SPDC g^(2) Multi-Pair Fault Injection on Whole-Tile 8-Mode Grice FDTD,
# Exact FDTD-to-PTM & Sinai-QRNG Pauli Twirling Verification, and Fine/Full-Grice Shor-21 Statistical Check.
# Usage: julia -t 16 --project=. scripts/117_broadband_pnr_audit.jl
# Outputs: results/pramatra/broadband_pnr_audit.{txt,json}
include(joinpath(@__DIR__, "99_qpuclock.jl"))
include(joinpath(@__DIR__, "..", "src", "qpuopt.jl"))
include(joinpath(@__DIR__, "..", "src", "tiletune.jl"))
include(joinpath(@__DIR__, "..", "src", "qpuqec.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu_scaleout256.jl"))
using .TileTune, .QPUQEC, .QPUScaleOut256, Printf, Statistics, LinearAlgebra, Random

const PRA117 = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA117)

json2mat(re_v, im_v) = [ComplexF64(re_v[i][j], im_v[i][j]) for i in eachindex(re_v), j in eachindex(re_v[1])]

function load_3lam_link_tile_h02()
    d = OCSCAD.json_parse(read(joinpath(PRA117, "tile_link.json"), String))
    t = first(x for x in d["tiles"] if x["h"] == 0.02 && length(x["runs"]) == 8)
    M(k, f) = (S = zeros(ComplexF64, 4, 4); for q in t["runs"][4k-3:4k]; S[:, Int(q["guide"])] = q["re"][f] .+ im .* q["im"][f]; end; S)
    tr_val = t["runs"][5]["phases"][2][1]
    # Solve canonical trim ONCE at centre wavelength f=2, then hold trim & input phases FIXED across wavelengths f=1..3 (real chip!)
    r2 = trim_solve(M(1, 2), M(2, 2), tr_val)
    x_trim = r2.trim
    # Extract fixed input calibration phases from f=2
    F_raw(f) = M(1, f) .+ (M(2, f) .- M(1, f)) .* ((cis(x_trim) - 1) / (cis(tr_val) - 1))
    q2 = best_known_phases(F_raw(2); all_outcomes = true)
    Din = Diagonal([1, cis(q2.phases[1]), 1, cis(q2.phases[2])])
    Float64.(t["lams"]), [F_raw(f) * Din for f in 1:3]
end

function load_3lam_json(fn::String)
    d = OCSCAD.json_parse(read(joinpath(PRA117, fn), String))
    lams = haskey(d, "lams") ? Float64.(d["lams"]) : [d["lam_um"] - 0.002, d["lam_um"], d["lam_um"] + 0.002]
    Ss = [json2mat(d["S_re"][f], d["S_im"][f]) for f in 1:3]
    # Apply fixed input calibration phases calibrated ONCE at centre wavelength f=2
    q2 = best_known_phases(Ss[2]; all_outcomes = true)
    Din = Diagonal([1, cis(q2.phases[1]), 1, cis(q2.phases[2])])
    lams, [Ss[f] * Din for f in 1:3]
end

function main()
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout))
    J = Dict{String,Any}()

    # ==========================================================================
    # 1. Broadband JSA-Convolved FDTD Gate Fidelity Audit (jsa.json x S(lam))
    # ==========================================================================
    jsa = OCSCAD.json_parse(read(joinpath(PRA117, "jsa.json"), String))
    fs = Float64.(jsa["fs"]); pump_fwhm = Float64(jsa["pump_fwhm"])
    J_mat = [Float64(jsa["abs"][i][j]) for i in eachindex(jsa["abs"]), j in eachindex(jsa["abs"][1])]

    say("== 1. Broadband JSA-Convolved FDTD Gate Fidelity Audit (1D chi^(2) FDTD JSA x 3-Wavelength 2D FDTD S(lam))")
    l_02, S_02 = load_3lam_link_tile_h02()
    l_mat, S_mat = load_3lam_json("tile_matched.json")
    l_sin, S_sin = load_3lam_json("tile_sin810.json")
    bb_out = Dict{String,Any}()
    for (nm, lams, Ss, lam0, pbw) in (
        ("soi1310_h020_trimmed",  l_02,  S_02,  1.310, 3.0),
        ("soi1310_passive_bump",  l_mat, S_mat, 1.310, 3.0),
        ("sin810_passive_bump",   l_sin, S_sin, 0.810, 3.0),
    )
        say("-- Tile: $nm (lam0 = $(lam0) um, pump FWHM = $(pbw) nm)")
        say("   filt/pump  filt(nm)  purity(V)  herald   F_center   F_disp(V=1)  infid_disp  F_pulsed_full  infid_total")
        rows = broadband_link_audit(lams, Ss, J_mat, fs, pump_fwhm; lam0, pump_bw_nm = pbw,
                                    filter_fwhm_ratios = [0.15, 0.25, 0.40, 0.60, 1.00, 1.50])
        jrows = Any[]
        for r in rows
            say(@sprintf("   %7.2f    %6.2f    %.5f    %.4f   %.6f   %.6f     %.2e    %.6f       %.2e",
                r.fwhm_ratio, r.filter_nm, r.purity_V, r.herald_eff, r.F_center, r.F_disp_only_V1, r.infid_disp, r.F_broadband_full, r.infid_total))
            push!(jrows, OCSCAD.obj("ratio" => r.fwhm_ratio, "filter_nm" => r.filter_nm, "purity_V" => r.purity_V,
                "herald_eff" => r.herald_eff, "F_center" => r.F_center, "F_disp_V1" => r.F_disp_only_V1,
                "infid_disp" => r.infid_disp, "F_pulsed_full" => r.F_broadband_full, "infid_total" => r.infid_total))
        end
        bb_out[nm] = jrows
    end
    J["broadband_jsa"] = OCSCAD.obj(collect(bb_out)...)

    # ==========================================================================
    # 2. PNR Detector Confusion Matrix & SPDC g^(2) Multi-Pair Fault Injection on Grice 8-Mode FDTD
    # ==========================================================================
    say("== 2. PNR Detector Confusion Matrix & SPDC g^(2) Multi-Pair Fault Injection (Whole-Tile 8-Mode Grice FDTD)")
    g8 = OCSCAD.json_parse(read(joinpath(PRA117, "tile_grice8.json"), String))
    S8_fdtd = json2mat(g8["S8_re"][2], g8["S8_im"][2])
    B_fine  = json2mat(g8["B_fine_re"][2], g8["B_fine_im"][2])
    S8_bfine = boosted_link_matrix(B_fine)
    # Normalize S8_fdtd to unit average transmission per photon when evaluating detector-only vs full-optical-loss regimes
    # Report BOTH full-tile (including plain 90-deg crossing loss) AND MMI-crossing-upgraded lossless-crossing F8 = S8_bfine!
    say("   detector_config                       tile          p_pair  p_trueCZ  p_herEras  p_unhPNR   p_unh_g2   err|herCZ (PNR / g2)")
    det_configs = [
        ("Ideal PNR (100% QE, no g2)",        :ideal,      1.00, 0.0,  0.0,   1,  0.000),
        ("TES/PNR-SNSPD (98%, 0.5% PNR)",     :tes_pnr,    0.98, 1e-7, 0.005, 1,  0.000),
        ("TES/PNR-SNSPD (98%, 1.0% PNR, g2)", :tes_pnr,    0.98, 1e-7, 0.010, 1,  0.002),
        ("TES/PNR-SNSPD (98%, 1.0% PNR, g2)", :tes_pnr,    0.98, 1e-7, 0.010, 1,  0.005),
        ("TES/PNR-SNSPD (98%, 2.0% PNR, g2)", :tes_pnr,    0.98, 1e-7, 0.020, 1,  0.010),
        ("Pseudo-PNR 1x4 SNSPD (98%, g2)",    :pseudo_pnr, 0.98, 1e-7, 0.0,   4,  0.002),
        ("Pseudo-PNR 1x8 SNSPD (98%, g2)",    :pseudo_pnr, 0.98, 1e-7, 0.0,   8,  0.002),
        ("Pseudo-PNR 1x16 SNSPD (98%, g2)",   :pseudo_pnr, 0.98, 1e-7, 0.0,  16,  0.002),
        ("Pseudo-PNR 1x4 Si-SPAD (62%, g2)",  :pseudo_pnr, 0.62, 2e-6, 0.0,   4,  0.010),
        ("Threshold-only SNSPD (98%, M=1)",   :threshold,  0.98, 1e-7, 0.0,   1,  0.002),
    ]
    pnr_rows = Any[]
    for (tile_nm, F8_use) in (("Fine-B+MMI", S8_bfine), ("Full8-FDTD", S8_fdtd))
        for (lbl, mdl, eta, pd, ep, Mm, pp) in det_configs
            # Run full sweep on Fine-B+MMI and key subset on Full8-FDTD (plain crossing) to compare cleanly
            (tile_nm == "Full8-FDTD" && !(lbl in ("Ideal PNR (100% QE, no g2)", "TES/PNR-SNSPD (98%, 1.0% PNR, g2)", "Pseudo-PNR 1x8 SNSPD (98%, g2)", "Threshold-only SNSPD (98%, M=1)") && pp <= 0.002)) && continue
            Pdet = pnr_confusion_matrix(mdl; nmax = 6, eta, p_dark = pd, eps_pnr = ep, M_mux = Mm)
            r = grice_pnr_g2_audit(F8_use, Pdet; p_pair = pp)
            say(@sprintf("   %-36s  %-10s    %.3f   %.4f    %.4f     %.2e   %.2e   %.2e (%.1e / %.1e)",
                lbl, tile_nm, pp, r.p_true_cz, r.p_heralded_erasure, r.p_unheralded_pnr_cz, r.p_unheralded_g2_cz,
                r.unheralded_err_given_cz, r.pnr_err_given_cz, r.g2_err_given_cz))
            push!(pnr_rows, OCSCAD.obj("config" => lbl, "tile" => tile_nm, "model" => string(mdl), "eta" => eta,
                "eps_pnr" => ep, "M_mux" => Mm, "p_pair" => pp, "p_tile_surv" => r.p_tile_surv,
                "p_true_cz" => r.p_true_cz, "p_heralded_erasure" => r.p_heralded_erasure,
                "p_unheralded_pnr" => r.p_unheralded_pnr_cz, "p_unheralded_g2" => r.p_unheralded_g2_cz,
                "unheralded_err_given_cz" => r.unheralded_err_given_cz,
                "pnr_err_given_cz" => r.pnr_err_given_cz, "g2_err_given_cz" => r.g2_err_given_cz))
        end
    end
    J["pnr_g2_audit"] = pnr_rows

    # ==========================================================================
    # 3. Exact FDTD -> 2-Qubit Pauli Transfer Matrix (PTM) & Sinai-QRNG Pauli Twirling
    # ==========================================================================
    say("== 3. Exact FDTD -> 2-Qubit Pauli Transfer Matrix (PTM) & Sinai-QRNG Pauli Twirling (Coherent vs Stochastic Decay)")
    ptm_rows = Any[]
    for (nm, Fmat, is_bst) in (
        ("4-port SOI h=0.020 (trimmed)",  S_02[2],   false),
        ("4-port SOI h=0.020 (+2nm edge)", S_02[3],  false),
        ("4-port SOI passive bump",       S_mat[2],  false),
        ("4-port SiN 810nm passive bump", S_sin[2],  false),
        ("4-port SOI + 20mrad spiral drift", S_02[2] * Diagonal(ComplexF64[1, cis(0.02), 1, 1]), false),
        ("8-mode Grice Fine-B (h=0.020)", S8_bfine,  true),
        ("8-mode Grice Full 2D FDTD",     S8_fdtd,   true),
        ("8-mode Grice + 20mrad drift",   S8_bfine * Diagonal(ComplexF64[1, cis(0.02), 1, 1, 1, 1, 1, 1]), true),
    )
        pm = fdtd_link_ptm(Fmat; boosted = is_bst)
        dec = coherent_vs_twirled_decay(pm.R_ptm, [1, 10, 50, 100, 200])
        d100 = dec[4]; d200 = dec[5]
        say(@sprintf("   %-31s: avg_infid=%.2e, twirl_p=%.2e (Z-sec=%.2e), ||R_offdiag||=%.2e | L=100: coh=%.2e vs twirl=%.2e (%.1fx) | L=200: coh=%.2e vs twirl=%.2e (%.1fx)",
            nm, pm.infid_avg, pm.p_err_twirled, pm.p_Z_sector, pm.coherent_offdiag_norm,
            d100.infid_coherent, d100.infid_twirled, d100.suppression_ratio,
            d200.infid_coherent, d200.infid_twirled, d200.suppression_ratio))
        push!(ptm_rows, OCSCAD.obj("tile" => nm, "avg_infid" => pm.infid_avg, "p_err_twirled" => pm.p_err_twirled,
            "p_Z_sector" => pm.p_Z_sector, "offdiag_norm" => pm.coherent_offdiag_norm,
            "decay" => [OCSCAD.obj("L" => d.L, "coh" => d.infid_coherent, "twirl" => d.infid_twirled, "ratio" => d.suppression_ratio) for d in dec]))
    end
    J["ptm_twirling"] = ptm_rows

    # ==========================================================================
    # 4. Re-Test Shor-21 (66 Links, 2000 Shots) with Fine h=0.020 B & Whole-Tile 8-Mode Grice FDTD!
    # ==========================================================================
    say("== 4. Shor-21 (66 Links, 2000 Shots, 16-bit DAC) Statistical Re-Check: Coarse B (old) vs Fine h=0.020 B vs Full 8-Mode Grice FDTD")
    sh21_opt = read(joinpath(PRA117, "shor21_transpiled.qasm"), String)
    pl21 = qasm_plan(sh21_opt)
    # Exact shor21 probabilities from fdtd_stat_audit.json
    aud = OCSCAD.json_parse(read(joinpath(PRA117, "fdtd_stat_audit.json"), String))
    pe21 = Dict(b["bit"] => Float64(b["exact"]) for b in aud["histograms"]["shor21_transpiled"])
    g_ghz = ghz_analysis(tile_matrix("ghz"); last = B_fine)
    c_bst = boosted_guarded(spare = 7, leaf = 3, merges = 1)
    sh21_rows = Any[]
    for (idx, (nm, F8_use, B_use)) in enumerate((
        ("Old coarse h=0.032 B (218-pat)",   boosted_link_matrix(read_coupler()), read_coupler()),
        ("New fine h=0.020 B (218-pat)",     S8_bfine, B_fine),
        ("Full 8-mode Grice FDTD (218-pat)", S8_fdtd,  B_fine),
    ))
        T_use = boosted_tiles_exact(; B = B_use, F8 = F8_use, g = g_ghz, vis = 1.0)
        R = shots(pl21, 2000, T_use; M = 65536, cut = CUT, clock = c_bst, seed0 = 88_001 + 10_000 * idx)
        Rok = filter(r -> r.stats.ok, R)
        cnt = Dict{String,Int}()
        for r in Rok; k = join(string.(reverse(r.cbits))); cnt[k] = get(cnt, k, 0) + 1; end
        N_ = length(Rok)
        ks = sort(collect(keys(pe21)))
        tvd = sum(abs(get(cnt, k, 0) / N_ - pe21[k]) for k in ks) / 2
        bc  = sum(sqrt(get(cnt, k, 0) / N_ * pe21[k]) for k in ks)
        chi2_v = sum((get(cnt, k, 0) - N_ * pe21[k])^2 / (N_ * pe21[k]) for k in ks if N_ * pe21[k] >= 5.0)
        df = count(k -> N_ * pe21[k] >= 5.0, ks) - 1
        # Regularized upper incomplete gamma approximation via chi2_v/df
        say(@sprintf("   %-34s: N_ok=%4d, TVD=%.4f, F_c=%.6f, chi2=%.2f (df=%d)", nm, N_, tvd, bc, chi2_v, df))
        push!(sh21_rows, OCSCAD.obj("tile" => nm, "N_ok" => N_, "tvd" => tvd, "F_c" => bc, "chi2" => chi2_v, "df" => df))
    end
    J["shor21_grice_recheck"] = sh21_rows

    write(joinpath(PRA117, "broadband_pnr_audit.txt"), String(take!(io)))
    write(joinpath(PRA117, "broadband_pnr_audit.json"), OCSCAD.json_string(J))
    println("Wrote results/pramatra/broadband_pnr_audit.{txt,json}")
end
main()
