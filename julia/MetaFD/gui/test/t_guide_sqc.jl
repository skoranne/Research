# Guide chapter 06_transmon.md: replays the chapter's studio calls (page 'sqc') and checks every number it quotes, to the
# precision quoted. All routes are analytic / small eigenproblems (fast tier). The Palace numbers of the chapter are
# checked against the recorded runs in golden/sqc_palace_final.json; re-running Palace is the remote tier of t_sqc.jl.

"x rounded to n significant digits equals the quoted value q"
sg_q(x, q, n) = round(x; sigdigits = n) == q
"x rounded to d decimals equals q"
sg_d(x, q, d) = round(x; digits = d) == q
const SG_TEXT = read(joinpath(GUI_ROOT, "static", "guide", "06_transmon.md"), String)
"the chapter quotes the string s"
sg_says(s) = occursin(s, SG_TEXT)

const SG_D = POST("/api/sqc/design", Dict{String,Any}())

@testset "chapter 06: design chain (step 1, design table)" begin
    q, j, r = SG_D["qubit"], SG_D["junction"], SG_D["readout"]
    @test q["f01_GHz"] ≈ 5.0 atol = 1e-9
    @test q["ratio"] == 52
    @test sg_d(q["alpha_MHz"], -296.07, 2) && sg_says("α/2π = −296.07 MHz")
    @test sg_d(abs(q["f01_dispersion_kHz"]), 7.268, 3) && sg_says("7.268 kHz")
    @test abs(q["f01_dispersion_kHz"]) < 10                                   # spec
    @test sg_d(q["C_sigma_fF"], 74.921, 3) && sg_says("CΣ = 74.921 fF")
    @test sg_d(q["EJ_GHz"], 13.444, 3) && sg_d(q["EC_GHz"], 0.25854, 5)
    @test sg_d(SG_D["pads_target"]["C_geom_fF"], 68.154, 3) && sg_says("68.154 fF + CJ")
    @test sg_d(j["area_um2"], 0.1353, 4) && sg_d(j["area_um2"], 0.13534, 5)
    @test sg_d(r["chi_MHz"], -0.32629, 5) && sg_d(r["chi_exact_MHz"], -0.32529, 5)
    @test sg_d(r["T1_purcell_us"], 270.99, 2) && sg_d(r["length_mm"], 4.2913, 4)
    @test sg_d(SG_D["coherence"]["T1_total_us"], 73.04, 2) && SG_D["coherence"]["Tphi_us"] ≈ 200
    @test any(w -> occursin("Purcell", w), SG_D["warnings"])
    # EJ/EC = 50 would miss the < 10 kHz spec: 10.46 kHz
    q50 = POST("/api/sqc/design", Dict("ratio" => 50))["qubit"]
    @test sg_d(abs(q50["f01_dispersion_kHz"]), 10.46, 2) && sg_says("10.46 kHz")
end

@testset "chapter 06: junction (step 2)" begin
    j = POST("/api/sqc/junction", Dict("Tc" => 1.2, "T_K" => 0.02, "mode" => "EJ", "value" => SG_D["qubit"]["EJ_GHz"],
                                       "Jc_uA_um2" => 0.2, "cs_fF_um2" => 50, "d" => 0.2))
    @test sg_d(j["Delta0_ueV"], 182.41, 2) && sg_d(j["IcRn_uV"], 286.53, 2)
    @test sg_d(j["Ic_nA"], 27.068, 3) && sg_d(j["Rn_kOhm"], 10.586, 3) && sg_d(j["LJ_nH"], 12.159, 3)
    @test sg_d(j["area_um2"], 0.13534, 5) && round(j["side_nm"]) == 368 && sg_d(j["CJ_fF"], 6.77, 2)
    @test isempty(j["warnings"])
    @test round(1e-9 / (4π * SQC.qe) / 1e9; digits = 7) == 0.4966835
    @test sg_says("1 nA ↔ 0.4966835 GHz")
end

@testset "chapter 06: transmon spectrum and checks (step 3)" begin
    q = SG_D["qubit"]
    t = POST("/api/sqc/transmon", Dict("EJ_GHz" => q["EJ_GHz"], "EC_GHz" => q["EC_GHz"]))
    @test sg_d(t["f12_GHz"], 4.7039, 4) && sg_d(t["alpha_MHz"], -296.07, 2)
    @test sg_d(t["f01_asym_GHz"], 5.0147, 4) && sg_d(t["alpha_asym_MHz"], -258.54, 2)
    @test round(100 * (1 - t["alpha_asym_MHz"] / t["alpha_MHz"])) == 13
    @test sg_d(t["n01"], 1.0992, 4) && sg_d(t["n01_asym"], 1.1291, 4)
    @test sg_d(t["dispersion_kHz"][1], 0.1008, 4) && sg_d(t["dispersion_kHz"][2], -7.168, 3)
    @test sg_d(t["koch_dispersion_kHz"][1], 0.1054, 4) && sg_d(t["koch_dispersion_kHz"][2], -8.601, 3)
    @test t["mathieu"]["max_diff_GHz"] < 1.5e-14                            # quoted 1.1e-14
    @test sg_q(t["phase"]["max_diff_GHz"], 1.4e-8, 2)
    @test sg_d(t["phase"]["cos_expect"], 0.90187, 5)
    d = 1e-5                                                                 # Hellmann–Feynman
    hf = -(SQC.levels(q["EJ_GHz"] + d, q["EC_GHz"]; nlev = 1)[1] - SQC.levels(q["EJ_GHz"] - d, q["EC_GHz"]; nlev = 1)[1]) / 2d
    @test abs(hf - t["phase"]["cos_expect"]) < 1e-6
    c = Dict(Int(x["N"]) => x["err_GHz"] for x in t["convergence"])
    @test sg_q(c[9], 4.7e-10, 2) && sg_q(c[10], 1.7e-12, 2)
    @test t["N"] == 23
    # fourth order: error ratio 15.96 under halving
    a = SQC.phase_solve(q["EJ_GHz"], q["EC_GHz"], 0.0; M = 128); b = SQC.phase_solve(q["EJ_GHz"], q["EC_GHz"], 0.0; M = 256)
    E = SQC.levels(q["EJ_GHz"], q["EC_GHz"]; nlev = 4)
    @test sg_d(maximum(abs.(a.E .- E)) / maximum(abs.(b.E .- E)), 15.96, 2)
end

@testset "chapter 06: SQUID tuning (step 4)" begin
    tv = SG_D["tunable"]
    @test sg_d(tv["EJsum_GHz"], 16.106, 3) && sg_d(tv["f_max_GHz"], 5.5, 3) && sg_d(tv["f_min_GHz"], 2.301, 3)
    @test sg_d(tv["EJ1_GHz"], 6.443, 3) && sg_d(tv["EJ2_GHz"], 9.664, 3)
    @test sg_d(tv["area1_um2"], 0.0649, 4) && sg_d(tv["area2_um2"], 0.0973, 4)
    u = POST("/api/sqc/tunable", Dict("EJsum_GHz" => tv["EJsum_GHz"], "d" => 0.2, "EC_GHz" => SG_D["qubit"]["EC_GHz"],
                                      "phi_bias" => 0.25, "A_phi_uPhi0" => 2))
    @test sg_d(u["f01_bias_GHz"], 4.627, 3) && sg_d(u["dfdphi_GHz_per_Phi0"], 7.13, 2) && sg_d(u["Tphi_flux_us"], 2.54, 2)
end

@testset "chapter 06: readout (step 5)" begin
    r = SG_D["readout"]
    @test sg_d(r["eeff"], 6.225, 3) && sg_d(r["Z0_Ohm"], 50.902, 3) && sg_d(r["Cr_fF"], 350.81, 2)
    @test sg_d(r["Vrms0_uV"], 2.5711, 4) && sg_d(r["beta"], 0.043902, 6) && sg_d(r["Cg_fF"], 3.2892, 4)
    @test sg_d(r["Delta_GHz"], -2.0, 6) && sg_d(r["kappa_MHz"], 0.65258, 5) && round(r["Qext"]) == 10727
    @test sg_d(r["n_crit"], 277.78, 2)
    @test sg_d(0.06^2 / r["Delta_GHz"] * 1e3, -1.8, 1)                     # two-level g²/Δ
    @test sg_d(100 * (r["chi_MHz"] / r["chi_exact_MHz"] - 1), 0.31, 2)      # verification: 0.31 %
end

@testset "chapter 06: Palace runs quoted in the chapter (golden/sqc_palace_final.json)" begin
    g = JSON.parsefile(joinpath(GOLDEN_DIR, "sqc_palace_final.json"))
    R = g["runs"]
    for (k, cs, b, tets, ts) in (("h4_p2", 75.976, 0.04472, 198382, 53), ("h4_p3", 75.439, 0.04423, 198382, 82),
                                 ("h2_p2", 75.453, 0.04422, 456420, 104), ("h2_p3", 75.189, 0.04399, 456420, 201))
        @test sg_d(R[k]["C_sigma_fF"], cs, 3) && sg_d(abs(R[k]["beta"]), b, 5) && R[k]["tets"] == tets
        @test round(R[k]["timing_s"]) == ts
    end
    x = g["extrapolated"]
    @test x["C_sigma_fF_p3"] ≈ 2R["h2_p3"]["C_sigma_fF"] - R["h4_p3"]["C_sigma_fF"]
    @test sg_d(x["C_sigma_fF_p3"], 74.94, 2) && sg_d(abs(x["beta_p3"]), 0.04374, 5)
    @test sg_d(100 * (x["C_sigma_fF_p3"] / SG_D["qubit"]["C_sigma_fF"] - 1), 0.02, 2)
    EC = SQC.ec_from_c(x["C_sigma_fF_p3"] * 1e-15)
    @test sg_d(EC, 0.25848, 5)
    @test sg_d(POST("/api/sqc/transmon", Dict("EJ_GHz" => SG_D["qubit"]["EJ_GHz"], "EC_GHz" => EC))["f01_GHz"], 4.9995, 4)
    # g with the Palace β
    r = POST("/api/sqc/readout", Dict("EJ_GHz" => SG_D["qubit"]["EJ_GHz"], "EC_GHz" => SG_D["qubit"]["EC_GHz"], "beta" => abs(x["beta_p3"])))
    @test sg_d(r["g_MHz"], 59.78, 2)
    # step 6: the analytic estimate and the studio job (= the h2_p3 run) through the pads route
    p = POST("/api/sqc/pads", Dict("Lp_um" => 100, "Wp_um" => 456, "s_um" => 30, "gp_um" => 30, "wc_um" => 30, "lc_um" => 87,
                                   "sc_um" => 30, "CJ_fF" => 6.77, "Cm_fF" => R["h2_p3"]["maxwell_fF"]))
    @test sg_d(p["analytic"]["C_sigma_fF"], 98.525, 3) && sg_d(p["palace"]["C_sigma_fF"], 75.189, 3)
    @test sg_d(abs(p["palace"]["beta"]), 0.04399, 5) && sg_d(p["ratio_analytic_over_palace"], 1.3104, 4)
    @test round(100 * (p["ratio_analytic_over_palace"] - 1)) == 31
    @test g["params"]["Wp"] == 456 && g["params"]["lc"] == 87 && g["params"]["CJ_fF"] == 6.77
    # CPW: Palace C′ vs conformal mapping on 500 µm Si
    @test sg_d(SQC.cpw(10e-6, 6e-6, 11.45; h = 500e-6).Cl * 1e12, 163.49, 2)
    C = g["cpw"]["runs"]
    for (k, v) in (("h1.5_p2", 168.04), ("h0.75_p2", 165.95), ("h1.5_p3", 165.68), ("h0.75_p3", 164.69))
        @test sg_d(C[k]["Cl_pF_per_m"], v, 2)
    end
    @test C["h1.5_p2"]["Cl_pF_per_m"] > C["h0.75_p2"]["Cl_pF_per_m"] > C["h0.75_p3"]["Cl_pF_per_m"] > 163.49  # from above
    @test sg_says("job 20261218-000151-a145ff") && sg_says("199 s")
end

@testset "chapter 06: two qubits (step 7)" begin
    q = SG_D["qubit"]
    c = POST("/api/sqc/coupling", Dict("mode" => "direct", "f1_GHz" => 5.0, "f2_GHz" => 5.2, "a1_MHz" => q["alpha_MHz"],
                                       "a2_MHz" => q["alpha_MHz"], "Cc_fF" => 0.3, "C1_fF" => q["C_sigma_fF"], "C2_fF" => q["C_sigma_fF"]))
    @test sg_d(c["J_MHz"], 10.209, 3) && sg_d(c["t_cz_ns"], 34.63, 2) && sg_d(c["t_iswap_ns"], 24.49, 2)
    @test sg_d(c["zz_kHz"] / 1e3, 2.59, 2) && sg_d(c["zz_exact_kHz"] / 1e3, 2.532, 3)
    b = POST("/api/sqc/coupling", Dict("mode" => "bus", "f1_GHz" => 5.0, "f2_GHz" => 5.2, "a1_MHz" => q["alpha_MHz"],
                                       "a2_MHz" => q["alpha_MHz"], "g1_MHz" => 60, "g2_MHz" => 60, "fr_GHz" => 7.0))
    @test sg_d(b["J_MHz"], -1.9, 3) && sg_d(b["zz_kHz"], 89.7, 1) && sg_d(b["zz_exact_kHz"], 89.63, 2)
end

@testset "chapter 06: QASM → transmon (step 8)" begin
    base = Dict("example" => "ghz3", "J_MHz" => 10, "T1_us" => 100, "T2_us" => 100, "t1q_ns" => 25, "alpha_MHz" => -296,
                "Delta_MHz" => 200, "Omega_MHz" => 50, "t_ro_ns" => 500, "readout_error" => 0.01)
    for (nat, t2, dur, F, Fg, n2) in (("cz", 35.355, 195.71, 0.9671, 0.99783, 2), ("iswap", 25.0, 375.0, 0.9642, 0.99568, 4),
                                      ("cr", 32.432, 239.86, 0.9664, 0.9973, 2))
        Q = POST("/api/sqc/qasm", merge(base, Dict("native" => nat)))
        @test sg_d(Q["t2q_ns"], t2, 3) && sg_d(Q["duration_ns"], dur, 2)
        @test sg_d(Q["fidelity"], F, 4) && sg_d(Q["fidelity_gates"], Fg, length(string(Fg)) - 2)
        @test Q["counts"]["native_2q"] == n2 && Q["n_qubits"] == 3
        @test sg_d(Q["fidelity_readout"], 0.9703, 4) && Q["Tphi_us"] ≈ 200
    end
end

@testset "chapter 06: images and links" begin
    for m in eachmatch(r"\]\(img/([^)]+)\)", SG_TEXT)
        @test isfile(joinpath(GUI_ROOT, "static", "guide", "img", m[1]))
    end
    for m in eachmatch(r"\]\(#/sqc\?tab=([a-z]+)\)", SG_TEXT)
        @test m[1] in ("design", "junction", "transmon", "tunable", "readout", "pads", "coupling", "qasm")
    end
end
