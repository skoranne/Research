# Superconducting-qubit page (server/sqc_api.jl over src/sqc.jl): routes against analytic / exact references, the
# design chain, diagnostics that must fire, invalid input (4xx), the QASM → transmon estimate against a hand count,
# and (remote tier) the Palace electrostatic job against conformal mapping and the guide's measured matrix.

const SQ_T = SQC

# Mathieu characteristic values at q = 25 (scipy.special.mathieu_a / _b, scipy 1.9.1; a0 agrees with A&S Table 20.1):
# ng = 0 → (a0, b2, a2, b4), ng = 1/2 → (b1, a1, b3, a3); EJ/EC = 2q = 50.
const SQ_MATHIEU_Q25 = ([-40.25677954656679, -21.314860622249853, -3.5221647271582945, 12.986489952742462],
                        [-40.25677898468416, -21.314899690665726, -3.520941526621369, 12.964079444326467])

@testset "transmon route: Mathieu values, phase grid, convergence, asymptotics" begin
    for (ng, ref) in ((0.0, SQ_MATHIEU_Q25[1]), (0.5, SQ_MATHIEU_Q25[2]))
        r = POST("/api/sqc/transmon", Dict("EJ_GHz" => 50.0, "EC_GHz" => 1.0, "ng" => ng))
        @test maximum(abs.(r["levels_GHz"][1:4] .- ref)) < 1e-9
        @test r["mathieu"]["max_diff_GHz"] < 1e-9
        @test r["phase"]["max_diff_GHz"] < 1e-5
    end
    r = POST("/api/sqc/transmon", Dict("EJ_GHz" => 13.44, "EC_GHz" => 0.2585, "ng" => 0.0))
    @test r["f01_GHz"] ≈ r["levels_GHz"][2] - r["levels_GHz"][1]
    @test r["alpha_MHz"] ≈ 1e3 * (r["levels_GHz"][3] - 2r["levels_GHz"][2] + r["levels_GHz"][1])
    @test abs(r["f01_GHz"] - r["f01_asym_GHz"]) < 0.1 && abs(r["alpha_MHz"] / r["alpha_asym_MHz"] - 1) < 0.2
    @test r["f01_dispersion_kHz"] ≈ r["dispersion_kHz"][2] - r["dispersion_kHz"][1]
    @test sign(r["dispersion_kHz"][1]) == sign(r["koch_dispersion_kHz"][1]) == 1
    @test sign(r["dispersion_kHz"][2]) == sign(r["koch_dispersion_kHz"][2]) == -1
    errs = [c["err_GHz"] for c in r["convergence"]]
    @test errs[1] > 1e-3 && errs[end] < 1e-12
    # the ground state sits in the cos φ well: ⟨cos φ⟩ = −∂E0/∂EJ (Hellmann–Feynman on the charge basis)
    d = 1e-5
    hf = -(SQ_T.levels(13.44 + d, 0.2585; nlev = 1)[1] - SQ_T.levels(13.44 - d, 0.2585; nlev = 1)[1]) / (2d)
    @test abs(r["phase"]["cos_expect"] - hf) < 1e-3
    ph = r["phase"]; p0 = ph["prob"][1]
    @test abs(ph["phi"][argmax(p0)]) < 0.05
    # ng symmetry and periodicity through the route
    a = POST("/api/sqc/transmon", Dict("EJ_GHz" => 3.0, "EC_GHz" => 1.0, "ng" => 0.3))["levels_GHz"]
    b = POST("/api/sqc/transmon", Dict("EJ_GHz" => 3.0, "EC_GHz" => 1.0, "ng" => -0.3))["levels_GHz"]
    c = POST("/api/sqc/transmon", Dict("EJ_GHz" => 3.0, "EC_GHz" => 1.0, "ng" => 1.3))["levels_GHz"]
    @test maximum(abs.(a .- b)) < 1e-11 && maximum(abs.(a .- c)) < 1e-11
    # Cooper-pair box: ⟨n⟩ follows the sign of ng
    @test SQ_T.n_matrix(0.1, 1.0; ng = 0.7, nlev = 2)[1, 1] > 0.95
    @test SQ_T.n_matrix(0.1, 1.0; ng = -0.7, nlev = 2)[1, 1] < -0.95
    # EC from the capacitance: 75 fF ↔ e²/2C = 258.27 MHz
    r = POST("/api/sqc/transmon", Dict("EJ_GHz" => 13.44, "C_fF" => 75.0))
    @test isapprox(r["EC_GHz"], 0.25827; atol = 1e-5)
end

@testset "junction route: Ambegaokar–Baratoff numbers, SQUID, diagnostics" begin
    j = POST("/api/sqc/junction", Dict("Tc" => 1.2, "T_K" => 0.0, "mode" => "EJ", "value" => 13.44, "Jc_uA_um2" => 0.2))
    @test isapprox(j["Delta0_ueV"], 182.4117; atol = 1e-3)
    @test isapprox(j["IcRn_uV"], 286.5316; atol = 1e-3)                    # πΔ/2e
    @test isapprox(j["Ic_nA"], 13.44 / 0.4966835; rtol = 1e-6)             # EJ/h = Ic/4πe: 1 nA ↔ 0.4966835 GHz
    @test j["Ic_nA"] * j["Rn_kOhm"] ≈ j["IcRn_uV"] rtol = 1e-12
    @test j["area_um2"] ≈ j["Ic_nA"] * 1e-3 / 0.2
    @test isapprox(j["LJ_nH"] * j["Ic_nA"], 329.106; rtol = 1e-5)         # Φ0/2π in nH·nA
    @test j["ab_curve"]["IcRn_norm"][1] ≈ 1 && j["ab_curve"]["IcRn_norm"][end] < 0.2
    @test isempty(j["warnings"])
    s = j["squid"]; i0 = argmin(abs.(s["phi"])); ih = argmin(abs.(s["phi"] .- 0.5))
    @test s["EJ_norm"][i0] ≈ 1 && s["EJ_norm"][ih] < 1e-12                 # symmetric SQUID (d = 0) vanishes at Φ0/2
    jr = POST("/api/sqc/junction", Dict("mode" => "Rn", "value" => j["Rn_kOhm"] * 1e3))
    @test jr["EJ_GHz"] ≈ 13.44 rtol = 1e-10
    @test any(occursin("0.3 Tc", w) for w in POST("/api/sqc/junction", Dict("T_K" => 0.5))["warnings"])
    @test any(occursin("hard to fabricate", w) for w in POST("/api/sqc/junction", Dict("Jc_uA_um2" => 100))["warnings"])
end

@testset "readout route: CPW, resonator, g, χ against exact JC, Purcell, diagnostics" begin
    r = POST("/api/sqc/readout", Dict("EJ_GHz" => 13.444118923139332, "EC_GHz" => 0.2585407485219102, "fr_GHz" => 7.0, "g_MHz" => 60,
                                      "w_um" => 10, "s_um" => 6, "substrate" => "Si"))
    @test r["eeff"] ≈ (11.45 + 1) / 2
    @test 50.5 < r["Z0_Ohm"] < 51.5
    @test isapprox(r["length_mm"], 4.2913; atol = 1e-3)
    @test 1 / (2π * sqrt(r["Lr_nH"] * 1e-9 * r["Cr_fF"] * 1e-15)) / 1e9 ≈ 7.0 rtol = 1e-10
    @test abs(r["chi_MHz"] / r["chi_exact_MHz"] - 1) < 0.01               # Koch 3.8 vs exact, (g/Δ)² corrections
    @test r["chi_MHz"] < 0                                                 # qubit below the resonator
    @test r["kappa_auto"] && r["kappa_MHz"] ≈ 2abs(r["chi_MHz"])
    @test r["T1_purcell_us"] ≈ (r["Delta_GHz"] / (r["g_MHz"] / 1e3))^2 / (2π * r["kappa_MHz"] * 1e6) * 1e6 rtol = 1e-10
    @test r["Cg_fF"] ≈ r["beta"] * r["C_sigma_fF"]
    # β → g → β round trip
    rb = POST("/api/sqc/readout", Dict("EJ_GHz" => 13.444118923139332, "EC_GHz" => 0.2585407485219102, "beta" => r["beta"]))
    @test rb["g_MHz"] ≈ 60 rtol = 1e-10
    # g = 2βeV⁰rms⟨0|n|1⟩/h by hand (CODATA e, h; ⟨0|n|1⟩ from the transmon route): the round trip alone cannot see
    # a constant factor in g, because β is solved from g with the same formula
    n01 = POST("/api/sqc/transmon", Dict("EJ_GHz" => 13.444118923139332, "EC_GHz" => 0.2585407485219102))["n01"]
    @test 2 * 0.05 * 1.602176634e-19 * r["Vrms0_uV"] * 1e-6 * n01 / 6.62607015e-34 / 1e6 ≈
          POST("/api/sqc/readout", Dict("EJ_GHz" => 13.444118923139332, "EC_GHz" => 0.2585407485219102, "beta" => 0.05))["g_MHz"] rtol = 1e-9
    @test round(r["Vrms0_uV"]; digits = 4) == 2.5711          # √(ħωr/2Cr) at 7 GHz, Cr = 350.81 fF
    @test any(occursin("dispersive regime", w) for w in POST("/api/sqc/readout", Dict("g_MHz" => 400))["warnings"])
    @test any(occursin("Purcell", w) for w in POST("/api/sqc/readout", Dict("kappa_MHz" => 5))["warnings"])
    sa = POST("/api/sqc/readout", Dict("substrate" => "sapphire"))
    @test sa["eeff"] ≈ (sqrt(9.3 * 11.5) + 1) / 2
end

@testset "pads route: coplanar estimate, Maxwell matrix → CΣ and β, target width" begin
    p = POST("/api/sqc/pads", Dict("Lp_um" => 100, "Wp_um" => 450, "s_um" => 30, "gp_um" => 30, "wc_um" => 30, "lc_um" => 85, "sc_um" => 30,
                                   "CJ_fF" => 6.77, "target_CS_fF" => 74.92))
    a = p["analytic"]
    M = reduce(hcat, a["Cm_fF"])
    @test M ≈ M'                                                            # symmetric
    @test all(M[i, i] > 0 for i in 1:3) && all(M[i, j] <= 0 for i in 1:3, j in 1:3 if i != j)
    @test a["C_sigma_fF"] > 74.92                                          # estimate is above target at this width ...
    @test p["Wp_for_target_um"] < 450                                      # ... so the target width is smaller
    q = POST("/api/sqc/pads", Dict("Lp_um" => 100, "Wp_um" => p["Wp_for_target_um"], "s_um" => 30, "gp_um" => 30, "wc_um" => 30,
                                   "lc_um" => 85, "sc_um" => 30, "CJ_fF" => 6.77))
    @test q["analytic"]["C_sigma_fF"] ≈ 74.92 rtol = 1e-6
    # a symmetric coupler does not couple to the qubit; grounded-pad limit gives β = Cg/CΣ
    s = POST("/api/sqc/pads", Dict("Cm_fF" => [[80, -30, -5], [-30, 80, -5], [-5, -5, 40]], "CJ_fF" => 0))
    @test abs(s["palace"]["beta"]) < 1e-12 && s["palace"]["C_sigma_fF"] ≈ 55
    g = POST("/api/sqc/pads", Dict("Cm_fF" => [[73, -40, -3], [-40, 1e6, 0], [-3, 0, 13]], "CJ_fF" => 5))
    @test g["palace"]["beta"] ≈ 3 / 78 rtol = 1e-4
    @test g["palace"]["C_sigma_fF"] ≈ 78 rtol = 1e-4
end

@testset "coupling route: J, ZZ vs exact, gate times, diagnostics" begin
    c = POST("/api/sqc/coupling", Dict("mode" => "direct", "f1_GHz" => 5.0, "f2_GHz" => 5.2, "a1_MHz" => -296, "a2_MHz" => -296,
                                       "Cc_fF" => 0.1, "C1_fF" => 74.92, "C2_fF" => 74.92))
    @test c["J_MHz"] ≈ 0.1 / (2 * 74.92) * sqrt(5.0 * 5.2) * 1e3
    @test abs(c["J_matrix_element_MHz"] / c["J_MHz"] - 1) < 0.02
    @test abs(c["zz_kHz"] / c["zz_exact_kHz"] - 1) < 0.02
    @test c["t_cz_ns"] ≈ 1 / (2sqrt(2) * c["J_MHz"] * 1e6) * 1e9
    @test c["t_iswap_ns"] ≈ 1 / (4 * c["J_MHz"] * 1e6) * 1e9
    b = POST("/api/sqc/coupling", Dict("mode" => "bus", "g1_MHz" => 60, "g2_MHz" => 60, "fr_GHz" => 7.0, "f1_GHz" => 5.0, "f2_GHz" => 5.2))
    @test b["J_MHz"] ≈ 0.06^2 / 2 * (1 / -2.0 + 1 / -1.8) * 1e3
    @test abs(b["zz_kHz"] / b["zz_exact_kHz"] - 1) < 0.01
    near = POST("/api/sqc/coupling", Dict("f1_GHz" => 5.0, "f2_GHz" => 4.7, "a1_MHz" => -300, "Cc_fF" => 1))
    @test any(occursin("resonance", w) for w in near["warnings"])
end

@testset "QASM → transmon: hand count of the Bell circuit" begin
    T1 = 100e-6; T2 = 80e-6; t1 = 25e-9; J = 10e6
    Tφ = 1 / (1 / T2 - 1 / (2T1))
    e1(t) = t / 3 * (1 / T1 + 1 / Tφ)                       # one qubit: 2/3 · (t/2)(1/T1 + 1/Tφ)
    e2(t) = 4 / 5 * t * (1 / T1 + 1 / Tφ)                   # two qubits: 4/5 · 2 · (t/2)(…)
    tcz = 1 / (2sqrt(2) * J)
    r = POST("/api/sqc/qasm", Dict("example" => "bell", "native" => "cz", "J_MHz" => 10, "T1_us" => 100, "T2_us" => 80, "t1q_ns" => 25,
                                   "readout_error" => 0.02))
    @test r["counts"]["native_2q"] == 1 && r["counts"]["pulses_1q"] == 3 && r["counts"]["measurements"] == 2
    @test r["t2q_ns"] ≈ tcz * 1e9
    # h on q0 (25 ns), then cx = CZ + 2 pulses (both qubits busy): total 25 + t_cz + 50 ns; q1 idles 25 ns
    @test r["duration_ns"] ≈ (t1 + tcz + 2t1) * 1e9
    @test r["error_gates"] ≈ e1(t1) + e2(tcz + 2t1) rtol = 1e-10
    @test r["error_idle"] ≈ e1(t1) rtol = 1e-10
    @test r["fidelity"] ≈ exp(-(e1(t1) + e2(tcz + 2t1))) * exp(-e1(t1)) * 0.98^2 rtol = 1e-10
    i = POST("/api/sqc/qasm", Dict("example" => "bell", "native" => "iswap", "J_MHz" => 10))
    @test i["counts"]["native_2q"] == 2 && i["t2q_ns"] ≈ 25.0
    q = POST("/api/sqc/qasm", Dict("qasm" => "OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[1];\nt q[0];\nrz(0.3) q[0];\nh q[0];\n"))
    @test q["counts"]["virtual_z"] == 2 && q["counts"]["pulses_1q"] == 1 && q["duration_ns"] ≈ 25
    @test any(occursin("leakage", w) for w in POST("/api/sqc/qasm", Dict("example" => "bell", "t1q_ns" => 3))["warnings"])
end

@testset "design route: the guide's chain is self-consistent" begin
    d = POST("/api/sqc/design", Dict("f01_GHz" => 5.0, "ratio" => 52, "fr_GHz" => 7.0, "g_MHz" => 60, "Jc_uA_um2" => 0.2))
    q = d["qubit"]
    @test q["f01_GHz"] ≈ 5.0 rtol = 1e-10
    @test q["ratio"] ≈ 52 rtol = 1e-10
    @test abs(q["f01_dispersion_kHz"]) < 10
    @test -300 < q["alpha_MHz"] < -200
    @test q["C_sigma_fF"] ≈ SQ_T.c_from_ec(q["EC_GHz"]) * 1e15
    @test d["junction"]["area_um2"] ≈ d["junction"]["Ic_nA"] * 1e-3 / 0.2
    @test d["tunable"]["f_max_GHz"] ≈ 5.5 rtol = 1e-9
    @test d["tunable"]["EJ1_GHz"] + d["tunable"]["EJ2_GHz"] ≈ d["tunable"]["EJsum_GHz"]
    @test d["coherence"]["T1_total_us"] < min(100, d["readout"]["T1_purcell_us"])
    @test d["pads_target"]["C_geom_fF"] ≈ q["C_sigma_fF"] - d["junction"]["CJ_fF"]
end

@testset "sqc: invalid input is 4xx, never 500" begin
    st(p, b) = status_of(() -> POST(p, b))
    @test st("/api/sqc/transmon", Dict("EC_GHz" => 0)) == 400
    @test st("/api/sqc/transmon", Dict("EC_GHz" => -1)) == 400
    @test st("/api/sqc/transmon", Dict("EJ_GHz" => -3)) == 400
    @test st("/api/sqc/transmon", Dict("N" => 1)) == 400
    @test st("/api/sqc/transmon", Dict("EJ_GHz" => 1e4, "EC_GHz" => 1e-3)) == 400       # EJ/EC beyond range
    @test st("/api/sqc/transmon", Dict("C_fF" => -5)) == 400
    @test st("/api/sqc/junction", Dict("T_K" => 2.0, "Tc" => 1.2)) == 400                # above Tc: no gap
    @test st("/api/sqc/junction", Dict("mode" => "Q")) == 400
    @test st("/api/sqc/junction", Dict("value" => -1)) == 400
    @test st("/api/sqc/junction", Dict("d" => 2)) == 400
    @test st("/api/sqc/readout", Dict("w_um" => 0)) == 400
    @test st("/api/sqc/readout", Dict("substrate" => "diamond")) == 400
    @test st("/api/sqc/readout", Dict("substrate" => "custom", "eps_r" => 0.5)) == 400
    @test st("/api/sqc/pads", Dict("Lp_um" => 0)) == 400
    @test st("/api/sqc/pads", Dict("Cm_fF" => [[1, 2], [3]])) == 400
    @test st("/api/sqc/pads", Dict("Cm_fF" => [[1, 2], [3, 1]])) == 400                  # not symmetric
    @test st("/api/sqc/pads", Dict("Cm_fF" => [[1, -2], [-2, 1]])) == 400                # not positive definite
    @test st("/api/sqc/pads", Dict("Cm_fF" => "x")) == 400
    @test st("/api/sqc/coupling", Dict("mode" => "magic")) == 400
    @test st("/api/sqc/coupling", Dict("mode" => "bus", "fr_GHz" => 5.0)) == 400          # degenerate with qubit 1
    @test st("/api/sqc/coupling", Dict("a1_MHz" => 100)) == 400                         # positive anharmonicity
    @test st("/api/sqc/design", Dict("f01_GHz" => -5)) == 400
    @test st("/api/sqc/tunable", Dict("d" => 3)) == 400
    @test st("/api/sqc/qasm", Dict()) == 400
    @test st("/api/sqc/qasm", Dict("example" => "../serve")) == 400
    @test st("/api/sqc/qasm", Dict("example" => "nonexistent")) == 404
    @test st("/api/sqc/qasm", Dict("example" => "bell", "native" => "swap")) == 400
    @test st("/api/sqc/qasm", Dict("example" => "bell", "T1_us" => 10, "T2_us" => 50)) == 400
    @test st("/api/sqc/qasm", Dict("qasm" => "OPENQASM 2.0; qreg q[1]; foo q[0];")) == 400
end

@testset "sqc_palace solver: registered, runner parses, reads its parameters" begin
    @test haskey(SOLVERS, "sqc_palace")
    sv = SOLVERS["sqc_palace"]
    f = joinpath(GUI_ROOT, "jobs", sv["script"])
    @test isfile(f) && sv["nodes"] == ["spark"] && sv["applies"] == ["sqc"]
    src = read(f, String)
    @test success(`python3 -c "import ast,sys; ast.parse(open(sys.argv[1]).read())" $(f)`)
    for p in sv["params"]
        @test occursin("\"$(p["k"])\"", src)
    end
    @test occursin("\"Electrostatic\"", src) && occursin("terminal-C.csv", src)
end

# ------------------------------------------------------------------ remote: Palace on 10.0.0.102 via spark
# measured 2026-12-17 (see the guide, 06_transmon.md): CPW C′ at h_min 1.5 µm, order 3: 165.68 pF/m vs conformal 163.49
# (+1.3 %, converging from above); transmon geometry of the guide at h_min 4 µm, order 2: SQ_PALACE_REF below.
if tier_on(:remote)
    function sq_wait(id; timeout = 3600)
        t0 = time()
        while time() - t0 < timeout
            r = GET("/api/job"; id = id)
            r["status"]["state"] in ("done", "failed", "cancelled") && return r
            sleep(10)
        end
        GET("/api/job"; id = id)
    end
    @testset "remote: Palace CPW capacitance vs conformal mapping" begin
        j = POST("/api/jobs", Dict("solver" => "sqc_palace", "node" => "spark", "structure" => Dict(),
                                   "params" => Dict("geometry" => "cpw", "w_cpw" => 10, "s_cpw" => 6, "L1" => 300, "L2" => 600,
                                                    "h_min" => 1.5, "order" => 3, "np" => 24, "margin" => 300, "wait_min" => 45)))
        r = sq_wait(j["jobs"][1]["id"])
        @test r["status"]["state"] == "done"
        if r["status"]["state"] == "done"
            Cl = r["result"]["metrics"]["Cl_pF_per_m"]
            ref = SQ_T.cpw(10e-6, 6e-6, 11.45; h = 500e-6).Cl * 1e12
            @test 0 < Cl / ref - 1 < 0.025                  # FEM energy capacitance converges from above
        end
    end
    @testset "remote: Palace transmon Maxwell matrix (the guide's geometry)" begin
        ref = JSON.parsefile(joinpath(GOLDEN_DIR, "sqc_palace_final.json"))
        j = POST("/api/jobs", Dict("solver" => "sqc_palace", "node" => "spark", "structure" => Dict(),
                                   "params" => merge(ref["params"], Dict("wait_min" => 45))))
        r = sq_wait(j["jobs"][1]["id"])
        @test r["status"]["state"] == "done"
        if r["status"]["state"] == "done"
            m = r["result"]["metrics"]
            @test m["C_sigma_fF"] ≈ ref["coarse"]["C_sigma_fF"] rtol = 2e-3       # same mesh recipe → same answer
            @test abs(m["beta"]) ≈ abs(ref["coarse"]["beta"]) rtol = 5e-3
            p = POST("/api/sqc/pads", Dict("Cm_fF" => r["result"]["maxwell_fF"]["C"], "CJ_fF" => ref["params"]["CJ_fF"]))
            @test p["palace"]["C_sigma_fF"] ≈ m["C_sigma_fF"] rtol = 1e-9           # server and runner use the same formula
        end
    end
end
