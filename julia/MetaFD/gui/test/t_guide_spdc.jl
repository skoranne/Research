# Guide chapter 04_squeezed_light_spdc.md: replays the chapter's studio calls and checks every number it quotes, to the
# precision quoted. Fast tier: reference, squeezing budget, thermal limits, QEI, vacuum QED, QC CV block.
# Full tier: pair-rate spectrum (M = 20, ~1–2 min), JSA (~3 min), vacuum invariants of the unit cell (~1 min).

"The chapter's design card: SPDC-best dimer, lossless, exact period of results/ln_design."
gs_best() = JSON.parse(read(joinpath(GUI_ROOT, "static", "guide", "04_squeezed_light_spdc.md"), String) |>
                       t -> match(r"```studio-structure spdc\n(.*?)\n\s*```"s, t)[1])
"x rounded to n significant digits equals the quoted value q"
gs_q(x, q, n) = round(x; sigdigits = n) == q

@testset "chapter 04: the design card is the validated SPDC-best dimer" begin
    s = gs_best()
    @test s["pattern"]["type"] == "dimer_grating" && s["pattern"]["alpha"] == 0.10 && s["pattern"]["fill"] == 0.7
    @test s["pattern"]["period_um"][1] == 0.9124561076800916                 # Λ of results/ln_design (needed for the reference badge)
    @test s["layers"][1]["thickness_um"] == 0.3 && s["pattern"]["etch_um"] == 0.3
    @test s["loss_Q"] === nothing                                             # lossless, as the design study
end

@testset "chapter 04: reference numbers (results/ln_design)" begin
    r = GET("/api/spdc/reference")
    b = r["best"]
    @test gs_q(b["peak_density"], 1.86e7, 3) && gs_q(b["int_dl_normal"], 3.86e6, 3) && gs_q(b["pairs_NA03"], 3.6e3, 2)
    @test b["eta0_I"] == 3.58983e-9 && b["Q"] == 5650
    p = Dict(x["label"] => x for x in r["eta_presets"])
    @test any(x -> x["eta_I"] == 2.8e-11 && x["Q"] == 1477, values(p))     # loss-capped preset quoted in the chapter
end

const GS_SQ = Dict("eta_I" => 3.58983e-9, "w_um" => 30, "P_W" => 1, "eta_det" => 0.9, "Q" => 5650, "damage_GW_cm2" => 1, "pulse_ps" => 0)

@testset "chapter 04: collection numbers from results/ln_design/spdc_map.txt" begin
    t = read(joinpath(METAFD_ROOT, "results", "ln_design", "spdc_map.txt"), String)
    @test occursin("collection NA for 50% / 90% of the NA-0.3 rate: 0.025 / 0.081", t)
    @test occursin("NA 0.30 (circle): metasurface 3.5953e+03", t)          # ≈ 3.6e3 pairs/s/mW
end

@testset "chapter 04: squeezing budget at 1 W in a 30 µm waist" begin
    q = POST("/api/spdc/squeeze", GS_SQ)
    @test gs_q(q["I_W_cm2"], 3.54e4, 3)
    @test gs_q(q["r"], 0.0113, 3)
    @test round(q["squeezing_ideal_dB"]; digits = 3) == 0.098
    @test round(q["squeezing_obs_dB"]; digits = 3) == 0.088
    @test q["max_obs_dB"] ≈ 10.0
    @test gs_q(q["photon_lifetime_s"] * 1e12, 4.65, 3) && gs_q(q["bandwidth_nm"], 0.274, 3) && gs_q(q["min_pulse_s"] * 1e12, 13.9, 3)
    t = Dict(Int(x["dB"]) => x for x in q["targets"])
    @test gs_q(t[1]["I_ideal_W_cm2"], 3.69e6, 3) && round(t[1]["P_ideal_W"]) == 104 && round(t[1]["P_needed_W"]) == 133
    @test gs_q(t[3]["I_ideal_W_cm2"], 3.32e7, 3) && round(t[3]["P_ideal_W"]) == 940 && round(t[3]["P_needed_W"]) == 1285
    @test gs_q(t[10]["I_ideal_W_cm2"], 3.69e8, 3) && !t[10]["reachable"] && !t[10]["below_damage"]
    # thermal limits of the SPDC design (results/ln_phonon), w = 30 µm
    th(T0, A) = only(x for x in q["thermal_cw"] if x["key"] == "spdc" && x["T0"] == T0 && x["A"] == A)
    @test round(th(300.0, 1e-3)["Pmax_W"]; digits = 1) == 15.0 && round(th(300.0, 1e-3)["dB_ideal"]; digits = 2) == 0.38
    @test round(th(300.0, 1.13e-4)["Pmax_W"]) == 132 && round(th(300.0, 1.13e-4)["dB_ideal"]; digits = 2) == 1.13
    @test round(th(4.0, 1.13e-4)["Pmax_W"]) == 490 && round(th(4.0, 1.13e-4)["dB_ideal"]; digits = 2) == 2.17
    @test round(th(300.0, 0.5)["Pmax_W"] * 1e3) == 30 && round(th(300.0, 0.5)["dB_ideal"]; digits = 3) == 0.017
    pl = only(x for x in q["thermal_pulsed"] if x["design"] == "spdc" && x["T0"] == 300.0)
    @test pl["damage_limited"] && round(pl["dB_ideal"]; digits = 1) == 16.5 && round(pl["dB_obs"]; digits = 1) == 9.2
    @test gs_q(pl["E_max_J"], 2.51e-5, 3)
    # the loss-capped preset: 128x smaller η_I -> r smaller by √128
    q2 = POST("/api/spdc/squeeze", merge(GS_SQ, Dict("eta_I" => 2.8e-11, "Q" => 1477)))
    @test round(3.58983e-9 / 2.8e-11) == 128
    @test gs_q(q2["targets"][1]["P_ideal_W"], 1.34e4, 3)
end

@testset "chapter 04: QEI on the squeezed vacuum (r = 0.5, λ = 1.55 µm, V = 3.724 µm³)" begin
    q = POST("/api/spdc/qei", Dict("r" => 0.5, "lambda_um" => 1.55, "V_um3" => 3.724, "two_mode" => false, "lambda_s" => 1.5, "lambda_i" => 1.6))
    @test q["holds"]
    @test round(q["rho_min_pointwise"]; digits = 4) == -0.0109
    @test round(q["worst_ratio"]; digits = 4) == -0.0090
end

@testset "chapter 04: Vacuum QED Brown–Maclay check (a = 100 nm)" begin
    r = POST("/api/vacuum/profile", Dict("case" => "pec_pec", "nz" => 4, "a" => 0.1))
    @test round(r["rho"][1]; digits = 2) == -4.33 && round(r["P"][1]; digits = 2) == -13.00
    @test r["check"]["rho_relerr"] < 1e-9
end

@testset "chapter 04: Quantum computer CV/GKP block for GHZ-3" begin
    ex = only(e for e in GET("/api/qc/examples")["examples"] if e["name"] == "ghz3")
    r = POST("/api/qc/compile", Dict("qasm" => ex["qasm"], "name" => "ghz3", "cz_kind" => "auto", "M" => 0))
    cv = r["cv"]
    @test cv["cluster_nodes"] == 21 && cv["modes_time_domain"] == 84 && cv["depth"] == 3
    @test round(cv["dB_at_inputs"]; digits = 3) == 0.098
    @test round(cv["dB_thermal_cw"]; digits = 2) == 0.73 && round(cv["dB_reachable_ideal"]; digits = 1) == 16.5
    @test cv["dB_observed_ceiling"] ≈ 10.0
    th = Dict(t["dB"] => t for t in cv["thresholds"])
    @test th[10.5]["reachable_ideal"] && !th[10.5]["reachable_observed"]
    @test !th[20.5]["reachable_ideal"]
    @test gs_q(r["rates"]["seconds_per_event"], 4.66e4, 3)
end

if tier_on(:full)
    @testset "chapter 04: pair-rate spectrum of the design card (M = 20)" begin
        r = POST("/api/spdc/spectrum", Dict("structure" => gs_best(), "M" => 20, "lo" => 1.5, "hi" => 1.6, "n" => 41))
        @test gs_q(r["degenerate"]["rate"], 1.86e7, 3)
        @test round(r["reference"]["ratio"]; digits = 4) == 1.0000
        @test gs_q(r["degenerate"]["eta0_I_cm2_W"], 3.59e-9, 3)
        @test gs_q(r["int_dl"], 3.86e6, 3)
        @test gs_q(r["film_degenerate"], 0.0822, 3) && gs_q(r["enhancement"], 2.27e8, 3)
        @test r["peak_lambda"] ≈ 1.55
        @test round(r["Q"]; sigdigits = 3) == 5610 && round(r["Q_line"]; sigdigits = 3) == 8720   # mode Q vs pair-rate line Q
        @test round(100 * abs(r["Q"] / 5650 - 1); digits = 1) == 0.7
    end
    @testset "chapter 04: JSA with a 0.1 nm pump" begin
        r = POST("/api/spdc/jsa", Dict("structure" => gs_best(), "M" => 20, "span_nm" => 2, "n" => 25, "pump_fwhm_nm" => 0.1))
        @test round(r["K"]; digits = 2) == 1.17 && round(r["purity"]; digits = 3) == 0.855
        @test round(r["schmidt"][1]; digits = 3) == 0.923
    end
    @testset "chapter 04: vacuum invariants above the unit cell" begin
        r = POST("/api/invariants/cell", Dict("structure" => gs_best(), "orders" => 2, "zs" => [0.05, 0.1, 0.2], "quad" => "fast", "ln_model" => "zelmon"))
        @test r["all_pass"]
        @test round(r["rows"][1]["rho"]; digits = 2) == 2.92 && round(r["decay"]["slope"]; digits = 2) == -3.47
        @test all(x -> x["qei_ok"] && x["tangential_ok"] && x["three_rho_ok"], r["rows"])
    end
end
