# Vacuum QED page (server/vacuum_api.jl on src/vacuumqed.jl): analytic limits and the invariants it reports.
#   Brown–Maclay (PEC|PEC), Boyer (PEC|PMC = −7/8), Lifshitz → Brown–Maclay as ε → ∞, tangential NEC holds,
#   normal-direction T(k,k) = 4ρ < 0 for ideal plates (the expected, legitimate violation; information only).

const VSI = VQ.HBARC_J_UM4
bm_rho(a) = -π^2 / (720a^4) * VSI
bm_P(a) = -π^2 / (240a^4) * VSI

@testset "Brown–Maclay PEC | gap | PEC (a = 100 nm)" begin
    r = POST("/api/vacuum/profile", Dict("case" => "pec_pec", "nz" => 4, "a" => 0.1))
    @test all(abs.(r["rho"] ./ bm_rho(0.1) .- 1) .< 1e-6)
    @test all(abs.(r["P"] ./ bm_P(0.1) .- 1) .< 1e-6)
    @test isapprox(r["rho"][1], -4.3338; rtol = 1e-4)          # |ρ| = 4.33 J/m³
    @test isapprox(r["P"][1], -13.0013; rtol = 1e-4)           # |P| = 13.0 Pa
    @test r["check"]["kind"] == "Brown–Maclay" && r["check"]["rho_relerr"] < 1e-6 && r["check"]["P_relerr"] < 1e-6
    # P_xx = P_yy = −ρ (traceless, isotropic in the plane)
    @test all(isapprox.(r["P1"], .-r["rho"]; rtol = 1e-6))
    @testset "tangential NEC holds; normal-k T(k,k) = 4ρ < 0 (expected violation, not a test failure)" begin
        @test all(f -> f["nec_tangential"] && f["three_rho_P"] && f["dPdz"] && f["T0i"], r["flags"])
        @test all(r["Tkk_tan_min"] .>= -1e-9 * abs(bm_rho(0.1)))
        @test all(isapprox.(r["Tkk_normal_plus"], 4 .* r["rho"]; rtol = 1e-6))
        @test all(<(0), r["Tkk_normal_plus"])
        @test isapprox(r["Tkk_normal_plus"][1], -17.335; rtol = 1e-4)
        @test r["check"]["normal_Tkk_over_4rho"] < 1e-6
        @test all(f -> f["rho_nonneg"] == false, r["flags"])    # ρ < 0 in a gap: reported as returned, not required
    end
end

@testset "Brown–Maclay scaling a⁻⁴ (a = 50 nm, 1 µm)" begin
    for a in (0.05, 1.0)
        r = POST("/api/vacuum/profile", Dict("case" => "pec_pec", "nz" => 2, "a" => a))
        @test isapprox(r["rho"][1], bm_rho(a); rtol = 1e-6)
        @test isapprox(r["P"][1], bm_P(a); rtol = 1e-6)
    end
end

@testset "Boyer PEC | gap | PMC = −7/8 Brown–Maclay" begin
    r = POST("/api/vacuum/profile", Dict("case" => "pec_pmc", "nz" => 3, "a" => 0.1))
    @test isapprox(r["check"]["rho_ratio"], -7 / 8; atol = 1e-6)
    @test isapprox(r["check"]["P_ratio"], -7 / 8; atol = 1e-6)
    @test all(isapprox.(r["rho"] ./ bm_rho(0.1), -7 / 8; atol = 1e-6))
    @test all(f -> f["nec_tangential"], r["flags"])
end

@testset "Lifshitz → Brown–Maclay as ε → ∞ (nondispersive and plasma plates)" begin
    a = 0.1
    η(m) = VQ.casimir_pressure(VQ.Planar(VQ.Side(m), VQ.Side(m), a)) * VSI / bm_P(a)
    ηs = [η(VQ.nondispersive(e)) for e in (10.0, 1e3, 1e5, 1e7)]
    @test all(0 .< ηs .< 1)
    @test issorted(ηs)                                         # monotone toward the ideal conductor
    @test abs(ηs[end] - 1) < 1e-2                              # η(ε = 1e7) = 0.9948: slow ~ε^{-1/2} approach
    ηp = [η(VQ.plasma(wp)) for wp in (10.0, 1e3, 1e5)]         # ωp in µm⁻¹: ωp a = 1, 100, 1e4
    @test issorted(ηp) && abs(ηp[end] - 1) < 1e-3
    # the gap energy density converges only pointwise and slowly near imperfect plates (Sopova & Ford, PRD 66, 045026
    # (2002)); at mid-gap and ωp a = 1e4 it is within 2 % of Brown–Maclay
    ρp = VQ.vacuum_invariants(VQ.Planar(VQ.Side(VQ.plasma(1e5)), VQ.Side(VQ.plasma(1e5)), a), 0.5a).ρ * VSI
    @test isapprox(ρp, bm_rho(a); rtol = 2e-2)
end

@testset "Au | gap | Au and LN | gap | LN: invariants as returned" begin
    r = POST("/api/vacuum/profile", Dict("case" => "au_au", "nz" => 3))
    @test all(f -> f["nec_tangential"] && f["three_rho_P"] && f["dPdz"], r["flags"])
    @test all(r["P"] .< 0)                                      # attractive
    @test 0.3 < r["P"][1] / bm_P(0.1) < 0.6                     # Drude Au at 100 nm: η ≈ 0.44
    r = POST("/api/vacuum/profile", Dict("case" => "ln_ln", "nz" => 2))
    @test all(f -> f["nec_tangential"] && f["three_rho_P"], r["flags"])
end

@testset "pressure, pull-in and torque" begin
    r = POST("/api/vacuum/pressure", Dict("case" => "au_au", "n" => 5, "amin" => 0.1, "amax" => 1.0, "k_N_m" => 0.5, "area_um2" => 1e4, "g0_um" => 0.2))
    @test isapprox(r["eta"][end], 0.878; atol = 0.01)           # results/vacuumqed: Au|Au Drude η(1 µm) = 0.878
    p = r["pullin"]
    @test p["pullin_gap_um"] < p["critical_rest_gap_um"] && !p["collapses"]
    @test p["pullin_gap_um"] / p["critical_rest_gap_um"] ≈ 0.8 atol = 0.05  # ≈ 4/5 for a g⁻⁴-like law
    PEC = POST("/api/vacuum/pressure", Dict("case" => "pec_pec", "n" => 4, "amin" => 0.1, "amax" => 1.0))
    @test all(isapprox.(PEC["eta"], 1; rtol = 1e-6))
    if tier_on(:full)
        t = POST("/api/vacuum/torque", Dict("a" => 0.1, "n_angles" => 5))
        @test isapprox(abs(t["torque45"]), 2.4e-11; rtol = 0.05)  # results/vacuumqed/torque.txt
        @test t["fit_resid"] < 1e-2
    end
end

@testset "bad input is a 4xx" begin
    @test status_of(() -> POST("/api/vacuum/profile", Dict())) == 400
    @test status_of(() -> POST("/api/vacuum/profile", Dict("case" => "nope"))) == 400
    @test status_of(() -> POST("/api/vacuum/profile", Dict("geometry" => Dict("lower" => Dict("back" => "unobtainium"))))) == 400
    @test status_of(() -> POST("/api/vacuum/profile", Dict("geometry" => Dict("lower" => Dict("layers" => [Dict("m" => "SiO2")]))))) == 400
    @test status_of(() -> POST("/api/vacuum/profile", Dict("case" => "pec_pec", "a" => -1))) == 400
    @test status_of(() -> POST("/api/vacuum/pressure", Dict("structure" => nothing, "upper" => "none"))) == 400
    @test status_of(() -> POST("/api/vacuum/torque", Dict())) == 400
end
