# Solver-invariants page (server/invariants_api.jl): property tests on random passive stacks (fixed seed) and negative
# tests: each diagnostic must fire on a deliberately broken input (gain pole, non-interlaced TO/LO, missing vacuum
# subtraction, sign-flipped stress tensor).
using Random

const ISI = VQ.HBARC_J_UM4
inv_ok(c) = c["tangential_ok"] && c["three_rho_ok"] && c["qei_ok"] && c["traceless_ok"]

@testset "default structure (planar volume-average, VacuumQED): 3ρ ≥ P, tangential NEC, flags as returned" begin
    # the true unit-cell (VacuumCell RCWA) scan of the same structure is in the full tier: its first call compiles ~3 min
    r = POST("/api/vacuum/profile", Dict("structure" => nothing, "upper" => "none", "nz" => 4, "zmin" => 0.05, "zmax" => 0.4))
    @test all(f -> f["nec_tangential"] && f["three_rho_P"] && f["dPdz"] && f["T0i"] && f["rho_nonneg"], r["flags"])
    @test all(r["three_rho_minus_P"] .>= 0) && all(r["Tkk_tan_min"] .>= 0)
    @test inv_decay_check(r["z"], r["rho"])["decays"]
    @test any(n -> occursin("volume-average", n), r["notes"])
end

@testset "random passive planar stacks (seed 20261217): tangential NEC, 3ρ ≥ P, QEI, traceless" begin
    rng = MersenneTwister(20261217)
    lorentz(f, w0, γ) = VQ.Iso(ξ -> 1 + f * w0^2 / (w0^2 + ξ^2 + γ * ξ), "Lorentz")
    function randmat()
        k = rand(rng, 1:6)
        k == 1 ? VQ.nondispersive(1 + 15rand(rng)) : k == 2 ? VQ.plasma(5 + 60rand(rng)) :
        k == 3 ? lorentz(10rand(rng), 2 + 20rand(rng), 3rand(rng)) : k == 4 ? VQ.Iso(VQ.sio2_eps, "SiO2") :
        k == 5 ? VQ.Iso(VQ.si_eps, "Si") : VQ.au_drude()
    end
    randside() = VQ.Side(Tuple{VQ.Medium,Float64}[(randmat(), 0.01 + 0.2rand(rng)) for _ in 1:rand(rng, 0:2)], randmat())
    cases = map(1:20) do k
        if isodd(k)
            g = VQ.Planar(randside()); z = 0.02 + 0.3rand(rng); (g, z, Inf)
        else
            a = 0.05 + 0.4rand(rng); g = VQ.Planar(randside(), randside(), a); z = a * (0.15 + 0.7rand(rng)); (g, z, a)
        end
    end
    res = Vector{Any}(undef, length(cases))
    Threads.@threads for k in eachindex(cases)
        g, z, a = cases[k]
        res[k] = VQ.vacuum_invariants(g, z; quad = VQ.Quad(h = 0.1, tmax = 3.4))   # the GUI "fast" quadrature
    end
    for (k, (g, z, a)) in enumerate(cases)
        v = res[k]
        @test v.flags.nec_tangential
        @test v.flags.three_rho_P
        @test v.flags.dPdz
        c = inv_checks(v.Tmunu .* ISI, z; L = 2min(z, a - z))
        @test inv_ok(c)
    end
end

@testset "permittivity audit: corrected LN passes, broken fits are flagged" begin
    good = VC.check_material(VC.Uniaxial(inv_ln_model(:o), inv_ln_model(:e), [0.0, 1, 0]))
    @test good.ok
    leg = VC.check_material(VC.Isotropic(inv_ln_model(:e; phonons = :legacy)))   # VQ.LN_PH_LEGACY
    @test !leg.ok
    @test any(s -> occursin("negative oscillator strength", s) && occursin("331", s) && occursin("-0.195", s), leg.issues)
    gain = VC.check_material(VC.Isotropic(VC.DrudeLorentz(εinf = 2.0, f = [1.0, -0.5], ω0 = [VQ.cm2k(250), VQ.cm2k(600)], γ = [VQ.cm2k(20), VQ.cm2k(30)])))
    @test !gain.ok
    @test gain.passive_real < 0
    @test any(s -> occursin("gain", s), gain.issues)
    acausal = VC.check_material(VC.Isotropic(VC.DrudeLorentz(εinf = 2.0, f = [1.0], ω0 = [VQ.cm2k(400)], γ = [-VQ.cm2k(20)])))
    @test !acausal.ok
    @test VC.check_material(VC.silica()).ok && VC.check_material(VC.gold_drude()).ok
end

@testset "vacuum_invariants: T(k,k) and flags are consistent with the returned T_μν" begin
    # recompute every null contraction and flag from Tmunu, so a wrong formula in src cannot hide behind
    # physically passing cases (all vacuum cases satisfy the tangential NEC)
    for g in (VQ.Planar(VQ.Side(VQ.au_drude())), VQ.Planar(VQ.Side(VQ.au_drude()), VQ.Side(VQ.au_drude()), 0.2))
        v = VQ.vacuum_invariants(g, 0.07)
        T = v.Tmunu
        want = [T[1, 1] + T[i, i] + s * 2T[1, i] for i in 2:3 for s in (-1, 1)]
        @test collect(v.Tkk) ≈ want rtol = 1e-12 atol = 1e-14 * v.scale
        @test v.flags.nec_tangential == (minimum(want) >= -1e-6 * v.scale)
        @test v.flags.three_rho_P == (3T[1, 1] - T[4, 4] >= -1e-6 * v.scale)
        @test v.three_rho_minus_P ≈ 3T[1, 1] - T[4, 4]
    end
end

@testset "vacuum-subtraction bug is flagged" begin
    # a correct isolated-surface profile decays; a leftover z-independent vacuum term does not
    g = VQ.Planar(VQ.Side(VQ.au_drude()))
    zs = [0.1, 0.2, 0.4]
    vs = [VQ.vacuum_invariants(g, z) for z in zs]
    ρ = [v.ρ * ISI for v in vs]
    @test inv_decay_check(zs, ρ)["decays"]
    ρ0 = 10 * maximum(abs, ρ)                                    # finite-cutoff Minkowski ρ that was not subtracted
    @test !inv_decay_check(zs, ρ .+ ρ0)["decays"]
    # un-subtracted ρ only (pressures subtracted): the trace check fires
    T = vs[1].Tmunu .* ISI
    @test inv_checks(T, zs[1])["traceless_ok"]
    Tb = copy(T); Tb[1, 1] += ρ0
    @test !inv_checks(Tb, zs[1])["traceless_ok"]
    # sign-flipped stress tensor (wrong overall sign of the scattered Green function): positivity checks fire
    c = inv_checks(-T, zs[1])
    @test !c["tangential_ok"] && !c["three_rho_ok"]
end

@testset "job invariants block format" begin
    j = GET("/api/invariants/jobs")
    @test haskey(j, "providers") && haskey(j, "format")
    @test status_of(() -> GET("/api/invariants/job"; id = "no-such-job")) == 404
    @test status_of(() -> GET("/api/invariants/job"; id = "../etc")) == 400
end

@testset "bad input is a 4xx" begin
    @test status_of(() -> POST("/api/invariants/cell", Dict())) == 400
    @test status_of(() -> POST("/api/invariants/cell", Dict("structure" => Dict()))) == 400
    @test status_of(() -> POST("/api/invariants/cell", Dict("structure" => nothing, "zs" => [-0.1]))) == 400
    @test status_of(() -> POST("/api/invariants/cell", Dict("structure" => nothing, "zs" => "abc"))) == 400
    @test status_of(() -> POST("/api/invariants/materials", Dict())) == 400
    @test status_of(() -> POST("/api/invariants/reference", Dict())) == 400
end

if tier_on(:full)
    @testset "default structure: cell-averaged 3ρ̄ ≥ P̄, tangential NEC, QEI, traceless (VacuumCell, ±1 order)" begin
        r = POST("/api/invariants/cell", Dict("structure" => nothing, "orders" => 1, "zs" => [0.1, 0.2]))
        @test r["lattice"] == "1D Λ=0.91659"
        for row in r["rows"]
            @test row["three_rho_minus_P"] >= 0
            @test inv_ok(row)
            @test row["rho"] > 0
        end
        @test r["decay"]["decays"] && r["all_pass"]
        @test all(p -> all(values(p["flags"])), r["planar"])
    end
    @testset "HADAMARD Si grating | gap | Au reference (±2 orders)" begin
        r = POST("/api/invariants/reference", Dict("orders" => 2))
        @test isapprox(r["rho_03a"], 91.4621; rtol = 1e-5)
        @test isapprox(r["P"], -3.3598; rtol = 1e-4)
        @test all(inv_ok, r["rows"])
        @test isapprox(r["P_06a"], r["P"]; rtol = 1e-3)            # dP/dz = 0 across the gap
    end
    @testset "materials route: structure rows pass, every demo row is flagged" begin
        r = POST("/api/invariants/materials", Dict("structure" => nothing))
        @test all(x -> x["ok"], filter(x -> startswith(x["role"], "structure"), r["rows"]))
        demos = filter(x -> startswith(x["role"], "demo"), r["rows"])
        @test length(demos) == 5 && all(x -> !x["ok"], demos)
    end
    @testset "default structure ±2 orders, three heights" begin
        r = POST("/api/invariants/cell", Dict("structure" => nothing, "orders" => 2, "zs" => [0.05, 0.1, 0.2]))
        @test r["all_pass"] && r["decay"]["decays"]
    end
end
