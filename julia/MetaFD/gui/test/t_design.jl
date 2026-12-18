# Structure document -> RCWA conversion (jobs/lib/structure_rcwa.jl via server/design.jl) and the materials API.
# Analytic: Fresnel / Airy thin film (normal and oblique TE, isotropic and LiNbO3 o/e), energy conservation, χ2 tensor.
using LinearAlgebra

dsn_default() = JSON.parse(JSON.json(DEFAULT_STRUCTURE))
"Unpatterned 1-layer stack with constant-index media."
function dsn_film(n1, n2, n3, d; λ = 1.55, θ = 0.0, pol = "y")
    s = dsn_default()
    s["superstrate"] = Dict("n" => n1); s["substrate"] = Dict("n" => n3)
    s["layers"] = Any[Dict("material" => n2 isa Number ? Dict("n" => n2) : n2, "thickness_um" => d, "patterned" => false, "nonlinear" => false)]
    s["pattern"] = Dict("type" => "none", "period_um" => [1.0, 1.0]); s["loss_Q"] = nothing
    s["source"]["lambda_um"] = λ; s["source"]["theta_deg"] = θ; s["source"]["pol"] = pol
    s
end
function dsn_RT(s)
    m = SR.rcwa_model(s)
    sp = SP.pump_solution(m.S, m.o, m.λ, m.side, m.pol; θ = m.θ, φ = m.φ)
    R, T, _, _ = SR.order_flux(sp)
    R, T
end
"Closed-form TE (s) Airy film: R, T for incidence from n1 at angle θ."
function dsn_airy(n1, n2, n3, d, λ, θ)
    k0 = 2π / λ; kt = n1 * k0 * sin(θ)
    kz(n) = (q = sqrt(complex((n * k0)^2 - kt^2)); imag(q) < 0 ? -q : q)
    k1, k2, k3 = kz(n1), kz(n2), kz(n3)
    r12 = (k1 - k2) / (k1 + k2); r23 = (k2 - k3) / (k2 + k3); t12 = 2k1 / (k1 + k2); t23 = 2k2 / (k2 + k3)
    e = cis(2k2 * d)
    r = (r12 + r23 * e) / (1 + r12 * r23 * e); t = t12 * t23 * cis(k2 * d) / (1 + r12 * r23 * e)
    abs2(r), real(k3) / real(k1) * abs2(t)
end

@testset "Fresnel / Airy against RCWA (1e-10)" begin
    R, T = dsn_RT(dsn_film(1.0, 1.0, 1.5, 0.2))           # bare interface air | n = 1.5
    @test abs(R - 0.04) < 1e-10
    @test abs(T - 0.96) < 1e-10
    for (n2, d, λ) in ((2.2, 0.3, 1.55), (1.8, 0.77, 1.31), (3.4, 0.05, 2.0))
        R, T = dsn_RT(dsn_film(1.0, n2, 1.45, d; λ))
        Ra, Ta = dsn_airy(1.0, n2, 1.45, d, λ, 0.0)
        @test abs(R - Ra) < 1e-10
        @test abs(T - Ta) < 1e-10
        @test abs(R + T - 1) < 1e-10
    end
    # oblique TE (y = s for φ = 0)
    R, T = dsn_RT(dsn_film(1.0, 2.2, 1.45, 0.3; θ = 30.0))
    Ra, Ta = dsn_airy(1.0, 2.2, 1.45, 0.3, 1.55, deg2rad(30))
    @test abs(R - Ra) < 1e-10 && abs(T - Ta) < 1e-10
    # X-cut LiNbO3: y-pol sees n_e, x-pol sees n_o (c-axis along lab y)
    for (pol, ax) in (("y", :e), ("x", :o))
        R, T = dsn_RT(dsn_film(1.0, "LiNbO3", 1.45, 0.3; pol))
        Ra, Ta = dsn_airy(1.0, SP.n_ln(1.55, ax), 1.45, 0.3, 1.55, 0.0)
        @test abs(R - Ra) < 1e-10 && abs(T - Ta) < 1e-10
    end
end

@testset "R + T = 1 for lossless patterned stacks" begin
    s = dsn_default(); s["loss_Q"] = nothing
    for (typ, tweak) in (("dimer_grating", identity), ("grating", x -> (x["pattern"]["fill"] = 0.5; x)),
                         ("pillar_array", x -> (x["pattern"]["period_um"] = [0.9, 0.9]; x["pattern"]["w_um"] = 0.5; x["pattern"]["shape"] = "square"; x)))
        x = deepcopy(s); x["pattern"]["type"] = typ; x = tweak(x)
        for λ in (1.4, 1.55)
            x["source"]["lambda_um"] = λ
            R, T = dsn_RT(x)
            @test abs(R + T - 1) < 1e-8
        end
    end
    s["loss_Q"] = 2000                       # lossy LN: A > 0
    R, T = dsn_RT(s)
    @test 1 - R - T > 1e-3
end

@testset "geometry conversion" begin
    s = dsn_default()
    m = SR.rcwa_model(s)
    Λ = 0.91659; f = 0.7; α = 0.15
    @test m.dim == 1 && length(m.o) == 31 && length(m.S.layers) == 1
    b = m.S.layers[1].blocks
    @test length(b) == 2
    @test b[1].x2 - b[1].x1 ≈ f * Λ / 2 && (b[1].x1 + b[1].x2) / 2 ≈ Λ / 4
    @test b[2].x2 - b[2].x1 ≈ f * (1 - α) * Λ / 2 && (b[2].x1 + b[2].x2) / 2 ≈ 3Λ / 4
    @test all(x -> x.nl, b) && !m.S.layers[1].bg_nl
    # partial etch: patterned top + uniform residual film
    s2 = dsn_default(); s2["pattern"]["etch_um"] = 0.1
    m2 = SR.rcwa_model(s2)
    @test [L.d for L in m2.S.layers] ≈ [0.1, 0.2] && m2.S.layers[2].bg_nl && isempty(m2.S.layers[2].blocks)
    # staircased disk: area within 2 % of π r²
    s3 = dsn_default(); s3["pattern"] = Dict("type" => "nanodisk_array", "period_um" => [0.85, 0.85], "etch_um" => 0.3, "w_um" => 0.55)
    m3 = SR.rcwa_model(s3)
    A = sum((x.x2 - x.x1) * (x.y2 - x.y1) for x in m3.S.layers[1].blocks)
    @test abs(A / (π * 0.275^2) - 1) < 0.02
    @test m3.dim == 2 && m3.M == 3 && length(m3.o) == 49
    # the conversion reproduces scripts/81_ln_design.jl dimer_structure exactly (same ε, same blocks)
    s0 = dsn_default(); s0["loss_Q"] = nothing
    @test SR.rcwa_model(s0).S.layers[1].blocks[1].mat === SP.eps_ln_xcut
    @test m.S.layers[1].blocks[1].mat(1.55)[2] ≈ SP.eps_ln_xcut(1.55)[2] * (1 + im / 2000)      # loss_Q proxy
    # rcwa summary route
    r = POST("/api/design/rcwa", Dict("structure" => s))
    @test r["dim"] == 1 && r["orders"] == 31 && length(r["layers"][1]["blocks"]) == 2
end

@testset "χ2 tensor" begin
    s = dsn_default()
    @test SR.chi2_lab(s) == SP.chi2_ln_lab()
    for c in ("x", "y", "z")
        s["crystal"]["c_axis"] = c
        χ = SR.chi2_lab(s); i = c == "x" ? 1 : c == "y" ? 2 : 3
        @test χ[i, i, i] ≈ 2 * 25.2
        @test maximum(abs, χ) ≈ 2 * 25.2
        @test all(χ[a, b, d] ≈ χ[a, d, b] for a in 1:3, b in 1:3, d in 1:3)          # intrinsic permutation symmetry
        @test sort(vec(abs.(χ))) ≈ sort(vec(abs.(SP.chi2_ln_lab())))                  # same tensor, rotated
    end
    r = POST("/api/materials/chi2", Dict("structure" => dsn_default()))
    @test r["chi"][2][2][2] ≈ 50.4 && r["d"][2][2] ≈ 25.2 && r["kleinman"] == true
end

@testset "materials API" begin
    s = dsn_default()
    r = POST("/api/materials/dispersion", Dict("structure" => s, "materials" => ["SiO2", "LiNbO3", "Si", "Au"], "lo" => 1.0, "hi" => 2.0, "n" => 11))
    sio2 = r["materials"][1]; i = findfirst(≈(1.5), sio2["lambda"])
    @test sio2["n_x"][i] ≈ SP.n_sio2(1.5)
    ln = r["materials"][2]
    @test isapprox(ln["n_y"][i], SP.n_ln(1.5, :e); rtol = 1e-6) && isapprox(ln["n_x"][i], SP.n_ln(1.5, :o); rtol = 1e-6)
    @test isapprox(ln["k_y"][i], ln["n_y"][i] / (2 * 2000); rtol = 1e-3)      # loss_Q = 2000 proxy: k ≈ n/2Q
    s0 = dsn_default(); s0["loss_Q"] = nothing
    l0 = POST("/api/materials/dispersion", Dict("structure" => s0, "materials" => ["LiNbO3"], "lo" => 1.0, "hi" => 2.0, "n" => 11))["materials"][1]
    @test l0["n_y"][i] ≈ SP.n_ln(1.5, :e) && l0["n_x"][i] ≈ SP.n_ln(1.5, :o) && all(==(0), l0["k_y"])
    @test any(>(1), r["materials"][4]["k_x"])                 # gold is lossy
    c = POST("/api/materials/check", Dict("structure" => s, "materials" => ["SiO2", "LiNbO3", "Au", "SiN"]))
    byname = Dict(x["name"] => x for x in c["checks"])
    @test byname["SiO2"]["ok"] && byname["Au"]["ok"] && byname["SiN"]["ok"]
    @test byname["LiNbO3 (lossless Zelmon, optics model)"]["ok"]
    @test !byname["LiNbO3 (with loss_Q proxy)"]["ok"]                 # negative: the constant-loss proxy must be flagged
    @test all(x -> get(x, "consistency_relerr", 0.0) < 1e-9, c["checks"])  # optics model == audited model
end

@testset "invalid structures are 4xx, not 500" begin
    bad(f) = (s = dsn_default(); f(s); status_of(() -> POST("/api/design/rcwa", Dict("structure" => s))))
    @test bad(s -> s["layers"][1]["thickness_um"] = -0.3) == 400
    @test bad(s -> s["layers"][1]["thickness_um"] = 0) == 400
    @test bad(s -> s["pattern"]["period_um"] = [0, 0]) == 400
    @test bad(s -> s["source"]["lambda_um"] = 0) == 400
    @test bad(s -> s["source"]["lambda_um"] = -1.55) == 400
    @test bad(s -> s["rcwa"] = Dict("M" => 1e9)) == 400
    @test bad(s -> s["layers"][1]["material"] = "unobtainium") == 400
    @test bad(s -> s["substrate"] = "kryptonite") == 400
    @test bad(s -> s["pattern"]["type"] = "fractal") == 400
    @test bad(s -> s["pattern"]["alpha"] = 2) == 400
    @test bad(s -> s["layers"] = Any[]) == 400
    @test bad(s -> s["source"]["pol"] = "q") == 400
    @test bad(s -> delete!(s, "source")) == 400
    @test bad(s -> (s["pattern"]["type"] = "pillar_array"; s["rcwa"] = Dict("M" => 12))) == 400   # 625 orders: cost cap
    @test status_of(() -> POST("/api/design/rcwa", Dict())) == 400
    @test status_of(() -> SR.material_eps("unobtainium")) == 500        # plain error inside the library (wrapped by routes)
end
