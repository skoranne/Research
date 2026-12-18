# SPDC & squeezed light page (server/spdc_api.jl): pair rate of the validated best design (results/ln_design), the
# squeezing convention against an independent integration of the coupled-mode equations, the QEI check, 4xx on bad input.

function spdc_best_structure()
    s = deepcopy(DEFAULT_STRUCTURE)
    s["pattern"]["alpha"] = 0.10
    s["loss_Q"] = nothing                                          # the reference design study is lossless
    s["pattern"]["period_um"] = [0.9124561076800916, 0.9124561076800916]
    s
end

@testset "pair rate of the SPDC-best dimer (α = 0.10, Λ = 0.91246 µm, M = 20)" begin
    st = sp_setup(Dict("structure" => spdc_best_structure(), "M" => 20))
    r = sp_rate(st, 2st.λp)
    K = SP_KREF / (2st.λp * 1e-6)^4
    @test isapprox(sum(r), 1.8645e7; rtol = 2e-3)                 # results/ln_design/spdc_map.txt peak density
    @test isapprox(r[2, 2] / K, 3.58983e-9; rtol = 5e-3)          # η_SHG,0/I (joint.txt) by reciprocity
    golden("spdc_best_degenerate", Dict("rate" => sum(r), "rate_yy" => r[2, 2], "eta0_I" => r[2, 2] / K); rtol = 1e-6)
end

# ---- independent check of the squeezing convention: RK4 on the power-normalised coupled-mode equations
#   dA_SH/dz = −iκ A_FF²,   dA_FF/dz = −iκ A_SH A_FF*      (|A|² = power, κ real)
function cme_rhs(A, κ; half = false)
    f, s = A
    (-im * (half ? κ / 2 : κ) * s * conj(f), -im * κ * f^2)
end
function cme_rk4(A0, κ, L; n = 4000, half = false, pump_fixed = false)
    h = L / n; A = A0
    for _ in 1:n
        k1 = cme_rhs(A, κ; half); k2 = cme_rhs(A .+ (h / 2) .* k1, κ; half)
        k3 = cme_rhs(A .+ (h / 2) .* k2, κ; half); k4 = cme_rhs(A .+ h .* k3, κ; half)
        A = A .+ (h / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        pump_fixed && (A = (A[1], A0[2]))
    end
    A
end

@testset "squeezing r = √(η P_p): coupled-mode integration and Manley–Rowe (factor-of-2 convention)" begin
    κ, L = 0.37, 1.3                                               # arbitrary units: W^-1/2 per length, length
    # SHG efficiency from integration with a weak, effectively undepleted fundamental
    Pf = 1e-6
    A = cme_rk4((sqrt(Pf) + 0im, 0.0im), κ, L)
    η = abs2(A[2]) / Pf^2
    @test isapprox(η, (κ * L)^2; rtol = 1e-6)
    # degenerate parametric amplification with the SH as undepleted pump: max quadrature gain = e^r
    Pp = 2.5
    gains = map(range(0, π, length = 721)) do ϕ
        a0 = 1e-6 * cis(ϕ)
        abs(cme_rk4((a0, sqrt(Pp) + 0im), κ, L; pump_fixed = true)[1]) / abs(a0)
    end
    rnum = log(maximum(gains))
    @test isapprox(rnum, sqrt(η * Pp); rtol = 1e-5)
    @test isapprox(log(minimum(gains)), -sqrt(η * Pp); rtol = 1e-4)    # the other quadrature is squeezed by e^{-r}
    # the page's formula with η_I·I = η·P
    q = POST("/api/spdc/squeeze", Dict("eta_I" => η, "I_W_cm2" => Pp, "eta_det" => 1.0))
    @test isapprox(q["r"], rnum; rtol = 1e-5)
    @test isapprox(q["squeezing_ideal_dB"], 10log10(exp(2rnum)); rtol = 1e-5)
    # Manley–Rowe with strong depletion: total power (= photon flux N_FF + 2 N_SH in units of ħω) conserved
    A = cme_rk4((1.0 + 0im, 0.0im), κ, 5L)
    @test abs2(A[2]) > 0.5                                         # substantial conversion
    @test isapprox(abs2(A[1]) + abs2(A[2]), 1.0; atol = 1e-9)
    # the κ/2 variant breaks Manley–Rowe: this is what fixes the relative factor of the two equations
    B = cme_rk4((1.0 + 0im, 0.0im), κ, 5L; half = true)
    @test abs(abs2(B[1]) + abs2(B[2]) - 1) > 1e-2
end

@testset "squeezing budget: observed variance, anti-squeezing, pump for 1/3/10 dB" begin
    q = POST("/api/spdc/squeeze", Dict("eta_I" => 3.58983e-9, "I_W_cm2" => 1e8, "eta_det" => 0.9))
    r = sqrt(3.58983e-9 * 1e8)
    @test isapprox(q["r"], r; rtol = 1e-12)
    @test isapprox(q["V_minus"], 0.9exp(-2r) + 0.1; rtol = 1e-12)
    @test isapprox(q["V_plus"], 0.9exp(2r) + 0.1; rtol = 1e-12)
    @test isapprox(q["max_obs_dB"], 10.0; rtol = 1e-12)
    t = Dict(Int(x["dB"]) => x for x in q["targets"])
    @test isapprox(t[1]["I_ideal_W_cm2"], (log(10) / 20)^2 / 3.58983e-9; rtol = 1e-12)   # ≈ 3.7e6 W/cm²
    @test isapprox(t[10]["I_ideal_W_cm2"], (log(10) / 2)^2 / 3.58983e-9; rtol = 1e-12)   # ≈ 3.7e8 W/cm²
    @test !t[10]["reachable"]                                      # 10 dB observed needs η_det > 0.9
    @test t[3]["reachable"] && t[3]["r_needed"] > t[3]["r_ideal"]
    @test isapprox(q["photon_lifetime_s"], 5650 / (2π * 299_792_458 / 1.55e-6); rtol = 1e-12)
    @test !isempty(q["thermal_cw"]) && !isempty(q["thermal_pulsed"])   # results/ln_phonon parsed
end

@testset "Hadamard-state view: squeezed vacuum ⟨:T00:⟩ obeys the Fewster–Pfenning QEI" begin
    # bound −3ħ/(32π²c³τ0⁴) equals −(ħ/8π²c³)∫|(√g)''|² for the normalised Gaussian g = e^{-t²/τ0²}/(√π τ0)
    τ0 = 1.0
    f(t) = sqrt(exp(-t^2 / τ0^2) / (sqrt(π) * τ0))
    ts = range(-12, 12, length = 24001); h = step(ts)
    f2 = [(f(t + h) - 2f(t) + f(t - h)) / h^2 for t in ts]
    @test isapprox(sum(abs2, f2) * h / (8π^2), 3 / (32π^2); rtol = 1e-5)
    for (r, two) in ((0.1, false), (1.0, false), (3.0, false), (1.0, true))
        q = POST("/api/spdc/qei", Dict("r" => r, "lambda_um" => 1.55, "V_um3" => 1.55^3, "two_mode" => two, "lambda_s" => 1.5, "lambda_i" => 1.6))
        @test q["holds"] && q["worst_ratio"] >= -1
        @test q["rho_min_pointwise"] < 0                           # negative energy density exists: the bound is non-trivial
        @test q["max_closed_numeric_dev"] < 1e-6
    end
end

@testset "bad input is a 4xx" begin
    @test status_of(() -> POST("/api/spdc/squeeze", Dict("P_W" => -1))) == 400
    @test status_of(() -> POST("/api/spdc/squeeze", Dict("lambda_F" => -1.55))) == 400
    @test status_of(() -> POST("/api/spdc/squeeze", Dict("eta_det" => 2))) == 400
    @test status_of(() -> POST("/api/spdc/qei", Dict("lambda_um" => -1))) == 400
    @test status_of(() -> POST("/api/spdc/spectrum", Dict())) == 400
    @test status_of(() -> POST("/api/spdc/spectrum", Dict("structure" => nothing, "lambda_p" => -0.775))) == 400
    @test status_of(() -> POST("/api/spdc/map", Dict("structure" => Dict("layers" => [Dict("material" => "unobtainium", "thickness_um" => 0.3)])))) == 400
end

if tier_on(:full)
    @testset "spectrum route on the best design" begin
        r = POST("/api/spdc/spectrum", Dict("structure" => spdc_best_structure(), "M" => 20, "lo" => 1.545, "hi" => 1.555, "n" => 21))
        @test isapprox(r["reference"]["ratio"], 1; rtol = 2e-3)
        # Mode Q of the SPDC-best dimer: results/ln_design/summary.txt α=0.100 Q=5.65e+03 (FWHM 0.274 nm of the linear
        # resonance). The pair-rate line is Lorentzian² (signal and idler on the same resonance), so its own λ/FWHM is
        # 1/√(√2−1) = 1.554 × larger: this test caught the route reporting the line value (8942) as "Q".
        rf = POST("/api/spdc/spectrum", Dict("structure" => spdc_best_structure(), "M" => 20, "lo" => 1.5490, "hi" => 1.5510, "n" => 41))
        @info "SPDC-best Q on a 0.05 nm grid" Q = rf["Q"] Q_line = rf["Q_line"]
        @test isapprox(rf["Q"], 5.65e3; rtol = 0.03)
        @test rf["Q_line"] / rf["Q"] ≈ 1 / sqrt(sqrt(2) - 1)
    end
    @testset "JSA: CW is grid-limited, a broadband pump gives small K" begin
        b = Dict("structure" => spdc_best_structure(), "M" => 20, "span_nm" => 1.0, "n" => 11)
        cw = POST("/api/spdc/jsa", merge(b, Dict("pump_fwhm_nm" => 0)))
        pl = POST("/api/spdc/jsa", merge(b, Dict("pump_fwhm_nm" => 2.0)))
        @test pl["K"] < cw["K"] && pl["K"] >= 1
    end
end
