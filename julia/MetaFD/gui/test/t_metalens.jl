# Metalens designer (server/metalens_api.jl): angular-spectrum propagator against an ideal lens, phase library coverage,
# designed lens focus vs f and the diffraction limit, SH library from reciprocity, invalid input.

ml_default() = JSON.parse(JSON.json(DEFAULT_STRUCTURE))

@testset "angular spectrum: ideal hyperbolic lens focuses at f, FWHM at the 1D diffraction limit" begin
    λ = 0.775; f = 10.0; D = 20.0; dx = 0.02
    xs = collect(-30:dx:30)
    u = [abs(x) <= D / 2 ? cis(lens_phase_um(x, f, λ)) : 0.0im for x in xs]
    zs = collect(range(5.0, 15.0, length = 401))
    I = abs2.(as_propagate(u, dx, zs, λ))
    i0 = argmin(abs.(xs))
    zf = zs[argmax(I[:, i0])]
    @test abs(zf - f) / f < 0.02
    line = I[argmax(I[:, i0]), :]
    above = findall(>=(line[i0] / 2), line)
    fw = (last(above) - first(above) + 1) * dx
    NA = sin(atan(D / 2 / f))
    @test abs(fw / (0.886 * λ / (2NA)) - 1) < 0.15
    # energy: propagating spectrum conserves power (no evanescent content in a smooth aperture beyond a few %)
    @test abs(sum(abs2, as_propagate(u, dx, [f], λ)) / sum(abs2, u) - 1) < 0.03
end

@testset "FF lens: TiO2 ridges, phase coverage ≥ 2π, focus at f within a few %" begin
    s = ml_default()
    r = POST("/api/metalens/design", Dict("structure" => s, "P_um" => 0.6, "H_um" => 1.4, "material" => "TiO2", "geometry" => "ridges",
                                          "D_um" => 30, "f_um" => 20, "harmonic" => "FF", "nw" => 41))
    L = r["library"]; m = r["metrics"]
    @test L["ff"]["coverage_rad"] >= 2π
    @test abs(m["focal_shift_pct"]) < 3
    @test 0.85 < m["fwhm_ratio"] < 1.15
    @test m["eff_focus"] > 0.6
    @test r["phase_err_rms_rad"] < 0.3
    @test r["n_atoms"] == 50 && length(r["widths_um"]) == 50 && all(w -> 0 < w < 0.6, r["widths_um"])
    @test !L["nonlinear"]
    # library sanity: lossless, |t|² n ratio = zeroth-order power ≤ total T ≤ 1
    @test all(L["ff"]["T0"] .<= L["ff"]["T"] .+ 1e-9) && all(L["ff"]["T"] .<= 1 + 1e-9)
end

@testset "SH lens: LiNbO3 pillars, SH phase from reciprocity" begin
    s = ml_default()
    r = POST("/api/metalens/design", Dict("structure" => s, "P_um" => 0.4, "H_um" => 0.6, "material" => "LiNbO3", "geometry" => "ridges",
                                          "D_um" => 20, "f_um" => 10, "harmonic" => "SH", "nw" => 31))
    L = r["library"]
    @test L["nonlinear"] && r["lambda_design_um"] ≈ 0.775
    @test L["sh"]["coverage_rad"] > 1.4π                      # 0.6 µm LN: ≈ 1.6π of SH phase
    @test maximum(L["sh"]["amp"]) ≈ 1
    @test all(>=(0), L["sh"]["eta0_cm2_W"])
    @test abs(r["metrics"]["focal_shift_pct"]) < 5
end

@testset "metalens: invalid input is 4xx" begin
    s = ml_default()
    d(b) = status_of(() -> POST("/api/metalens/design", merge(Dict("structure" => s), b)))
    @test status_of(() -> POST("/api/metalens/design", Dict())) == 400
    @test status_of(() -> POST("/api/metalens/library", Dict())) == 400
    @test d(Dict("harmonic" => "SH", "material" => "TiO2")) == 400        # SH lens needs a χ2 material
    @test d(Dict("material" => "unobtainium")) == 400
    @test d(Dict("geometry" => "spirals")) == 400
    @test d(Dict("P_um" => 0)) == 400
    @test d(Dict("H_um" => -1)) == 400
    @test d(Dict("D_um" => 2000, "P_um" => 0.1)) == 400                    # 20000 atoms: cost cap
end
