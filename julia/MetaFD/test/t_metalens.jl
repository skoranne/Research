# Metalens design helpers and full-wave lens metrics (src/metalens.jl), KernelAbstractions CPU backend.
# References: results/metalens/summary.txt (scripts/06_metalens.jl, GPU Float32 at res 60): D20 focus 9.927 um,
# FWHM 0.367 um (diffraction limit 0.375), focusing efficiency 74.1 %, transmission 87.6 %; D60 74 % / 89 %.
using KernelAbstractions, FFTW
include(joinpath(@__DIR__, "lib_ka.jl"))

@testset "metalens: hyperbolic phase, angular-spectrum propagation" begin
    f, λ = 10.0, 0.6
    @test lens_phase(0.0, f, λ) == 0
    @test lens_phase(3.0, f, λ) == lens_phase(-3.0, f, λ)
    # equal optical path to the focus: phase + k * distance is constant across the aperture
    @test all(lens_phase(x, f, λ) + 2π / λ * hypot(x, f) ≈ 2π / λ * f for x in -9:0.5:9)
    dx = 0.02; x = ((1:1024) .- 512.5) .* dx
    w0 = 2λ; u = exp.(-(x ./ w0) .^ 2)
    @test angular_spectrum(u, dx, 0.0, λ) ≈ u                          # z = 0 is the identity
    zR = π * w0^2 / λ
    v = angular_spectrum(u, dx, zR, λ)
    @test sum(abs2, v) ≈ sum(abs2, u) rtol = 1e-9                       # unitary for propagating waves
    # 1D Gaussian beam: on-axis |u|^2 = w0 / w(z) = 1/sqrt(2) at z = zR, width w0 sqrt(2) (paraxial, (λ/πw0)^2 ≈ 0.6 %)
    @test abs2(v[512]) * 0.5 + abs2(v[513]) * 0.5 ≈ 1 / sqrt(2) rtol = 1e-2
    # semigroup: propagate by z1 then z2 == by z1 + z2
    @test angular_spectrum(angular_spectrum(u, dx, 3.0, λ), dx, 4.0, λ) ≈ angular_spectrum(u, dx, 7.0, λ) rtol = 1e-8
    # a thin lens with the hyperbolic phase focuses at f (D = 20, f = 10 as the D20 design)
    D = 20.0; dx = 0.01; xs = ((1:3000) .- 1500.5) .* dx
    ul = [abs(xx) <= D / 2 ? cis(lens_phase(xx, f, λ)) : 0.0im for xx in xs]
    zs = 9.0:0.02:11.0
    Iax = [abs2(angular_spectrum(ul, dx, z, λ; pad = 1)[1500]) for z in zs]
    @test abs(zs[argmax(Iax)] - f) < 0.1
end

@testset "metalens: focal_metrics on a synthetic Gaussian focus; rejected input" begin
    Ly = LensLayout(res = 50, H = 0.6, t_pml = 1.0)
    h = 1 / Ly.res; nx = 400; ny = 700; i0 = 200; x0 = (i0 - 0.5) * h; y0 = 1.8
    g = (nx = nx, ny = ny, h = h, x0 = x0, y0 = y0, D = 6.0, xs = ((1:nx) .- 0.5) .* h, ys = (0:ny-1) .* h)
    σ = 0.25; yf = y0 + Ly.H + 4.0
    Ez = [exp(-(x - x0)^2 / (2σ^2) - (y - yf)^2 / (2 * 1.5^2)) + 0im for x in g.xs, y in g.ys]
    r = (Ez = Ez, Hx = Ez, g = g, aperture_source = true)
    rref = (Ez = ones(ComplexF64, nx, ny), Hx = ones(ComplexF64, nx, ny), g = g, aperture_source = true)
    m = focal_metrics(r, rref, Ly, 0.6, 4.0)
    @test m.focal_distance ≈ 4.0 atol = 1e-9                        # focus sits on a grid row
    @test m.fwhm ≈ 2σ * sqrt(log(2)) rtol = 2e-3                        # |Ez|^2 FWHM, linear interpolation
    @test m.NA ≈ sin(atan(3.0 / 4.0))
    @test m.fwhm_dl ≈ 0.886 * 0.6 / (2m.NA)
    @test m.eff_focus > 0 && m.transmission > 0                      # (the synthetic field has no real flux balance)
    flat = (Ez = ones(ComplexF64, nx, ny), Hx = ones(ComplexF64, nx, ny), g = g, aperture_source = true)
    @test_throws ErrorException focal_metrics(flat, rref, Ly, 0.6, 4.0)     # no half-maximum crossing
end

@testset "metalens: lens geometry integrates the pillar areas" begin
    Ly = LensLayout(res = 30, H = 0.84, z_air = 4.0, margin = 1.0)
    ws = [0.05, 0.1, 0.0, 0.2, 0.26]
    g = lens_geometry(Ly, ws); g0 = lens_geometry(Ly, zeros(length(ws)))
    @test sum(g.eps .- g0.eps) * g.h^2 ≈ sum(ws) * Ly.H * (Ly.n_pil^2 - 1) rtol = 1e-12
    @test g.D ≈ length(ws) * Ly.P
    gs = lens_geometry(Ly, [0.1, 0.2, 0.1])
    @test gs.eps ≈ gs.eps[end:-1:1, :]                                    # symmetric design -> mirror-symmetric ε
end

@testset "metalens: small full-wave lens (CPU, Float32): focus, FWHM, efficiency" begin
    # D = 6 um, f = 3 um (NA 0.707 like D20/D60), H = 0.84 um, res 30 (full: 60); widths from a run_cells library at
    # the same resolution (stand-in for the surrogate). Cross-reference: summary D20 focus 9.927/10, FWHM/DL 0.98,
    # efficiency 74.1 %, transmission 87.6 % (res 60, D = 20).
    m = ka_cached("lib_ka2d.jl", :ka2d_all, tier_on(:full))["ml"]
    f = m["f"]; ws = m["ws"]
    @test ws == reverse(ws)                                                 # symmetric design
    @test maximum(abs.(m["lib"])) < 1.2                                     # library |t| physical
    @test abs(m["focal_distance"] - f) < 0.15 * f
    @test 0.8 < m["fwhm"] / m["fwhm_dl"] < 1.25
    @test 0.4 < m["eff_focus"] < 0.9
    @test 0.75 < m["transmission"] < 1.0
    @test m["eff_focus"] < m["transmission"]
    # mirror symmetry of the focal line (symmetric lens and source; x nodes at (i - 1/2) h, axis at Wx/2, mirror
    # i <-> nx + 1 - i; the open-boundary closure rows are not exact mirror images, so to the PML level only)
    I = m["Iline"]
    @test maximum(abs.(I .- reverse(I))) < 1e-2 * maximum(I)
    tier_on(:full) || golden("metalens", "small_focal_distance" => m["focal_distance"], "small_fwhm" => m["fwhm"],
                             "small_eff_focus" => m["eff_focus"], "small_transmission" => m["transmission"]; rtol = 1e-4)
end
