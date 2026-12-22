# Studies of the Kronos gallery (add-on src/gallery.jl).
# References: results/gallery/bragg.txt (scripts/85_kronos_gallery.jl bragg); the published values of
# gallery.kronosai.co/s/bragg-mirror-reflectance-q2lfh; the exact characteristic-matrix reflectance.
addon("gallery.jl")
using .KronosGallery

@testset "gallery: Bragg mirror design values and exact reflectance" begin
    d = bragg_design()
    # the published study: 59.27 nm, 99.64 nm, 794.5 nm, 98.53 %
    @test 1e3d.dH ≈ 59.27 atol = 0.005
    @test 1e3d.dL ≈ 99.64 atol = 0.005
    @test 1e3d.total ≈ 794.5 atol = 0.05
    @test 100d.R0 ≈ 98.53 atol = 0.005
    R, T = bragg_tmm(0.55)
    @test R ≈ d.R0 rtol = 1e-12                       # quarter-wave admittance formula = characteristic matrix
    for λ in (0.40, 0.47, 0.55, 0.68, 0.75)
        R, T = bragg_tmm(λ)
        @test R + T ≈ 1 atol = 1e-12                  # lossless stack
    end
    @test bragg_tmm(0.55; pairs = 0)[1] ≈ ((1.5 - 1) / (1.5 + 1))^2 rtol = 1e-12     # bare glass: Fresnel
    @test bragg_tmm(0.75)[1] < 0.5 < bragg_tmm(0.60)[1]                               # edge of the stop band
    @test KronosGallery.cellavg(0.0, 1.0, [0.25, 0.75], [1.0, 3.0, 5.0]) ≈ 0.25 * 1 + 0.5 * 3 + 0.25 * 5
end

@testset "gallery: Bragg mirror by 1D FDTD against the exact spectrum, 400-750 nm" begin
    d = bragg_design()
    r = bragg_fdtd(h = 0.004)                                           # results/gallery/bragg.txt, first row
    i0 = argmin(abs.(r.λ .- 0.55))
    @test r.λ[i0] ≈ 0.55 atol = 1e-12
    @test r.R[i0] / d.R0 ≈ 1 atol = 2e-4                               # measured 0.99989
    @test maximum(abs.(r.R .- r.Rtmm)) < 5e-3                          # measured 3.2e-3
    @test maximum(abs.(r.T .- r.Ttmm)) < 5e-3
    @test maximum(abs.(r.R .+ r.T .- 1)) < 5e-6                        # measured 5.5e-7: energy balance
    @test r.residual < 1e-6                                            # the run has rung down
    # the cell-mean permittivity is what makes the band edges right: node sampling is several times worse
    s = bragg_fdtd(h = 0.004, subcell = false)
    @test maximum(abs.(s.R .- s.Rtmm)) > 3 * maximum(abs.(r.R .- r.Rtmm))
    if tier_on(:full)
        f = bragg_fdtd(h = 0.002)
        @test f.R[i0] / d.R0 ≈ 1 atol = 5e-5                           # measured 0.99998
        @test maximum(abs.(f.R .- f.Rtmm)) < 1e-3                      # measured 6.4e-4: second order in h
        y = bragg_fdtd(h = 0.002, scheme = :yee2)
        @test maximum(abs.(y.R .- y.Rtmm)) < 4e-3                      # measured 2.7e-3
    end
end
