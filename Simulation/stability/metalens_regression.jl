include("../../julia/MetaFD/src/nonlinear_metalens.jl")
using .NonlinearMetalens, Printf, Test
@testset "nonlinear metalens regression" begin
    lp=0.8; lam_shg=0.4; f=115.0; D=38.0; N=128
    xs = collect(range(-D/2, D/2, length=N))
    phase = [-NonlinearMetalens.lens_phase_shg_profile(abs(x), f, lp) for x in xs]
    amp = ones(N)
    xo,I = NonlinearMetalens.fresnel_focus_2d(xs,phase,amp,115.0,lam_shg)
    m = focus_metrics(xo,I)
    @test abs(m.x_peak) < 1.0
    @test m.fwhm > 0.5 && m.fwhm < 3.0
    @test c3_selection(2,3) == true
    @test c3_selection(2,2) == false
end
