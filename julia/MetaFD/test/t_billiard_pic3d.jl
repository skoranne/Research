# Three-dimensional solver for the parts of the billiard chip (src/billiard_pic3d.jl). References: slab equation, MEEP (meep/billiard3d_meep.py: guide index, tight bend),
# mode matching and a separate Yee code for the copper wall, flux balance, exact phase of the mode. The large parts run in scripts/99_billiard_pic3d.jl on a GPU. Golden: test/golden/billiard_pic3d.toml.
using MetaFD, LinearAlgebra, SparseArrays, SpecialFunctions, Random, Statistics, KernelAbstractions
for f in ("fdtd2d_te.jl", "pic2d.jl", "pic_trans.jl", "billiard.jl", "billiard_wave.jl", "billiard_pic.jl", "billiard_pic3d.jl"); addon(f); end

@testset "chip 3D: modes on the grid" begin
    f = [bp3_mode(Inf, 0.0, 1, 0.04, hz, round(Int, 2 / hz)) for hz in (0.025, 0.0125)]; e = [m.n - bp_neff() for m in f]; @test abs(e[2]) < 2e-4 && e[1] / e[2] > 3; @test f[2].residual < 1e-10 && f[2].inplane < 1e-20      # second order: the surface lies on the grid
    g = bp3_mode(BP.wg, 2.0, 134, 0.03, 0.03, 66); @test g.n ≈ 1.6068 atol = 3e-3                                              # MEEP at 60 points per um: 1.6068
    @test sum(g.Eu .* g.Hz .- g.Ez .* g.Hu) ≈ 1 rtol = 1e-10; @test g.n < pic_slab_mode(bp_neff(), bp_ox(), BP.wg, BP.lam; pol = :E).neff && 0.005 < g.inplane < 0.02; golden("billiard_pic3d", "film" => f[2].n, "guide" => g.n, "inplane" => g.inplane)
end

@testset "chip 3D: edges of the core" begin
    h = 0.1; @test bp3_fill((x, y) -> true, 0.0, 0.0, h) == (1.0, 0.5) && bp3_fill((x, y) -> false, 0.0, 0.0, h) == (0.0, 0.5); s, c = bp3_fill((x, y) -> x < 0.02, 0.0, 0.0, h); @test s ≈ 0.7 && c ≈ 1; s, c = bp3_fill((x, y) -> y < 0.02, 0.0, 0.0, h); @test s ≈ 0.7 && c < 1e-12
    @test bp3_inv(0.25, 1.0, 4.0, 2.0) ≈ 0.25 / 4 + 0.75 / 2 && bp3_inv(0.25, 0.0, 4.0, 2.0) ≈ 1 / (0.25 * 4 + 0.75 * 2)
end

@testset "chip 3D: straight guide" begin
    h = 0.05; core = (x, y) -> abs(x - 3) <= BP.wg / 2; q, l, i = bp3_run(core, 6.0, 8.0, h; srcs = [(:y, 1.9, 3.0, BP.wg)], mons = [(:y, 2.8, 3.0, BP.wg), (:y, 5.8, 3.0, BP.wg), (:y, 5.8, 0.0, 0)], Tend = 65.0)
    a = q[2][1] / q[1][1]; @test abs2(a) ≈ 1 atol = 2e-4; @test abs2(q[1][2] / q[1][1]) < 1e-4 && l < 1e-3; @test abs(rem2pi(angle(a) - i.index * 2π / BP.lam * 3, RoundNearest)) < 0.03
    @test q[3][3] ≈ abs2(q[2][1]) rtol = 8e-3; @test 0.9 < q[3][4] / q[3][3] < 1                                            # flux through the whole plane is that of the mode
    p, _, _ = bp3_run((x, y) -> core(y, x), 8.0, 6.0, h; srcs = [(:x, 1.9, 3.0, BP.wg)], mons = [(:x, 2.8, 3.0, BP.wg), (:x, 5.8, 3.0, BP.wg)], Tend = 65.0); @test p[2][1] / p[1][1] ≈ a rtol = 1e-3      # the same guide along x
end

@testset "chip 3D: tight bend" begin
    r = bp3_bend(3.0; h = 0.0625, hz = 0.05); @test -10log10(r.through) ≈ 3.827 atol = 0.03; @test r.back < 1e-3 && r.residual < 1e-2                   # MEEP, 30 points per um: 3.827 dB
    golden("billiard_pic3d", "bend3" => r.through; rtol = 1e-4)
end

@testset "chip 3D: copper wall" begin
    e = bp3_wall_exact(); @test e.R ≈ 0.90896 atol = 5e-4; @test e.index ≈ bp_neff() atol = 2e-3                                              # 0.908956 by scalar mode matching on a 2.5 nm grid
    a, b = (bp3_wall(; h).R for h in (0.02, 0.01)); @test 0.88 < 2b - a < 0.93 && a > b > e.R; @test 2b - a ≈ e.R atol = 0.008             # time stepping, first order in the skin depth
    @test bp3_wall_exact(; deg = 45.0).R ≈ 0.848 atol = 3e-3                                                                               # separate Yee code: 0.9059, 0.8769 at 20, 10 nm, limit 0.848
    c = bp3_wall(; h = 0.04, hz = 0.0375); @test c.residual < 1e-3 && 0.9 < c.R < 1                                                            # stable although the plasma frequency of copper shortens the step
    p(d) = bp3_wall_exact(; deg = d, nm = 0.0 + 200.0im).R; @test p(0.0) > 0.995 && p(45.0) > 0.99                                         # an ideal conductor mixes nothing
    lo = bp3_wall_exact(; zmetal = 0.25).R; t = bp3_wall(; zmetal = 0.25, h = 0.01).R; @test lo ≈ 0.7520 atol = 5e-3; @test abs(t - lo) < 0.03     # a wall 0.1 um above the film
    nm = bl_metal_n(:Cu, BP.lam); @test bp3_wall_exact(; deg = 80.0).R ≈ 0.985 atol = 3e-3; @test bp3_wall_exact(; deg = 60.0).R < 0.7 < e.R < abs2((bp_neff() - nm) / (bp_neff() + nm))  # surface wave
    golden("billiard_pic3d", "wall0" => e.R, "wall45" => bp3_wall_exact(; deg = 45.0).R, "wall60" => bp3_wall_exact(; deg = 60.0).R, "wall_low" => lo, "wall_time" => b; rtol = 1e-4)
end
