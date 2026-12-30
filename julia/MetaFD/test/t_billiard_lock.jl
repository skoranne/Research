# Laser lock and key reading of the billiard chip (src/billiard_lock.jl). References: closed forms (Fabry-Perot and ring formulas, plane heat flow, thermal shift by the logarithmic derivative), FDTD of
# the ring coupler, Monte Carlo of the grid, and eight simulated chips (results/billiard/copies/lock_*.toml). Golden: test/golden/billiard_lock.toml.
using MetaFD, Random, Statistics, LinearAlgebra, SpecialFunctions, SparseArrays, TOML
for f in ("fdtd2d_te.jl", "pic2d.jl", "pic_trans.jl", "pic_thermal.jl", "billiard.jl", "billiard_wave.jl", "billiard_pic.jl", "billiard_lock.jl"); addon(f); end

@testset "lock: temperature, coupler, ring" begin
    s = bk_shift(bp_neff, 35.0); n = bp_neff(); dn = (bp_neff(BP.lam, 35.0) - n) / 10; @test s ≈ -10 * 299792.458 / BP.lam * (dn + n * BK.alpha) / bk_group(bp_neff) rtol = 2e-3; @test bk_shift(bp_neff, 25.0) == 0; @test bk_group(bp_neff) ≈ 2.1388 atol = 2e-3
    @test bk_copper_growth(0.3, 125.0) ≈ 300 * 1.34 / 0.66 * 13.9e-6 * 100; @test bk_copper_growth(0.3, -40.0) < 0 && bk_copper_growth(0.3, 25.0) == 0
    n1, n2 = bp_neff(), bp_ox(); w = BP.wg; k0 = 2π / BP.lam                                                         # the two supermodes against a finite-difference solution of the same equation
    x = -3.0:0.005:3.0; g = 0.4; e = [abs(abs(v) - (g + w) / 2) <= w / 2 ? n1^2 : n2^2 for v in x]; v = eigvals(SymTridiagonal(e .- 2 / (k0 * 0.005)^2, fill(1 / (k0 * 0.005)^2, length(x) - 1)), length(x)-1:length(x)); C = k0 * (sqrt(v[2]) - sqrt(v[1])) / 2
    @test bk_couple(g; L = 1.0) ≈ C rtol = 0.03; @test bk_couple(g; L = 7.0) ≈ 7bk_couple(g; L = 1.0) rtol = 1e-9; θ = bk_couple(g; R = 20.0); γ = k0 * sqrt((pic_slab_mode(n1, n2, w, BP.lam; pol = :E).neff)^2 - n2^2); @test θ ≈ C * sqrt(2π * 20 / γ) rtol = 0.06       # curved guide: exp(-γ x^2 / 2R)
    r = bk_ring(100.0, 2.0, 0.0, 0.04); @test r.fsr ≈ 299792.458 / 200; @test r.drop ≈ 1 && abs(r.through) < 1e-12; @test r.fwhm ≈ r.fsr * 0.04 / π / sqrt(0.96) rtol = 1e-3; for f in (0.0, 3.0, 50.0, 700.0); p = bk_ports(r, f); @test p.drop + p.through ≈ 1; end
    r = bk_ring(2π * BK.R, 2.154, 0.05, 0.044); @test bk_ports(r, 0.0).drop ≈ r.drop && bk_ports(r, 0.0).through ≈ r.through; @test bk_ports(r, r.fwhm / 2).drop ≈ r.drop / 2 rtol = 1e-6; @test r.drop + r.through < 1
    q = bk_flank(r); p = bk_ports(r, q.f0); @test p.drop ≈ p.through rtol = 1e-6; @test q.slope < 0; @test bk_flank(r; P = 2e-5).f0 ≈ q.f0; @test bk_flank(r; P = 2e-5).noise < q.noise; @test bk_flank(r; B = 4e5).noise ≈ 2q.noise rtol = 1e-6
    a = Xoshiro(1); I = q.current; sg = [sqrt((2BP_Q * i + 4BP_KB * 298.15 / 1e5) * 1e5) for i in I]; z = [(u = I[1] + sg[1] * randn(a); v = I[2] + sg[2] * randn(a); (u - v) / (u + v) / q.slope) for _ in 1:20000]; @test std(z) ≈ q.noise rtol = 0.03
    golden("billiard_lock", "shift125" => bk_shift(bp_neff, 125.0), "couple" => θ, "fwhm" => r.fwhm, "zero" => q.f0, "slope" => q.slope; rtol = 1e-6)
end

@testset "lock: ring coupler by FDTD" begin
    R, g, w, h = 10.0, 0.3, BP.wg, 0.04; x0 = 3.2; cx = x0 + w + g + R; cy = 0.8R + 4; Lx = cx + 4; Ly = cy + R + 4                                   # a small ring at a narrow gap keeps the run short
    f(x, y) = abs(x - x0) <= w / 2 || (x <= cx ? (abs(hypot(x - cx, y - cy) - R) <= w / 2 && (y >= cy || x < cx - 0.6R)) : abs(y - cy - R) <= w / 2)
    q, e = bp_fdtd(f, Lx, Ly, h; srcs = [(:y, 1.9, x0, w)], mons = [(:y, 2.8, x0, w), (:y, Ly - 2.2, x0, w), (:x, Lx - 2.2, cy + R, w)], n1 = bp_neff(), n2 = bp_ox(), lam = BP.lam, hs = 0.5, Tend = 60 + 1.4 * bp_neff()^2 / bp_ox() * (π / 2 * R + 25))
    t, c = abs2(q[2][1] / q[1][1]), abs2(q[3][1] / q[1][1]); @test t + c ≈ 1 atol = 0.03; @test c ≈ sin(bk_couple(g; R))^2 rtol = 0.15
end

@testset "lock: oven" begin
    o = bk_oven(; h = 0.5, t_end = 1e-3); u = 1e-6; @test 1 / o.power ≈ 2.25u / 1.38 / (π * (45u)^2) + 8 / (3π^2 * 148 * 45u) rtol = 0.1                  # plane flow through 2.25 um of oxide, then a disc of uniform flow on a half space
    a = bk_oven(; a = 400.0, rc = 31.0, h = 0.25, t_si = 5.0, t_end = 1e-5); R1 = ((2.25) * u / 1.38 + 5u / 148) / (π * (400u)^2); @test 1 / a.power ≈ R1 rtol = 0.07; @test a.spread < 1e-3; @test a.heater ≈ (3.375u / 1.38 + 5u / 148) / (2.25u / 1.38 + 5u / 148) rtol = 0.07     # wide heater: one dimension
    @test 1.3 < o.heater < 1.7; @test 0.005 < o.spread < 0.05; @test o.settle_us > o.tau_us > 1; @test o.trace[end] ≈ 1 atol = 0.02; @test issorted(o.trace)
    golden("billiard_lock", "oven_power" => o.power, "oven_spread" => o.spread, "oven_heater" => o.heater; rtol = 1e-5)
end

@testset "lock: uneven index by reciprocity" begin
    t = bl_regular(6, 0.76); om = 60.0; c = (; wall = bw_metal(1.872, bl_metal_n(:Cu, 0.94), om), feeds = [BWPort(0.3, 0.1), BWPort(1.3, 0.1)], reads = [BWPort(k + 0.6, 0.1) for k in 2:5], Tmax = 14.0, loss = 0.6)
    D = bk_sense_index(t, om, 10, [(x, y) -> 1.0, (x, y) -> x]; c...); d = 2e-4; p = bp_transfer_set(t, om, 10, [(0.0, 0.0), (d, 0.0), (-d, 0.0)]; c...); s = (p[2] .- p[3]) ./ 2d
    o(b) = (q = bp_align(p[1], p[1] .+ 1e-4 .* b); q.*(norm(p[1]) / norm(q)) .- p[1]) .* 1e4; a, b = o(s), o(D[1]); κ = real(dot(b, a)) / sum(abs2, b); @test κ ≈ 1 atol = 0.1; @test norm(a .- κ .* b) < 0.12norm(a)                  # a uniform index change acts as a detuning, up to outer phases, the total power and the light in the metal
    @test norm(D[2]) < norm(D[1])
end

extrema_sum(v) = (maximum(v), sum(v))
@testset "lock: helper data" begin
    g = Xoshiro(4); s, q = 1.7, 1.0; w = q .* (rand(g, 4000) .- 0.5); pm(w) = extrema_sum([exp(-(w + n * q)^2 / 2s^2) for n in -20:20]); m = pm.(w); @test sum(first, m) / sum(last, m) ≈ 2^(-bk_grid_bits(q, s)) rtol = 0.02; @test bk_grid_bits(10.0, 1.0) < 1e-5
    H0 = randn(g, ComplexF64, 5, 3); J = 0.05 .* randn(g, ComplexF64, 15, 12); e = 1e-6; C = BKCode(H0, J, e); @test C.limit ≈ bp_channel_bits(J, H0, e) rtol = 1e-9; @test 0 < C.bits < C.limit; @test length(C.s) <= 12; @test C.U' * C.U ≈ I atol = 1e-10
    v = e * norm(H0)^2 / 22; @test 22erfc(C.q / 2 / sqrt(2v)) ≈ 1e-6 rtol = 1e-6                                          # failure of the whole key
    Jm = J[:, 1:7]; Jr = J[:, 8:12]; chips(a) = reduce(hcat, [bk_vec(reshape(a .* (Jm * randn(g, 7)), 5, 3)) for _ in 1:4000]); z = bk_bits_checked(C, Jm, Jr, chips(1.0)); @test z.bits ≈ C.bits rtol = 0.02; @test z.ratio ≈ 1 rtol = 0.03          # chips as the model says: nothing changes
    y = bk_bits_checked(C, Jm, Jr, chips(0.5)); @test y.ratio ≈ 0.5 rtol = 0.03; half = [0.5 .* Jm Jr]; @test y.bits ≈ sum(bk_grid_bits.(C.q, sqrt.(vec(sum(abs2, C.U' * [real(half); imag(half)]; dims = 2))))) rtol = 0.02; @test y.bits < 0.95C.bits   # chips that spread half as far: the bits of a model with half the size
    @test bk_bits_checked(C, Jm, Jr, chips(3.0)).bits ≈ C.bits rtol = 1e-9; @test bk_bits_checked(C, J, zeros(ComplexF64, 15, 0), chips(0.0)).bits < 1e-6                                                         # more spread than the model has is not counted; chips without any spread hold nothing
    H = H0 .+ 0.3 .* reshape(J * randn(g, 12), 5, 3); E = bk_enrol(C, H); @test all(abs.(E.w) .<= 0.5); r = bk_read(C, E.w, H); @test r.n == E.n && r.misfit < 1e-20
    turn = cis.(randn(g, 5)) .* H .* transpose(cis.(randn(g, 3))) .* 1.7; r = bk_read(C, E.w, turn); @test r.n == E.n && r.misfit < 1e-4                      # phases of the guides and the laser power do not matter
    K = [bk_read(C, E.w, H .+ sqrt(e / 2 / 15) * norm(H) .* randn(g, ComplexF64, 5, 3) .* sqrt(2)) for _ in 1:300]; @test all(k.n == E.n for k in K); @test 0.2v / C.q^2 < mean(k.misfit for k in K) < 3v / C.q^2
    x = [bk_read(C, E.w, H0 .+ reshape(J * randn(g, 12), 5, 3)).misfit for _ in 1:200]; @test mean(x) ≈ 1 / 12 rtol = 0.1
end

@testset "lock: eight simulated chips" begin
    o = joinpath(@__DIR__, "..", "results", "billiard"); mat(v) = reshape(complex.(v[1:60], v[61:120]), 10, 6); L = [Dict(k => mat(v) for (k, v) in TOML.parsefile(joinpath(o, "copies", "lock_$i.toml"))) for i in 0:8]; H0 = L[1]["f0"]
    J = reduce(hcat, [begin; q = TOML.parsefile(joinpath(o, "copies", "shape_$i.toml")); h = reshape(complex.(q["re"], q["im"]), 10, 6); vec(bp_align(H0, h) .- H0); end for i in 1:13]); C = BKCode(H0, 5.0 .* J, 5e-5)             # shape only: the roughness needs the cache of `sense`
    for x in L[2:9]; e = bk_enrol(C, x["f0"]); m(k) = bk_read(C, e.w, x[k]); @test m("f3").n == e.n && m("f-3").n == e.n; @test m("f3").misfit < m("f10").misfit; @test m("f-3").misfit < m("f-10").misfit; @test min(m("f30").misfit, m("f-30").misfit, m("f60").misfit, m("f-60").misfit) > 2max(m("f3").misfit, m("f-3").misfit)
        @test m("grown").n != e.n; end
    golden("billiard_lock", "shape_limit" => C.limit, "shape_bits" => C.bits, "misfit3" => mean(bk_read(C, bk_enrol(C, x["f0"]).w, x["f3"]).misfit for x in L[2:9]), "misfit10" => mean(bk_read(C, bk_enrol(C, x["f0"]).w, x["f10"]).misfit for x in L[2:9]); rtol = 1e-5)
end

@testset "lock: digital loop" begin
    r = bk_ring(2π * BK.R, 2.154, 0.05, 0.044); f0 = bk_flank(r).f0; g = 600.0 / 65536
    run(f; n = 3000, k = 3600.0, o...) = begin; s = BKLoop(32768); c = 32768; for _ in 1:n; p = bk_ports(r, f + (c - 32768) * g); c = bk_loop_step(s, round(Int, k * p.drop), round(Int, k * p.through); o...); end; (f + (c - 32768) * g - f0, s.locked); end
    for f in (-5.0, 0.0, 20.0, 150.0); e, l = run(f); @test l && abs(e) < 0.05; end; @test abs(run(0.0; k = 900.0)[1]) < 0.1; @test !run(0.0; n = 40)[2]; @test abs(run(0.0; trim = 400)[1]) > 0.2; @test !run(-100.0)[2]
    s = BKLoop(1000); bk_loop_step(s, 50, 0); @test s.acc >> 8 == 1000 && !s.locked; for _ in 1:10^4; bk_loop_step(s, 0, 4095); end; @test s.acc == 0; for _ in 1:10^5; bk_loop_step(s, 4095, 0); end; @test s.acc == 1 << 24 - 1
end
