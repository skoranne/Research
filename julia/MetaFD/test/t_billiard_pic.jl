# Parts, receiver, corners and digital part of the billiard chip (src/billiard_pic.jl). References: the independent compact-scheme FDTD of src/pic2d.jl (bend losses), self-image
# length of a two-mode box, unitarity, Monte Carlo of the keyed symbols, NIST's formula for the health tests, exact limits. Golden: test/golden/billiard_pic.toml.
# The layout itself is checked by billiard_pic/check_layout.py --plant (KLayout and gdstk).
using MetaFD, Random, Statistics, LinearAlgebra, SpecialFunctions, TOML
addon("fdtd2d_te.jl"); addon("pic2d.jl"); addon("pic_trans.jl"); addon("billiard.jl"); addon("billiard_wave.jl"); addon("billiard_pic.jl")

@testset "chip: boxes by mode propagation" begin
    n1, n2 = bp_neff(), bp_ox(); @test n1 ≈ 1.8718 atol = 1e-4; @test bp_neff(; t = 0.3) ≈ 1.7258 atol = 1e-4; @test 1.5e-5 < (bp_neff(0.94, 125.0) - n1) / 100 < 2.5e-5 && bp_neff(0.95) < n1
    a, b = (pic_slab_mode(n1, n2, 0.7, 0.94; pol = :E, m).neff for m in 0:1); @test isnan(pic_slab_mode(n1, n2, 0.7, 0.94; pol = :E, m = 2).neff); Lp = 0.94 / 2(a - b); S = bp_mmi_map(0.7, [0.0, 2Lp, Lp], [-0.15, 0.15], [-0.15, 0.15]; wa = 0.35)      # two modes: bar at 2 L, crossed at L
    P = abs2.(S); @test P[1, 1, 2] ≈ P[1, 1, 1] rtol = 1e-9; @test P[2, 1, 3] ≈ P[1, 1, 1] rtol = 1e-6; @test S[:, :, 1] ≈ transpose(S[:, :, 1])
    for k in (:split6, :split10, :split2, :coupler, :hybrid); e = bp_ends(k); s = bp_mmi_map(BP[k].W, [BP[k].L], e...)[:, :, 1]; @test all(0.85 .< vec(sum(abs2, s; dims = 1)) .<= 1.0); end
    s = bp_mmi_map(BP.split6.W, [BP.split6.L], bp_ends(:split6)...)[:, 1, 1]; q = bp_split(s); @test s ≈ reverse(s) rtol = 1e-6; c = bp_mmi_map(BP.coupler.W, [BP.coupler.L], bp_ends(:coupler)...)[:, :, 1]; @test abs(abs(rad2deg(angle(c[1, 1] / c[2, 1]))) - 90) < 3
    # an ideal hybrid: quarter-turn phases, no residue, efficiency 1
    I = [0.5 0.5; 0.5 0.5im; 0.5 -0.5im; 0.5 -0.5]; h = bp_hybrid(I); @test maximum(abs, h.loss_dB) < 1e-12 && abs(h.angle) < 1e-9 && h.ratio ≈ 1 && maximum(abs, h.cm) < 1e-12 && h.efficiency ≈ 1
    J = copy(I); J[2, 2] *= cis(0.1); J[3, 2] *= cis(0.1); @test abs(bp_hybrid(J).angle) ≈ rad2deg(0.1); J = copy(I); J[1, 2] *= sqrt(1.2); J[4, 2] *= sqrt(0.8); @test bp_hybrid(J).cm[1] ≈ 0.2
    h = bp_hybrid(bp_mmi_map(BP.hybrid.W, [BP.hybrid.L], bp_ends(:hybrid)...)[:, :, 1]); golden("billiard_pic", "split6_loss" => q[1], "split6_spread" => q[2], "hybrid_angle" => h.angle, "hybrid_ratio" => h.ratio, "hybrid_cm" => h.cm[1], "hybrid_eff" => h.efficiency; rtol = 1e-6)
end

@testset "chip: FDTD of the parts" begin
    old = (wg = 0.45, n1 = bp_neff(; t = 0.3), h = 0.04); b = -10log10(bp_bend(5.0; old...)); @test b ≈ 2.4026 rtol = 0.03                                                        # pic2d.jl, compact scheme: 2.4026 dB for a guide of 0.45 um in a film of 0.3 um
    @test 10log10(1 / bp_bend(10.0; old...)) ≈ 0.3297 rtol = 0.15                                                         # pic2d.jl: 0.3297 dB
    e = bp_ends(:split2); q = bp_mmi(BP.split2.W, BP.split2.L, e...; h = 0.04); s = abs2.(q.S[:, 1]); m = bp_mmi_map(BP.split2.W, [BP.split2.L], e...)[:, 1, 1]
    @test s[1] ≈ s[2] rtol = 1e-2; @test 0.94 < sum(s) < 1 && abs(sum(s) - sum(abs2, m)) < 0.05 && q.R[1] < 1e-3 && q.residual < 1e-2
    x = bp_crossing(BP.cross.wc, BP.cross.Lt; BP.cross.Lb, h = 0.04); @test x.through > 0.98 && x.side < 1e-4 && x.back < 1e-3; p = bp_port(; w = 1.0, h = 0.04); @test p.back < 5e-3; @test p.overlap ≈ 0.9463 atol = 1e-3
    golden("billiard_pic", "bend5_dB" => b, "split2_sum" => sum(s), "cross_through" => x.through, "port_overlap" => p.overlap; rtol = 1e-6)
end

@testset "chip: receiver and symbols" begin
    q = bp_receiver(; P = 1e-4, R = 0.7, Id = 0.0, rin = 0.0); @test q.shot ≈ 4 * 1.602176634e-19 * 0.7e-4 * 5e8; @test q.thermal > 4 * 1.380649e-23 * 298.15 * 5e8 / 5e3 && q.dark == 0 && q.excess == 0
    @test bp_receiver(; P = 1e-4, R = 0.7, T = 125.0).thermal / bp_receiver(; P = 1e-4, R = 0.7).thermal ≈ 398.15 / 298.15; @test bp_receiver(; P = 2e-4, R = 0.7).excess ≈ 4bp_receiver(; P = 1e-4, R = 0.7).excess
    @test bp_receiver(; P = 1e-4, R = 0.7, cm = 0.1).excess ≈ 1e-14 * (1.4e-5)^2 * 5e8; @test q.clear ≈ q.shot / q.thermal
    g = bl_apsk_rings(2); p = bp_symbols(0.0im, 1.0, g, 8); @test maximum(abs, p .- 1 / 16) < 1e-9
    r = Xoshiro(4); for (e, v, A) in ((0.6 + 0.3im, 0.5, [1.0 0; 0 1.0]), (0.4 - 0.7im, 0.8, [1.0 0; 0.2 0.8]))                 # Monte Carlo of the definition
        c = zeros(16); n = 400_000; for _ in 1:n; z = e + sqrt(v / 2) * complex(randn(r), randn(r)); w = A * [real(z), imag(z)]; c[bl_apsk(complex(w...), 2, 8)+1] += 1 / n; end; p = bp_symbols(e, v, g, 8; A, m = 96); @test sum(p) ≈ 1 atol = 1e-5; @test maximum(abs, p - bp_symbols(e, v, g, 8; A)) < 2e-4; @test maximum(abs, c - p) < 4sqrt(0.25 / n); end
    @test bp_guess_noise(1.0, 0.0) ≈ 1 / 16 rtol = 1e-6; k = [bp_guess_noise(1.0, x) for x in (0.01, 0.1, 1.0, 30.0)]; @test issorted(k) && k[4] > 0.7; u = [bp_guess_noise(1.0, 0.1; n) for n in (400, 1600)]; @test u[1] ≈ u[2] rtol = 5e-3
    h = bp_health(1.0); @test h.repeat == 21 && h.proportion == 311                                                              # SP 800-90B, 4.4.1 and 4.4.2: 21; CRITBINOM(512, 1/2, 1 - 2^-20) + 1 = 311
    B = BigFloat; H = 2.0; cdf(c) = sum(binomial(big(512), j) * B(0.25)^j * B(0.75)^(512 - j) for j in 0:c); c = bp_health(H).proportion - 1; @test cdf(c) >= 1 - B(2)^-20 > cdf(c - 1) && bp_health(H).repeat == 11
    golden("billiard_pic", "guess_01" => k[2], "guess_1" => k[3]; rtol = 1e-6)
end

@testset "chip: codes, copper, silicon, gain layer" begin
    r2 = round(Int, 8 * 32.0^2 * log(2)); ok = all(bp_code_symbol(i, q, r2) == bl_apsk(complex(2i + 1, 2q + 1) * cis(1e-9), 2, 8; rings = [sqrt(r2 - 1e-6)]) for i in -128:127, q in -128:127 if abs(2i + 1) != abs(2q + 1)); @test ok
    @test bp_code_symbol(3, 3, r2) == 1 && bp_code_symbol(-4, 3, r2) == 3 && bp_code_symbol(-4, -4, r2) == 5 && bp_code_symbol(3, -4, r2) == 7; p = bp_adc(8, 32.0); @test sum(p) ≈ 1; @test 3.8 < -log2(maximum(p)) < 4 && maximum(bp_adc(4, 2.0)) > maximum(p)
    @test bp_copper(0.94) ≈ bl_metal_n(:Cu, 0.94) && bl_reflect(1.726, bp_copper(0.94, 1.39), :E) < bl_reflect(1.726, bp_copper(0.94), :E)
    let (wp, L) = BL_METALS[:Cu], E = 1.239841984 / 0.94, (f, g, _) = L[1]; dr(x) = f * wp^2 / (-E^2 - im * E * g * x); @test bp_copper(0.94, 1.39)^2 - bp_copper(0.94)^2 ≈ dr(1.39) - dr(1.0); end          # only the free electrons change
    @test bp_si(0.94) ≈ 183 && bp_si(0.93) ≈ 209.5 && bp_si(0.94, 125.0) > 183 > bp_si(0.94, -40.0)
    a = bp_gain_layer(0.1, 0.02); @test a.conf ≈ bp_gain_layer(0.1, 0.02; dx = 0.001).conf rtol = 0.05; @test a.neff > bp_neff() && bp_gain_layer(0.1, 0.02; N = 6).conf ≈ 2a.conf
    let n = 1.0001, d = 0.1; z = bp_gain_layer(1e-9 + 0.05, 0.02; n3 = bp_ox(), N = 1); e = 1e-4; u(dn) = pic_stack_modes([(0.0, BP.t, bp_sin(0.94)), (BP.t / 2 + 0.02 + 0.025, 0.008, bp_ox() + dn)], bp_ox(), 0.94; nmodes = 1, dx = 0.002, window = (-1.6, 1.6), pol = :H).neff[1]
        ey = bp_ox() / bp_neff(); @test 0.7 < z.conf / ((u(0.01) - u(-0.01)) / 0.02) < 1.0; end                                    # the index response counts both field components, the confinement only the normal one
    golden("billiard_pic", "gain_conf_100" => a.conf, "adc8_max" => maximum(p); rtol = 1e-6)
end

@testset "chip: transfer matrix and copies" begin
    om = 2π / (2 * 0.94 / 1.726 / 30); w = bw_metal(1.726, bl_metal_n(:Cu, 0.94), om); P = [BWPort(0.22, 1 / 15), BWPort(1.22, 1 / 15)]; Q = [BWPort(3.4, 1 / 15), BWPort(4.78, 1 / 15), BWPort(2.78, 1 / 15)]; t = bl_regular(6, 0.76)
    a = bp_transfer(t, om, 9; wall = w, feeds = P, reads = Q, Tmax = 6.0); b = bp_transfer(t, om, 9; wall = w, feeds = Q, reads = P, Tmax = 6.0); @test a ≈ transpose(b) rtol = 1e-9; @test all(sum(abs2, a; dims = 1) .< 1)                       # reciprocity, no gain
    # continuous light switched on at time 0 and read at the end is the same sum over delays: checks size and phase
    let C = BWCavity(t, 2π / om / 9; wall = w, ports = [P; Q]), n = floor(Int, 6.0 / C.dt), y = zeros(ComplexF64, 3); for (k, h) in ((1.0, cos), (1.0im, sin)); S = BWState(C); o = zeros(5); u = zeros(5); for i in 0:n-1; u[1] = h(om * i * C.dt); bw_step!(S, C, u, o); end; y .+= k .* o[3:5]; end; y .*= cis(-om * (n - 1) * C.dt); @test norm(y - a[:, 1]) < 0.1norm(a[:, 1]); end
    l = [bp_transfer(t, om, 9; wall = w, feeds = P[1:1], reads = Q[1:1], Tmax = T, loss = g)[1] for T in (2.0, 2.02), g in (0.0, 0.8)]; @test (l[2, 2] - l[1, 2]) / (l[2, 1] - l[1, 1]) ≈ exp(-0.8 * 2.01 / 2) rtol = 0.02      # light that arrives after two sides loses 0.8 per side in power
    d = bp_device(6, 0.76, 0.0; rng = Xoshiro(1)); @test d.r == t.r && maximum(abs, collect(d.vx) - collect(t.vx)) < 1e-14; d = bp_device(6, 0.76, 1e-3; rng = Xoshiro(1)); c = bp_transfer(d, om, 9; wall = w, feeds = P, reads = Q, Tmax = 6.0); s = abs(dot(a, c)) / norm(a) / norm(c); @test 0.3 < s < 0.99
    golden("billiard_pic", "transfer_norm" => norm(a), "copy_similarity" => s; rtol = 1e-6)
end

@testset "chip: spec, layout record and digital part" begin
    root = normpath(joinpath(MF_ROOT, "..", "..", "billiard_pic"))
    if !occursin("MetaFD", MF_ROOT); @info "copy made by mutation.jl: no layout beside it"; else                              # in the repository the files must be there
    j = read(joinpath(root, "spec.json"), String); num(k) = parse(Float64, match(Regex("\"$k\":([-0-9.e]+)"), j)[1])
    @test num("bend_radius") == BP.R && num("width") == BP.wg && num("disc") ≈ 22.8 && num("box") == BP.cross.Lb; for k in (:split6, :split10, :split2, :coupler, :hybrid); @test occursin("\"$k\":{\"W\":$(BP[k].W),\"L\":$(BP[k].L)", j); end      # layout and simulation use the same parts
    if Sys.which("iverilog") === nothing; @info "iverilog not found: Verilog of billiard_pic/rtl not run"
    else
        r2 = 5678; g = Xoshiro(2); v = [k < 15000 ? (rand(g, -128:127), rand(g, -128:127)) : (17, -3) for k in 1:20000]; h = bp_health(2.0)
        mktempdir() do d; cd(d) do; run(`iverilog -g2005 -o tb $(joinpath(root, "rtl", "tb.v")) $(joinpath(root, "rtl", "billiard_channel.v"))`); write("in.hex", join([string(mod(i, 256) * 256 + mod(q, 256); base = 16, pad = 4) for (i, q) in v], "\n")); run(pipeline(`vvp tb +r2=$r2 +cr=$(h.repeat) +cp=$(h.proportion)`; stdout = devnull))
            L = [parse.(Int, split(l)) for l in readlines("out.txt")[1:20000]]; @test all(L[k][1] == bp_code_symbol(v[k]..., r2) for k in 1:20000); f = findfirst(l -> l[2] == 1, L); @test f in 15010:15012; end; end
    end; end
end

@testset "chip: what a device key can hold" begin
    g = Xoshiro(3); H0 = randn(g, ComplexF64, 10, 6); u(n) = cis.(2π .* rand(g, n)); P = Diagonal(u(10)) * H0 * Diagonal(u(6)); @test norm(bp_align(H0, P) - H0) / norm(H0) < 1e-10; @test norm(P - H0) / norm(H0) > 0.5
    e = 0.02; q = bp_secret([Diagonal(u(10)) * (H0 + e * randn(g, ComplexF64, 10, 6)) * Diagonal(u(6)) for _ in 1:300], H0); @test q.var ≈ 52e^2 / norm(H0)^2 rtol = 0.02; @test q.dims ≈ 52^2 / 48.5 rtol = 0.03      # 120 real numbers less 15 phases and the scale: tr C = 104/2, tr C^2 = 104/4 + 90/4
    V = [randn(g, ComplexF64, 10, 6) for _ in 1:3]; few(M, r) = bp_secret([H0 + 0.01 * sum(randn(r, ComplexF64, 3) .* V) for _ in 1:M], H0).dims; b = few(3000, g); @test 2 < b < 3.5; @test 1 / mean(1 / few(6, Xoshiro(i)) for i in 1:800) ≈ b rtol = 0.06        # three unknown numbers; six chips give the same answer on average
    @test bp_key_bits(10, 3.0, 1.0) == 20 && bp_key_bits(50.0, 0.2, 0.2e-2) ≈ 50 * log2(101)
    x = randn(g, ComplexF64, 60); r(x) = [real(x); imag(x)]; B = hcat([r(vec(im .* H0 .* ((1:10) .== k))) for k in 1:10]..., [r(vec(im .* H0 .* ((1:6)' .== k))) for k in 1:6]..., r(vec(H0))); y = r(x) - B * (B \ r(x)); v = 0.01 * norm(H0)^2 / 104
    @test bp_channel_bits(reshape(x, :, 1), H0, 0.01) ≈ log2(1 + sum(abs2, y) / v) / 2; @test bp_channel_bits([vec(im .* H0 .* ((1:10) .== 3)) vec(2 .* H0)], H0, 0.01) < 1e-9; @test bp_channel_bits([x 1.0im .* x], H0, 0.01) > 1.9bp_channel_bits(reshape(x, :, 1), H0, 0.01)      # outer phases and power tell nothing
end

@testset "chip: rough walls" begin
    t = bl_regular(6, 0.76); r = [bp_rough(t, 2.0, 0.002, 900.0; rng = Xoshiro(i)) for i in 1:60]; for w in (0, 1); @test mean(abs2(g(w, s)) for g in r for s in 0:0.05:4.7) ≈ 4 * 2 / π * atan(1.8) rtol = 0.05; end; @test r[1](1, 0.3) ≈ r[1](1, 0.3 + t.per) && r[1](0, 0.3) ≈ r[1](0, 0.3 + 2π * t.r)
    om = 2π / (4 * 0.94 / 1.872 / 30); w = bw_metal(1.872, bl_metal_n(:Cu, 0.94), om); P = [BWPort(0.22, 0.05), BWPort(2.22, 0.05)]; Q = [BWPort(0.78, 0.05), BWPort(3.4, 0.05), BWPort(4.6, 0.05)]; f(t, P, Q; o...) = bp_transfer(t, om, 9; wall = w, feeds = P, reads = Q, Tmax = 6.0, o...); a = f(t, P, Q)
    δ = 1e-4; c = δ / sind(60); v = collect(zip(t.vx, t.vy)); v[2] = v[2] .+ c .* (t.tx[1], t.ty[1]); v[3] = v[3] .- c .* (t.tx[3], t.ty[3]); m = BLTable(v, t.r); @test m.d[2] - t.d[2] ≈ δ rtol = 1e-6                            # wall 2, which has no port, moved outwards
    fx(p) = (i = floor(Int, p.s) + 1; x = t.vx[i] + (p.s - t.s[i]) * t.tx[i]; y = t.vy[i] + (p.s - t.s[i]) * t.ty[i]; BWPort(m.s[i] + (x - m.vx[i]) * m.tx[i] + (y - m.vy[i]) * m.ty[i], p.w)); b = f(m, fx.(P), fx.(Q)); q = f(t, P, Q; rough = (i, s) -> i == 2 ? δ : 0.0); @test norm(b - a) / norm(a) > 0.02; @test norm(b - q) < 0.05 * norm(b - a)
    b = f(BLTable(collect(zip(t.vx, t.vy)), t.r - δ), P, Q); q = f(t, P, Q; rough = (i, s) -> i == 0 ? δ : 0.0); @test norm(b - q) < 0.15 * norm(b - a); q = f(t, P, Q; rough = (i, s) -> i == 2 && s > 5 ? δ : 0.0); @test q == a                                       # the disc; a wall sees only its own displacement
    a = f(t, P, Q; loss = 1.0, Tmax = 16.0); R = bp_sense(t, om, 9; wall = w, ports = [P; Q], loss = 1.0, Tmax = 16.0); u = bp_rough(t, 1e-5, 0.02, 2om; rng = Xoshiro(2)); p = bp_shift_matrix(R, [u(i, s) for (i, s) in zip(R.wall, R.s)], om, 3); d = f(t, P, Q; loss = 1.0, Tmax = 16.0, rough = u) - a; @test norm(d - p) < 0.05 * norm(d)      # reciprocity against a run with rough walls
    c = bp_rough_columns(R, t, om, 3, 1e-3, 0.02, 2om); z = zeros(3, 2); for i in 1:400; h = bp_rough(t, 1e-3, 0.02, 2om; rng = Xoshiro(i)); z .+= abs2.(bp_shift_matrix(R, [h(i, s) for (i, s) in zip(R.wall, R.s)], om, 3)) ./ 400; end; @test sum(z) ≈ sum(abs2, c) rtol = 0.1; @test vec(z) ≈ vec(sum(abs2, c; dims = 2)) rtol = 0.15
    golden("billiard_pic", "sense_change" => norm(p) / norm(a), "rough_columns" => norm(c) / norm(a), "channel_bits" => bp_channel_bits(c, a, 1e-4), "rough_copy" => norm(d) / norm(a); rtol = 1e-5)
end
