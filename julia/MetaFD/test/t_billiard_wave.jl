# Waves in the billiard cavity (src/billiard_wave.jl). References: exact eigenvalues of the equilateral triangle (Lame) and of the annulus (Bessel), Fresnel reflection
# of copper, conservation laws, reciprocity, the ray code (itself checked against DynamicalBilliards.jl, also directly here), worked examples of NIST SP 800-90B.
# The general solver FDTD2D (staircase walls) runs the same beam, so this file is also a regression test of src/fdtd2d.jl. Golden: test/golden/billiard_wave.toml.
using MetaFD, Random, Statistics, LinearAlgebra, SpecialFunctions, KernelAbstractions
addon("billiard.jl"); addon("billiard_wave.jl")
const BW_LAM = 0.94 / 1.726 / 30; const BW_NM = bl_metal_n(:Cu, 0.94)
bw_put(C, p) = BWState(C, (x, y) -> p(x, y, 0.0), (x, y) -> p(x, y, -C.dt))
bw_mid(C, S) = ((id, e) = bw_density(S, C); s = sum(e); (sum(bw_xy(C.G, I)[1] * v for (I, v) in zip(id, e)) / s, sum(bw_xy(C.G, I)[2] * v for (I, v) in zip(id, e)) / s))

@testset "wave: eigenvalues with walls that cut the grid" begin
    k1(D, h; m = 90, o...) = bw_eigs(bw_matrix(BWGrid(D, h; o...))[1], 0.0, m); tri = BWDomain(bl_regular(3, 0.0)); ex = sort([(4π / 3)^2 * (m^2 + m * n + n^2) for m in 1:6 for n in 1:6])
    e = [k1(tri, 1 / N)[1:12] ./ ex[1:12] .- 1 for N in (20, 40, 80)]; @test all(abs.(e[3]) .< 2e-4) && abs(e[2][1]) < 1.2e-4 && conv_order([4.0, 2, 1], abs.(getindex.(e, 12))) > 3.0
    @test abs(k1(tri, 1 / 40; order = 2)[1] / ex[1] - 1) > 1.5e-3                                                            # what the correction buys
    h = sqrt(k1(BWDomain(bl_regular(6, 0.0)), 1 / 40)[1]); @test h ≈ 2.674946 rtol = 1e-5
    f(k) = besselj0(k) * bessely0(0.4k) - besselj0(0.4k) * bessely0(k); a, b = 4.0, 6.0; for _ in 1:60; c = (a + b) / 2; f(a) * f(c) <= 0 ? (b = c) : (a = c); end
    n = 400; ring = BLTable([(cos(2π * k / n), sin(2π * k / n)) ./ sqrt(cos(π / n)) for k in 0:n-1], 0.4); q = sqrt(k1(BWDomain(ring), 1 / 40)[1]); @test q ≈ a rtol = 4e-5
    A, nodes = bw_matrix(BWGrid(BWDomain(bl_regular(6, 0.76)), 1 / 40)); @test maximum(abs, A - A') < 1e-15 * maximum(abs, A) && size(A, 1) == length(nodes); s = bw_eigs(A, 0.0, 90)[1]
    L = 1e-3; sh = bw_eigs(bw_matrix(BWGrid(tri, 1 / 40); L)[1], 0.0, 90)[1]; @test sh / k1(tri, 1 / 40)[1] ≈ (1 / (1 + 2sqrt(3) * L))^2 rtol = 2e-4        # an inductive wall is a wall moved outwards by L
    W = bw_wedge(0.4); M, _ = bw_matrix(BWGrid(W, 1 / 160)); l = bw_levels(M, 4000.0; m = 60, dens = (3sqrt(3) / 2 - π * 0.16) / 48π); @test length(l.levels) == l.count && issorted(l.levels) && l.levels ≈ filter(<(4000.0), eigvals(Matrix(M)))
    golden("billiard_wave", "tri12_N40" => ex[12] * (1 + e[2][12]), "hex_k1_N40" => h, "ring_k1_N40" => q, "cavity_k2_N40" => s, "wedge_count_4000" => l.count, "wedge_last" => l.levels[end]; rtol = 1e-8)
end

@testset "wave: energy, reciprocity, copper wall" begin
    t = bl_regular(6, 0.76); p = bw_pulse(0.4375, 0.7578, cos(0.7), sin(0.7), 0.05, 0.05, 2BW_LAM); G = Float64[]
    for chi in (0.0, 1e-6)
        C = BWCavity(t, 2BW_LAM / 9; chi); S = bw_put(C, p); e0 = bw_energy(S, C); m = 0.0; for i in 1:1500; bw_step!(S, C); i % 250 == 0 && (m = max(m, abs(bw_energy(S, C) / e0 - 1))); end; @test m < 1e-12; push!(G, sum(abs, S.u))
    end
    @test abs(G[2] / G[1] - 1) > 1e-6                                                                                        # the Kerr run is not the linear one
    let m = 0.3, s = 0.2, r = 0.7, chi = 2.0; e = bw_kerr(m, s, r, chi); @test (1 + 1.5chi * (e^2 + m^2)) * (e - m) + s * e ≈ r; end
    # index change of a plane standing wave: D = E + chi E^3 lowers the frequency by 3 chi E0^2 / 8 (mode of a square)
    sq = bl_regular(4, 0.0); fr(chi, A) = (local C, S, I, z, o, v; C = BWCavity(sq, 1 / 16; chi); f(x, y, t) = A / (π * sqrt(2)) * cospi(x) * cospi(y) * sin(π * sqrt(2) * t); S = BWState(C, (x, y) -> f(x, y, 0.0), (x, y) -> f(x, y, -C.dt)); I = argmax(vec([hypot(bw_xy(C.G, I)...) < 0.06 ? 1.0 : 0.0 for I in 1:C.G.nx*C.G.ny]));
        z = Float64[]; o = S.u[I]; while length(z) < 21; bw_step!(S, C); v = S.u[I]; o < 0 <= v && push!(z, S.t - C.dt * v / (v - o)); o = v; end; 20 / (z[21] - z[1])); r1 = fr(1e-3, 1.0) / fr(0.0, 1.0) - 1; @test r1 ≈ -3e-3 / 8 * 9 / 16 rtol = 0.05            # 9/16: <cos^4>^2 / <cos^2>^2 over 4 with both axes
    w = bw_metal(1.726, BW_NM, 2π / BW_LAM); P = [BWPort(0.22, 1 / 30), BWPort(0.78, 1 / 30), BWPort(1.22, 1 / 30)]; C = BWCavity(t, BW_LAM / 9; wall = w, ports = P)
    run(f, r; g = 0.0, T = 1.6) = (local D, S, a, o, y; D = g == 0 ? C : BWCavity(t, BW_LAM / 9; wall = w, ports = P, gain = g); S = BWState(D); a = zeros(3); o = zeros(3); y = Float64[]; while S.t < T; a[f] = exp(-((S.t - 0.1) / 0.03)^2) * cos(2π / BW_LAM * (S.t - 0.1)); bw_step!(S, D, a, o); push!(y, o[r]); end; y)
    a, b = run(1, 3), run(3, 1); @test maximum(abs, a - b) < 1e-11 * maximum(abs, a); y = run(1, 3; g = 0.4); z = a .* exp.(0.2 .* ((0:length(a)-1) .* C.dt .- 0.1)); @test norm(y - z) < 8e-3 * norm(z) && norm(y - a) > 0.1norm(a)      # gain: same phases
    hx = bl_regular(6, 0.0); R = map(((1, 0), (2, 30))) do (wl, th)
        D = BWCavity(hx, BW_LAM / 11; wall = w); d = (wl == 1 ? -π / 2 : -π / 6) + deg2rad(th); vx, vy = cos(d), sin(d); q = bw_pulse((hx.vx[wl] + hx.vx[wl+1]) / 2 - 0.2vx, (hx.vy[wl] + hx.vy[wl+1]) / 2 - 0.2vy, vx, vy, 0.07, 0.05, BW_LAM); S = bw_put(D, q); e0 = bw_energy(S, D)
        while S.t < 0.4; bw_step!(S, D); end; e = bw_energy(S, D) / e0; @test abs(e - bl_fresnel(1.726, BW_NM, deg2rad(th), :E)) < 0.005; e; end
    # a matched port absorbs a beam at normal incidence and reads the overlap with its mode
    D = BWCavity(hx, BW_LAM / 11; ports = [BWPort(0.5, 0.9)]); S = bw_put(D, bw_pulse(0.0, hx.vy[1] + 0.2, 0.0, -1.0, 0.07, 0.05, BW_LAM)); e0 = bw_energy(S, D); o = zeros(1); y = Float64[]; while S.t < 0.4; bw_step!(S, D, nothing, o); push!(y, o[1]); end
    @test bw_energy(S, D) < 2e-3e0; ov = sum(sqrt(2 / 0.9) * cospi(x / 0.9) * exp(-(x / 0.07)^2) * 1e-3 for x in -0.45:1e-3:0.45)^2 / (0.07 * sqrt(π / 2)); @test sum(abs2, y) * D.dt / e0 ≈ ov rtol = 0.02
    golden("billiard_wave", "refl_0" => R[1], "refl_30_tilted" => R[2], "transmission" => sum(abs2, a) * C.dt, "kerr_shift" => r1, "port_overlap" => sum(abs2, y) * D.dt / e0; rtol = 1e-6)
    @test_throws ArgumentError BWCavity(t, 0.05; gain = 0.1, chi = 1.0); @test_throws ArgumentError BWCavity(t, 0.05; gain = 0.1, sat = 1.0)
    D = BWCavity(t, BW_LAM / 9; wall = w, ports = P, gain = 0.4, sat = 1e-3, om = 2π / BW_LAM); S = BWState(D); u = zeros(3); while S.t < 1.6; u[1] = exp(-((S.t - 0.1) / 0.03)^2) * cos(2π / BW_LAM * (S.t - 0.1)); bw_step!(S, D, u); end; e1 = sum(abs2, S.u)
    e(g) = (local D, S, u; D = BWCavity(t, BW_LAM / 9; wall = w, ports = P, gain = g); S = BWState(D); u = zeros(3); while S.t < 1.6; u[1] = exp(-((S.t - 0.1) / 0.03)^2) * cos(2π / BW_LAM * (S.t - 0.1)); bw_step!(S, D, u); end; sum(abs2, S.u)); @test e(0.0) < e1 < e(0.4)            # saturation lies between no gain and full gain
end

@testset "wave: a beam follows the ray of DynamicalBilliards.jl, then its bundle" begin
    ref = TOML.parsefile(joinpath(TEST_ROOT, "fixtures", "billiard_dynamicalbilliards.toml")); o = [q for q in ref["orbits"] if q["r"] == 0.4][2]; t = bl_regular(6, 0.4); x0, y0, φ = o["start"]
    lam = BW_LAM; w = 0.05; l = 0.04; T = cumsum(o["t"]); ks = 2:5; ts = [(T[i] + T[i-1]) / 2 for i in ks]; mid = [((o["x"][i] + o["x"][i-1]) / 2, (o["y"][i] + o["y"][i-1]) / 2) for i in ks]
    C = BWCavity(t, lam / 9); S = bw_put(C, bw_pulse(x0, y0, cos(φ), sin(φ), w, l, lam)); d = Float64[]; for (τ, m) in zip(ts, mid); while S.t - C.dt / 2 < τ; bw_step!(S, C); end; c = bw_mid(C, S); push!(d, hypot(c[1] - m[1], c[2] - m[2])); end; @test all(d[1:3] .< 0.6w) && d[4] > 4w                    # three flights, two walls and the disc; then spreading wins
    t = bl_regular(6, 0.76); L = (0.4375, 0.7578, cos(0.7), sin(0.7)); C = BWCavity(t, lam / 9); S = bw_put(C, bw_pulse(L..., 0.04, 0.05, lam)); te = [0.08, 0.6, 1.0, 1.6]; c = [(while S.t - C.dt / 2 < τ; bw_step!(S, C); end; bw_mid(C, S)) for τ in te]
    b = bw_bundle(t, L..., 0.04, 0.05, lam, te); r = bw_bundle(t, L..., 0.04, 0.05, lam, te; blur = false); D(q) = [hypot(c[i][1] - q[1][i], c[i][2] - q[2][i]) for i in 1:4]; @test D(b)[1] < 2e-3 && maximum(D(b)) < 0.08 && D(r)[2] < 0.05 && D(r)[4] > 0.25
    # the general solver with staircase walls, at twice the wavelength
    lam2 = 2BW_LAM; h = lam2 / 14; G = BWGrid(BWDomain(t), h); e = [G.inside[i, j] ? 1.0 : Inf for i in 1:G.nx, j in 1:G.ny, k in 1:1]; p = bw_pulse(L..., 0.05, 0.05, lam2); X(i) = G.x0 + (i - 1) * h; Y(j) = G.y0 + (j - 1) * h; E = Float64[]
    q = bw_bundle(t, L..., 0.05, 0.05, lam2, [0.5])
    for sc in (:yee2, :compact4)
        st = FDTD2D(CPU(), Float64, e, h; scheme = sc, periodic_x = false, npml_y = 0); for j in 1:G.ny, i in 1:G.nx; G.inside[i, j] && (st.Ez[i, j, 1] = p(X(i), Y(j), 0.0)); st.Hx[i, j, 1] = L[4] * p(X(i), Y(j) + h / 2, -st.dt / 2); st.Hy[i, j, 1] = -L[3] * p(X(i) + h / 2, Y(j), -st.dt / 2); end
        while st.t < 0.5; step!(st); end; v = [G.inside[i, j] ? st.Ez[i, j, 1]^2 + (st.Hx[i, j, 1]^2 + st.Hx[i, j-1, 1]^2 + st.Hy[i, j, 1]^2 + st.Hy[i-1, j, 1]^2) / 2 : 0.0 for i in 2:G.nx, j in 2:G.ny]; s = sum(v)
        push!(E, hypot(sum(v[i-1, j-1] * X(i) for i in 2:G.nx, j in 2:G.ny) / s - q[1][1], sum(v[i-1, j-1] * Y(j) for i in 2:G.nx, j in 2:G.ny) / s - q[2][1])); end; @test all(E .< 0.03)
    golden("billiard_wave", "beam_x_1" => c[3][1], "beam_y_1" => c[3][2], "beam_x_1.6" => c[4][1], "beam_y_1.6" => c[4][2], "fdtd2d_yee2_dist" => E[1], "fdtd2d_compact4_dist" => E[2]; rtol = 1e-3)
end

@testset "wave: statistics of levels and symbols" begin
    x = -log.(rand(Xoshiro(1), 2000)); a = bw_ks(x, bw_poisson); @test a.p > 0.01 && bw_ks(x, bw_wigner).p < 1e-10 && bw_ks([0.5], identity).D ≈ 0.5; y = sqrt.(-4 / π .* log.(rand(Xoshiro(2), 2000))); @test bw_ks(y, bw_wigner).p > 0.01
    S = [1, 0, 0, 0, 1, 1, 1, 0, 0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 0]; T = [2, 2, 0, 1, 0, 2, 0, 1, 2, 1, 2, 0, 1, 2, 1, 0, 0, 1, 0, 0, 0]       # SP 800-90B, section 6.3
    @test bw_mcv([0, 1, 1, 2, 0, 1, 2, 2, 0, 1, 0, 1, 1, 0, 2, 2, 1, 0, 2, 1]) ≈ 0.5363 atol = 1e-4; @test bw_collision(S) ≈ 0.4483 atol = 1e-4; @test bw_markov(S) ≈ 0.761 atol = 5e-4; @test bw_ttuple(T; cut = 3) ≈ 0.273 atol = 5e-4; @test bw_lrs(T; cut = 3) ≈ 0.6146 atol = 1e-4
    for v in (0, 1); z = [i % 50 == 0 ? 1 - v : v for i in 1:5000]; @test bw_markov(z) ≈ -(log2(0.98) + 127log2(4800 / 4900)) / 128 rtol = 2e-4; end       # long runs of one value: the path that stays
    @test bw_unpack([5, 2], 3) == [1, 0, 1, 0, 1, 0] && bw_mcv(fill(3, 1000)) == 0
    @test bw_guess(0.4cis(0.3), 0.0, 2, 8) == 1.0; @test bw_guess(0.7 + 0im, Inf, 2, 8; n = 100_000) ≈ 1 / 16 rtol = 0.05; @test bw_guess(0.4cis(0.39), 0.01, 2, 8) > bw_guess(0.4cis(0.39), 0.3, 2, 8)
end
