# Squeezed-light processor (src/cvqpu.jl). References: Brown-Maclay and Helfer-Lang closed forms, the planar Green's-function engine, an RK4 integration of the
# guide, the high-finesse OPO formula, the cavity-field overlap of spdc.jl, the 3D FDTD harmonic of epic_ocs, two-mode-squeezed-state identities, precision matrices.
addon("vacuumqed.jl"); addon("spdc.jl"); addon("pgocs.jl"); addon("ocs_cad.jl"); addon("fdtd2d_te.jl"); addon("pic2d.jl"); addon("cvqpu.jl")
using LinearAlgebra, Random
const CQ = Main.CVQPU
const CQV = Main.VacuumQED
const CQP = Main.PGOCS

@testset "cvqpu: vacuum" begin
    b = CQ.bm_image(0.7, 0.2); @test b.rho ≈ -π^2 / (720 * 0.7^4) rtol = 1e-9
    E, B, _ = CQV.correlators(CQV.Planar(CQV.PEC(), CQV.PEC(), 0.7), 0.2); @test b.E2 ≈ tr(E) rtol = 1e-7; @test b.B2 ≈ tr(B) rtol = 1e-7
    for c in (0.05, 1.0, 13.65, 1e3)
        h = CQ.hl_coefficients(c); p = CQ.hl_closed(c); E, B, _ = CQV.correlators(CQV.Planar(CQV.nondispersive(1 + c)), 1.0)
        for k in keys(h); @test h[k] ≈ p[k] rtol = 1e-9; end                                      # integral = printed closed forms, eqs. 28-48
        @test [h.Ez, h.ET, h.Bz, h.BT] ≈ [E[3, 3], E[1, 1] + E[2, 2], B[3, 3], B[1, 1] + B[2, 2]] rtol = 1e-7
        @test !isapprox(CQ.hl_closed(c; bt_divide = true).BT, h.BT; rtol = 0.1)
    end
    h = CQ.hl_coefficients(1e-5); u = 1e-5 / (4π^2); @test [h.Ez, h.ET, h.Bz, h.BT, h.rho] ≈ u .* [9 / 80, 7 / 40, -1 / 80, -3 / 40, 1 / 10] rtol = 1e-4
    h = CQ.hl_coefficients(1e10); @test h.Ez + h.ET ≈ 3 / (16π^2) rtol = 1e-3                     # perfect conductor
    cs = 10:0.05:18; m = argmax(c -> CQ.hl_coefficients(c).rho, cs); @test m ≈ 13.65 atol = 0.1; @test CQ.hl_coefficients(m).rho ≈ 0.0034 atol = 5e-5
    @test CQ.vacuum_kerr_shift(3 / (16π^2)) ≈ 3 * (4 * 2.14^2 * 8.854e-12 * 2.998e8 * 1.8e-19 / 3) * 6.783e7 / 4.28 rtol = 2e-3
    @test 1e-14 < CQ.vacuum_kerr_shift(3 / (16π^2)) < 1e-12
end

"Squeezing in a guide by RK4: dV/dz = -(a1 + 2 s G e^{-a2 z/2}) V + a1."
function cq_rk4(V, G, a1, a2, L, s; n = 4000)
    h = L / n; f(z, v) = -(a1 - 2s * G * exp(-a2 * z / 2)) * v + a1
    for k in 0:n-1; z = k * h; p = f(z, V); q = f(z + h / 2, V + h / 2 * p); r = f(z + h / 2, V + h / 2 * q); w = f(z + h, V + h * r); V += h / 6 * (p + 2q + 2r + w); end
    V
end
@testset "cvqpu: source" begin
    G = sqrt(120 * 0.03)
    for s in (-1, 1)
        @test CQ.single_pass(120.0, 0.03, 0.6; a = 0.2)[s < 0 ? 1 : 2] ≈ cq_rk4(1.0, G, 0.2, 0.0, 0.6, s) rtol = 1e-9
        o = CQ.OPO(eta = 120.0, L = 0.6, a1 = 0.02, a2 = 0.07, P = 0.03); @test CQ.opo_quadratures(o)[s < 0 ? 1 : 2] ≈ cq_rk4(1.0, G, 0.02, 0.07, 0.6, s) rtol = 2e-3
        # back mirror: noise after the first pass
        o = CQ.OPO(eta = 120.0, L = 0.6, R1 = 0.7, a1 = 0.2, P = 0.03); @test CQ.opo_quadratures(o)[s < 0 ? 1 : 2] ≈ cq_rk4(1.0, G, 0.2, 0.0, 0.6, s) rtol = 1e-9
    end
    a, g = 0.2, G; @test CQ.single_pass(120.0, 0.03, 0.6; a)[1] ≈ (1 - a / (a + 2g)) * exp(-(a + 2g) * 0.6) + a / (a + 2g)
    @test CQ.opo_segment(1.0, 0.3, 0.15) ≈ 1.3 && CQ.opo_segment(0.4, 0.0, 0.0) == 0.4
    # high finesse: V = 1 -+ esc 4x/((1 -+ x)^2 + w^2), x = sqrt(P/Pth), w = f/(linewidth/2)
    mk(P) = CQ.OPO(eta = 120.0, L = 0.5, R1 = 0.9995, R2 = 0.99, a1 = 0.004, P = P); Pt = CQ.opo_threshold(mk(1.0))
    for x in (0.2, 0.7), w in (0.0, 1.5)
        o = mk(x^2 * Pt); m, p = CQ.opo_quadratures(o; f = w * CQ.opo_linewidth(o) / 2); e = CQ.opo_escape(o)
        @test m ≈ 1 - e * 4x / ((1 + x)^2 + w^2) atol = 5e-3; @test p ≈ 1 + e * 4x / ((1 - x)^2 + w^2) rtol = 2e-2
    end
    @test CQ.opo_quadratures(mk(0.9999Pt))[2] > 1e6 && CQ.opo_quadratures(mk(1.0001Pt))[2] == Inf
    o = CQ.OPO(eta = 120.0, L = 0.5, R1 = 1.0, R2 = 0.4, P = 0.002); m, p = CQ.opo_quadratures(o); @test m * p ≈ 1 rtol = 1e-9; @test m < CQ.single_pass(120.0, 0.002, 0.5)[1]
    o = CQ.OPO(eta = 120.0, L = 0.5, R1 = 0.9, R2 = 0.4, a1 = 0.1, a2 = 0.2, P = 0.002); for f in (0.0, 1e9, 1e10); m, p = CQ.opo_quadratures(o; f); @test m * p >= 1; end
    @test all(CQ.opo_quadratures(CQ.OPO(eta = 120.0, L = 0.5, R1 = 0.9, R2 = 0.4, a1 = 0.1, P = 0.0)) .≈ 1)
    L = 300 * 1.311 / 2 / 2.14                                                                       # resonant film; residual: pump-counterpropagating terms, order 1/(k L)
    for (n1, n3) in ((1.0, 1.0), (0.2, 0.5), (0.05, 0.3)), f in (0.0, 3e10, 1e11); @test CQ.cavity_pairs_opo(L, 2.14, n1, n3, 1e-3, f) ≈ CQ.cavity_pairs_green(L, 2.14, n1, n3, 1e-3, f) rtol = 5e-4; end
    P1 = CQ.shg_drive(0.007, 122.5, 1.0); @test P1 * tanh(sqrt(122.5 * P1))^2 ≈ 0.007 rtol = 1e-9; @test P1 > 0.007
end

@testset "cvqpu: coupling against 3D FDTD" begin
    m1 = pic_slab_mode(MetaFD.sellmeier_LN(1.31), 1.0, 0.6, 1.31; pol = :E); m2 = pic_slab_mode(MetaFD.sellmeier_LN(0.655), 1.0, 0.6, 0.655; pol = :E)
    # rows of epic_ocs/out/fdtd/shg.txt (tests run on a copy without epic_ocs): pump V/nm, P(2w)/P(w). 30 nm grid: 1.5 %
    for (E, ratio) in ((0.0999855, 0.0107371), (0.19996, 0.0420388))
        @test tanh(sqrt(CQ.shg_film_ratio(E * 1e9, m1, m2, 0.6, 1.31, 0.84, 36.09, 4.23513; xs = 1.92)))^2 ≈ ratio rtol = 0.015
    end
end

@testset "cvqpu: Gaussian states" begin
    r = 0.8; tms(e) = CQ.cluster_state(exp(-2r), exp(2r), ones(1, 1); etaA = e, etaB = e)
    @test CQ.log_negativity(tms(1.0), [1]) ≈ 2r / log(2) rtol = 1e-10
    @test CQ.log_negativity(tms(0.6), [1]) ≈ -log2(0.6exp(-2r) + 0.4) rtol = 1e-10
    @test CQ.symplectic_eigenvalues(tms(1.0)) ≈ [1, 1] && all(CQ.symplectic_eigenvalues(tms(0.6)) .> 1)
    @test CQ.symplectic_eigenvalues(CQ.squeezed_state([3.0, 0.5], [3.0, 8.0])) ≈ [2, 3]
    W = CQ.homodyne(tms(1.0), [1], [2], [0.0]); @test sort(diag(W)) ≈ [1 / cosh(2r), cosh(2r)] rtol = 1e-10
    rng = Xoshiro(3); U = Matrix(qr(randn(rng, ComplexF64, 3, 3)).Q); V = CQ.squeezed_state([0.2, 1.0, 4.0], [6.0, 1.5, 0.3])
    @test CQ.symplectic_eigenvalues(CQ.passive(V, U)) ≈ CQ.symplectic_eigenvalues(V) rtol = 1e-9
    @test CQ.passive(CQ.vacuum_state(3), 0.7U) ≈ I; @test_throws ArgumentError CQ.passive(V, 1.1U)
    @test CQ.passive(V, fill(1.0im, 1, 1) .* Matrix(I, 3, 3))[1, 1] ≈ V[4, 4]                        # i a: x -> -p
    V = CQ.passive(V, U); sg = [0.3, 0.0, 0.2]; ts = range(-8, 8; length = 161); w = exp.(-ts .^ 2 ./ 2); w ./= sum(w); A = zeros(6, 6)
    for (a, p) in zip(ts, w), (b, q) in zip(ts, w); A .+= p * q .* CQ.passive(V, Diagonal(cis.([sg[1] * a, 0.0, sg[3] * b]))); end
    @test CQ.phase_noise(V, sg) ≈ A rtol = 1e-9
    # conditioning through the precision matrix of the measured quadratures and the kept modes
    th = [0.4, -1.1]; R = CQ.passive(V, Diagonal(cis.([0.0, -th[1], -th[2]]))); ix = [1, 4, 2, 3]; Q = inv(R[ix, ix])
    @test CQ.homodyne(V, [1], [2, 3], th) ≈ inv(Q[1:2, 1:2]) rtol = 1e-9
end

@testset "cvqpu: plane, mesh, cluster" begin
    for q in (2, 3, 4)
        P = CQP.Plane(q); M = CQ.plane_unitary(P); n = P.n; @test M * M' ≈ I && M' * M ≈ I
        @test count(>(0), M) == n * (q + 1) && length(unique(round.(M; digits = 10))) == 2 && maximum(M) > abs(minimum(M))
        m = CQ.mesh_decompose(M'); @test CQ.mesh_transfer(m) ≈ M' && CQ.mesh_depth(m) == n && length(m.cells) == n * (n - 1) ÷ 2
        @test all(allunique(vcat(([j, j + 1] for (l, j, _) in m.cells if l == k)...)) for k in 1:n)      # no mode in two cells of a layer
        @test CQ.mesh_transfer(m; eta = 0.9) ≈ 0.9^(n / 2) .* M'
        T = CQ.mesh_transfer(m; eta = 0.9, balanced = false); s = svdvals(T); @test 0.9^(n / 2) <= minimum(s) + 1e-12 && maximum(s) < 1
        Vm, Vp = 0.1, 14.0; V = CQ.cluster_state(Vm, Vp, M; etaA = 0.8, etaB = 0.7, sigma = 0.05); s = CQ.nullifiers(V, M)
        @test all(s .≈ CQ.pair_variance(Vm, Vp, 0.8, 0.7, 0.05)); @test all(CQ.nullifiers(CQ.cluster_state(Vm, Vp, M), M) .≈ Vm)
        @test all(CQ.nullifiers(CQ.vacuum_state(2n), M) .≈ 1) && CQ.vlf_margin(CQ.nullifiers(CQ.vacuum_state(2n), M), M, P) < 0
        @test CQ.vlf_margin(s, M, P) ≈ 10log10(maximum(M) / s[1])
        @test all(CQ.symplectic_eigenvalues(V) .> 1 - 1e-9)
        a = [CQ.pair_negativity(CQ.cluster_state(0.03, 35.0, M), P, i, j, (1.2, 0.3, -0.5, 0.2, 0.1)) for (i, j) in ((0, 1), (0, n - 1), (2, 5))]
        @test all(x -> isapprox(x, a[1]; rtol = 1e-8), a)                                                # every pair is alike
    end
    # bound: products of a state of point i and one of line k cannot violate Var(d_i) + Var(d_k) >= 4 |M_ik|
    rng = Xoshiro(5); w = 0.5; lowest = Inf
    for _ in 1:2000; a, b = exp.(1.5 .* randn(rng, 2)); lowest = min(lowest, 1 / a + w^2 * b + 1 / b + w^2 * a); end
    @test lowest >= 4w && lowest < 4w * 1.02
    for n in (2, 5, 8), _ in 1:4                                                                       # any orthogonal matrix, either sign of the determinant
        O = Matrix(qr(randn(rng, n, n)).Q); O[:, 1] .*= rand(rng, (-1, 1)); m = CQ.mesh_decompose(O); @test CQ.mesh_transfer(m) ≈ O && CQ.mesh_depth(m) <= n
    end
    @test_throws ArgumentError CQ.mesh_decompose([1.0 0.2; 0.0 1.0])
    P = CQP.Plane(2); M = CQ.plane_unitary(P); V = CQ.cluster_state(0.05, 25.0, M; etaA = 0.9, etaB = 0.85)
    a = CQ.pair_program(P, 0, 1, (1.0, 2.0, 3.0, 4.0, 5.0)); @test count(==(1.0), a) == 1 && count(==(2.0), a) == 4 && count(==(3.0), a) == 2 && count(==(4.0), a) == 1 && count(==(5.0), a) == 4
    @test a[7+CQP.line_through(P, 0, 1)+1] == 1.0
    th, e = CQ.optimise_program(V, P); @test e >= CQ.pair_negativity(V, P, 0, 1) > 0; @test e ≈ CQ.pair_negativity(V, P, 3, 6, th) rtol = 1e-8
    @test e >= maximum(CQ.pair_negativity(V, P, 0, 1, Tuple(π .* rand(rng, 5))) for _ in 1:2000)
    @test CQ.pair_negativity(CQ.vacuum_state(14), P, 0, 1, th) == 0
end

@testset "cvqpu: optimiser" begin
    kw = (eta = 120.0, a1 = 0.023, a2 = 0.07, R1 = 0.99, ng = 2.25, lam = 1.311, etaA = 0.8, etaB = 0.7, sigma = 0.03, f = 1e8, Lmax = 0.4, Pmax = 0.004, xmax = 0.8)
    r = CQ.optimise_source(; kw...); o = r.opo; @test o.P <= 0.004 * (1 + 1e-12) && o.L <= 0.4 && sqrt(o.R1 * o.R2) * exp(-o.a1 * o.L + CQ.opo_gain(o)) <= 0.8 + 1e-12
    rng = Xoshiro(7); best = Inf
    for _ in 1:20000
        p = CQ.OPO(eta = 120.0, L = 0.05 + 0.35rand(rng), R1 = 0.99, R2 = 0.98rand(rng), a1 = 0.023, a2 = 0.07, P = 0.004rand(rng)^0.3)
        sqrt(p.R1 * p.R2) * exp(-p.a1 * p.L + CQ.opo_gain(p)) <= 0.8 || continue
        best = min(best, CQ.pair_variance(CQ.opo_quadratures(p; f = 1e8)..., 0.8 * (0.8 + 0.2rand(rng)), 0.7, 0.03))
    end
    @test best * 0.97 < r.s <= best
    for (a, b) in ((0.9, 0.5), (0.7, 0.7), (0.5, 0.9)); t = CQ.best_pad(0.1, 12.0, a, b, 0.05); f(x) = CQ.pair_variance(0.1, 12.0, a * x, b, 0.05); @test f(t) <= minimum(f, 0.01:0.01:1.0) + 1e-12; end
end

@testset "cvqpu: tool" begin
    text = CQ.json_string(CQ.cv_example_spec()); spec = CQ.json_parse(text); spec["q"] = [2, 4]
    b = CQ.budget(spec, 7); @test CQ.dB(b.B) ≈ 0.5 + 8 * 0.05522238 + 6 * 0.0116 - 10log10(0.9 * 1.239841984 / 1.311 / 1.01) rtol = 1e-9; @test CQ.dB(b.A) ≈ CQ.dB(b.B) - 7 * 0.05522238 rtol = 1e-9
    r = CQ.cv_design(spec); d = CQ.json_parse(CQ.json_string(r.design)); v = d["verdict"]
    @test v["meets_nullifier"] == (v["nullifier_dB"] >= 10) == false && v["fully_inseparable"] && !v["meets_all"] && !v["fault_tolerant"] && v["classically_simulable"]
    @test d["plane"]["q"] == 2 && d["source"]["total_pump_W"] <= 0.1 + 1e-9 && d["source"]["pump_W"] < d["source"]["threshold_W"]
    # the interferometer rebuilt from the JSON alone is the plane
    T = Matrix{Float64}(I, 7, 7); for c in d["mesh"]["cells"]; t = c["theta"]; k = c["mode"]; T[k:k+1, :] = [cos(t) -sin(t); sin(t) cos(t)] * T[k:k+1, :]; end
    T = cos.(d["mesh"]["output_phase"]) .* T; D = d["plane"]["difference_set"]; @test all(isapprox(T[k+1, mod(k + e, 7)+1], d["plane"]["weight_incident"]; atol = 1e-5) for k in 0:6 for e in D)
    ex = d["homodyne_program"]["example"]; @test d["homodyne_program"]["line_of_pair"][1][2] == ex["line"] && count(isnothing, ex["angle_points"]) == 2
    x = r.best; @test ex["ebits"] ≈ x.en_ideal rtol = 1e-5; @test x.en <= x.en_ideal + 1e-9 && x.dB_err < x.dB && x.en_direct > x.en_ideal
    @test x.dB > x.dB_no_mirror                                                                      # the cavity earns its place at this pump
    for y in r.runs, t in y.through; @test t.dB < min(y.dB, CQ.dB((1 - CQ.undB(t.loss)) / 2)) && t.margin < 0; end      # squeezed light through the switch: not inseparable
    @test r.runs[2].margin < 0
    l = Dict(r.limits); @test all(l[k] > l["as specified"] for k in keys(l) if k != "as specified" && !startswith(k, "cells at")) && l["cells at their worst wavelength"] < l["as specified"]
    @test r.laser ≈ 14 * (r.drive + 1e-3) * 10^0.46 && r.pmin < 0.1
    golden("cvqpu", "nullifier_dB" => x.dB, "no_mirror_dB" => x.dB_no_mirror, "q4_dB" => r.runs[2].dB, "ebits" => x.en_ideal, "direct" => x.en_direct, "R2" => x.src.opo.R2, "all_improved" => last(r.limits[end]); rtol = 1e-4)
    for (f, bad) in (("format", "x"), ("q", [5]), ("q", Any[])); s = deepcopy(spec); s[f] = bad; @test_throws ArgumentError CQ.cv_design(s); end
    s = deepcopy(spec); delete!(s["optics"], "cell_dB"); @test_throws ArgumentError CQ.cv_design(s)
    s = deepcopy(spec); s["detection"]["responsivity_A_W"]["value"] = 1.2; @test_throws ArgumentError CQ.cv_design(s)
end
