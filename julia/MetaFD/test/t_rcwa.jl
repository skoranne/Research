# src/rcwa.jl (EUV-mask Fourier modal method), src/rcwa_spec.jl (spec/JSON/reference I/O), src/rcwa_gpu.jl (KA kernels on
# CPU here; CUDA paths only in the gpu tier).  References: results/rcwa/{summary,match,conv}.txt, euv_bench/spec.json.
addon("rcwa.jl"); addon("rcwa_spec.jl"); addon("spdc.jl")
isdefined(Main, :LIB_RCWA) || include(joinpath(@__DIR__, "lib_rcwa.jl"))
using .RCWA, .RCWASpec
using LinearAlgebra

const EUV_SPEC = joinpath(TEST_ROOT, "fixtures", "euv_bench", "spec.json")   # subset of euv_bench/, see its README
const EUV_REFS = joinpath(TEST_ROOT, "fixtures", "euv_bench", "refs")
# euv_bench materials (spec.json, n + iκ at 13.5 nm)
euv_eps(n, k) = complex(n, k)^2
const E_TaBN = euv_eps(0.9497, 0.031); const E_Ru = euv_eps(0.8864, 0.017); const E_Si = euv_eps(0.999, 0.0018)
const E_Mo = euv_eps(0.9238, 0.0064); const E_SiO2 = euv_eps(0.978, 0.0108)
const λEUV = 13.5; const ωEUV = 2π / λEUV
"Ru cap + nbil × (Si 4.17 / Mo 2.78) on SiO2 (the euv_bench stack, truncated to nbil bilayers)."
euv_stack(nbil) = UniformStack(vcat([E_Ru], repeat([E_Si, E_Mo], nbil)), vcat([2.5], repeat([4.17, 2.78], nbil)), E_SiO2)
"ls64_11-like line/space: Lx 64 nm, TaBN line [16, 48)."
ls_cell(; eps = E_TaBN, bg = 1.0 + 0im, Lx = 64.0) = MaskCell(Lx, Lx, bg, [Rect(Lx / 4, 3Lx / 4, 0.0, Lx, eps)], 1)
"Contact-hole-like 2D cell: TaBN background with a vacuum square hole."
ch_cell(; L = 128.0, w = 64.0) = MaskCell(L, L, E_TaBN, [Rect((L - w) / 2, (L + w) / 2, (L - w) / 2, (L + w) / 2, 1.0 + 0im)], 2)
"(rs, rp) of order 0 for s and p incidence: 2×2 [rs_s rp_s; rs_p rp_p] (rows = incident pol)."
function r00(L, o, cell, st, h, ω, inc; solver = solve_reflection)
    b0 = solver(L, o, cell, st, h, ω, inc)
    _, rs, rp, _ = reflected_fields(b0, o, cell, inc, ω)
    rs, rp
end
"Efficiency η = (|rs|² + |rp|²) Re kz / Re kz0 summed over propagating orders, per incident pol (spec output convention)."
function total_eff(b0, o, cell, inc, ω)
    _, rs, rp, kz = reflected_fields(b0, o, cell, inc, ω)
    [sum((abs2(rs[p, i]) + abs2(rp[p, i])) * real(kz[i]) / real(kz[1]) for i in 1:length(o) if abs(imag(kz[i])) < 1e-12) for p in 1:2]
end

@testset "unpatterned absorber == scalar Airy/Fresnel stack (s, p, oblique, conical)" begin
    # a uniform 'patterned' layer (no rects) over Ru + 5 bilayers: every order decouples; order 0 must equal the
    # independent scalar recursion (lib_rcwa.jl airy_r). Spec convention: r_p = H-field Fresnel ratio = −(tangential-E ratio).
    st = euv_stack(5); h = 60.0
    cell = MaskCell(64.0, 64.0, E_TaBN, Rect[], 1)
    o = orders_1d(3); L = layer_matrices(cell, o)
    epsl = vcat([1.0 + 0im, E_TaBN], st.eps, [st.eps_sub]); ds = vcat([h], st.d)
    for (sx, sy) in ((0.0, 0.0), (0.1045, 0.0), (0.0, 0.1045), (0.0578, 0.1458))
        inc = Incidence(ωEUV * sx, ωEUV * sy)
        rs, rp = r00(L, o, cell, st, h, ωEUV, inc)
        as = airy_r(epsl, ds, ωEUV, ωEUV * hypot(sx, sy), :s); ap = airy_r(epsl, ds, ωEUV, ωEUV * hypot(sx, sy), :p)
        @test abs(rs[1, 1] - as) < 1e-13
        @test abs(rp[2, 1] - ap) < 1e-13
        @test abs(rs[2, 1]) < 1e-14 && abs(rp[1, 1]) < 1e-14          # no s/p mixing for a uniform layer
        @test maximum(abs, rs[:, 2:end]) < 1e-14                        # no diffraction
        # eigen-free (Redheffer doubling) CPU reference path solves the same problem
        rs2, rp2 = r00(L, o, cell, st, h, ωEUV, inc; solver = solve_reflection_doubling)
        @test abs(rs2[1, 1] - as) < 1e-12 && abs(rp2[2, 1] - ap) < 1e-12
    end
    # flat mirror helper and the two stack recursions (2x2 matrix form vs scalar s/p form)
    for kρ in (0.0, 0.05, 0.2)
        R0, _ = flat_mirror_rho(st, ωEUV, kρ, 0.0)
        a_s = airy_r(vcat([1.0 + 0im], st.eps, [st.eps_sub]), st.d, ωEUV, kρ, :s)
        a_p = airy_r(vcat([1.0 + 0im], st.eps, [st.eps_sub]), st.d, ωEUV, kρ, :p)
        Ys, Yp = stack_admittance_sp(st, ωEUV, kρ^2)
        R, Ψ = stack_reflection_2x2(st, ωEUV, kρ, 0.0)
        Y = RCWA.m2mul(RCWA.m2mul(Ψ, RCWA.m2sub(RCWA.I2, R)), RCWA.m2inv(RCWA.m2add(RCWA.I2, R)))
        @test collect(Y) ≈ collect(admittance_2x2(Ys, Yp, kρ, 0.0, ωEUV)) rtol = 1e-12
        # R0 is in the h-amplitude basis: for kρ along x, h_x ↔ s (TE, R = −r_E) and h_y ↔ p (TM, R = r_H)
        @test abs(R0[1] + a_s) < 1e-13 && abs(R0[4] - a_p) < 1e-13 && abs(R0[2]) + abs(R0[3]) < 1e-15
    end
end

@testset "solver paths agree on a lamellar grating (eig, 1D block-triangular, doubling, batch)" begin
    st = euv_stack(8); h = 60.0; cell = ls_cell(); o = orders_1d(12)
    L = layer_matrices(cell, o; form = :li)
    incs = [Incidence(ωEUV * s[1], ωEUV * s[2]) for s in ((0.0, 0.0), (0.1045, 0.0), (0.0, 0.1045), (0.0578, 0.1458))]
    for inc in incs
        b = solve_reflection(L, o, cell, st, h, ωEUV, inc)
        @test maximum(abs, solve_reflection_1d(L, o, cell, st, h, ωEUV, inc) .- b) < 1e-11 * maximum(abs, b)
        @test maximum(abs, solve_reflection_doubling(L, o, cell, st, h, ωEUV, inc) .- b) < 1e-10 * maximum(abs, b)
    end
    # determinism: repeat is bit-identical; threaded batch == serial batch (single-threaded LAPACK per task)
    b1 = solve_reflection(L, o, cell, st, h, ωEUV, incs[4]); b2 = solve_reflection(L, o, cell, st, h, ωEUV, incs[4])
    @test b1 == b2
    ser = solve_reflection_batch(L, o, cell, st, h, ωEUV, incs; threads = false)
    thr = solve_reflection_batch(L, o, cell, st, h, ωEUV, incs; threads = true)
    @test maximum(maximum(abs, a .- b) / maximum(abs, b) for (a, b) in zip(thr, ser)) < 1e-12
    thr1 = solve_reflection_batch(L, o, cell, st, h, ωEUV, incs; threads = true, fast1d = true)
    @test maximum(maximum(abs, a .- b) / maximum(abs, b) for (a, b) in zip(thr1, ser)) < 1e-11
end

@testset "TE (E ∥ lines) is formulation independent; Li beats Laurent for TM" begin
    # classical mount (ky0 = 0): s-pol sees only ⟦ε⟧ in both :li and :laurent; p-pol differs (inverse rule)
    st = euv_stack(5); h = 60.0; cell = ls_cell(); inc = Incidence(ωEUV * 0.1045, 0.0)
    o = orders_1d(10)
    rsL, rpL = r00(layer_matrices(cell, o; form = :laurent), o, cell, st, h, ωEUV, inc)
    rsI, rpI = r00(layer_matrices(cell, o; form = :li), o, cell, st, h, ωEUV, inc)
    # s incidence → E along y ⟂ k_x plane = TE; its reflection is identical
    @test abs(rsL[1, 1] - rsI[1, 1]) < 1e-13
    @test abs(rpL[2, 1] - rpI[2, 1]) > 1e-6                     # TM does see the factorization rule
    # TM convergence vs a high-truncation Li reference: Li error ≪ Laurent error at equal N
    oR = orders_1d(tier_on(:full) ? 160 : 80)
    _, rpR = r00(layer_matrices(cell, oR; form = :li), oR, cell, st, h, ωEUV, inc)
    Ms = tier_on(:full) ? [5, 10, 20, 40] : [5, 10, 20]
    eI = Float64[]; eL = Float64[]
    for M in Ms
        oM = orders_1d(M)
        push!(eI, abs(r00(layer_matrices(cell, oM; form = :li), oM, cell, st, h, ωEUV, inc)[2][2, 1] - rpR[2, 1]))
        push!(eL, abs(r00(layer_matrices(cell, oM; form = :laurent), oM, cell, st, h, ωEUV, inc)[2][2, 1] - rpR[2, 1]))
    end
    pI = -conv_order(Float64.(Ms), eI); pL = -conv_order(Float64.(Ms), eL)
    @info "RCWA TM truncation orders (results/rcwa/summary.txt: Li ≈ M^-3, Laurent-type ≈ M^-1)" Ms eI eL pI pL
    @test all(eI[2:end] .< eL[2:end] ./ 5)                       # (M = 5 is pre-asymptotic)
    @test pI > 2.0                                              # Li: ~M^-3 (results/rcwa/summary.txt §2)
    @test pL < 1.6                                              # Laurent: ~M^-1
end

@testset "lossless grating over a lossless mirror: Σ η = 1 (energy), both pols, oblique + conical" begin
    # dielectric bars (ε = 3.2) in vacuum over a lossless 'metal' half-space (ε = −20): nothing transmitted, nothing absorbed
    st = UniformStack(ComplexF64[], Float64[], -20.0 + 0im)
    λ = 500.0; ω = 2π / λ
    cell = MaskCell(800.0, 800.0, 1.0 + 0im, [Rect(100.0, 450.0, 0.0, 800.0, 3.2 + 0im)], 1)   # several propagating orders
    o = orders_1d(20); L = layer_matrices(cell, o)
    for s in ((0.0, 0.0), (0.3, 0.0), (0.2, 0.25))
        inc = Incidence(ω * s[1], ω * s[2])
        η = total_eff(solve_reflection(L, o, cell, st, 120.0, ω, inc), o, cell, inc, ω)
        @test all(abs.(η .- 1) .< 1e-11)
    end
    # 2D cell (rectangular truncation, Li analytic) — same statement
    cell2 = MaskCell(700.0, 600.0, 1.0 + 0im, [Rect(100.0, 400.0, 150.0, 500.0, 3.2 + 0im)], 2)
    o2 = orders_rect(3); L2 = layer_matrices(cell2, o2)
    inc = Incidence(ω * 0.2, ω * 0.15)
    η2 = total_eff(solve_reflection(L2, o2, cell2, st, 120.0, ω, inc), o2, cell2, inc, ω)
    @test all(abs.(η2 .- 1) .< 1e-10)
    # blazed-like asymmetric two-bar grating, oblique: ±1 order efficiencies differ; pinned (no independent reference;
    # the same solver matches FMMAX to 1e-12 in results/rcwa/match.txt). Catches mirrored Fourier indexing.
    ca = MaskCell(800.0, 800.0, 1.0 + 0im, [Rect(50.0, 300.0, 0.0, 800.0, 3.2 + 0im), Rect(400.0, 480.0, 0.0, 800.0, 3.2 + 0im)], 1)
    inc = Incidence(ω * 0.2, 0.0)
    b0 = solve_reflection(layer_matrices(ca, o), o, ca, st, 120.0, ω, inc)
    _, rs, rp, kz = reflected_fields(b0, o, ca, inc, ω)
    ip = findfirst(i -> o.G[i, 1] == 1, 1:length(o)); im_ = findfirst(i -> o.G[i, 1] == -1, 1:length(o))
    e(i) = abs2(rs[1, i]) * real(kz[i]) / real(kz[1])
    @test abs(e(ip) - e(im_)) > 1e-3
    golden("rcwa", "asym_grating_s_eta_p1" => e(ip), "asym_grating_s_eta_m1" => e(im_); rtol = 1e-9)
    # passivity with the absorbing EUV materials: 0 < Σ η < 1
    st2 = euv_stack(5); c3 = ls_cell(); o3 = orders_1d(10)
    η3 = total_eff(solve_reflection(layer_matrices(c3, o3), o3, c3, st2, 60.0, ωEUV, Incidence(ωEUV * 0.1, 0.0)), o3, c3,
                   Incidence(ωEUV * 0.1, 0.0), ωEUV)
    @test all(0 .< η3 .< 1)
end

@testset "Lorentz reciprocity of the specular order (2D absorbing cell, conical)" begin
    # e_b(−k) · E_refl[a in at k]  ==  e_a(k) · E_refl[b in at −k]  for every pol pair (a, b)
    st = euv_stack(3); cell = MaskCell(128.0, 96.0, E_TaBN, [Rect(20.0, 90.0, 10.0, 50.0, 1.0 + 0im)], 2)
    o = orders_rect(2); L = layer_matrices(cell, o)
    k1 = Incidence(ωEUV * 0.06, ωEUV * 0.11); k2 = Incidence(-k1.kx0, -k1.ky0)
    function upvec(inc)
        up, _, _, _ = reflected_fields(solve_reflection(L, o, cell, st, 60.0, ωEUV, inc), o, cell, inc, ωEUV)
        up[:, 1, :]
    end
    pv(inc) = (kz = kz_vac(1.0, ωEUV, inc.kx0, inc.ky0); (es, _, epd) = polar_vectors(inc.kx0, inc.ky0, kz, ωEUV); (es, epd))
    u1 = upvec(k1); u2 = upvec(k2); p1 = pv(k1); p2 = pv(k2)
    worst = 0.0; scale = 0.0
    for a in 1:2, b in 1:2
        v1 = sum(p2[b] .* u1[a, :]); v2 = sum(p1[a] .* u2[b, :])
        worst = max(worst, abs(v1 - v2)); scale = max(scale, abs(v1))
    end
    @test worst < 1e-11 * max(scale, 1e-3)
    @test scale > 1e-3
end

@testset "negative / argument checks" begin
    cell = ls_cell(); o = orders_1d(3)
    @test_throws ArgumentError layer_matrices(cell, o; form = :bogus)
    @test_throws ArgumentError layer_matrices(cell, o; form = :vector)              # :vector needs a tangent field
    c2 = ch_cell(); oc = orders_circ_fmmax(c2.Lx, c2.Ly, 49)
    @test_throws ArgumentError layer_matrices(c2, oc; form = :li)                   # Li needs a rectangular truncation
    @test length(orders_1d(5)) == 11 && orders_1d(5).G[1, :] == [0, 0]               # zeroth order first
    @test length(orders_rect(3)) == 49 && length(oc) == 45                           # FMMAX C49 -> 45 terms (match.txt)
    # Fourier table: exact rectangle coefficients, DC = fill-factor average, Hermitian for real ε
    T = coef_table_analytic(ls_cell(eps = 3.0 + 0im), identity, 4, 0)
    @test T[5, 1] ≈ 0.5 * 3 + 0.5 * 1
    @test T[6, 1] ≈ conj(T[4, 1])
    @test abs(T[6, 1]) ≈ 2 / π rtol = 1e-12                                          # (3−1) sin(π/2)/π
    # grid DFT of a fine pixel grid converges to the exact coefficients
    Tg = coef_table_grid(grid_eps(ls_cell(eps = 3.0 + 0im), 4096, 1), 4, 0)
    @test maximum(abs, Tg .- T) < 1e-6
    # convolution matrix: C v = Fourier coefficients of ε(x, y) g(x, y), g = Σ v_j e^{i G_j·r} (asymmetric 2D cell, so a
    # transposed / mirrored index would show); reference from a fine pixel grid with half-pixel phase (coef_table_grid)
    ca = MaskCell(100.0, 80.0, 1.0 + 0im, [Rect(10.0, 37.0, 5.0, 61.0, 2.5 + 0.3im), Rect(55.0, 70.0, 20.0, 30.0, 4.0 + 0im)], 2)
    oa = orders_rect(2); Na = length(oa)
    C = RCWA.toeplitz(coef_table_analytic(ca, identity, 4, 4), oa)
    nx, ny = 1000, 800; E = grid_eps(ca, nx, ny)
    v = ComplexF64[cispi(0.37j) / (1 + j) for j in 1:Na]
    xs = [(i - 0.5) * ca.Lx / nx for i in 1:nx]; ys = [(j - 0.5) * ca.Ly / ny for j in 1:ny]
    g = [sum(v[k] * cis(2π * (oa.G[k, 1] * x / ca.Lx + oa.G[k, 2] * y / ca.Ly)) for k in 1:Na) for x in xs, y in ys]
    Tg = coef_table_grid(E .* g, 2, 2)
    w = [Tg[oa.G[i, 1] + 3, oa.G[i, 2] + 3] for i in 1:Na]
    @test maximum(abs, C * v .- w) < 5e-3 * maximum(abs, w)               # pixel error O(1/n)
    Cm = RCWA.toeplitz(coef_table_analytic(MaskCell(100.0, 80.0, 1.0 + 0im, [Rect(100 - r.x2, 100 - r.x1, r.y1, r.y2, r.eps) for r in ca.rects], 2), identity, 4, 4), oa)
    @test maximum(abs, Cm * v .- w) > 0.05 * maximum(abs, w)              # the mirror image is distinguishable
    # kz branch: Im kz ≥ 0 (decaying) for evanescent orders
    @test imag(kz_vac(1.0, 1.0, 2.0, 0.0)) > 0 && kz_vac(1.0, 1.0, 0.6, 0.0) ≈ 0.8
end

@testset "RCWASpec: JSON parser and spec readers" begin
    j = RCWASpec.parse_json("{\"a\": [1, 2.5, -3e-2, true, null], \"b\": {\"s\": \"x\\\"y\\u00b5\"}, \"c\": []}")
    @test j["a"] == Any[1, 2.5, -0.03, true, nothing] && j["b"]["s"] == "x\"yµ" && j["c"] == Any[]
    @test rel_maxdiff([1.0, 2.0], [1.0, 4.0]) ≈ 0.5
    if isfile(EUV_SPEC)
        spec = load_spec(EUV_SPEC)
        @test spec_h(spec) == 60.0 && spec_omega(spec) ≈ ωEUV
        st = spec_stack(spec)
        @test length(st.eps) == 81 && st.eps[1] ≈ E_Ru && st.eps_sub ≈ E_SiO2
        cell = spec_cell(spec, "ls64_11")
        @test cell.Lx == 64.0 && cell.rects[1].eps ≈ E_TaBN
        names, incs = spec_incidences(spec, "acc")
        @test names == ["N", "Y6", "X6", "Y5355", "C033", "C055"] && incs[2].ky0 ≈ ωEUV * 0.10452846326765347
    else
        @info "euv_bench/spec.json not present: spec reader checks skipped"
    end
end

@testset "vs FMMAX 0.11 on the identical discrete problem and vs the converged Li reference (euv_bench)" begin
    if !(isfile(EUV_SPEC) && isdir(EUV_REFS))
        @info "euv_bench not present (mutation copy?): FMMAX comparison skipped"
    else
        spec = load_spec(EUV_SPEC); st = spec_stack(spec); h = spec_h(spec); ω = spec_omega(spec)
        function ours(case, label, form, coef)
            cell = spec_cell(spec, case)
            meta, o, upF = read_fmmax_txt(joinpath(EUV_REFS, "$(case)__fft__$(label).txt"))
            names = split(strip(split(meta, "incidences=")[2]))
            incs = [spec_incidences(spec, String(n))[2][1] for n in names]
            L = layer_matrices(cell, o; form, coef, grid = RCWASpec.spec_grid(spec, case))
            up = zeros(ComplexF64, size(upF))
            for (b, inc) in enumerate(incs)
                up[b, :, :, :] .= reflected_fields(solve_reflection(L, o, cell, st, h, ω, inc), o, cell, inc, ω)[1]
            end
            up, upF, cell, incs, o
        end
        # results/rcwa/match.txt: ls64_11 fft M20 2.03e-13, ch128 fft R3 3.32e-13 (gate 1e-9)
        for (case, lab) in (("ls64_11", "M20"), ("ch128", "R3"))
            up, upF, _, _, _ = ours(case, lab, :laurent, :grid)
            d = rel_maxdiff(up, upF)
            @info "FMMAX match $(case) $(lab)" d
            @test d < 1e-10
        end
        # results/rcwa/summary.txt §2: ours Li M20 err vs the M320 converged reference 1.50e-5 (ls64_11)
        cell = spec_cell(spec, "ls64_11")
        _, oR, upR = read_fmmax_txt(joinpath(EUV_REFS, "conv__ls64_11__li_analytic__M320.txt"))
        names, incs = spec_incidences(spec, "acc")
        o = orders_1d(20); L = layer_matrices(cell, o)
        err = 0.0
        for (b, inc) in enumerate(incs)
            up = reflected_fields(solve_reflection(L, o, cell, st, h, ω, inc), o, cell, inc, ω)[1]
            for i in 1:length(o)
                j = findfirst(k -> oR.G[k, 1] == o.G[i, 1], 1:length(oR))
                kx = inc.kx0 + 2π * o.G[i, 1] / cell.Lx; kz = kz_vac(1.0, ω, kx, inc.ky0)
                abs(imag(kz)) < 1e-12 || continue
                es, epu, _ = polar_vectors(kx, inc.ky0, kz, ω)
                for p in 1:2, e in (es, epu)
                    err = max(err, abs(sum(e .* up[p, i, :]) - sum(e .* upR[b, p, j, :])))
                end
            end
        end
        @info "ls64_11 Li M20 error vs M320 (results/rcwa/summary.txt: 1.50e-5)" err
        golden("rcwa", "ls64_11_li_M20_err_vs_M320" => err; rtol = 0.02)
    end
end

@testset "rcwa_gpu KernelAbstractions kernels on CPU() == host recursion / Toeplitz" begin
    addon("rcwa_gpu.jl")
    st = euv_stack(10)
    kr2 = collect(range(0.0, 3.0, length = 37)) .* ωEUV^2     # propagating and evanescent orders
    Ys = zeros(ComplexF64, length(kr2)); Yp = similar(Ys)
    RCWAGPU.stack_admittance_dev!(Ys, Yp, kr2, st.eps, st.d, st.eps_sub, ωEUV)
    ref = [stack_admittance_sp(st, ωEUV, k) for k in kr2]
    @test maximum(abs.(Ys .- first.(ref)) ./ abs.(first.(ref))) < 1e-13
    @test maximum(abs.(Yp .- last.(ref)) ./ abs.(last.(ref))) < 1e-13
    cell = MaskCell(128.0, 96.0, E_TaBN, [Rect(20.0, 90.0, 10.0, 50.0, 1.0 + 0im)], 2); o = orders_rect(3)   # asymmetric
    T = coef_table_analytic(cell, identity, 6, 6)
    C = zeros(ComplexF64, length(o), length(o))
    RCWAGPU.toeplitz_dev!(C, T, o.G[:, 1], o.G[:, 2])
    @test C == RCWA.toeplitz(T, o)
    # hybrid work queue with CPU workers only (G = nothing): every incidence solved once, results == solve_reflection
    L = layer_matrices(cell, o)
    incs = [Incidence(ωEUV * s, ωEUV * 0.1) for s in (-0.05, 0.0, 0.03, 0.07, 0.1)]
    out, dev = RCWAGPU.solve_batch_hybrid(L, nothing, o, cell, st, 60.0, ωEUV, incs; gpu_tasks = 0, cpu_workers = 3)
    @test all(==(:cpu), dev)
    @test maximum(maximum(abs, out[b] .- solve_reflection(L, o, cell, st, 60.0, ωEUV, incs[b])) for b in eachindex(incs)) < 1e-12
    if tier_on(:gpu)
        @eval using CUDA
        if CUDA.functional()
            L = layer_matrices(cell, o); G = RCWAGPU.GPULayer(L); inc = Incidence(ωEUV * 0.06, ωEUV * 0.11)
            bc = solve_reflection(L, o, cell, st, 60.0, ωEUV, inc)
            bg = Array(RCWAGPU.solve_reflection_gpu(G, o, cell, st, 60.0, ωEUV, inc))
            @test maximum(abs, bg .- bc) < 1e-10 * maximum(abs, bc)
            bd = Array(RCWAGPU.solve_reflection_doubling_gpu(G, o, cell, st, 60.0, ωEUV, inc))
            @test maximum(abs, bd .- bc) < 1e-10 * maximum(abs, bc)
        else
            @warn "gpu tier requested but CUDA is not functional"
        end
    end
end
