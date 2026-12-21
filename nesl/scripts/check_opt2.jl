# check_opt.jl -- correctness of the constant-depth NESL kernels (cfd.nesl section f: Green-function
# stencil derivative, masked Newton) against MetaFD, same references and inputs as check.jl.
#   julia --project=.../MetaFD scripts/check_opt.jl [rt1 rt2 ...]   (VCODE in vc/chk_*_t/prog_00001.vc)
# Writes results/correctness_opt2_<rts>.txt; exits 1 if any relative error exceeds 1e-12.
include(joinpath(@__DIR__, "common.jl"))
using LinearAlgebra

const VARIANTS = Tuple(split(get(ENV, "NESL_CHK_VARIANTS", "t f f6 r")))  # _t: nested stencil (cfd.nesl f), _f: flat stencil (g), _f6: flat, 6 terms per round (j), _r: all terms at once (k); NL steps use the hybrid Newton (h)
rts = isempty(ARGS) ? [:cpp_cpu, :cpp_gpu] : Symbol.(ARGS)
vc(name) = joinpath(VCDIR, name, "prog_00001.vc")
maxerr(a, b) = (length(a) == length(b) || error("length $(length(a)) vs $(length(b))"); maximum(abs.(a .- b)))
relerr(a, b) = maxerr(a, b) / maximum(abs.(b))
rows = String[]; worst = Ref(0.0); sfx_cur = Ref("t")
report(name, rt, a, b) = (rt = string(rt, "_", sfx_cur[]); r = relerr(a, b); worst[] = max(worst[], r);
                          s = @sprintf("%-38s %-13s n=%-7d max|err|=%.3e  rel=%.3e", name, rt, length(b), maxerr(a, b), r);
                          println(s); push!(rows, s))

# ---------------- (a)+(b): fused stencil derivatives and the Green-function solve over ragged lines
lens = [3, 5, 8, 13, 64, 100, 257, 1000, 4096, 70001]
for sch in (:compact4, :compact6)
    h = 0.05; S = STAGGERED[sch]
    wvec(joinpath(DATA, "chk_ab_i.txt"), lens)
    wvec(joinpath(DATA, "chk_ab_f.txt"), [h, S.α, S.a, S.b])
    offs = cumsum([0; lens[1:end-1]])
    lines = [[hrand(o + i, 1) for i in 0:n-1] for (o, n) in zip(offs, lens)]
    af = S.a / h; bf = S.b / 3 / h
    P(i, n) = mod1(i, n)
    rf(f) = (n = length(f); [af * (f[P(i + 1, n)] - f[i]) + bf * (f[P(i + 2, n)] - f[P(i - 1, n)]) for i in 1:n])
    rb(f) = (n = length(f); [af * (f[i] - f[P(i - 1, n)]) + bf * (f[P(i + 1, n)] - f[P(i - 2, n)]) for i in 1:n])
    sol(r) = MetaFD.solve!(copy(r), TriFactor(length(r), S.α; periodic = true))
    D1 = reduce(vcat, sol.(rf.(lines))); D2 = reduce(vcat, sol.(rb.(lines))); D4 = sol(rf(lines[1]))
    tot = sum(lens)
    for rt in rts
        for sfx in VARIANTS; sfx_cur[] = sfx
        v = lastvec(run_vc(rt, vc("chk_ab_$sfx")))
        seg(k) = v[(k-1)*tot+1:k*tot]
        report("a+b. dfwd Green stencil ragged $sch", rt, seg(1), D1)
        report("a+b. dbwd Green stencil ragged $sch", rt, seg(2), D2)
        report("b. Green solve of rhs_fwd $sch", rt, seg(3), D1)
        report("a+b. dfwd single line n=3 $sch", rt, v[3tot+1:end], D4)
    end end
end

# ---------------- (c): masked-Newton CN Lorentz + Kerr update
let M = 20000, dt = 0.9 / stability_rho(STAGGERED[:compact4]) * 0.02
    wvec(joinpath(DATA, "chk_c_i.txt"), [M]); wvec(joinpath(DATA, "chk_c_f.txt"), mat_params(dt))
    ref = [cn_node_ref(0.8hrand(i, 2), 3.0hrand(i, 3), 0.2hrand(i, 4), 0.2hrand(i, 5), MATS[1+mod(div(i, 7), 2)], dt)
           for i in 0:M-1]
    E = first.(ref); F = getindex.(ref, 2); J = getindex.(ref, 3)
    for rt in rts
        for sfx in Tuple(split(get(ENV, "NESL_CHK_CN", "t h p u"))); sfx_cur[] = sfx
        v = lastvec(run_vc(rt, vc("chk_c_$sfx")))
        report("c. masked Newton E", rt, v[1:M], E)
        report("c. masked Newton F", rt, v[M+1:2M], F)
        report("c. masked Newton J", rt, v[2M+1:3M], J)
        end end
end

# ---------------- (d): K full leapfrog steps vs MetaFD.NLMaxwell1D (periodic, compact4)
for (N, K) in ((256, 200), (1000, 400), (70000, 20))
    h = 0.02; dt = 0.9 / stability_rho(STAGGERED[:compact4]) * h
    E0 = pulse(N, h)
    st, D0 = metafd_run(N, h, dt, K, E0)
    wvec(joinpath(DATA, "chk_d_i.txt"), [N, K])
    wvec(joinpath(DATA, "chk_d_f.txt"), vcat(mat_params(dt), scheme_params(h, :compact4)))
    wvec(joinpath(DATA, "chk_d_e0.txt"), E0); wvec(joinpath(DATA, "chk_d_d0.txt"), D0)
    for rt in rts
        for sfx in VARIANTS; sfx_cur[] = sfx
        v = lastvec(run_vc(rt, vc("chk_d_$sfx")))
        for (k, (nm, ref)) in enumerate((("E", st.E), ("H", st.H), ("D", st.D), ("F", st.F[1, :]), ("J", st.J[1, :])))
            report("d. NL step N=$N K=$K $nm", rt, v[(k-1)*N+1:k*N], ref)
        end
    end end
end

# ---------------- (e): batch of cells of different lengths, K steps
let lens = [64, 100, 128, 200, 333], K = 150, h = 0.02
    dt = 0.9 / stability_rho(STAGGERED[:compact4]) * h
    E0s = [pulse(N, h; f0 = 0.7 + 0.1c) for (c, N) in enumerate(lens)]
    res = [metafd_run(N, h, dt, K, E0s[c]) for (c, N) in enumerate(lens)]
    wvec(joinpath(DATA, "chk_e_i.txt"), vcat(K, lens))
    wvec(joinpath(DATA, "chk_e_f.txt"), vcat(mat_params(dt), scheme_params(h, :compact4)))
    wvec(joinpath(DATA, "chk_e_e0.txt"), reduce(vcat, E0s)); wvec(joinpath(DATA, "chk_e_d0.txt"), reduce(vcat, last.(res)))
    ref = reduce(vcat, [vcat(st.E, st.H, st.D, st.F[1, :], st.J[1, :]) for (st, _) in res])
    for rt in rts
        for sfx in VARIANTS; sfx_cur[] = sfx
        v = lastvec(run_vc(rt, vc("chk_e_$sfx")))
        report("e. batched ragged cells K=$K", rt, v, ref)
        end
    end
end

@printf("worst relative error %.3e (gate 1e-12): %s\n", worst[], worst[] <= 1e-12 ? "PASS" : "FAIL")
open(joinpath(NB, "results", "correctness_opt2_$(join(rts, "_")).txt"), "w") do io
    println(io, "# constant-depth NESL kernels (cfd.nesl f) vs MetaFD reference, max abs error (rel = / max|ref|)")
    foreach(r -> println(io, r), rows)
    @printf(io, "worst relative error %.3e (gate 1e-12): %s\n", worst[], worst[] <= 1e-12 ? "PASS" : "FAIL")
end
worst[] <= 1e-12 || exit(1)
