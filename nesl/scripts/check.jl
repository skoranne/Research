# check.jl -- correctness of the NESL kernels (vc/chk_*/prog_00001.vc) against MetaFD on every runtime.
#   julia --project=.../MetaFD scripts/check.jl [rt1 rt2 ...]     (rt in cpp_cpu cpp_gpu jl_cpu jl_gpu)
include(joinpath(@__DIR__, "common.jl"))
using LinearAlgebra

rts = isempty(ARGS) ? [:cpp_cpu, :cpp_gpu, :jl_gpu] : Symbol.(ARGS)
vc(name) = joinpath(VCDIR, name, "prog_00001.vc")
maxerr(a, b) = (length(a) == length(b) || error("length $(length(a)) vs $(length(b))"); maximum(abs.(a .- b)))
relerr(a, b) = maxerr(a, b) / maximum(abs.(b))
rows = String[]
report(name, rt, a, b) = (s = @sprintf("%-34s %-8s n=%-7d max|err|=%.3e  rel=%.3e", name, rt, length(b), maxerr(a, b), relerr(a, b));
                          println(s); push!(rows, s))

# ---------------- (a)+(b): RHS stencils and cyclic compact solves over ragged lines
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
    sol(r) = MetaFD.solve!(copy(r), TriFactor(length(r), S.α; periodic = true))   # MetaFD Thomas + Sherman-Morrison
    R1 = reduce(vcat, rf.(lines)); R2 = reduce(vcat, rb.(lines))
    D1 = reduce(vcat, sol.(rf.(lines))); D2 = reduce(vcat, sol.(rb.(lines)))
    D4 = sol(rf(lines[1]))
    # sanity: MetaFD's own staggered_derivative (different op order: (a d + b/3 d2)/h)
    Dsd = reduce(vcat, [staggered_derivative(f, h, S; fwd = true) for f in lines])
    @printf("[%s] MetaFD staggered_derivative vs transcribed reference: %.2e\n", sch, maxerr(D1, Dsd))
    tot = sum(lens)
    for rt in rts
        v = lastvec(run_vc(rt, vc("chk_ab")))
        seg(k) = v[(k-1)*tot+1:k*tot]
        report("a. rhs_fwd ragged $sch", rt, seg(1), R1)
        report("a. rhs_bwd ragged $sch", rt, seg(2), R2)
        report("b. dfwd eo-scan ragged $sch", rt, seg(3), D1)
        report("b. dbwd eo-scan ragged $sch", rt, seg(4), D2)
        report("b. dfwd rd-scan ragged $sch", rt, seg(5), D1)
        report("b. dfwd single line n=3 $sch", rt, v[5tot+1:end], D4)
        report("b. dfwd seq-Thomas ragged $sch", rt, lastvec(run_vc(rt, vc("chk_seq"))), D1)
    end
end

# ---------------- (c): pointwise CN Lorentz + Kerr Newton update
let M = 20000, dt = 0.9 / stability_rho(STAGGERED[:compact4]) * 0.02
    wvec(joinpath(DATA, "chk_c_i.txt"), [M]); wvec(joinpath(DATA, "chk_c_f.txt"), mat_params(dt))
    ref = [cn_node_ref(0.8hrand(i, 2), 3.0hrand(i, 3), 0.2hrand(i, 4), 0.2hrand(i, 5), MATS[1+mod(div(i, 7), 2)], dt)
           for i in 0:M-1]
    E = first.(ref); F = getindex.(ref, 2); J = getindex.(ref, 3); its = last.(ref)
    @printf("[c] Newton iterations: mean %.2f max %d\n", sum(its) / M, maximum(its))
    for rt in rts
        v = lastvec(run_vc(rt, vc("chk_c")))
        report("c. CN+Kerr Newton E", rt, v[1:M], E)
        report("c. CN+Kerr Newton F", rt, v[M+1:2M], F)
        report("c. CN+Kerr Newton J", rt, v[2M+1:3M], J)
    end
end

# ---------------- (d): K full leapfrog steps vs MetaFD.NLMaxwell1D (periodic, compact4)
for (N, K) in ((256, 200), (1000, 400), (70000, 20))
    h = 0.02; dt = 0.9 / stability_rho(STAGGERED[:compact4]) * h
    E0 = pulse(N, h)
    st, D0 = metafd_run(N, h, dt, K, E0)
    wvec(joinpath(DATA, "chk_d_i.txt"), [N, K])
    wvec(joinpath(DATA, "chk_d_f.txt"), vcat(mat_params(dt), scheme_params(h, :compact4)))
    wvec(joinpath(DATA, "chk_d_e0.txt"), E0); wvec(joinpath(DATA, "chk_d_d0.txt"), D0)
    @printf("[d] N=%d K=%d  max|E|=%.3f  Newton its total %d\n", N, K, maximum(abs.(st.E)), st.newton_iters)
    for rt in rts
        v = lastvec(run_vc(rt, vc("chk_d")))
        for (k, (nm, ref)) in enumerate((("E", st.E), ("H", st.H), ("D", st.D), ("F", st.F[1, :]), ("J", st.J[1, :])))
            report("d. NL step N=$N K=$K $nm", rt, v[(k-1)*N+1:k*N], ref)
        end
    end
end

# ---------------- (e): batch of cells of different lengths (nested / segmented), K steps
let lens = [64, 100, 128, 200, 333], K = 150, h = 0.02
    dt = 0.9 / stability_rho(STAGGERED[:compact4]) * h
    E0s = [pulse(N, h; f0 = 0.7 + 0.1c) for (c, N) in enumerate(lens)]
    res = [metafd_run(N, h, dt, K, E0s[c]) for (c, N) in enumerate(lens)]
    wvec(joinpath(DATA, "chk_e_i.txt"), vcat(K, lens))
    wvec(joinpath(DATA, "chk_e_f.txt"), vcat(mat_params(dt), scheme_params(h, :compact4)))
    wvec(joinpath(DATA, "chk_e_e0.txt"), reduce(vcat, E0s)); wvec(joinpath(DATA, "chk_e_d0.txt"), reduce(vcat, last.(res)))
    ref = reduce(vcat, [vcat(st.E, st.H, st.D, st.F[1, :], st.J[1, :]) for (st, _) in res])
    for rt in rts
        v = lastvec(run_vc(rt, vc("chk_e")))
        report("e. batched ragged cells K=$K", rt, v, ref)
    end
end

open(joinpath(NB, "results", "correctness_$(join(rts, "_")).txt"), "w") do io
    println(io, "# NESL/VCODE vs MetaFD reference, max abs error (rel = / max|ref|)")
    foreach(r -> println(io, r), rows)
end
