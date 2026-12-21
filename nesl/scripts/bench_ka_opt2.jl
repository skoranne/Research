# bench_ka_opt.jl -- KernelAbstractions baseline for the SAME algorithm as the constant-depth NESL
# kernels (cfd.nesl f/g): each compact derivative is one (2K+4)-point periodic stencil, the truncated
# Green function of the cyclic matrix folded into the RHS, one work-item per node.  Together with
# bench_ka.jl (Thomas) it separates the algorithmic gain from the NESL-vs-hand-written gap.
#   julia --project=.../MetaFD -t 2 scripts/bench_ka_opt.jl gpu|cpu [lin,cn,nl]
# Appends to results/opt2_ka_<backend>.csv (same columns as ka_<backend>.csv).
include(joinpath(@__DIR__, "bench_ka.jl"))      # backend, dev, sync, axpy!, cn_kernel!, coef_table, hrand

"weights exactly as green_w / dcoef_fwd / dcoef_bwd in cfd.nesl"
function green_weights(α, ca, cb)
    ρ = -2.0 * α / (1.0 + sqrt(1.0 - 4.0 * α * α)); C = 1.0 / (1.0 + 2.0 * α * ρ)
    k = 0; p = abs(ρ); while !(p < 1.0e-18); p *= abs(ρ); k += 1; end
    pw = zeros(k + 1); pw[1] = 1.0; for j in 2:k+1; pw[j] = pw[j-1] * ρ; end      # mult_scan
    g = C .* vcat(reverse(pw[2:end]), pw)
    G(j) = (j < -k || j > k) ? 0.0 : g[j+k+1]
    of = collect(-k-1:k+2); ob = collect(-k-2:k+1)
    wf = [ca * (G(m - 1) - G(m)) + cb * (G(m - 2) - G(m + 1)) for m in of]
    wb = [ca * (G(m) - G(m + 1)) + cb * (G(m - 1) - G(m + 2)) for m in ob]
    (wf, Int32.(of)), (wb, Int32.(ob))
end

"lines along dim 1 (n, L): d[i,l] = sum_m w[m] f[i + o[m] mod n, l]"
@kernel function green_x!(d, @Const(f), @Const(w), @Const(o), M, n)
    i, l = @index(Global, NTuple)
    s = 0.0
    @inbounds for m in 1:M
        s += w[m] * f[mod(i - 1 + o[m], n) + 1, l]
    end
    @inbounds d[i, l] = s
end
devi(v) = (d = KernelAbstractions.allocate(backend, Int32, size(v)); copyto!(d, v); d)
gx!(d, f, (w, o)) = green_x!(backend)(d, f, w, o, length(w), size(f, 1); ndrange = size(f))

function bench_lin_green(L, n, R; h = 0.02, c = 0.005)
    S = STAGGERED[:compact4]
    (wf, of), (wb, ob) = green_weights(S.α, S.a / h, S.b / 3 / h)
    F = (dev(wf), devi(of)); B = (dev(wb), devi(ob))
    E0 = [hrand(k * n + i, 1) for i in 0:n-1, k in 0:L-1]
    E = dev(E0); H = similar(E); fill!(H, 0); w = similar(E)
    st!(R) = for _ in 1:R
        gx!(w, E, F); axpy!(backend)(H, w, c; ndrange = length(H))
        gx!(w, H, B); axpy!(backend)(E, w, c; ndrange = length(E))
    end
    st!(1); sync(); copyto!(E, E0); fill!(H, 0); sync()
    t = @elapsed (st!(R); sync())
    t, sum(Array(E)), sum(Array(H))
end

function bench_nl_green(C, N, R; h = 0.02)
    S = STAGGERED[:compact4]; dt = 0.9 / stability_rho(S) * h
    (wf, of), (wb, ob) = green_weights(S.α, S.a / h, S.b / 3 / h)
    F = (dev(wf), devi(of)); B = (dev(wb), devi(ob))
    E0 = [0.2hrand(c * N + i, 1) for i in 0:N-1, c in 0:C-1]
    matv = [1 + mod(div(i, 16), 2) for i in 0:N-1, c in 0:C-1]
    tbh = coef_table(dt); tb = dev(tbh)
    D0 = [tbh[1, matv[k]] * x + tbh[2, matv[k]] * (x * x) + tbh[3, matv[k]] * (x * x * x) for (k, x) in enumerate(E0)]
    mat = devi(Int32.(matv))
    E = dev(E0); Dv = dev(D0); H = similar(E); Fp = similar(E); J = similar(E); w = similar(E)
    st!(R) = for _ in 1:R
        gx!(w, E, F); axpy!(backend)(H, w, dt; ndrange = length(H))
        gx!(w, H, B); axpy!(backend)(Dv, w, dt; ndrange = length(Dv))
        cn_kernel!(backend)(E, Fp, J, Dv, mat, tb; ndrange = length(E))
    end
    reset!() = (copyto!(E, E0); copyto!(Dv, D0); fill!(H, 0); fill!(Fp, 0); fill!(J, 0); sync())
    reset!(); st!(1); sync(); reset!()
    t = @elapsed (st!(R); sync())
    t, sum(Array(E)), sum(Array(H))
end

if abspath(PROGRAM_FILE) == @__FILE__
    out = joinpath(NB, "results", "opt2_ka_$(BK).csv")
    io = open(out, isfile(out) ? "a" : "w")
    filesize(out) == 0 && println(io, "kernel,variant,lines,len,reps,cells,seconds,Mcell_steps_per_s,chk1,chk2")
    rec(k, v, L, n, R, t, c1, c2) = (r = @sprintf("%s,%s,%d,%d,%d,%d,%.6g,%.6g,%.17g,%.17g", k, v, L, n, R, L * n, t,
                                         L * n * R / t / 1e6, c1, c2); println(r); println(io, r); flush(io))
    parts = length(ARGS) >= 2 ? split(ARGS[2], ",") : ["lin", "nl"]
    "lin" in parts && for (L, n) in LIN_CONFIGS
        BK == "cpu" && L * n > 2^20 && continue
        R = lin_reps(L, n, :ka); t, c1, c2 = bench_lin_green(L, n, R); rec("lin", "green_x", L, n, R, t, c1, c2)
    end
    "nl" in parts && for (C, N) in NL_CONFIGS
        R = nl_reps(C, N, :ka); t, c1, c2 = bench_nl_green(C, N, R); rec("nl", "green_x", C, N, R, t, c1, c2)
    end
    close(io)
end
