# validate_opt2.jl -- validate.jl for results/opt2_nesl_*.csv (bench_nesl_opt2.jl), writes validation_opt2.csv.
# Checks every benchmark row against an independent reference:
#   lin : sum(E) is an exact invariant of the periodic leapfrog -> must equal sum of the initial data
#   cn  : sum(E) after R constitutive updates, recomputed with the transcribed MetaFD formulas
#   nl  : sum(E) after R steps of MetaFD.NLMaxwell1D (CPU, the gold reference), cell by cell
# Writes results/validation_opt2.csv (one line per row, ok = relative difference < 1e-8).
include(joinpath(@__DIR__, "common.jl"))
using DelimitedFiles

const CACHE = Dict{Any, Float64}()
h = 0.02; dt = 0.9 / stability_rho(STAGGERED[:compact4]) * h
batch_lens(nl, n, var) = [var == 0 ? n : div(n, 2) + mod(k * 7919 + 13, n + 1) for k in 0:nl-1]

lin_expect(total) = get!(CACHE, (:lin, total)) do
    sum(hrand(j, 1) for j in 0:total-1)
end
cn_expect(M, R) = get!(CACHE, (:cn, M, R)) do
    s = 0.0
    for i in 0:M-1
        E, F, J = 0.8hrand(i, 2), 0.2hrand(i, 4), 0.2hrand(i, 5); D = 3.0hrand(i, 3); m = MATS[1+mod(div(i, 7), 2)]
        for _ in 1:R
            E, F, J, _ = cn_node_ref(E, D, F, J, m, dt)
        end
        s += E
    end
    s
end
nl_expect(C, N, R, var) = get!(CACHE, (:nl, C, N, R, var)) do
    lens = batch_lens(C, N, var); offs = cumsum([0; lens[1:end-1]]); s = 0.0
    for (o, n) in zip(offs, lens)
        st = NLMaxwell1D(n, h, MATS, matid(n); scheme = :compact4, periodic = true, dt = dt)
        set_state!(st, [0.2hrand(o + i, 1) for i in 0:n-1], zeros(n))
        for _ in 1:R
            MetaFD.step!(st)
        end
        s += sum(st.E)
    end
    s
end

io = open(joinpath(NB, "results", "validation_opt2.csv"), "w")
println(io, "kernel,variant,runtime,lines,len,reps,expected,got,reldiff,ok")
for f in sort(filter(f -> startswith(f, "opt2_nesl_") && endswith(f, ".csv"), readdir(joinpath(NB, "results"))))
    d, hd = readdlm(joinpath(NB, "results", f), ','; header = true)
    col(r, name) = d[r, findfirst(==(name), vec(hd))]
    for r in 1:size(d, 1)
        k = col(r, "kernel"); v = col(r, "variant"); L = col(r, "lines"); n = col(r, "len"); R = col(r, "reps")
        got = Float64(col(r, "chk1")); var = occursin("ragged", v) ? 1 : 0
        exp = k == "lin" ? lin_expect(Int(col(r, "cells"))) :
              k == "cn" ? cn_expect(n, R) : nl_expect(L, n, R, var)
        rd = abs(got - exp) / max(1.0, abs(exp))
        line = @sprintf("%s,%s,%s,%d,%d,%d,%.12g,%.12g,%.2e,%s", k, v, col(r, "runtime"), L, n, R, exp, got, rd, rd < 1e-8)
        println(line); println(io, line)
    end
end
close(io)
