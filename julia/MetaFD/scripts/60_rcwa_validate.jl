# RCWA (src/rcwa.jl) validation against FMMAX references and converged references (euv_bench).
#   julia -t 20 --project=. scripts/60_rcwa_validate.jl SECTION [cases]
# SECTION:
#   match      every euv_bench/refs/<case>__<form>__<label>.txt (FMMAX): our solver on the identical
#              discrete problem (same orders, same pixel grid, same formulation) -> results/rcwa/match.txt
#   converged  high-truncation references with our Li/analytic formulation -> euv_bench/refs/conv__*.txt
#   conv       convergence table: FMMAX (each formulation) and ours vs the converged reference
#              -> results/rcwa/conv.txt and results/rcwa/conv.csv
# CPU only (threads over incidence directions, single-threaded LAPACK per direction).
using LinearAlgebra, Printf, DelimitedFiles
const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "rcwa.jl")); include(joinpath(SRC, "rcwa_spec.jl"))
using .RCWA, .RCWASpec
const BENCH = joinpath(@__DIR__, "..", "euv_bench")
const REFS = joinpath(BENCH, "refs")
const OUT = joinpath(@__DIR__, "..", "results", "rcwa"); mkpath(OUT)
const SPEC = load_spec(joinpath(BENCH, "spec.json"))
const ST = spec_stack(SPEC); const Ω = spec_omega(SPEC); const H = spec_h(SPEC)
const SECTION = isempty(ARGS) ? "match" : ARGS[1]
const CASES = length(ARGS) >= 2 ? split(ARGS[2], ",") : collect(keys(SPEC["cases"]))
BLAS.set_num_threads(1)

function parse_meta(meta)
    d = Dict{String,String}()
    for kv in split(meta[3:end])
        occursin('=', kv) && (p = split(kv, '='; limit = 2); d[p[1]] = p[2])
    end
    d["incidences"] = strip(split(meta, "incidences=")[2])
    d
end

"Solve all incidences; returns up (B, 2, N, 3)."
function solve_all(L, o, cell, incs)
    b0s = solve_reflection_batch(L, o, cell, ST, H, Ω, incs)
    up = zeros(ComplexF64, length(incs), 2, length(o), 3)
    for (b, inc) in enumerate(incs)
        u, _, _, _ = reflected_fields(b0s[b], o, cell, inc, Ω)
        up[b, :, :, :] .= u
    end
    up
end

function write_ref(path, meta, o, names, up)
    open(path, "w") do f
        println(f, meta * " incidences=" * join(names, " "))
        println(f, "# ib pol m n re_Ex im_Ex re_Ey im_Ey re_Ez im_Ez   (ib 1-based in the incidence list, pol 1=s 2=p)")
        for b in axes(up, 1), p in 1:2, i in 1:length(o)
            @printf(f, "%d %d %d %d", b, p, o.G[i, 1], o.G[i, 2])
            for c in 1:3
                @printf(f, " %.17e %.17e", real(up[b, p, i, c]), imag(up[b, p, i, c]))
            end
            println(f)
        end
    end
end

# ---------------------------------------------------------------- match
function sec_match()
    io = open(joinpath(OUT, "match.txt"), "w")
    say(a...) = (s = string(a...); println(s); println(io, s); flush(io))
    say("# FMMAX vs ours on the identical discrete problem: max_orders,pols,incidences |up_ours - up_FMMAX| / max |up_FMMAX|")
    say("# fft -> :laurent on the pixel grid; pol/jones_direct -> :vector with FMMAX's tangent field (exported .tangent.bin)")
    say(@sprintf("%-9s %-13s %-6s %5s  %-9s  %s", "case", "form", "trunc", "N", "rel.diff", "gate(1e-9)"))
    worst = 0.0
    for f in sort(readdir(REFS))
        m = match(r"^(\w+?)__(fft|pol|jones_direct)__([MRC]\d+)\.txt$", f)
        m === nothing && continue
        case, form, lab = m.captures
        case in CASES || continue
        meta, o, upF = read_fmmax_txt(joinpath(REFS, f))
        md = parse_meta(meta)
        cell = spec_cell(SPEC, case); grid = RCWASpec.spec_grid(SPEC, case)
        _, incs = spec_incidences(SPEC, "acc")
        names = split(md["incidences"])
        incs = [spec_incidences(SPEC, String(n))[2][1] for n in names]
        if form == "fft"
            L = RCWA.layer_matrices(cell, o; form = :laurent, coef = :grid, grid)
        else
            tf = joinpath(REFS, replace(f, ".txt" => ".tangent.bin"))
            isfile(tf) || (say("$f: no tangent file, skipped"); continue)
            L = RCWA.layer_matrices(cell, o; form = :vector, coef = :grid, grid, tangent = read_tangent(tf, grid...))
        end
        up = solve_all(L, o, cell, incs)
        d = rel_maxdiff(up, upF)
        worst = max(worst, d)
        say(@sprintf("%-9s %-13s %-6s %5d  %.2e  %s", case, form, lab, length(o), d, d <= 1e-9 ? "PASS" : "FAIL"))
    end
    say(@sprintf("worst %.2e", worst))
    close(io)
end

# ---------------------------------------------------------------- converged references
const CONV_LABELS = Dict("1" => ["M240", "M320"], "2" => ["R19", "R23"], "clip" => ["R20", "R26"])
conv_labels(case) = case == "clip400" ? CONV_LABELS["clip"] : CONV_LABELS[string(SPEC["cases"][case]["dim"])]
conv_incset(case) = SPEC["cases"][case]["dim"] == 1 ? "acc" : case == "clip400" ? "acc_clip" : "acc2d"

function sec_converged()
    for case in CASES
        cell = spec_cell(SPEC, case)
        names, incs = spec_incidences(SPEC, conv_incset(case))
        for lab in conv_labels(case)
            path = joinpath(REFS, "conv__$(case)__li_analytic__$(lab).txt")
            isfile(path) && (println("exists: $path"); continue)
            o = spec_orders(cell, lab)
            t = @elapsed begin
                L = RCWA.layer_matrices(cell, o; form = :li, coef = :analytic)
                up = solve_all(L, o, cell, incs)
            end
            meta = "# case=$case form=li_analytic trunc=$lab num_terms=$(length(o)) solver=MetaFD.RCWA (Li factorization, exact rectangle coefficients)"
            write_ref(path, meta, o, names, up)
            @printf("%s %s N=%d  %.1f s -> %s\n", case, lab, length(o), t, path)
        end
    end
end

# ---------------------------------------------------------------- convergence
"Propagating orders of the reference; error = max over common propagating orders, pols, incidences of |Δr_s|, |Δr_p|."
function rsp(up, o, cell, incs)
    B = size(up, 1); N = length(o)
    D = Dict{Tuple{Int,Int,Int},NTuple{4,ComplexF64}}()
    for b in 1:B
        inc = incs[b]
        for i in 1:N
            kx = inc.kx0 + 2π * o.G[i, 1] / cell.Lx; ky = inc.ky0 + 2π * o.G[i, 2] / cell.Ly
            kz = kz_vac(1.0, Ω, kx, ky)
            abs(imag(kz)) < 1e-12 || continue
            es, epu, _ = polar_vectors(kx, ky, kz, Ω)
            r = ntuple(k -> (p = (k + 1) ÷ 2; e = isodd(k) ? es : epu; sum(e[c] * up[b, p, i, c] for c in 1:3)), 4)
            D[(b, o.G[i, 1], o.G[i, 2])] = r       # (rs_s, rp_s, rs_p, rp_p)
        end
    end
    D
end
err_vs(D, Dref) = maximum(maximum(abs.(collect(D[k]) .- collect(Dref[k]))) for k in keys(Dref) if haskey(D, k))

function sec_conv()
    io = open(joinpath(OUT, "conv.txt"), "w"); csv = open(joinpath(OUT, "conv.csv"), "w")
    println(csv, "case,solver,form,trunc,num_terms,err_vs_converged")
    say(a...) = (s = string(a...); println(s); println(io, s); flush(io))
    say("# error = max over propagating orders, s/p in and out, incidences of |r - r_conv|  (unit incident amplitude)")
    say("# r_conv: ours, Li factorization with exact rectangle coefficients at the highest truncation (file conv__*)")
    for case in CASES
        cell = spec_cell(SPEC, case)
        names, incs = spec_incidences(SPEC, conv_incset(case))
        labs = conv_labels(case)
        _, oR, upR = read_fmmax_txt(joinpath(REFS, "conv__$(case)__li_analytic__$(labs[end]).txt"))
        Dref = rsp(upR, oR, cell, incs)
        _, o2, up2 = read_fmmax_txt(joinpath(REFS, "conv__$(case)__li_analytic__$(labs[1]).txt"))
        say("\n== $case  (reference $(labs[end]); ours at $(labs[1]) differs by $(@sprintf("%.1e", err_vs(rsp(up2, o2, cell, incs), Dref))))")
        # FMMAX
        for f in sort(readdir(REFS))
            m = match(Regex("^$(case)__(fft|pol|jones_direct)__([MRC])(\\d+)\\.txt\$"), f)
            m === nothing && continue
            form, ty, v = m.captures
            meta, o, upF = read_fmmax_txt(joinpath(REFS, f))
            names_f = split(parse_meta(meta)["incidences"])
            names_f == names || continue
            e = err_vs(rsp(upF, o, cell, incs), Dref)
            say(@sprintf("  FMMAX %-13s %s%-4s N=%5d  err %.2e", form, ty, v, length(o), e))
            println(csv, "$case,fmmax,$form,$ty$v,$(length(o)),$e")
        end
        # ours
        Ms = SPEC["cases"][case]["dim"] == 1 ? [5, 10, 15, 20, 30, 40, 60, 80, 120, 160] :
             case == "clip400" ? [5, 8, 11, 14, 17] : [3, 5, 7, 9, 11, 13, 15]
        pre = SPEC["cases"][case]["dim"] == 1 ? "M" : "R"
        for (form, coef) in ((:li, :analytic), (:li, :grid), (:laurent, :analytic))
            for M in Ms
                o = spec_orders(cell, "$pre$M")
                L = RCWA.layer_matrices(cell, o; form, coef, grid = RCWASpec.spec_grid(SPEC, case))
                e = err_vs(rsp(solve_all(L, o, cell, incs), o, cell, incs), Dref)
                say(@sprintf("  ours  %-13s %s%-4d N=%5d  err %.2e", "$(form)_$(coef)", pre, M, length(o), e))
                println(csv, "$case,ours,$(form)_$(coef),$pre$M,$(length(o)),$e")
            end
        end
    end
    close(io); close(csv)
end

Dict("match" => sec_match, "converged" => sec_converged, "conv" => sec_conv)[SECTION]()
