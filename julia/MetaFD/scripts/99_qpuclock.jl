# Clocked one-way photonic processor (src/qpuclock.jl) on QASM programs of any width, readout against MINSPM, control signals as event files.
#   julia -t auto --project=. scripts/99_qpuclock.jl SECTION
#     regress [NAME]          every QASM 2.0 file of the corpora: probability of each readout of the processor against MINSPM's amplitudes (results/qpuclock/regress.csv, .txt)
#     summary                 joins the parts of a split run (env SHARD=k/n for `regress`, k = 0 .. n-1) and writes regress.txt
#     algorithms              algorithms with a known answer: decoded readout of the processor and of MINSPM, 1000 shots each (algorithms.txt)
#     events FILE [M]         one run with its control signals: results/qpuclock/NAME.qpue (binary), NAME.tsv, checked by replaying the signals alone
#     tex                     numbers and table of the paper (LaTeX/qpu_clock.tex, qpu_tab_algorithms.tex) from the results
#     big                     four programs of 1024 qubits against MINSPM (big.txt, big.csv)
#     clock                   run time against the number of tiles and the detector delay (clock.txt)
# MINSPM_QCS = path of MINSPM's qspm.jl. M = phase grid 2 pi / M (0 = exact phases; default for `events` 65536, one step of the 16-bit DAC).
ENV["GKSwstype"] = "100"
isempty(ARGS) && push!(ARGS, "none"); const ARGS99 = copy(ARGS); empty!(ARGS); push!(ARGS, "none")
include(joinpath(@__DIR__, "98_oneway.jl"))                  # corpora, tiles, reader
include(joinpath(@__DIR__, "..", "src", "qpuclock.jl")); using .QPUClock
include(joinpath(@__DIR__, "..", "src", "qpuclock_qasm.jl"))
include(joinpath(@__DIR__, "..", "src", "qpuprograms.jl")); using .QPUPrograms
const RES99 = mkpath(joinpath(@__DIR__, "..", "results", "qpuclock"))
arg99(k, d) = length(ARGS99) > k ? ARGS99[k+1] : d

"Draws that MINSPM is told to make: 0 gives outcome 1 when it is possible, 1 gives outcome 0."
mutable struct Forced <: AbstractRNG; b::Int; end
Base.rand(r::Forced) = r.b == 1 ? 0.0 : 1.0
struct NoReference <: Exception; end
"""log of the probability that MINSPM gives to a whole record of a run: measurements and resets by number, then every qubit at the end. MINSPM applies its own gates, in an order that keeps few qubits entangled (disjoint operations change places),
and every qubit is read after its last gate; without that a program that begins with H on 30 qubits needs 2^30 amplitudes. Programs of up to 24 qubits without mid-program measurement are compared in their own order instead."""
function minspm_record(c, h, ids, r; limit = Inf, cap = 1 << 20)
    S = Main.MINSPMQCS; st = S.init_state(c.n_qubits); lp = 0.0; cb = falses(max(c.n_cbits, 1)); reg = Dict(g.name => g for g in c.cregs); t0 = time()
    function look!(q, b); w = S.marginal_probabilities(st, [q])[2]; p = b == 1 ? w : 1 - w; p > 1e-13 || return false; lp += log(p); st, o = S.project_measure!(st, q, Forced(b)); o == b || error("MINSPM projected on the other outcome"); true; end
    for (j, k) in enumerate(h.order)
        op = c.ops[k]; go = true; time() - t0 > limit && throw(NoReference())
        if !isempty(op.cond_reg); g = reg[op.cond_reg]; go = sum(big(cb[g.offset+i]) << (i - 1) for i in 1:g.size) == op.cond_val; end
        if go && op.kind === :measure; look!(op.qubits[1], r.ids[ids[k]]) || return -Inf; cb[op.cbit+1] = r.ids[ids[k]] == 1
        elseif go && op.kind === :reset; b = r.ids[ids[k]]; look!(op.qubits[1], b) || return -Inf; b == 1 && (st = S.apply_op!(st, S.QASMOp(:x, [op.qubits[1]], Float64[], -1, "", -1)))
        elseif go && op.kind !== :barrier; st = S.apply_op!(st, op; allow_promote_dense = c.n_qubits <= 24); st isa S.UNZSparseState && length(st.basis) > cap && throw(NoReference()); end
        for q in h.ends[j]; look!(q - 1, r.bits[q]) || return -Inf; end
    end
    all(q -> r.bits[q] == 0, h.idle) ? lp : -Inf
end
"Order of MINSPM's operations and the numbers of its measurements and resets."
function minspm_order(c)
    reg = Dict(g.name => g for g in c.cregs); bar(o) = o.kind === :barrier; qs = [bar(o) ? Int[] : o.qubits .+ 1 for o in c.ops]; cs = [vcat(o.kind === :measure ? [o.cbit + 1] : Int[], isempty(o.cond_reg) ? Int[] : (g = reg[o.cond_reg]; collect(g.offset+1:g.offset+g.size))) for o in c.ops]
    keep = findall(!bar, c.ops); h = exec_order(c.n_qubits, max(c.n_cbits, 0), qs[keep], cs[keep]); ids = zeros(Int, length(c.ops)); i = 0; for (k, o) in enumerate(c.ops); o.kind in (:measure, :reset) && (ids[k] = i += 1); end
    out = Int[]; wait_ = [Int[] for _ in 1:c.n_qubits]; touched = falses(c.n_qubits)                    # one-qubit gates on a qubit still alone wait until something else needs it
    for k in keep[h.order]
        q = qs[k]; if length(q) == 1 && isempty(cs[k]) && c.ops[k].kind !== :reset && !touched[q[1]]; push!(wait_[q[1]], k); continue; end
        for a in q; append!(out, wait_[a]); empty!(wait_[a]); touched[a] = true; end; push!(out, k)
    end
    foreach(w -> append!(out, w), wait_); fin = Dict{Int,Int}(); for (j, k) in enumerate(out), a in qs[k]; fin[a] = j; end; ends = [Int[] for _ in out]; for (a, j) in fin; push!(ends[j], a); end; (order = out, ends = ends, idle = h.idle), ids
end
key(bits) = sum(big(b) << (i - 1) for (i, b) in enumerate(bits))
"Amplitude of a readout in a MINSPM state of any width."
amp_of(st, bits) = (S = Main.MINSPMQCS; k = key(bits); length(bits) <= 64 ? S.amplitude(st, UInt64(k)) : S.amplitude(st, k))

"File text, repaired where a benchmark file measures registers it never declared: q[i] is then the i-th qubit of all registers together, and the missing classical register is declared."
function load_qasm(file)
    s = read(file, String); Q = [(m[1], parse(Int, m[2])) for m in eachmatch(r"^\s*qreg\s+(\w+)\s*\[(\d+)\]"m, s)]; C = [m[1] for m in eachmatch(r"^\s*creg\s+(\w+)"m, s)]; M = [(m[1], parse(Int, m[2]), m[3], parse(Int, m[4])) for m in eachmatch(r"measure\s+(\w+)\[(\d+)\]\s*->\s*(\w+)\[(\d+)\]", s)]
    bad = setdiff(unique(m[1] for m in M), first.(Q)); miss = setdiff(unique(m[3] for m in M), C); isempty(bad) && isempty(miss) && return s, false; (isempty(Q) || length(bad) > 1) && return s, false
    flat = [(n, i) for (n, k) in Q for i in 0:k-1]; if !isempty(bad); all(m -> m[1] != bad[1] || m[2] < length(flat), M) || return s, false; s = replace(s, Regex("measure\\s+$(bad[1])\\[(\\d+)\\]") => t -> (k = parse(Int, match(r"\[(\d+)\]", t)[1]); "measure $(flat[k+1][1])[$(flat[k+1][2])]")); end
    decl = join("creg $c[$(maximum(m[4] for m in M if m[3] == c) + 1)];\n" for c in miss); replace(s, r"^\s*qreg"m => t -> decl * t; count = 1), true
end
const CUT = 1e-8            # FDTD tiles: terms with less probability are left out, the sum is reported
const MAXBYTES = 6_000_000; const MAXOPS = 150_000; const SECS = 60.0
function regress99(say)
    (sh, ns) = parse.(Int, split(get(ENV, "SHARD", "0/1"), '/')); load_minspm(); rows = Vector{Any}[]; only_ = arg99(1, ""); F = fdtd_tiles(); io = open(joinpath(RES99, "regress$(only_)$(ns > 1 ? "_$sh" : "").csv"), "w"); println(io, "set,name,n,status,peak_lanes,links,tries,cycles,shots,worst_rel_dev,fdtd_runs_allowed,note,seconds")
    for (i, (set, name, file)) in enumerate(corpora())
        i % ns == sh % ns && occursin(only_, name) || continue; row = Any[set, name, 0, "", 0, 0, 0, 0, 0, NaN, NaN, "", 0.0]; t0 = time()
        try
            if filesize(file) > MAXBYTES; row[4] = "too long"; @goto done; end; src, fixed = load_qasm(file); occursin(r"OPENQASM\s+3", src) && (row[4] = "QASM 3"; @goto done); fixed && (row[12] = "register name repaired")
            pl = qasm_plan(src); row[3] = pl.n; if length(pl.ops) > MAXOPS; row[4] = "too long"; @goto done; end; c = Base.invokelatest(Main.MINSPMQCS.parse_qasm, src); c.n_qubits == pl.n || error("MINSPM register size")
            r = run_clocked(pl; seed = 1, limit = SECS); s = r.stats; row[5:8] = [s.peak_lanes, s.links, s.tries, s.cycles]; el = time() - t0; shots = clamp(floor(Int, SECS / 2 / max(el, 1e-3)), 1, 20)
            own = !pl.dynamic && pl.n <= 24; h, ids = own ? (nothing, nothing) : Base.invokelatest(minspm_order, c); own || (row[12] = strip(row[12] * (pl.dynamic ? " dynamic" : "") * " reordered reference"))
            st = !own ? nothing : Base.invokelatest(() -> Main.MINSPMQCS.simulate(c; track_entropy = false).state); worst = 0.0; done_ = 0
            for k in 1:shots
                k > 1 && (r = run_clocked(pl; seed = k)); lp = Base.invokelatest(() -> st === nothing ? minspm_record(c, h, ids, r; limit = SECS) : log(abs2(amp_of(st, r.bits)))); worst = max(worst, abs(expm1(r.logp - lp))); done_ = k; time() - t0 > SECS && break
            end
            row[9] = done_; row[10] = worst; row[4] = worst < 1e-7 ? "agree" : "DIFFER"
            if own && time() - t0 < SECS / 2; ok = 0; for k in 1:done_; q = run_clocked(pl, F; seed = 100 + k, cut = CUT); ok += Base.invokelatest(() -> abs2(amp_of(st, q.bits))) > 1e-300; end; row[11] = ok / done_; end
        catch e
            row[4] = e isa QPUClock.TooEntangled ? "too entangled for the simulation" : e isa NoReference ? "too entangled for MINSPM" : "refused: " * replace(first(sprint(showerror, e), 90), r"[,\n\"]" => " ")
        end
        @label done
        row[13] = round(time() - t0; digits = 2); push!(rows, row); println(io, join((x isa AbstractFloat ? @sprintf("%.6g", x) : x for x in row), ",")); flush(io); row[4] == "DIFFER" && println("!! ", row)
    end
    close(io)
end
"Summary of regress.csv, or of the shards regress_*.csv, which are joined into it."
function summary99(say)
    fs = filter(f -> occursin(r"^regress_\d+\.csv$", f), readdir(RES99)); all_ = joinpath(RES99, "regress.csv")
    isempty(fs) || (L = [readlines(joinpath(RES99, f)) for f in fs]; write(all_, join(vcat(L[1][1:1], sort(reduce(vcat, [l[2:end] for l in L]))), "\n"), "\n"); foreach(f -> rm(joinpath(RES99, f)), fs))
    R = [split(l, ',') for l in readlines(all_)[2:end]]; num(r, k) = parse(Float64, r[k]); ok = [r for r in R if r[4] == "agree"]; mx(k) = ok[argmax([num(r, k) for r in ok])]
    say("$(length(R)) QASM files; $(length(ok)) run on the clocked processor and compared with MINSPM, $(count(r -> r[4] == "DIFFER", R)) differ")
    st(r) = startswith(r[4], "refused") ? "refused by one of the readers" : r[4]; for s in sort(unique(st.(R))); say("  ", s, ": ", count(r -> st(r) == s, R)); end; isempty(ok) && return
    say(@sprintf("  widest program %d qubits (%s), longest %s links (%s), most lanes alive at once %s (%s)", num(mx(3), 3), mx(3)[2], mx(6)[6], mx(6)[2], mx(5)[5], mx(5)[2]))
    say(@sprintf("  %d readouts compared, largest relative difference of a probability %.1e", sum(num(r, 9) for r in ok), maximum(num(r, 10) for r in ok)))
    say("  over 24 qubits: $(count(r -> num(r, 3) > 24, ok)); register name repaired: $(count(r -> occursin("repaired", r[12]), ok)); with measurement in mid-program, reset or if: $(count(r -> occursin("dynamic", r[12]), ok))")
    f = [num(r, 11) for r in ok if r[11] != "NaN"]; isempty(f) || say(@sprintf("  FDTD tiles: share of runs whose readout has a probability above 0 in MINSPM: mean %.4f, lowest %.3f, over %d programs", sum(f) / length(f), minimum(f), length(f)))
end
SEC99 = ARGS99[1]
report99(f, name) = open(joinpath(RES99, name * ".txt"), "w") do io; say(x...) = (println(x...); println(io, x...); flush(io)); f(say); end
SEC99 == "regress" && regress99(println)
SEC99 == "summary" && report99(summary99, "regress")

bitstr(b) = join(reverse(b))
"Two-sample chi-square of two histograms; outcomes with fewer than 10 counts together are pooled. Returns (chi2, degrees of freedom, chance of a larger value by the Wilson-Hilferty formula)."
function chi2(a, b)
    ks = collect(union(keys(a), keys(b))); t(k) = get(a, k, 0) + get(b, k, 0); big_ = filter(k -> t(k) >= 10, ks); rest = setdiff(ks, big_); G = [[k] for k in big_]; isempty(rest) || push!(G, rest)
    na, nb = sum(values(a)), sum(values(b)); x = 0.0; for g in G; u = sum(get(a, k, 0) for k in g); v = sum(get(b, k, 0) for k in g); x += (u * sqrt(nb / na) - v * sqrt(na / nb))^2 / (u + v); end
    d = length(G) - 1; d == 0 && return (x, 0, 1.0); z = ((x / d)^(1 / 3) - (1 - 2 / 9d)) / sqrt(2 / 9d); f(y) = exp(-y^2 / 2) / sqrt(2π); hs = range(z, max(z, 0) + 10; length = 20001); (x, d, clamp(sum(f, hs) * step(hs), 0.0, 1.0))
end
shots(pl, n, t; M = 0, seed0 = 0, cut = 1e-26, clock = Clock()) = (R = Vector{Any}(undef, n); Threads.@threads :dynamic for k in 1:n; R[k] = run_clocked(pl, t; seed = seed0 + k, M, cut, clock); end; R)
function algorithms_(say; N = 1000)
    load_minspm(); F = fdtd_tiles(); S = Main.MINSPMQCS; dir = mkpath(joinpath(@__DIR__, "..", "gui", "static", "qpu"))
    say("Algorithms on the clocked processor, $N shots each (FDTD tiles: fewer when a shot is slow). right = share of shots with the right answer. MINSPM = its own $N shots; chance = probability that two samples of one distribution differ more (two-sample chi-square)."); say("FDTD = tiles from the field simulation and every phase on the 16-bit DAC grid 2 pi / 65536.")
    csv = open(joinpath(RES99, "algorithms" * arg99(1, "") * ".csv"), "w"); println(csv, "program,qubits,links,cycles,peak_lanes,right_qpu,right_minspm,chance,worst_rel_dev,right_fdtd,shots_fdtd")
    ref_ = Dict{String,Any}(); for (name, what, src, good) in programs()
        occursin(arg99(1, ""), name) || continue; write(joinpath(dir, name * ".qasm"), "// ", what, "\n", src); pl = qasm_plan(src); R = shots(pl, N, ideal_tiles(); clock = Clock(spare = 20)); h(R) = (d = Dict{String,Int}(); for r in R; k = bitstr(r.cbits); d[k] = get(d, k, 0) + 1; end; d); q = h(R); ok(d) = sum(v for (k, v) in d if good(parse(BigInt, k; base = 2)); init = 0) / sum(values(d))
        c = Base.invokelatest(S.parse_qasm, src); ord, ids = Base.invokelatest(minspm_order, c); worst = maximum(abs(expm1(r.logp - Base.invokelatest(minspm_record, c, ord, ids, r))) for r in R[1:20])
        m = c.n_qubits <= 24 ? Dict(filter(isdigit, k) => v for (k, v) in Base.invokelatest(() -> S.simulate_shots(c; shots = N, seed = 7).counts)) : nothing; ch = m === nothing ? NaN : chi2(q, m)[3]
        m === nothing || (ref_[name] = OCSCAD.obj("shots" => N, "counts" => OCSCAD.obj(sort(collect(m); by = x -> (-x[2], x[1]))...)))
        t0 = time(); RF = Any[]; while length(RF) < N && time() - t0 < 30; append!(RF, shots(pl, length(RF) < 20 ? 20 : min(N - length(RF), 5length(RF)), F; M = 65536, seed0 = 10^6 + length(RF), cut = CUT)); end; f = ok(h(RF)); dr = maximum(r.stats.dropped for r in RF); s = R[1].stats; top(d) = join(["$(parse(BigInt, k; base = 2)): $v" for (k, v) in first(sort(collect(d); by = x -> -x[2]), 5)], ", ")
        say(@sprintf("%-15s %s", name, what)); say(@sprintf("  %d qubits, %d lanes alive at most, %d links, %d cycles; right: QPU %.3f, MINSPM %s, FDTD tiles %.3f of %d shots (left out %.0e); probability of 20 readouts against MINSPM: within %.1e", pl.n, s.peak_lanes, s.links, s.cycles, ok(q), m === nothing ? "- (too wide in its own order)" : @sprintf("%.3f, chance %.2f", ok(m), ch), f, length(RF), dr, worst))
        say("  readouts QPU    ", top(q)); m === nothing || say("  readouts MINSPM ", top(m)); println(csv, join((name, pl.n, s.links, s.cycles, s.peak_lanes, ok(q), m === nothing ? "" : ok(m), m === nothing ? "" : @sprintf("%.3f", ch), @sprintf("%.1e", worst), f, length(RF)), ",")); worst < 1e-7 || error("$name: probability differs from MINSPM")
    end
    close(csv); arg99(1, "") == "" && write(joinpath(dir, "minspm.json"), OCSCAD.json_string(OCSCAD.obj(sort(collect(ref_); by = first)...)), "\n")
end
SEC99 == "algorithms" && report99(algorithms_, "algorithms" * arg99(1, ""))
jsonmeta(name, src, pl, r, M, c) = OCSCAD.json_string(OCSCAD.obj("name" => name, "qubits" => pl.n, "readout" => bitstr(r.bits), "cbits" => bitstr(r.cbits), "M" => M, "detect" => c.detect, "settle" => c.settle, "route" => c.route, "links" => c.links, "reads" => c.reads, "spare" => c.spare, "logp" => r.logp, "assumed" => "clock numbers are assumptions"))
if SEC99 == "events"
    file = arg99(1, ""); M = parse(Int, arg99(2, "65536")); name = splitext(basename(file))[1]; src = read(file, String); pl = qasm_plan(src); c = Clock(); r = nothing; for s in 1:200; global r = run_clocked(pl; M, trace = true, clock = c, seed = s); r.stats.ok && break; end; r.stats.ok || error("no run with enough spare photons"); meta = jsonmeta(name, src, pl, r, M, c)
    write_events(joinpath(RES99, name * ".qpue"), r.events, pl.n, c; meta); write_tsv(joinpath(RES99, name * ".tsv"), r.events, pl.n, c; meta); a = read_events(joinpath(RES99, name * ".qpue")); b = read_tsv(joinpath(RES99, name * ".tsv")); a.events == r.events == b.events || error("files differ")
    bad = check_events(a.events, c); p = replay(a.events); got = [get(p.bits, q, 0) for q in 1:pl.n]
    println(length(r.events), " events, ", r.stats, "\nbroken timing rules: ", length(bad), isempty(bad) ? "" : " " * first(bad), "\nreplayed from the file alone: ", got == r.bits && abs(p.logp - r.logp) < 1e-6 ? "same readout and probability " : "OTHER READOUT OR PROBABILITY ", bitstr(got), ", probability ", exp(p.logp), " (run ", exp(r.logp), ")")
end
function clock_(say)
    say("Run time in cycles, mean of 10 runs (clock numbers are assumptions: 1 cycle = 1 ns, detector 4, phase settling 3, switch 1 cycles unless varied)")
    for (name, _, src, _) in programs()
        pl = qasm_plan(src); t(c) = sum(run_clocked(pl; clock = c, seed = s).stats.cycles for s in 1:10) / 10
        say(@sprintf("  %-15s tiles of each kind 1: %7.0f  2: %7.0f  4: %7.0f  8: %7.0f  32: %7.0f | 8 tiles, detector delay 1: %7.0f  16: %7.0f  64: %7.0f", name, (t(Clock(links = k, reads = k)) for k in (1, 2, 4, 8, 32))..., (t(Clock(detect = d)) for d in (1, 16, 64))...))
    end
end
SEC99 == "clock" && report99(clock_, "clock")
function tex99()
    T = joinpath(@__DIR__, "..", "..", "..", "LaTeX"); R = [split(l, ',') for l in readlines(joinpath(RES99, "regress.csv"))[2:end]]; ok = filter(r -> r[4] == "agree", R); num(r, k) = parse(Float64, r[k]); f = [num(r, 11) for r in ok if r[11] != "NaN"]; sci(x) = (e = floor(Int, log10(x)); @sprintf("%.0f\\times10^{%d}", ceil(x / 10.0^e), e))
    io = open(joinpath(T, "qpu_clock.tex"), "w"); d(k, v) = println(io, "\\newcommand{\\", k, "}{", v, "}"); cnt(p) = count(r -> startswith(r[4], p), R)
    d("ClkAll", length(R)); d("ClkOk", length(ok)); d("ClkDiffer", cnt("DIFFER")); d("ClkQ", round(Int, maximum(num(r, 3) for r in ok))); d("ClkLinks", round(Int, maximum(num(r, 6) for r in ok))); d("ClkDev", sci(maximum(num(r, 10) for r in ok))); d("ClkReadouts", round(Int, sum(num(r, 9) for r in ok)))
    d("ClkWide", count(r -> num(r, 3) > 24, ok)); d("ClkDyn", count(r -> occursin("dynamic", r[12]), ok)); d("ClkRepaired", count(r -> occursin("repaired", r[12]), ok)); d("ClkEnt", cnt("too entangled")); d("ClkLong", cnt("too long")); d("ClkQthree", cnt("QASM 3")); d("ClkRef", cnt("refused"))
    d("ClkFdtdMean", @sprintf("%.3f", sum(f) / length(f))); d("ClkFdtdMin", @sprintf("%.2f", minimum(f))); d("ClkFdtdN", length(f)); d("ClkPeak", round(Int, maximum(num(r, 5) for r in ok))); close(io)
    W = Dict(p[1] => p[2] for p in programs()); open(joinpath(T, "qpu_tab_algorithms.tex"), "w") do io
        for l in readlines(joinpath(RES99, "algorithms.csv"))[2:end]; c = split(l, ','); g(x) = isempty(x) ? "--" : @sprintf("%.3f", parse(Float64, x)); println(io, W[c[1]], " & ", join((c[2], c[5], c[3], c[4], g(c[6]), g(c[7]), g(c[8]), g(c[10])), " & "), " \\\\"); end; println(io, "\\bottomrule")
    end
end
"Programs of 1024 qubits; 20 spare photons per link."
function big_(say; n = 1024, K = 10)
    load_minspm(); H = "OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[$n];"; rng = Xoshiro(3); cz_ = join("cz q[$(i - 1)],q[$i];" for i in 1:n-1); csv = open(joinpath(RES99, "big.csv"), "w"); println(csv, "program,qubits,peak_lanes,links,cycles,photons,worst_rel_dev,runs,ok")
    P = [("GHZ state", H * "h q[0];" * join("cx q[$(i - 1)],q[$i];" for i in 1:n-1)), ("Bernstein--Vazirani", QPUPrograms.bv(n - 1, sum(big(1) << i for i in 0:3:n-2))), ("511-bit adder", QPUPrograms.adder(n ÷ 2 - 1, big(3)^300, big(7)^170)),
         ("chain of CZ and random rotations", H * "h q;" * cz_ * join("ry($(rand(rng))) q[$i];" for i in 0:n-1) * cz_ * join("rx($(rand(rng))) q[$i];" for i in 0:n-1))]
    for (nm, src) in P
        pl = qasm_plan(src; maxq = 2000); c = Base.invokelatest(Main.MINSPMQCS.parse_qasm, src); h, ids = Base.invokelatest(minspm_order, c); R = Vector{Any}(undef, K); Threads.@threads for k in 1:K; R[k] = run_clocked(pl; clock = Clock(spare = 20), seed = k); end; w = 0.0; t0 = time(); m = 0
        for r in R; w = max(w, abs(expm1(r.logp - Base.invokelatest(minspm_record, c, h, ids, r)))); m += 1; time() - t0 > 40 && break; end; s = R[1].stats; w < 1e-7 || error("$nm differs")
        say(@sprintf("%-34s %d qubits, %d lanes alive, %d links, %d cycles, %d photons; %d readouts against MINSPM: within %.1e; runs that had enough spare photons: %d of %d", nm, pl.n, s.peak_lanes, s.links, s.cycles, s.photons, m, w, count(r -> r.stats.ok, R), K)); println(csv, join((nm, pl.n, s.peak_lanes, s.links, s.cycles, s.photons, @sprintf("%.1e", w), m, count(r -> r.stats.ok, R)), ",")); flush(csv)
    end; close(csv)
end
SEC99 == "big" && report99(big_, "big")
texnum(x) = (v = parse(Float64, x); v == 0 ? "0" : (e = floor(Int, log10(v)); @sprintf("\$%.0f\\cdot10^{%d}\$", v / 10.0^e, e)))
function tex_more()
    low(x) = parse(Float64, x) == 0 ? "\$<0.001\$" : parse(Float64, x) == 1 ? "\$>0.999\$" : x
    L = joinpath(@__DIR__, "..", "..", "..", "LaTeX"); rows(f) = [split(l, ',') for l in readlines(f)[2:end]]
    open(joinpath(L, "qpu_tab_big.tex"), "w") do io; for r in rows(joinpath(RES99, "big.csv")); println(io, join((r[1:6]..., texnum(r[7])), " & "), "\\\\"); end; println(io, "\\bottomrule"); end
    open(joinpath(L, "qpu_tab_qec.tex"), "w") do io
        for (key_, nm) in (("surface d=9", "surface"), ("bicycle:72", "bicycle"), ("bicycle:144", "bicycle"), ("PG(24)", "\$\\mathrm{PG}(2,4)\$"), ("PG(28)", "\$\\mathrm{PG}(2,8)\$"), ("Fano x3", "lifted Fano, \$m=3\$"), ("Fano x4", "lifted Fano, \$m=4\$"), ("Fano x6", "lifted Fano, \$m=6\$"), ("Fano x7", "lifted Fano, \$m=7\$"))
            k = split(key_, ':'); r = only(filter(r -> startswith(r[1], k[1]) && !occursin("even", r[1]) && (length(k) == 1 || r[2] == k[2]), rows(joinpath(@__DIR__, "..", "results", "qpuqec", "loss.csv")))); up = startswith(r[1], "Fano") && r[2] != "42" ? "{\\le}" : ""
            println(io, join((nm, "\$[[$(r[2]),$(r[3]),$up$(r[4])]]\$", r[5], low(r[6]), low(r[7]), low(r[9]), low(r[11])), " & "), "\\\\")
        end; println(io, "\\bottomrule")
    end
end
SEC99 == "tex" && (tex99(); tex_more())
