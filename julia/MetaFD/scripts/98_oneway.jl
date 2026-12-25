# Photonic processor of many qubits run by measurements (src/oneway.jl), programmed in OpenQASM 2.0 and checked against the MINSPM quantum circuit simulator (module MINSPMQCS, file qspm.jl of the minspm_qae repository).
#
#   julia -t auto --project=. scripts/98_oneway.jl SECTION [args]
#     tiles gpu               FDTD of the three tiles                                   -> results/oneway/tiles.json
#     design                  tiles against ideal, link errors, photon bookkeeping      -> design.txt
#     qasm FILE [M]           one program on the processor and on MINSPM
#     regress [NAME]          all circuits of the corpora against MINSPM                -> regress.csv, regress.txt
#     fuzz [COUNT]            random programs over the whole gate set, and planted bugs -> fuzz.txt
#     tiles gpu link          one tile again
#     tex                     numbers and tables for LaTeX/photonic_qpu.tex, and the figure oneway.png
#     golden                  stored MINSPM references for the test suite
#     lanes N gpu             N lanes in one state vector on the GPU host, against MINSPM amplitudes -> lanes_N.txt
# MINSPM: environment variable MINSPM_QCS = path of qspm.jl (default ~/GITHUB/minspm_qae-fix/src/qspm.jl). Corpora: MINSPM_QASM = list of folders separated by ':'.
ENV["GKSwstype"] = "100"
using MetaFD, Printf, LinearAlgebra, Random
import KernelAbstractions as KA
const RES = joinpath(@__DIR__, "..", "results", "oneway"); mkpath(RES)
for f in ("fdtd2d_te", "pic2d", "chip2d", "pgocs", "ocs_cad", "qpu22", "oneway"); include(joinpath(@__DIR__, "..", "src", f * ".jl")); end
isdefined(Main, :ApiError) || @eval struct ApiError <: Exception; status::Int; msg::String; end
include(joinpath(@__DIR__, "..", "gui", "server", "qc_qasm.jl"))
using .OneWay
const GPU = "gpu" in ARGS; GPU && @eval using CUDA
backend() = GPU ? Base.invokelatest(() -> CUDA.CUDABackend()) : KA.CPU()
report(body, name) = open(joinpath(RES, name * ".txt"), "w") do io; body((a...) -> (println(a...); println(io, a...); flush(io); flush(stdout))); end
const QCS = get(ENV, "MINSPM_QCS", (p = [joinpath(homedir(), "GITHUB", d, "src", "qspm.jl") for d in ("minspm_qae-dict256", "minspm_qae-fix")]; p[something(findfirst(isfile, p), 2)]))
load_minspm() = (isfile(QCS) || error("MINSPM not found at $QCS (set MINSPM_QCS)"); @eval include(QCS))

# ------------------------------------------------------------------ tiles
# straight lengths for 1/2 and for all of the power: asin(sqrt(k)) = 0.07091 Lc + 0.2137 (results/qpu22/couplers.txt)
lc(k) = k == 0.5 ? 8.06 : (asin(sqrt(k)) - 0.2137) / 0.07091
spec(n, C; h = 0.032) = ChipSpec(; n, columns = Tuple{Vector{Tuple{Int,Int}},Float64}[(p, isempty(p) ? 0.0 : lc(k)) for (p, k) in C], h, npml = round(Int, 0.768 / h), margin = h == 0.032 ? 1.504 : 1.5)
const READ_PHASES = [0.0, π / 4, π / 2, 3π / 4, 3.1, -3π / 4, -π / 2, -π / 4, 0.1, 1.0]
"Phase (rad) driven on the two outer guides of the link tile behind its middle column. There they run straight while the other two bend towards each other and swap, and fall behind by this much (fit to the FDTD run without it, h = 0.032)."
const TRIM = 0.9955
function tiles_(_)
    lams = [1.308, 1.31, 1.312]; only_ = length(ARGS) > 2 ? ARGS[3] : ""; file = joinpath(RES, "tiles.json")
    R = only_ == "" || !isfile(file) ? Any[] : Any[t for t in OCSCAD.json_parse(read(file, String))["tiles"] if t["tile"] != only_]              # tiles gpu NAME: this tile again, keep the others
    function go(name, s, runs; h = 0.032)
        only_ in ("", name) || return
        t = @elapsed r = chip_run(s, runs; backend = backend(), lams, settle = 1.15)
        println(name, " grid ", r.n, " steps ", r.steps, " ", round(t), " s, reflected ", maximum(r.R), ", power out ", round.([sum(abs2, r.S[:, k, 2]) for k in axes(r.S, 2)]; digits = 4)); flush(stdout)
        push!(R, OCSCAD.obj("tile" => name, "h_um" => s.h, "size_um" => [chip_size(s)...], "wavelengths_um" => lams, "reflected" => maximum(r.R), "runs" => [OCSCAD.obj("guide" => g, "phases" => ph, "re" => [real.(r.S[:, k, f]) for f in 1:3], "im" => [imag.(r.S[:, k, f]) for f in 1:3]) for (k, (g, ph)) in enumerate(runs)]))
        write(joinpath(RES, "tiles.json"), OCSCAD.json_string(OCSCAD.obj("tiles" => R)), "\n")
    end
    for h in (0.032, 0.02); go("link", spec(4, link_columns(); h), [(g, [[0.0, 0, 0, p], [TRIM, 0, 0, TRIM]]) for p in (π / 2, 0.0) for g in 1:4]); end
    go("read", spec(2, [(Tuple{Int,Int}[], 0.0), ([(1, 2)], 0.5)]), [(g, [[0.0, p]]) for p in READ_PHASES for g in 1:2])
    go("ghz", spec(12, ghz_columns()), [(g, [zeros(12), zeros(12)]) for g in OneWay.GIN])
end
function tile_matrix(name; f = 2, h = 0.032, n = 0, first = 1, file = "tiles.json")
    d = OCSCAD.json_parse(read(joinpath(RES, file), String)); t = only(t for t in d["tiles"] if t["tile"] == name && t["h_um"] == h); r = t["runs"]; n == 0 && (n = length(r[1]["re"][1]))
    M = zeros(ComplexF64, n, n); for q in (name == "ghz" ? r : r[first:first+n-1]); M[:, Int(q["guide"])] = complex.(Float64.(q["re"][f]), Float64.(q["im"][f])); end; M
end
"50:50 coupler of the read tile, from its run at phase 0 (common phase removed)."
function read_coupler(; f = 2); M = tile_matrix("read"; f, first = 1); M .* cis(-angle(M[1, 1])); end
fdtd_tiles(; f = 2, vis = 1.0) = tiles_from(tile_matrix("link"; f), read_coupler(; f); g = ghz_analysis(tile_matrix("ghz"; f); last = read_coupler(; f)), vis)

function design_(say)
    say("Tiles from 2D FDTD at 1.31 um (grid 0.032 um)")
    for f in 1:3
        g = ghz_analysis(tile_matrix("ghz"; f); last = read_coupler(; f)); say(@sprintf("  %.3f um: GHZ tile announces with probability %.6f (ideal 1/32 = %.6f), fidelity %.5f, one photon in the wrong rail %.1e, photons in wrong guides %.1e", (1.308, 1.31, 1.312)[f], g.p, 1 / 32, g.fidelity, g.flip, g.leak))
        L = link_outcomes(tile_matrix("link"; f)); good = [l for l in L if l.link]; id(l) = [(-1)^(l.link * a * b) * cis(l.pa * a + l.pb * b) for a in 0:1, b in 0:1]; F(l) = abs2(dot(id(l), l.E)) / (4 * sum(abs2, l.E))
        say(@sprintf("           link tile: success %.5f (ideal 0.5), gate fidelity of a success %.5f, of a failure (known phases only) %.5f; rail sums %s; click pairs that the ideal tile never gives, recognised as errors: %.1e", sum(sum(abs2, l.E) for l in good) / 4, sum(F, good) / length(good), sum(F(l) for l in L if !l.link) / (length(L) - length(good)), round.(vec(sum(abs2, tile_matrix("link"; f); dims = 1)); digits = 4), OneWay.link_odd(tile_matrix("link"; f))))
    end
    L = link_outcomes(tile_matrix("link"; h = 0.02)); id2(l) = [(-1)^(l.link * a * b) * cis(l.pa * a + l.pb * b) for a in 0:1, b in 0:1]; good = [l for l in L if l.link]
    say(@sprintf("  link tile on a 0.02 um grid (lengths kept): success %.5f, gate fidelity %.5f", sum(sum(abs2, l.E) for l in good) / 4, sum(abs2(dot(id2(l), l.E)) / (4 * sum(abs2, l.E)) for l in good) / length(good)))
    B = read_coupler(); for (k, p) in enumerate(READ_PHASES); M = tile_matrix("read"; first = 2k - 1); W = B * Diagonal(ComplexF64[1, cis(p)]); say(@sprintf("  read tile, phase %+.4f: measured against coupler x phase: fidelity %.6f, phase error %+.4f rad", p, abs2(tr(W' * M)) / (sum(abs2, W) * sum(abs2, M)), rem2pi(angle((B \ M)[2, 2] / (B \ M)[1, 1]) - p, RoundNearest))); end
end

# ------------------------------------------------------------------ programs
"Gates for OneWay.compile from QASM text (reader and lowering of the studio, independent of MINSPM's)."
function qasm_gates(src; maxq = 34)
    c = qc_parse(src; maxq); H = qc_matrix("h", Float64[]); out = Any[]; any(w -> occursin("reset", w) || occursin("opaque", w), c.warnings) && throw(ApiError(400, "reset or opaque inside the program"))
    for g in c.gates, b in qc_lower(g); q = b.qubits .+ 1
        b.name == "cx" ? push!(out, (H, (q[2],)), (:cz, (q[1], q[2])), (H, (q[2],))) : b.name == "cz" ? push!(out, (:cz, (q[1], q[2]))) : push!(out, (qc_matrix(b.name, b.params), (q[1],))); end
    c.n, out
end
qpu(src; tiles = ideal_tiles(), seed = 1, M = 0, T = ComplexF64, backend = nothing, inplace = false) = ((n, g) = qasm_gates(src); p = M == 0 ? compile(n, g) : compile_grid(n, g, M); r = run_oneway(p, tiles; rng = Xoshiro(seed), T, backend); (r = r, p = p, psi = logical_vector(r, p; inplace)))
minspm(src) = Base.invokelatest(() -> (S = Main.MINSPMQCS; c = S.parse_qasm(src); r = S.simulate(c; track_entropy = false); (S.statevector(r.state), r.state)))
"Largest amplitude difference after the best common phase."
function deviation(a, b); c = dot(a, b); abs(c) < 1e-9 && return 1.0; maximum(abs(x * c / abs(c) - y) for (x, y) in zip(a, b)); end
tvd(a, b) = sum(abs(abs2(x) - abs2(y)) for (x, y) in zip(a, b)) / 2
S0 = isempty(ARGS) ? "none" : ARGS[1]
"Probabilities of the readout as the processor gives them: clicks of the last photon of every lane, flipped by the remembered bits; no phases are used."
readout(r) = (m = sum(r.x[q] << (q - 1) for q in eachindex(r.x)); [abs2(r.psi[((i-1)⊻m)+1]) for i in eachindex(r.psi)])
tvdp(p, b) = sum(abs(x - abs2(y)) for (x, y) in zip(p, b)) / 2

# ------------------------------------------------------------------ regression
function corpora()
    h = joinpath(homedir(), "GITHUB"); d = haskey(ENV, "MINSPM_QASM") ? split(ENV["MINSPM_QASM"], ':') : [joinpath(h, "QUEST", "data", "qasmbench", "qasm"), joinpath(h, "QUEST", "results", "qcs", "qasm", "gen"), joinpath(h, "minspm_qae", "examples", "QASM"),
        joinpath(h, "Research", "julia", "MetaFD", "gui", "jobs", "minspm", "in"), joinpath(@__DIR__, "..", "gui", "static", "qasm")]
    out = Tuple{String,String,String}[]; for (k, r) in enumerate(d), (p, _, fs) in walkdir(r), f in fs; endswith(f, ".qasm") && push!(out, (basename(dirname(joinpath(p, f))), replace(f, ".qasm" => ""), joinpath(p, f))); end; sort!(out; by = x -> filesize(x[3])); out
end
const MAXN, WORK = 24, 2e10
function regress_(say; only_name = "")
    load_minspm(); real_ = isfile(joinpath(RES, "tiles.json")) ? fdtd_tiles() : nothing; rows = Vector{Any}[]; io = open(joinpath(RES, "regress$(only_name).csv"), "w"); hd = "set,name,n,status,links,reads,tries,dev_ideal,tvd_ideal,fid_fdtd,tvd_fdtd,fid_grid8,fid_grid64,fid_grid1024,nodes,single_photons,photons_read,t_minspm,t_qpu"; println(io, hd)
    for (set, name, file) in corpora()
        occursin(only_name, name) || continue; row = Any[set, name, 0, "", 0, 0, 0, NaN, NaN, NaN, NaN, NaN, NaN, NaN, 0, 0.0, 0, 0.0, 0.0]
        try
            src = read(file, String); occursin(r"OPENQASM\s+3", src) && (row[4] = "QASM 3"; @goto done); occursin(r"^\s*if\s*\("m, src) && (row[4] = "classical control"; @goto done)
            n, g = qasm_gates(src; maxq = 10^6); row[3] = n; n > MAXN && (row[4] = "over $MAXN qubits"; @goto done); p = compile(n, g); c = resources(p); row[5] = c.links; row[15:17] = [c.nodes, c.single_photons, c.photons_read]
            length(p.steps) * 2.0^n > WORK && (row[4] = "too long"; @goto done); local ref; row[18] = @elapsed(ref = minspm(src)[1]); length(ref) == 1 << n || error("MINSPM register size"); d = 0.0; tv = 0.0
            for seed in 1:2; row[19] = @elapsed(q = qpu(src; seed)); d = max(d, deviation(q.psi, ref)); tv = max(tv, tvdp(readout(q.r), ref)); row[6] = q.r.stats.reads; row[7] = q.r.stats.tries; end
            row[8] = d; row[9] = tv; row[4] = d < 1e-10 ? "agree" : "DIFFER"
            if length(p.steps) * 2.0^n < WORK / 10
                real_ === nothing || (F = 0.0; W = 0.0; P = zeros(1 << n); for seed in 1:4; q = qpu(src; seed, tiles = real_); F += q.r.weight * abs2(dot(ref, q.psi)); P .+= q.r.weight .* readout(q.r); W += q.r.weight; end; row[10] = F / W; row[11] = tvdp(P ./ W, ref))
                for (k, M) in enumerate((8, 64, 1024)); row[11+k] = abs2(dot(ref, qpu(src; M).psi)); end
            end
        catch e
            row[4] = "refused: " * replace(first(sprint(showerror, e), 90), r"[,\n\"]" => " ")
        end
        @label done
        push!(rows, row); println(io, join((x isa AbstractFloat ? @sprintf("%.8g", x) : x for x in row), ",")); flush(io); row[4] in ("DIFFER",) && println("!! ", row)
    end
    close(io); st(x) = count(r -> r[4] == x, rows); ok = [r for r in rows if r[4] == "agree"]; say("$(length(rows)) QASM files; $(length(ok)) run on the processor model and compared with MINSPM, $(st("DIFFER")) differ")
    for s in sort(unique(startswith(r[4], "refused") ? "refused" : r[4] for r in rows)); say("  ", s, ": ", count(r -> startswith(r[4], s), rows)); end
    isempty(ok) && return; mx(k) = maximum(r[k] for r in ok if !isnan(r[k])); mn(k) = minimum(r[k] for r in ok if !isnan(r[k]); init = NaN)
    say(@sprintf("  qubits up to %d, links up to %d; ideal tiles, two records of detector outcomes each: largest amplitude difference %.1e, largest total variation distance of the readout %.1e", maximum(r[3] for r in ok), maximum(r[5] for r in ok), mx(8), mx(9)))
    f = [r for r in ok if !isnan(r[10])]; isempty(f) || say(@sprintf("  FDTD tiles (%d programs, 4 records each): lowest state fidelity %.4f (%s, %d links), log-loss per link %.2e", length(f), minimum(r[10] for r in f), f[argmin([r[10] for r in f])][2], f[argmin([r[10] for r in f])][5], sum(-log(r[10]) for r in f) / sum(r[5] for r in f)))
    for (k, M) in ((12, 8), (13, 64), (14, 1024)); g = [r[k] for r in ok if !isnan(r[k])]; say(@sprintf("  phase settings on a grid of 2 pi/%d (nonzero never rounded to zero): fidelity above 0.99 in %d of %d programs, lowest %.4f", M, count(>(0.99), g), length(g), minimum(g))); end
end

"Random program over the whole gate set of the reader."
function random_qasm(rng, n, m)
    L = ["OPENQASM 2.0;", "include \"qelib1.inc\";", "gate mix(a,b) p,q { u2(a,b/2) p; cx p,q; rz(-a) q; }", "qreg a[$(n - 1)];", "qreg b[1];", "creg c[$n];"]; qn(k) = k < n ? "a[$(k - 1)]" : "b[0]"; ang() = rand(rng, ("pi/4", "-pi/2", "3*pi/8", "0.1", @sprintf("%.6f", 7 * rand(rng) - 3.5), "2*pi/3", "1e-3", "0.2+0.7", "pi-0.4*2", "7/(12*pi)", "(1+0.5)*pi/(2+1)", "-cos(0.3)+sqrt(2)"))
    names = sort([k for k in keys(QC_ARITY) if QC_ARITY[k][1] <= n && k != "ccz"])      # ccz is no qelib1 gate and MINSPM refuses it
    ; for _ in 1:m; g = rand(rng, vcat(names, n >= 2 ? ["mix"] : String[])); (q, p) = g == "mix" ? (2, 2) : QC_ARITY[g]
        push!(L, g * (p > 0 ? "(" * join((ang() for _ in 1:p), ",") * ")" : "") * " " * join(qn.(randperm(rng, n)[1:q]), ",") * ";"); end
    join(push!(L, "h a;", "barrier a,b;"), "\n") * "\n"
end
function fuzz_(say; count_ = 400)
    load_minspm(); S = Main.MINSPMQCS; rng = Xoshiro(2026); worst = tv = 0.0; ref = 0; bad = 0; caught = 0; planted = 0; names = Dict{String,Int}(); miss = Dict{String,Int}()
    for k in 1:count_
        n = rand(rng, 2:9); src = random_qasm(rng, n, rand(rng, 5:60)); local a
        try; a = minspm(src)[1]; catch e; ref += 1; m = first(sprint(showerror, e), 70); miss[m] = get(miss, m, 0) + 1; write(joinpath(RES, "minspm_error_$k.qasm"), src); continue; end
        q = qpu(src; seed = k); d = deviation(q.psi, a); worst = max(worst, d); tv = max(tv, tvdp(readout(q.r), a)); d < 1e-9 || (bad += 1; println("DIFFER\n", src))
        L = split(src, "\n"); i = rand(rng, 7:length(L)-3); b = join(vcat(L[1:i-1], L[i+1:end]), "\n")                                       # planted bug: one gate missing on the processor; it counts when the true states differ
        c = minspm(b)[1]; if abs2(dot(a, c)) < 1 - 1e-6; planted += 1; caught += deviation(qpu(b; seed = k).psi, a) > 1e-6; end
    end
    say("$count_ random programs, 2 to 9 qubits, 5 to 60 gates from the whole gate set, a user-defined gate and two registers: $(count_ - ref) compared, $bad differ"); say(@sprintf("  largest amplitude difference %.1e, readout %.1e", worst, tv)); isempty(miss) || say("  not run by MINSPM: ", miss)
    say("  one gate left out on the processor side: difference seen in $caught of $planted programs where it changes the state")
end
function qasm_(file, M)
    load_minspm(); src = read(file, String); a = minspm(src)[1]; T = fdtd_tiles()
    for (nm, t) in (("ideal tiles", ideal_tiles()), ("FDTD tiles", T)); q = qpu(src; tiles = t, M); println(nm, @sprintf(": fidelity with MINSPM %.6f, readout distance %.2e, ", abs2(dot(a, q.psi)), tvdp(readout(q.r), a)), q.r.stats); t === T && println(resources(q.p)); end
    p = readout(qpu(src; tiles = T, M).r); n = trailing_zeros(length(p)); for i in partialsortperm(p, 1:min(8, length(p)); rev = true); println("  ", string(i - 1; base = 2, pad = n), @sprintf("  %.4f   MINSPM %.4f", p[i], abs2(a[i]))); end
end
"Programs for n lanes with states MINSPM holds sparsely."
wide(n) = [("GHZ state", "h q[0];\n" * join(("cx q[$(k - 1)],q[$k];" for k in 1:n-1), "\n")),
    ("Bernstein-Vazirani, secret 1011 repeated", "x q[$(n - 1)];\nh q[$(n - 1)];\n" * join(("h q[$k];\n" * (k % 4 != 1 ? "cx q[$k],q[$(n - 1)];\n" : "") * "h q[$k];" for k in 0:n-2), "\n") * "\nh q[$(n - 1)];"),
    ("Toffoli ladder", "h q[0];\nx q[1];\nh q[2];\n" * join(("ccx q[$k],q[$(k + 1)],q[$(k + 2)];\ncx q[$k],q[$(k + 2)];" for k in 1:2:n-3), "\n") * "\nt q[2];\nh q[2];\ns q[0];\nh q[0];")]
function lanes_(say, n)
    load_minspm(); S = Main.MINSPMQCS; b = backend(); T = fdtd_tiles()
    for (nm, body) in wide(n), (tn, t) in (("ideal", ideal_tiles()), ("FDTD", T))
        src = "OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[$n];\n" * body * "\n"; st = Base.invokelatest(() -> S.simulate(S.parse_qasm(src); track_entropy = false).state); 
        if st isa S.UNZSparseState; keys_ = Int.(st.basis); ref = [Base.invokelatest(S.amplitude, st, UInt64(x)) for x in keys_]
        else; n <= 24 || error("MINSPM state is not sparse"); ref = Base.invokelatest(S.statevector, st); keys_ = findall(!iszero, ref) .- 1; ref = ref[keys_.+1]; end
        sec = @elapsed q = qpu(src; tiles = t, T = ComplexF32, backend = b, inplace = true); v = Array(view(q.psi, KA.adapt(b, keys_ .+ 1))); tot = sum(abs2, q.psi); c = dot(ref, v)
        say(@sprintf("%d lanes, %s, %s tiles: %d nonzero amplitudes in MINSPM; fidelity %.6f, largest difference %.1e, %d links, %d tries, %d reads, %.0f s, %.1f GB", n, nm, tn, length(ref), abs2(c) / tot, maximum(abs, v .* conj(c) / abs(c) - ref), q.r.stats.links, q.r.stats.tries, q.r.stats.reads, sec, 8 * 2.0^n / 1e9)); q = nothing; GC.gc(); GPU && Base.invokelatest(() -> CUDA.reclaim())
    end
end
"Stored references for test/t_oneway.jl: programs and MINSPM's amplitudes."
function golden_()
    load_minspm(); rng = Xoshiro(77); P = Any[]; for n in (2, 3, 4, 5, 6); src = random_qasm(rng, n, 12 + 6n); a = minspm(src)[1]; push!(P, OCSCAD.obj("qasm" => src, "re" => string.(real.(a)), "im" => string.(imag.(a)))); end
    write(joinpath(@__DIR__, "..", "test", "golden", "oneway_minspm.json"), OCSCAD.json_string(OCSCAD.obj("source" => "MINSPMQCS, " * basename(dirname(dirname(QCS))) * "/src/qspm.jl", "programs" => P)), "\n")
end
read_csv() = (L = readlines(joinpath(RES, "regress.csv")); h = split(L[1], ","); [Dict(zip(h, split(l, ","))) for l in L[2:end]])
num(r, k) = parse(Float64, r[k])
grab(file, re) = (m = match(re, read(file, String)); m === nothing ? error("$re not in $file") : m)
sci(x) = (e = floor(Int, log10(x)); m = @sprintf("%.1f", x / 10.0^e); "$m\\times10^{$e}")
"Numbers of the paper: every one is read from a result file or computed from the stored tile matrices."
function tex_()
    T = joinpath(@__DIR__, "..", "..", "..", "LaTeX"); Q = joinpath(RES, "..", "qpu22"); io = open(joinpath(T, "qpu_numbers.tex"), "w"); d(k, v) = println(io, "\\newcommand{\\", k, "}{", v, "}"); println(io, "% written by julia/MetaFD/scripts/98_oneway.jl tex")
    g = ghz_analysis(tile_matrix("ghz"); last = read_coupler()); id(l) = [(-1)^(l.link * a * b) * cis(l.pa * a + l.pb * b) for a in 0:1, b in 0:1]; Fl(L) = (G = [l for l in L if l.link]; sum(abs2(dot(id(l), l.E)) / (4 * sum(abs2, l.E)) for l in G) / length(G))
    L = link_outcomes(tile_matrix("link")); d("GhzP", @sprintf("%.5f", g.p)); d("GhzF", @sprintf("%.5f", g.fidelity)); d("GhzFlip", sci(g.flip)); d("LinkP", @sprintf("%.4f", sum(sum(abs2, l.E) for l in L if l.link) / 4)); d("LinkF", @sprintf("%.5f", Fl(L))); d("LinkOdd", sci(OneWay.link_odd(tile_matrix("link"))))
    d("LinkFbare", @sprintf("%.2f", Fl(link_outcomes(tile_matrix("link"; file = "tiles_untrimmed.json"))))); d("LinkFfine", @sprintf("%.5f", Fl(link_outcomes(tile_matrix("link"; h = 0.02))))); Ff = Fl(link_outcomes(tile_matrix("link"; h = 0.02))); d("LinkErrFine", sci(1 - Ff)); d("HalfFine", round(Int, log(2) / (1 - Ff))); d("LinkFedge", @sprintf("%.4f", minimum(Fl(link_outcomes(tile_matrix("link"; f))) for f in (1, 3)))); d("GhzFedge", @sprintf("%.4f", minimum(ghz_analysis(tile_matrix("ghz"; f); last = read_coupler(; f)).fidelity for f in (1, 3))))
    R = read_csv(); ok = [r for r in R if r["status"] == "agree"]; cnt(x) = count(r -> startswith(r["status"], x), R); d("RegAll", length(R)); d("RegOk", length(ok)); d("RegDiffer", cnt("DIFFER")); d("RegBig", cnt("over")); d("RegCtl", cnt("classical")); d("RegQthree", cnt("QASM 3")); d("RegLong", cnt("too long")); d("RegRef", cnt("refused"))
    d("RegDev", sci(maximum(num(r, "dev_ideal") for r in ok))); d("RegTvd", sci(maximum(num(r, "tvd_ideal") for r in ok))); d("RegQ", Int(maximum(num(r, "n") for r in ok))); d("RegLinks", Int(maximum(num(r, "links") for r in ok)))
    f = [r for r in ok if !isnan(num(r, "fid_fdtd"))]; eps = sum(-log(num(r, "fid_fdtd")) for r in f) / sum(num(r, "links") for r in f); d("RegF", length(f)); d("RegEps", sci(eps)); d("RegFmin", @sprintf("%.3f", minimum(num(r, "fid_fdtd") for r in f))); d("RegHalf", Int(round(log(2) / eps; sigdigits = 2)))
    for (k, M) in (("Eight", 8), ("Sixtyfour", 64), ("Thousand", 1024)); g = [num(r, "fid_grid$M") for r in ok if !isnan(num(r, "fid_grid$M"))]; d("Grid" * k, count(>(0.99), g)); d("Grid" * k * "Min", @sprintf("%.3f", minimum(g))); k == "Eight" && d("GridAll", length(g)); end
    z = joinpath(RES, "fuzz.txt"); d("FuzzN", grab(z, r": (\d+) compared")[1]); d("FuzzDiffer", grab(z, r"compared, (\d+) differ")[1]); d("FuzzDev", sci(parse(Float64, grab(z, r"largest amplitude difference (\S+),")[1]))); m = grab(z, r"seen in (\d+) of (\d+)"); d("FuzzCaught", m[1]); d("FuzzPlanted", m[2])
    q = joinpath(Q, "photons.txt"); d("CnotF", grab(q, r"1\.310 um: process fidelity ([\d.]+)")[1]); d("CnotP", grab(q, r"1\.310 um: .*success probability ([\d.]+)")[1]); d("ClusterF", grab(q, r"cluster state\n  fidelity ([\d.]+)")[1]); G = [parse(Float64, m[1]) for m in eachmatch(r"marked item \d\d: found with probability ([\d.]+)", read(q, String))]; d("GroverMin", @sprintf("%.5f", minimum(G)))
    m = grab(q, r"by ([\d.]+)e-(\d+) rad"); d("KerrPhase", "$(m[1])\\times10^{-$(parse(Int, m[2]))}")
    close(io); io = open(joinpath(T, "qpu_tab_programs.tex"), "w")
    for (nm, lab) in (("grover_n2", "Grover, 2 qubits"), ("adder_n4", "adder"), ("qft_n4", "Fourier transform"), ("hhl_n7", "linear solver (HHL)"), ("dnn_n8", "neural network"), ("ising_n10", "Ising model"), ("multiplier_n15", "multiplier"), ("square_root_n18", "square root"), ("cat_state_n22", "cat state"), ("cat_n22", "cat state"), ("bv_n19", "Bernstein--Vazirani"), ("qft_n18", "Fourier transform"))
        k = findfirst(r -> r["name"] == nm && r["status"] == "agree", R); k === nothing && continue; r = R[k]; n = Int(num(r, "photons_read")); ff = num(r, "fid_fdtd")
        println(io, lab, " & ", r["n"], " & ", r["links"], " & \$", sci(num(r, "dev_ideal")), "\$ & ", isnan(ff) ? "--" : @sprintf("%.4f", ff), " & \$", sci(num(r, "single_photons")), "\$ & ", n, " & ", @sprintf("%.5f", 0.5^(1 / n)), " \\\\"); end
    println(io, "\\bottomrule"); close(io); io = open(joinpath(T, "qpu_tab_lanes.tex"), "w")
    for fl in filter(x -> occursin(r"^lanes_(2\d|3\d)\.txt$", x), readdir(RES)), m in eachmatch(r"(\d+) lanes, (.*?)(?:, secret 1011 repeated)?, (ideal|FDTD) tiles: (\d+) nonzero .*?fidelity ([\d.]+), .*?(\d+) links, (\d+) tries, .*?, (\d+) s, ([\d.]+) GB", read(joinpath(RES, fl), String)); println(io, m[1], " & ", replace(m[2], "Bernstein-V" => "Bernstein--V"), " & ", m[3], " & ", m[6], " & ", m[7], " & ", m[5], " & ", m[8], " & ", m[9], " \\\\"); end
    println(io, "\\bottomrule"); close(io); @eval using Plots; Base.invokelatest(draw, ok)
end
function draw(ok)
    gr(); ink = "#52514e"; blue = "#2a78d6"; fr = (; titlefontsize = 9, guidefontsize = 8, tickfontsize = 7, legendfontsize = 7, foreground_color_text = ink, foreground_color_guide = ink, titlelocation = :left, gridalpha = 0.15, legend = false)
    f = [r for r in ok if !isnan(num(r, "fid_fdtd")) && num(r, "links") > 0]; e = [max(1 - num(r, "fid_fdtd"), 1e-8) for r in f]; x = [num(r, "links") for r in f]
    a = scatter(x, e; xscale = :log10, yscale = :log10, mc = blue, ms = 4, msw = 0.5, msc = :white, xlabel = "links in the program", ylabel = "1 - fidelity", title = "Programs run on the FDTD tiles", fr...)
    b = plot(; xscale = :log10, xlabel = "photons that must all arrive", ylabel = "chance that they do", title = "Loss sets the size of a program", ylims = (0, 1.02), fr...); xs = 10 .^ range(0, 5; length = 300)
    for (l, c, p) in ((1e-2, "#86b6ef", 6), (1e-3, "#256abf", 60), (1e-4, "#0d366b", 600)); plot!(b, xs, (1 - l) .^ xs; c, lw = 2); annotate!(b, 0.69 / l * 1.25, 0.55, text(@sprintf("%g %% loss", 100l), 7, ink, :left)); end
    savefig(plot(a, b; layout = (1, 2), size = (1100, 380), dpi = 150, left_margin = 6Plots.mm, bottom_margin = 6Plots.mm), joinpath(RES, "oneway.png")); println("figure written")
end
arg(k, d) = length(ARGS) >= k && ARGS[k] != "gpu" ? ARGS[k] : d
S0 == "tiles" ? tiles_(nothing) : S0 == "design" ? report(design_, "design") : S0 == "regress" ? report(say -> regress_(say; only_name = arg(2, "")), "regress" * arg(2, "")) : S0 == "fuzz" ? report(say -> fuzz_(say; count_ = parse(Int, arg(2, "400"))), "fuzz") :
S0 == "tex" ? tex_() : S0 == "golden" ? golden_() : S0 == "qasm" ? qasm_(ARGS[2], parse(Int, arg(3, "0"))) : S0 == "lanes" ? report(say -> lanes_(say, parse(Int, ARGS[2])), "lanes_" * ARGS[2]) : nothing
