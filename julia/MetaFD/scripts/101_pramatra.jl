# One OpenQASM 2.0 file on MINSPM and on the PRAMATRA processor (clocked one-way photonic model), readouts side by side. Called by tools/pramatra.sh, which describes the options.
include(joinpath(@__DIR__, "99_qpuclock.jl")); include(joinpath(@__DIR__, "..", "src", "qpuopt.jl")); include(joinpath(@__DIR__, "..", "src", "qpu44.jl"))
const OPT = Dict("shots" => "1000", "seed" => "1", "tiles" => "ideal", "grid" => "65536", "spare" => "0", "out" => "", "top" => "8", "boosted" => "0", "opt" => "0"); const FILES = String[]
let i = 1; while i <= length(ARGS99); a = ARGS99[i]; if a == "--boosted"; OPT["boosted"] = "1"; i += 1; elseif a == "--opt"; OPT["opt"] = "1"; i += 1; elseif startswith(a, "--"); k = a[3:end]; haskey(OPT, k) && i < length(ARGS99) || (println(stderr, "unknown option or missing value: $a"); exit(2)); OPT[k] = ARGS99[i+1]; i += 2; else; push!(FILES, a); i += 1; end; end; end
"MINSPM's own shots; for a program that is too wide or not in measured form: none."
function minspm_shots(c, N, seed); c.n_qubits <= 24 && c.n_cbits > 0 || return nothing; try Dict(filter(isdigit, k) => v for (k, v) in Main.MINSPMQCS.simulate_shots(c; shots = N, seed).counts) catch; nothing end; end
function compare_file(file)
    N = parse(Int, OPT["shots"]); seed = parse(Int, OPT["seed"]); M = parse(Int, OPT["grid"]); OPT["tiles"] in ("ideal", "fdtd") || error("--tiles ideal or fdtd"); fd = OPT["tiles"] == "fdtd"; bst = OPT["boosted"] == "1"; opt = OPT["opt"] == "1"
    tiles = bst ? (fd ? boosted_tiles(; B = read_coupler(), g = ghz_analysis(tile_matrix("ghz"); last = read_coupler())) : boosted_tiles()) : (fd ? fdtd_tiles() : ideal_tiles()); cut = fd ? CUT : 1e-26
    name = splitext(basename(file))[1]; src, fixed = load_qasm(file); fixed && println("note: a register name in the file was repaired")
    src_run = opt ? qasm_optimize(src).qasm : src
    pl = qasm_plan(src_run; maxq = 1024); c = Base.invokelatest(Main.MINSPMQCS.parse_qasm, src_run); pl.n == c.n_qubits || error("the two readers find different registers")
    links = run_clocked(pl; seed, limit = SECS).stats.links; spare = parse(Int, OPT["spare"]); spare == 0 && (spare = bst ? 5 : max(10, ceil(Int, log2(100 * max(links, 1))))); ck = bst ? boosted_guarded(; spare, leaf = 3, merges = 1) : Clock(; spare)
    println("program      $name: $(pl.n) qubits, $(pl.nc) classical bits, $(length(pl.ops)) operations after compiling"); all_ = shots(pl, N, tiles; M, seed0 = seed, cut, clock = ck); R = filter(r -> r.stats.ok, all_); isempty(R) && error("every run ran out of spare photons"); s = R[1].stats
    println("PRAMATRA     $(OPT["tiles"]) tiles, $(M == 0 ? "exact phases" : "phases on 2pi/$M"), $spare spare photons per link; first run: $(s.links) links in $(s.tries) tries, $(s.cycles) cycles ($(s.cycles) ns at the assumed 1 GHz), $(s.peak_lanes) lanes at once")
    println("             $(length(R)) of $N runs good, $(N - length(R)) ran out of spare photons"); println(@sprintf("photons      %d in a run; all must arrive: %.2g of the runs survive at 0.1 %% loss per photon, %.2g at 1 %%", s.photons, 0.999^s.photons, 0.99^s.photons))
    h, ids = Base.invokelatest(minspm_order, c); K = min(20, length(R)); dev = Float64[]; imposs = 0
    for r in R[1:K]; lp = Base.invokelatest(minspm_record, c, h, ids, r; limit = SECS); lp == -Inf ? (imposs += 1) : push!(dev, abs(expm1(r.logp - lp))); end
    tolerance = fd || M != 0 && M < 65536 ? Inf : M == 0 ? 1e-7 : 0.05; word(r) = bitstr(pl.nc > 0 ? r.cbits : r.bits); hist(R) = (d = Dict{String,Int}(); for r in R; k = word(r); d[k] = get(d, k, 0) + 1; end; d)
    println(@sprintf("probability  %d readouts looked up in MINSPM: largest relative difference %.1e, readouts that MINSPM rules out: %d", K, maximum(dev; init = 0.0), imposs))
    q = hist(R); m = Base.invokelatest(minspm_shots, c, length(R), seed); top = first(sort!(collect(q); by = x -> (-x[2], x[1])), parse(Int, OPT["top"])); w = max(8, min(66, maximum(length ∘ first, top))); sh(k) = length(k) > 66 ? k[1:63] * "..." : k
    println("\n", rpad("readout", w), lpad("PRAMATRA", 10), lpad("MINSPM", 10)); for (k, v) in top; println(rpad(sh(k), w), lpad(v, 10), lpad(m === nothing ? "-" : get(m, k, 0), 10)); end; length(q) > length(top) && println("($(length(q)) different readouts, $(length(top)) shown)")
    ch = m === nothing ? 1.0 : chi2(q, m)[3]; m === nothing ? println("MINSPM draws its own shots only up to 24 qubits with measurements in the file; the probabilities above are the comparison.") : println(@sprintf("chance of a larger difference between two samples of one distribution: %.2f", ch))
    if OPT["out"] != ""; r = run_clocked(pl, tiles; seed = seed + findfirst(r -> r.stats.ok, all_), M, cut, clock = ck, trace = true); mkpath(OPT["out"]); meta = jsonmeta(name, src, pl, r, M, ck); for (f, e) in ((write_events, ".qpue"), (write_tsv, ".tsv")); f(joinpath(OPT["out"], name * e), r.events, pl.n, ck; meta); end
        bad = check_events(r.events, ck); println("signals      $(length(r.events)) events of the first good run in $(joinpath(OPT["out"], name)).qpue and .tsv; broken rules: $(length(bad))"); end
    good = imposs == 0 && maximum(dev; init = 0.0) < tolerance && ch > 1e-4
    println("\n", good ? "RESULT       readouts agree" * (tolerance == Inf ? " within the noise of these shots (these tiles or phases are not exact)" : "") : fd ? "RESULT       readouts differ (expected in part: the FDTD tiles are not perfect)" : "RESULT       READOUTS DIFFER"); good
end
load_minspm(); isempty(FILES) && (println(stderr, "no QASM file"); exit(2))
function checked(f); try compare_file(f) catch e; e isa InterruptException && rethrow(); println(stderr, "$(basename(f)): ", e isa ApiError ? e.msg : first(sprint(showerror, e), 300)); exit(2); end; end
exit(all(f -> (r = checked(f); length(FILES) > 1 && println("-"^78); r), FILES) ? 0 : 1)
