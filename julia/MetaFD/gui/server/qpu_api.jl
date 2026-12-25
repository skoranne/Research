# Clocked photonic QPU: control signals of a program on the one-way processor (src/oneway.jl, src/qpuclock.jl).
#   GET  /api/qpu/examples                       programs of static/qpu, with MINSPM's readout histogram (static/qpu/minspm.json, written by scripts/99_qpuclock.jl algorithms)
#   POST /api/qpu/run    {qasm, name, M, seed, shots, clock:{MHz, detect, settle, route, links, reads, spare}}   one traced run as event file (base64) and table (TSV), and a histogram of `shots` more runs
#   POST /api/qpu/check  {file (base64 of a .qpue file) | tsv}     reads a control file alone: broken timing rules, and the readout found by replaying its signals
# The tiles are ideal here; the runs with tiles from the field simulation are in scripts/99_qpuclock.jl.
using Base64
for f in ("qpu22", "oneway", "qpuclock", "qpuclock_qasm"); include(joinpath(METAFD_ROOT, "src", f * ".jl")); end

const QPU_MAXOPS = 60_000
const QPU_MAXEVENTS = 300_000
const QPU_SECONDS = 15.0
qpu_bits(b) = join(reverse(b))
function qpu_clock(b)
    d = b === nothing ? nothing : get(b, "clock", nothing); d === nothing || d isa AbstractDict || throw(ApiError(400, "clock must be a set of numbers")); c = QPUClock.Clock()
    QPUClock.Clock(; MHz = getnum(d, "MHz", c.MHz; lo = 1, hi = 1e5), detect = getint(d, "detect", c.detect; lo = 1, hi = 10_000), settle = getint(d, "settle", c.settle; lo = 0, hi = 10_000), route = getint(d, "route", c.route; lo = 0, hi = 10_000),
                   links = getint(d, "links", c.links; lo = 1, hi = 256), reads = getint(d, "reads", c.reads; lo = 1, hi = 256), spare = getint(d, "spare", c.spare; lo = 1, hi = 1000))
end
qpu_guard(f) = try f() catch e
    e isa ApiError && rethrow(); e isa QPUClock.TooEntangled && throw(ApiError(400, "this program is " * sprint(showerror, e) * ": too much for the simulation")); rethrow()
end
function qpu_run(b)
    src = getstr(b, "qasm", ""); isempty(strip(src)) && throw(ApiError(400, "empty QASM program")); M = getint(b, "M", 65536; lo = 0, hi = 65536); M == 0 || (M >= 8 && M % 4 == 0) || throw(ApiError(400, "M must be 0 (exact phases) or a multiple of 4 from 8 to 65536"))
    seed = getint(b, "seed", 1; lo = 0, hi = 2^31); shots = getint(b, "shots", 200; lo = 0, hi = 5000); c = qpu_clock(b); name = qc_name(b)
    pl = qasm_plan(src; maxq = 2000); pl.n >= 1 || throw(ApiError(400, "no qubits")); length(pl.ops) <= QPU_MAXOPS || throw(ApiError(400, "$(length(pl.ops)) operations; the page takes $(QPU_MAXOPS)"))
    qpu_guard() do
        r = QPUClock.run_clocked(pl; clock = c, M, seed, trace = true, limit = QPU_SECONDS); t1 = time(); while !r.stats.ok && time() - t1 < QPU_SECONDS / 2; seed += 1; r = QPUClock.run_clocked(pl; clock = c, M, seed, trace = true, limit = QPU_SECONDS); end; s = r.stats      # a run that is out of spare photons is repeated, as the machine would
        length(r.events) <= QPU_MAXEVENTS || throw(ApiError(400, "$(length(r.events)) events; the page takes $(QPU_MAXEVENTS)"))
        cls = pl.nc > 0; word(r) = qpu_bits(cls ? r.cbits : r.bits)
        meta = JSON.json(Dict("name" => name, "qubits" => pl.n, "readout" => qpu_bits(r.bits), "cbits" => qpu_bits(r.cbits), "M" => M, "seed" => seed, "detect" => c.detect, "settle" => c.settle, "route" => c.route, "links" => c.links, "reads" => c.reads, "spare" => c.spare, "logp" => r.logp))
        io = IOBuffer(); QPUClock.write_events(io, r.events, pl.n, c; meta); bin = take!(io); QPUClock.write_tsv(io, r.events, pl.n, c; meta); tsv = String(take!(io)); counts = Dict{String,Int}(); t0 = time(); done = 0; nt = Threads.nthreads()
        while done < shots && time() - t0 < QPU_SECONDS / 2                         # runs in parallel; fewer than asked for when they are slow
            W = Vector{String}(undef, min(8nt, shots - done)); Threads.@threads for k in eachindex(W); W[k] = word(QPUClock.run_clocked(pl; M, seed = seed + done + k)); end; done += length(W); for w in W; counts[w] = get(counts, w, 0) + 1; end
        end
        top = first(sort!(collect(counts); by = x -> (-x[2], x[1])), 32)
        Dict("name" => name, "file" => base64encode(bin), "tsv" => tsv, "word" => word(r), "register" => cls ? "classical bits" : "qubits", "prob" => exp(r.logp), "shots" => done, "distinct" => length(counts), "counts" => [Dict("bits" => k, "n" => v) for (k, v) in top],
             "stats" => Dict("qubits" => pl.n, "events" => length(r.events), "cycles" => s.cycles, "us" => s.cycles / c.MHz, "links" => s.links, "tries" => s.tries, "nodes" => s.nodes, "reads" => s.reads, "peak_lanes" => s.peak_lanes, "short" => s.short, "ok" => s.ok, "photons" => s.photons, "spare" => c.spare))
    end
end
"Verify a control file by itself. Whatever is in the file, a bad one ends with a 400."
function qpu_check(b)
    f = getstr(b, "file", ""); t = getstr(b, "tsv", ""); isempty(f) && isempty(t) && throw(ApiError(400, "no file"))
    d = try isempty(f) ? QPUClock.read_tsv(IOBuffer(t)) : QPUClock.read_events(IOBuffer(base64decode(f))) catch e; throw(ApiError(400, "not a QPU control file: " * first(sprint(showerror, e), 200))); end
    ev = d.events; isempty(ev) && throw(ApiError(400, "the file holds no events")); length(ev) <= QPU_MAXEVENTS || throw(ApiError(400, "too many events")); 1 <= d.lanes <= 100_000 || throw(ApiError(400, "number of lanes"))
    m = try JSON.parse(d.meta) catch; nothing end; m isa AbstractDict || (m = Dict{String,Any}()); c = qpu_clock(Dict("clock" => m)); lim = 4 * d.lanes + length(ev)
    all(e -> e.cycle < 2^53 && 1 <= e.type <= 10 && e.node <= lim && e.node2 <= lim && isfinite(e.phase) && (e.type == QPUClock.HERALD ? (e.result & 0x7f) < 10 : e.result <= 1), ev) || throw(ApiError(400, "the file holds impossible events"))
    bad = QPUClock.check_events(ev, c); out = Dict{String,Any}("events" => length(ev), "lanes" => d.lanes, "MHz" => d.MHz, "meta" => m, "broken_rules" => bad, "timing_ok" => isempty(bad))
    try
        p = QPUClock.replay(ev); w = qpu_bits([get(p.bits, q, 0) for q in 1:d.lanes]); out["replayed"] = w; out["prob"] = exp(p.logp); lp = get(m, "logp", nothing); same = !(lp isa Real) || abs(p.logp - lp) < 1e-6; out["replay_ok"] = get(m, "readout", w) == w && same; same || (out["replay_error"] = "the settings in the file give this readout another probability than the run recorded")
    catch e; out["replay_ok"] = false; out["replay_error"] = first(sprint(showerror, e), 300); end
    out
end
route!("GET", "/api/qpu/examples", function (q)
    dir = joinpath(GUI_ROOT, "static", "qpu"); fs = isdir(dir) ? sort(filter(endswith(".qasm"), readdir(dir))) : String[]; ref = joinpath(dir, "minspm.json"); r = isfile(ref) ? JSON.parsefile(ref) : Dict{String,Any}()
    Dict("examples" => [(n = splitext(f)[1]; Dict("name" => n, "qasm" => read(joinpath(dir, f), String), "minspm" => get(r, n, nothing))) for f in fs])
end)
route!("POST", "/api/qpu/run", (q, b) -> qpu_run(b))
route!("POST", "/api/qpu/check", (q, b) -> qpu_check(b))
