# Shared helpers for the MetaFD Studio solver runners (gui/jobs/run_*.jl).
#
#   include(joinpath(@__DIR__, "lib", "solver_common.jl"))
#   job, out = load_job()                 # ARGS = job.json result.json
#   R = new_result(job)                   # Dict with solver / node / metrics / spectra / notes / warnings
#   ...; R["metrics"]["R"] = 0.1; note!(R, "..."); warn!(R, "...")
#   finish!(R, out, t0)                   # writes result.json (NaN / Inf -> null)
#
# Runners are started as `julia --project=julia/MetaFD gui/jobs/run_X.jl job.json result.json` (gui/server/01_jobs.jl).
# The MetaFD project has no JSON package as a direct dependency, so a small JSON reader / writer lives here.
# The structure document -> RCWA conversion is the design page's gui/jobs/lib/structure_rcwa.jl (module StructureRCWA).

using Printf, LinearAlgebra

# ---------------------------------------------------------------- minimal JSON
module MiniJSON
export parse_json, write_json, json_string
struct P; s::String; i::Base.RefValue{Int}; end
peek(p) = p.i[] <= ncodeunits(p.s) ? p.s[p.i[]] : '\0'
adv(p) = (p.i[] = nextind(p.s, p.i[]))
function ws(p)
    while p.i[] <= ncodeunits(p.s) && p.s[p.i[]] in (' ', '\t', '\n', '\r'); adv(p); end
end
function val(p)
    ws(p); c = peek(p)
    if c == '{'
        adv(p); d = Dict{String,Any}(); ws(p)
        peek(p) == '}' && (adv(p); return d)
        while true
            ws(p); k = str(p); ws(p); peek(p) == ':' || error("JSON: ':' expected at $(p.i[])"); adv(p)
            d[k] = val(p); ws(p)
            c = peek(p); adv(p)
            c == '}' && return d
            c == ',' || error("JSON: ',' or '}' expected at $(p.i[])")
        end
    elseif c == '['
        adv(p); a = Any[]; ws(p)
        peek(p) == ']' && (adv(p); return a)
        while true
            push!(a, val(p)); ws(p)
            c = peek(p); adv(p)
            c == ']' && return a
            c == ',' || error("JSON: ',' or ']' expected at $(p.i[])")
        end
    elseif c == '"'
        return str(p)
    elseif startswith(SubString(p.s, p.i[]), "true"); p.i[] += 4; return true
    elseif startswith(SubString(p.s, p.i[]), "false"); p.i[] += 5; return false
    elseif startswith(SubString(p.s, p.i[]), "null"); p.i[] += 4; return nothing
    else
        j = p.i[]
        while p.i[] <= ncodeunits(p.s) && (p.s[p.i[]] in "+-.eE" || isdigit(p.s[p.i[]])); adv(p); end
        t = p.s[j:prevind(p.s, p.i[])]
        isempty(t) && error("JSON: unexpected '$(c)' at $(j)")
        v = tryparse(Int, t)
        return v === nothing ? parse(Float64, t) : v
    end
end
function str(p)
    peek(p) == '"' || error("JSON: string expected at $(p.i[])"); adv(p)
    io = IOBuffer()
    while true
        c = peek(p); adv(p)
        c == '"' && break
        if c == '\\'
            e = peek(p); adv(p)
            if e == 'u'
                h = p.s[p.i[]:p.i[]+3]; p.i[] += 4; u = parse(UInt16, h; base = 16)
                if 0xd800 <= u <= 0xdbff && peek(p) == '\\'
                    p.i[] += 2; l = parse(UInt16, p.s[p.i[]:p.i[]+3]; base = 16); p.i[] += 4
                    print(io, Char(0x10000 + ((UInt32(u) - 0xd800) << 10) + (UInt32(l) - 0xdc00)))
                else
                    print(io, Char(u))
                end
            else
                print(io, e == 'n' ? '\n' : e == 't' ? '\t' : e == 'r' ? '\r' : e == 'b' ? '\b' : e == 'f' ? '\f' : e)
            end
        else
            print(io, c)
        end
    end
    String(take!(io))
end
parse_json(s::AbstractString) = val(P(String(s), Ref(1)))

function esc(io, s)
    print(io, '"')
    for c in s
        if c == '"'; print(io, "\\\"")
        elseif c == '\\'; print(io, "\\\\")
        elseif c == '\n'; print(io, "\\n")
        elseif c == '\r'; print(io, "\\r")
        elseif c == '\t'; print(io, "\\t")
        elseif c < ' '; print(io, "\\u", string(UInt16(c); base = 16, pad = 4))
        else print(io, c)
        end
    end
    print(io, '"')
end
write_json(io, x::Nothing) = print(io, "null")
write_json(io, x::Bool) = print(io, x ? "true" : "false")
write_json(io, x::Integer) = print(io, x)
write_json(io, x::AbstractFloat) = isfinite(x) ? print(io, repr(Float64(x))) : print(io, "null")
write_json(io, x::Complex) = write_json(io, Dict("re" => real(x), "im" => imag(x)))
write_json(io, x::Union{AbstractString,Symbol}) = esc(io, string(x))
function write_json(io, x::AbstractDict)
    print(io, '{'); first = true
    for (k, v) in x
        first || print(io, ','); first = false
        esc(io, string(k)); print(io, ':'); write_json(io, v)
    end
    print(io, '}')
end
write_json(io, x::NamedTuple) = write_json(io, Dict(string(k) => v for (k, v) in pairs(x)))
function write_json(io, x::Union{AbstractVector,Tuple})
    print(io, '['); first = true
    for v in x
        first || print(io, ','); first = false
        write_json(io, v)
    end
    print(io, ']')
end
write_json(io, x::AbstractMatrix) = write_json(io, [x[i, :] for i in 1:size(x, 1)])
write_json(io, x) = esc(io, string(x))
json_string(x) = sprint(write_json, x)
end
using .MiniJSON

# ---------------------------------------------------------------- job I/O
const RUNNER_T0 = time()

"Read job.json (ARGS[1]); returns (job::Dict, result_path)."
function load_job()
    length(ARGS) >= 2 || error("usage: run_X.jl job.json result.json")
    job = parse_json(read(ARGS[1], String))
    job, ARGS[2]
end
params(job) = something(get(job, "params", nothing), Dict{String,Any}())
"Parameter with a default; numbers given as strings are parsed."
function param(job, k, default)
    v = get(params(job), k, nothing)
    (v === nothing || v == "") && return default
    default isa Bool && return v isa Bool ? v : string(v) in ("1", "true", "yes", "on")
    default isa Integer && return v isa Number ? round(Int, v) : parse(Int, string(v))
    default isa AbstractFloat && return v isa Number ? Float64(v) : parse(Float64, string(v))
    v
end

new_result(job) = Dict{String,Any}("solver" => get(job, "solver", "?"), "ok" => true, "node" => get(job, "node", "?"),
    "host" => gethostname(), "metrics" => Dict{String,Any}(), "notes" => String[], "warnings" => String[],
    "params" => params(job))
note!(R, s) = (push!(R["notes"], s); println("[note] ", s); flush(stdout))
warn!(R, s) = (push!(R["warnings"], s); println("[warning] ", s); flush(stdout))
progress(a...) = (println("[", Dates_now(), "] ", a...); flush(stdout))
Dates_now() = (t = time() - RUNNER_T0; @sprintf("%7.1fs", t))

function finish!(R, out, t0 = RUNNER_T0)
    R["timing_s"] = time() - t0
    tmp = out * ".tmp"
    open(io -> MiniJSON.write_json(io, R), tmp, "w")
    mv(tmp, out; force = true)
    println("[done] result written: ", out, @sprintf(" (%.1f s)", R["timing_s"])); flush(stdout)
    R
end
"Write a failed result (ok = false) with the error message, then rethrow so the job is marked failed."
function fail!(R, out, e)
    R["ok"] = false
    R["error"] = sprint(showerror, e)
    warn!(R, "runner error: " * first(R["error"], 2000))
    finish!(R, out)
end
"Run body(R) with error capture: result.json is always written."
function run_job(body, job, out)
    R = new_result(job)
    try
        body(R)
        finish!(R, out)
    catch e
        showerror(stderr, e, catch_backtrace()); println(stderr)
        fail!(R, out, e)
        exit(1)
    end
end

"""Re-launch this script with `-t n` when Julia was started single-threaded (the job runner starts plain `julia`).
Call at the top of a runner, before loading heavy packages. Children are in the same process group (timeout / cancel
reach them)."""
function ensure_threads!(n = min(Sys.CPU_THREADS, 16))
    if get(ENV, "MSTUDIO_CHILD", "") == "1"
        # exit when the launching runner dies (local cancel kills only the direct child of the job shell)
        pp = ccall(:getppid, Cint, ())
        Timer(t -> ccall(:getppid, Cint, ()) != pp && ccall(:_exit, Cvoid, (Cint,), 143), 2.0; interval = 2.0)
        return
    end
    (Threads.nthreads() > 1 || n <= 1) && return
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) -t $(n) $(PROGRAM_FILE) $(ARGS)`
    p = run(ignorestatus(addenv(cmd, "MSTUDIO_CHILD" => "1")))
    exit(p.exitcode)
end

# ---------------------------------------------------------------- small numerics shared by runners
trapz(x, y) = sum((x[k+1] - x[k]) * (y[k+1] + y[k]) / 2 for k in 1:length(x)-1; init = 0.0)
"FWHM (same units as λ) of the peak of r by linear interpolation; NaN if the half maximum is not crossed on both sides."
function fwhm_interp(λ, r)
    i = argmax(r); h = r[i] / 2
    lo = i; while lo > 1 && r[lo] >= h; lo -= 1; end
    hi = i; while hi < length(r) && r[hi] >= h; hi += 1; end
    (r[lo] >= h || r[hi] >= h) && return NaN
    xl = λ[lo] + (h - r[lo]) / (r[lo+1] - r[lo]) * (λ[lo+1] - λ[lo])
    xr = λ[hi-1] + (r[hi-1] - h) / (r[hi-1] - r[hi]) * (λ[hi] - λ[hi-1])
    xr - xl
end
"Threaded map (dynamic schedule)."
tmap(f, xs) = (out = Vector{Any}(undef, length(xs)); Threads.@threads :dynamic for i in eachindex(xs); out[i] = f(xs[i]); end; out)
"Least-squares demodulation of time series (columns of X along time) at frequencies fr -> complex amplitudes."
function demod(ts, X::AbstractMatrix, fr)
    Mx = reduce(hcat, vcat([[cos.(2π * q .* ts), sin.(2π * q .* ts)] for q in fr]..., [ones(length(ts))]))
    F = qr(Mx)
    C = F \ permutedims(X)
    [C[2k-1, :] .+ im .* C[2k, :] for k in 1:length(fr)]
end
demod(ts, x::AbstractVector, fr) = [v[1] for v in demod(ts, reshape(x, 1, :), fr)]
"Downsample a real matrix (nx × ny) to at most nmax per axis (block average) -> (data row-major j-major, nx, ny)."
function field_map(A::AbstractMatrix; nmax = 160)
    nx, ny = size(A)
    sx = max(1, ceil(Int, nx / nmax)); sy = max(1, ceil(Int, ny / nmax))
    mx = nx ÷ sx; my = ny ÷ sy
    B = [sum(A[(i-1)*sx+1:i*sx, (j-1)*sy+1:j*sy]) / (sx * sy) for i in 1:mx, j in 1:my]
    vec(B), mx, my                       # vec is column-major: index i + (j-1) mx = row j (y) major as plot.heatmap expects
end
