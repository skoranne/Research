# Test helpers for MetaFD Studio (see gui/TESTING.md).
using Test, JSON

const TIERS = (:fast, :full, :remote)
"Tier of this run: fast (< ~3 min, every change) ⊂ full (local solvers end-to-end, ~15 min) ⊂ remote (spark GPU / MEEP / Palace / FMMAX)."
const TIER = Symbol(get(ENV, "MS_TEST_TIER", "fast"))
TIER in TIERS || error("MS_TEST_TIER must be one of $(TIERS)")
tier_on(t::Symbol) = findfirst(==(t), TIERS) <= findfirst(==(TIER), TIERS)

const TEST_ROOT = @__DIR__
const GOLDEN_DIR = joinpath(TEST_ROOT, "golden")
const UPDATE_GOLDEN = get(ENV, "MS_UPDATE_GOLDEN", "") == "1"

"Round-trip through the wire format, exactly as the browser sees a handler's result."
wire(x) = x isa HTTP.Response ? JSON.parse(String(x.body)) : JSON.parse(JSON.json(sanitize(x)))

"""Call a registered route in-process. Returns the parsed JSON result, or throws ApiError like the server would
answer with a 4xx. `body` is passed through JSON first (so handlers see exactly what the browser sends)."""
function call(method::AbstractString, path::AbstractString; q = Dict{String,String}(), body = nothing)
    f = get(ROUTES, (String(method), String(path)), nothing)
    f === nothing && error("no route $(method) $(path)")
    qq = Dict{String,String}(string(k) => string(v) for (k, v) in q)
    out = method == "GET" ? f(qq) : f(qq, body === nothing ? nothing : JSON.parse(JSON.json(body)))
    wire(out)
end
GET(path; kw...) = call("GET", path; q = Dict(kw))
POST(path, body; kw...) = call("POST", path; q = Dict(kw), body = body)

"Status code an API call ends with: 200, the ApiError status, or 500 for any other exception (a bug)."
function status_of(f)
    try
        f(); 200
    catch e
        e isa ApiError ? e.status : 500
    end
end

# ---------------------------------------------------------------- golden values
"""Compare `x` (numbers / dicts / vectors) with test/golden/<name>.json within rtol/atol. With MS_UPDATE_GOLDEN=1 the
file is (re)written instead — review the diff before committing. A missing golden file is a test failure."""
function golden(name::AbstractString, x; rtol = 1e-6, atol = 0.0)
    path = joinpath(GOLDEN_DIR, name * ".json")
    val = wire(x)
    if UPDATE_GOLDEN
        mkpath(GOLDEN_DIR); open(io -> JSON.print(io, val, 2), path, "w")
        @test true
        return
    end
    @test isfile(path)
    isfile(path) || return
    ref = JSON.parsefile(path)
    diffs = String[]
    _cmp!(diffs, "", val, ref, rtol, atol)
    isempty(diffs) || @info "golden $(name) differs" diffs = first(diffs, 20)
    @test isempty(diffs)
end
function _cmp!(d, p, a, b, rtol, atol)
    if a isa Number && b isa Number
        isapprox(a, b; rtol = rtol, atol = atol) || push!(d, "$(p): $(a) vs golden $(b) (rel $(abs(a - b) / max(abs(b), 1e-300)))")
    elseif a isa AbstractDict && b isa AbstractDict
        for k in union(keys(a), keys(b))
            haskey(a, k) && haskey(b, k) ? _cmp!(d, p * "." * k, a[k], b[k], rtol, atol) : push!(d, "$(p).$(k): key only in $(haskey(a, k) ? "result" : "golden")")
        end
    elseif a isa AbstractVector && b isa AbstractVector
        length(a) == length(b) || (push!(d, "$(p): length $(length(a)) vs $(length(b))"); return)
        for i in eachindex(a); _cmp!(d, "$(p)[$(i)]", a[i], b[i], rtol, atol); end
    else
        a == b || push!(d, "$(p): $(repr(a)) vs golden $(repr(b))")
    end
end

# ---------------------------------------------------------------- a real server process (HTTP-level tests)
"Start serve.jl on a free port; returns (proc, base_url, token, logfile). Caller must stop_server."
function start_server(; threads = "auto,1")
    port = let s = Sockets.listen(Sockets.localhost, 0); p = Int(Sockets.getsockname(s)[2]); close(s); p end
    log = tempname() * "_studio.log"
    metafd = normpath(joinpath(TEST_ROOT, "..", ".."))
    cmd = `$(Base.julia_cmd()) -t $(threads) --project=$(joinpath(metafd, "gui")) $(joinpath(metafd, "gui", "serve.jl")) --port $(port)`
    proc = run(pipeline(Cmd(cmd; dir = metafd); stdout = log, stderr = log); wait = false)
    base = "http://127.0.0.1:$(port)"
    tok = ""
    for _ in 1:600
        process_running(proc) || error("server exited:\n" * read(log, String))
        try
            r = HTTP.get(base * "/"; readtimeout = 5, retry = false, status_exception = false)
            if r.status == 200
                m = match(r"name=\"ms-token\" content=\"([0-9a-f]+)\"", String(r.body))
                m === nothing || (tok = m[1]; break)
            end
        catch
        end
        sleep(0.5)
    end
    isempty(tok) && (kill(proc); error("server did not come up:\n" * read(log, String)))
    proc, base, tok, log
end
stop_server(proc) = (process_running(proc) && kill(proc); nothing)
