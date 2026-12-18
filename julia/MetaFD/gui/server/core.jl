# Core of the MetaFD Studio server: route registry, auth, JSON helpers, static files.
#
# Route API for the other server/*.jl files:
#   route!("GET",  "/api/foo", q -> Dict(...))            # q::Dict{String,String} = query string
#   route!("POST", "/api/foo", (q, body) -> Dict(...))    # body = parsed JSON (Dict) or nothing
# Handlers return anything JSON-serialisable (or an HTTP.Response); throw ApiError(status, msg) for errors.
# `warmup!(f)` registers a function run once in the background after start (precompile common requests).

struct ApiError <: Exception
    status::Int
    msg::String
end

const TOKEN = Ref("")
const SERVER_STARTED = Ref("")
const ROUTES = Dict{Tuple{String,String},Function}()
const MODULE_ERRORS = Pair{String,String}[]
const WARMUPS = Function[]
const MAX_REQ_BYTES = 64 * 1024 * 1024
"Where jobs, saved structures and other run data go (gui/runs unless MS_RUNS_ROOT is set)."
const RUNS_ROOT = get(ENV, "MS_RUNS_ROOT", joinpath(GUI_ROOT, "runs"))

route!(method::AbstractString, path::AbstractString, f::Function) = (ROUTES[(String(method), String(path))] = f; nothing)
warmup!(f::Function) = (push!(WARMUPS, f); nothing)

function warmup()
    for f in WARMUPS
        try
            f()
        catch e
            @warn "warm-up step failed" exception = e
        end
    end
end

const MIME = Dict(".html" => "text/html; charset=utf-8", ".js" => "text/javascript; charset=utf-8",
                  ".css" => "text/css; charset=utf-8", ".svg" => "image/svg+xml", ".json" => "application/json",
                  ".png" => "image/png", ".ico" => "image/x-icon", ".qasm" => "text/plain; charset=utf-8",
                  ".txt" => "text/plain; charset=utf-8", ".pdf" => "application/pdf", ".csv" => "text/csv")
const _SEC = ["X-Content-Type-Options" => "nosniff", "X-Frame-Options" => "DENY", "Referrer-Policy" => "no-referrer"]

function resp(status::Int, body, ctype::String)
    hdrs = Pair{String,String}["Content-Type" => ctype, "Cache-Control" => "no-store"]
    append!(hdrs, _SEC)
    startswith(ctype, "text/html") && push!(hdrs, "Content-Security-Policy" =>
        "default-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; connect-src 'self'; frame-ancestors 'none'; base-uri 'self'")
    HTTP.Response(status; headers = hdrs, body = body)
end
json_resp(x; status::Int = 200) = resp(status, JSON.json(sanitize(x)), "application/json")

"Replace NaN / Inf (not valid JSON) by nothing, recursively."
sanitize(x::AbstractFloat) = isfinite(x) ? x : nothing
sanitize(x::Complex) = Dict("re" => sanitize(real(x)), "im" => sanitize(imag(x)))
sanitize(x::AbstractDict) = Dict(string(k) => sanitize(v) for (k, v) in x)
sanitize(x::NamedTuple) = Dict(string(k) => sanitize(v) for (k, v) in pairs(x))
sanitize(x::AbstractArray{<:Real}) = ndims(x) == 1 ? [sanitize(v) for v in x] : [sanitize(collect(r)) for r in eachrow(x)]
sanitize(x::AbstractVector) = [sanitize(v) for v in x]
sanitize(x::Tuple) = [sanitize(v) for v in x]
sanitize(x::Symbol) = string(x)
sanitize(x) = x

"Numeric field of a JSON dict with a default and a sane range."
function getnum(d, k, default; lo = -Inf, hi = Inf)
    v = d === nothing ? nothing : get(d, k, nothing)
    x = v === nothing ? default : v isa Number ? Float64(v) : something(tryparse(Float64, string(v)), default)
    (lo <= x <= hi) || throw(ApiError(400, "$(k) = $(x) is outside [$(lo), $(hi)]"))
    x
end
getint(d, k, default; lo = typemin(Int), hi = typemax(Int)) = round(Int, getnum(d, k, default; lo = lo, hi = hi))
getstr(d, k, default) = (v = d === nothing ? nothing : get(d, k, nothing); v === nothing ? default : string(v))
qnum(q::Dict{String,String}, k, default) = something(tryparse(Float64, get(q, k, "")), default)

function static_file(path::AbstractString)
    rel = path == "/" ? "index.html" : lstrip(path, '/')
    startswith(rel, "static/") && (rel = rel[8:end])
    root = joinpath(GUI_ROOT, "static")
    full = normpath(joinpath(root, rel))
    (startswith(full, root * "/") && isfile(full)) || return resp(404, "not found", "text/plain")
    body = read(full)
    rel == "index.html" && (body = Vector{UInt8}(replace(String(body), "__MS_TOKEN__" => TOKEN[])))
    resp(200, body, get(MIME, lowercase(splitext(full)[2]), "application/octet-stream"))
end

function handle(req::HTTP.Request)
    uri = HTTP.URI(req.target)
    path = uri.path
    try
        if !startswith(path, "/api/")
            req.method == "GET" || return resp(405, "method not allowed", "text/plain")
            return static_file(path)
        end
        HTTP.header(req, "X-MS-Token") == TOKEN[] || throw(ApiError(403, "missing or stale session token (reload the page)"))
        q = Dict{String,String}(String(k) => String(v) for (k, v) in HTTP.queryparams(uri))
        f = get(ROUTES, (req.method, path), nothing)
        f === nothing && throw(ApiError(404, "no such API: $(req.method) $(path)"))
        out = if req.method == "GET"
            f(q)
        else
            length(req.body) <= MAX_REQ_BYTES || throw(ApiError(413, "request too large"))
            body = isempty(req.body) ? nothing : JSON.parse(String(req.body))
            f(q, body)
        end
        return out isa HTTP.Response ? out : json_resp(out)
    catch e
        if e isa ApiError
            return json_resp(Dict("error" => e.msg); status = e.status)
        end
        msg = sprint(showerror, e)
        @error "request failed: $(req.method) $(path)" exception = (e, catch_backtrace())
        return json_resp(Dict("error" => first(msg, 4000)); status = 500)
    end
end

route!("GET", "/api/info", q -> Dict(
    "app" => "MetaFD Studio", "julia" => string(VERSION), "threads" => Threads.nthreads(),
    "started" => SERVER_STARTED[], "pid" => getpid(), "metafd" => METAFD_ROOT, "repo" => REPO_ROOT,
    "routes" => sort!([m * " " * p for (m, p) in keys(ROUTES)]),
    "module_errors" => Dict(MODULE_ERRORS)))
