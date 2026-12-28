#!/usr/bin/env julia
# PRAMATRA 4x4 Photonic QPU Interactive Webserver (JuliaXLS-style HTTP.jl + JSON.jl architecture).
#
# Run directly:
#   cd julia/MetaFD
#   julia -t auto,1 --project=gui pramatra_web/serve.jl [--port 8795] [--host 127.0.0.1] [--open]
# Or via the repo-root launcher:
#   ./start_pramatra_web.sh
#   HOST=0.0.0.0 PORT=8795 ./start_pramatra_web.sh   # expose on another machine / LAN

const PW_ROOT     = @__DIR__
const METAFD_ROOT = normpath(joinpath(PW_ROOT, ".."))
const REPO_ROOT   = normpath(joinpath(METAFD_ROOT, "..", ".."))
const STATIC_DIR  = joinpath(PW_ROOT, "static")
const ASSETS_DIR  = joinpath(REPO_ROOT, "web", "pramatra")
const STUDIO_OUT_DIR = joinpath(REPO_ROOT, "pramatra_asic", "out", "studio")

using HTTP, JSON, Random, Dates, Printf

include(joinpath(PW_ROOT, "pramatra_engine.jl"))
using .PramatraEngine

const TOKEN = Ref("")
const SERVER_STARTED = Ref("")
const MAX_REQ_BYTES = 4 * 1024 * 1024

const MIME_MAP = Dict(
    ".html" => "text/html; charset=utf-8",
    ".js"   => "text/javascript; charset=utf-8",
    ".css"  => "text/css; charset=utf-8",
    ".svg"  => "image/svg+xml",
    ".json" => "application/json; charset=utf-8",
    ".png"  => "image/png",
    ".ico"  => "image/x-icon",
    ".qasm" => "text/plain; charset=utf-8",
    ".txt"  => "text/plain; charset=utf-8",
    ".tsv"  => "text/tab-separated-values; charset=utf-8",
    ".pdf"  => "application/pdf",
    ".gds"  => "application/octet-stream",
)

const SEC_HEADERS = [
    "X-Content-Type-Options" => "nosniff",
    "X-Frame-Options" => "DENY",
    "Referrer-Policy" => "no-referrer",
]

sanitize(x::AbstractFloat) = isfinite(x) ? x : nothing
sanitize(x::Complex) = Dict("re" => sanitize(real(x)), "im" => sanitize(imag(x)))
sanitize(x::AbstractDict) = Dict(string(k) => sanitize(v) for (k, v) in x)
sanitize(x::NamedTuple) = Dict(string(k) => sanitize(v) for (k, v) in pairs(x))
sanitize(x::AbstractArray{<:Real}) = ndims(x) == 1 ? [sanitize(v) for v in x] : [sanitize(collect(r)) for r in eachrow(x)]
sanitize(x::AbstractVector) = [sanitize(v) for v in x]
sanitize(x::Tuple) = [sanitize(v) for v in x]
sanitize(x::Symbol) = string(x)
sanitize(x) = x

function make_resp(status::Int, body, ctype::String)
    hdrs = Pair{String,String}["Content-Type" => ctype, "Cache-Control" => "no-store"]
    append!(hdrs, SEC_HEADERS)
    if startswith(ctype, "text/html")
        push!(hdrs, "Content-Security-Policy" =>
            "default-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; connect-src 'self'; frame-ancestors 'none'; base-uri 'self'")
    end
    HTTP.Response(status; headers = hdrs, body = body)
end

json_resp(x; status::Int = 200) = make_resp(status, JSON.json(sanitize(x)), "application/json; charset=utf-8")

function serve_from_dir(root::AbstractString, rel::AbstractString; inject_token::Bool = false)
    full = normpath(joinpath(root, rel))
    (startswith(full, normpath(root) * "/") && isfile(full)) || return make_resp(404, "not found", "text/plain")
    body = read(full)
    if inject_token
        body = Vector{UInt8}(replace(String(body), "__PW_TOKEN__" => TOKEN[]))
    end
    make_resp(200, body, get(MIME_MAP, lowercase(splitext(full)[2]), "application/octet-stream"))
end

const ARCH_CACHE  = Ref{Any}(nothing)
const AUDIT_CACHE = Ref{Any}(nothing)
function get_arch_cached()
    if ARCH_CACHE[] === nothing
        ARCH_CACHE[] = PramatraEngine.pramatra_arch_data()
    end
    ARCH_CACHE[]
end
function get_audit_cached()
    if AUDIT_CACHE[] === nothing
        AUDIT_CACHE[] = PramatraEngine.pramatra_critical_audit()
    end
    AUDIT_CACHE[]
end

function handle_request(req::HTTP.Request)
    uri = HTTP.URI(req.target)
    path = uri.path
    try
        # Static assets & main page
        if !startswith(path, "/api/")
            req.method == "GET" || return make_resp(405, "method not allowed", "text/plain")
            if path == "/" || path == "/index.html"
                return serve_from_dir(STATIC_DIR, "index.html"; inject_token = true)
            elseif startswith(path, "/assets/")
                return serve_from_dir(ASSETS_DIR, path[9:end])
            elseif startswith(path, "/static/")
                return serve_from_dir(STATIC_DIR, path[9:end])
            else
                return serve_from_dir(STATIC_DIR, lstrip(path, '/'))
            end
        end

        # Safe basename-only downloads of generated GDSII & Project JSON from pramatra_asic/out/studio
        if req.method == "GET" && startswith(path, "/api/pramatra/studio-file/")
            fname = basename(path[length("/api/pramatra/studio-file/")+1:end])
            (isempty(fname) || occursin("..", fname)) && return make_resp(400, "invalid filename", "text/plain")
            return serve_from_dir(STUDIO_OUT_DIR, fname)
        end

        # API routes (session-token protected like MetaFD Studio / JuliaXLS)
        if !isempty(TOKEN[]) && HTTP.header(req, "X-PW-Token") != TOKEN[]
            throw(PramatraEngine.ApiError(403, "missing or stale session token (reload the page)"))
        end

        if req.method == "GET" && path == "/api/info"
            return json_resp(Dict(
                "app" => "PRAMATRA 4×4 Photonic QPU Studio",
                "julia" => string(VERSION),
                "threads" => Threads.nthreads(),
                "started" => SERVER_STARTED[],
                "pid" => getpid(),
                "routes" => ["GET /api/info", "GET /api/pramatra/arch", "GET /api/pramatra/audit",
                             "GET /api/pramatra/examples", "GET /api/pramatra/scaleout",
                             "POST /api/pramatra/scaleout", "POST /api/pramatra/pgnq",
                             "GET /api/pramatra/flow/presets", "POST /api/pramatra/flow/compile",
                             "POST /api/pramatra/asic/build", "POST /api/pramatra/asic/reprogram",
                             "POST /api/pramatra/compile", "POST /api/pramatra/qec"]
            ))
        elseif req.method == "GET" && path == "/api/pramatra/arch"
            return json_resp(get_arch_cached())
        elseif req.method == "GET" && path == "/api/pramatra/audit"
            return json_resp(get_audit_cached())
        elseif req.method == "GET" && path == "/api/pramatra/examples"
            return json_resp(Dict("examples_4x4" => PramatraEngine.EXAMPLES,
                                  "examples_64" => PramatraEngine.SCALE64_EXAMPLES,
                                  "examples" => PramatraEngine.EXAMPLES))
        elseif req.method == "GET" && path == "/api/pramatra/scaleout"
            q = Dict{String,Any}(String(k) => String(v) for (k, v) in HTTP.queryparams(uri))
            return json_resp(PramatraEngine.pramatra_scaleout_fabric(q))
        elseif req.method == "POST" && path == "/api/pramatra/scaleout"
            length(req.body) <= MAX_REQ_BYTES || throw(PramatraEngine.ApiError(413, "request too large"))
            body = isempty(req.body) ? Dict{String,Any}() : JSON.parse(String(req.body))
            return json_resp(PramatraEngine.pramatra_scaleout_fabric(body))
        elseif req.method == "POST" && path == "/api/pramatra/pgnq"
            length(req.body) <= MAX_REQ_BYTES || throw(PramatraEngine.ApiError(413, "request too large"))
            body = isempty(req.body) ? Dict{String,Any}() : JSON.parse(String(req.body))
            return json_resp(PramatraEngine.pramatra_pg_nq_custom(body))
        elseif req.method == "GET" && path == "/api/pramatra/flow/presets"
            return json_resp(PramatraEngine.pramatra_flow_presets())
        elseif req.method == "POST" && path == "/api/pramatra/flow/compile"
            length(req.body) <= MAX_REQ_BYTES || throw(PramatraEngine.ApiError(413, "request too large"))
            body = isempty(req.body) ? Dict{String,Any}() : JSON.parse(String(req.body))
            return json_resp(PramatraEngine.pramatra_flow_compile(body))
        elseif req.method == "POST" && path == "/api/pramatra/asic/build"
            length(req.body) <= MAX_REQ_BYTES || throw(PramatraEngine.ApiError(413, "request too large"))
            body = isempty(req.body) ? Dict{String,Any}() : JSON.parse(String(req.body))
            return json_resp(PramatraEngine.pramatra_asic_build(body))
        elseif req.method == "POST" && path == "/api/pramatra/asic/reprogram"
            length(req.body) <= MAX_REQ_BYTES || throw(PramatraEngine.ApiError(413, "request too large"))
            body = isempty(req.body) ? Dict{String,Any}() : JSON.parse(String(req.body))
            return json_resp(PramatraEngine.pramatra_asic_reprogram(body))
        elseif req.method == "POST" && path == "/api/pramatra/compile"
            length(req.body) <= MAX_REQ_BYTES || throw(PramatraEngine.ApiError(413, "request too large"))
            body = isempty(req.body) ? Dict{String,Any}() : JSON.parse(String(req.body))
            return json_resp(PramatraEngine.pramatra_compile_and_run(body))
        elseif req.method == "POST" && path == "/api/pramatra/qec"
            length(req.body) <= MAX_REQ_BYTES || throw(PramatraEngine.ApiError(413, "request too large"))
            body = isempty(req.body) ? Dict{String,Any}() : JSON.parse(String(req.body))
            return json_resp(PramatraEngine.pramatra_qec_round(body))
        else
            throw(PramatraEngine.ApiError(404, "unknown API route: $(req.method) $(path)"))
        end
    catch e
        if e isa PramatraEngine.ApiError
            return json_resp(Dict("error" => e.msg); status = e.status)
        end
        msg = sprint(showerror, e)
        @error "PRAMATRA web request failed: $(req.method) $(path)" exception = (e, catch_backtrace())
        return json_resp(Dict("error" => first(msg, 3000)); status = 500)
    end
end

function warmup!()
    try
        PramatraEngine.init_modules!()
        get_arch_cached()
        get_audit_cached()
        PramatraEngine.pramatra_scaleout_fabric(Dict("fabric" => "dk_pg4", "src" => 0, "dst" => 11))
        # Precompile the full compile (4x4 & 64Q) & QEC paths so the first browser click responds in <50 ms!
        PramatraEngine.pramatra_compile_and_run(Dict(
            "qasm" => PramatraEngine.EXAMPLES[1]["qasm"],
            "scale_mode" => "native_4x4", "topology" => "grid4x4", "optimize" => true, "fusion" => "direct50", "shots" => 16
        ))
        PramatraEngine.pramatra_compile_and_run(Dict(
            "qasm" => PramatraEngine.SCALE64_EXAMPLES[1]["qasm"],
            "scale_mode" => "cluster_64", "topology" => "dk_pgocs", "optimize" => true, "fusion" => "direct50", "shots" => 16
        ))
        PramatraEngine.pramatra_qec_round(Dict("code" => "steane713", "fault_type" => "X", "fault_data_idx" => 3))
        PramatraEngine.pramatra_flow_presets()
        PramatraEngine.pramatra_pg_nq_custom(Dict("mode" => "pg_hyp", "n_dim" => 3, "q" => 4, "src" => 0, "dst" => 17))
        PramatraEngine.pramatra_flow_compile(Dict("flow_code" => Main.QPUFlowAlgebra.FLOW_PRESETS[1]["flow_code"]))
        println("PRAMATRA 4x4, 64Q, PG(n,q) & FlowAlgebra/CAD Web Studio: warmup complete")
        flush(stdout)
    catch e
        @warn "PRAMATRA warmup warning" exception = (e, catch_backtrace())
    end
end

function main(args)
    port = 8795
    host = "127.0.0.1"
    openb = false
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--port"
            port = parse(Int, args[i + 1]); i += 1
        elseif a == "--host"
            host = args[i + 1]; i += 1
        elseif a == "--open"
            openb = true
        end
        i += 1
    end
    TOKEN[] = bytes2hex(rand(RandomDevice(), UInt8, 16))
    SERVER_STARTED[] = string(now())
    PramatraEngine.init_modules!()
    url = "http://$(host == "0.0.0.0" ? "127.0.0.1" : host):$(port)/"
    println("PRAMATRA 4x4 Photonic QPU Webserver listening on $(url) (bind=$(host):$(port), threads=$(Threads.nthreads()))")
    flush(stdout)
    openb && Sys.isapple() && run(`open $(url)`; wait = false)
    Threads.@spawn warmup!()
    HTTP.serve(handle_request, host, port; verbose = false)
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
