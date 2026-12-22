# Solver registry, compute nodes and the job manager.
#
# A solver adapter registers itself with
#   solver!("meep2d"; label = "MEEP 1.x (2D, Python)", lang = :python, script = "run_meep.py",
#           gpu = false, nodes = ["spark"], kinds = ["unitcell", "metalens"], outputs = ["R", "T", "shg"],
#           description = "...", python = "meep")      # key into the node's "python" table
# The runner script (jobs/<script>) is called as
#   <julia --project=METAFD_ROOT | python> jobs/<script> <jobdir>/job.json <jobdir>/result.json
# job.json = {"id", "solver", "structure", "params", "node"}; the runner writes result.json:
#   {"solver", "ok", "metrics": {name: number}, "spectra": {"x": [...], "xlabel", "series": {name: [...]}},
#    "fields": {...optional maps...}, "timing_s", "notes": [..], "warnings": [..]}
# The compare view overlays `spectra.series` of several jobs with the same key and tabulates `metrics`.

const SOLVERS = Dict{String,Dict{String,Any}}()

function solver!(name::AbstractString; label = name, lang = :julia, script = "", gpu = false, nodes = ["local"],
                 kinds = String[], outputs = String[], description = "", python = "", timeout_s = 3600, available = true)
    SOLVERS[String(name)] = Dict{String,Any}("name" => String(name), "label" => label, "lang" => string(lang),
        "script" => script, "gpu" => gpu, "nodes" => collect(String, nodes), "kinds" => collect(String, kinds),
        "outputs" => collect(String, outputs), "description" => description, "python" => python,
        "timeout_s" => timeout_s, "available" => available)
    nothing
end

# ---------------------------------------------------------------- compute nodes
const COMPUTE_FILE = get(ENV, "MS_COMPUTE_FILE", joinpath(GUI_ROOT, "compute.json"))      # the variable lets a test instance use its own nodes
function default_compute()
    Dict{String,Any}("default" => "local", "nodes" => Any[
        Dict{String,Any}("name" => "local", "kind" => "local", "julia" => joinpath(Sys.BINDIR, Base.julia_exename()),
                         "python" => Dict{String,Any}("default" => "python3"), "gpu" => false,
                         "note" => "this machine; CPU only unless CUDA is functional"),
        Dict{String,Any}("name" => "spark", "kind" => "ssh", "host" => "spark-bc08.local",
                         "repo" => "/scratch1/skoranne/RESEARCH_MM/Research",
                         "runs" => "/scratch1/skoranne/RESEARCH_MM/gui_runs",
                         "julia" => "/home/skoranne/.juliaup/bin/julia", "gpu" => true, "gpu_lock" => "/tmp/metafd_gpu.lock", "guard_gb" => 25,
                         "python" => Dict{String,Any}("default" => "python3", "fmmax" => "/home/skoranne/venvs/fmmax/bin/python"),
                         "note" => "GB10 (aarch64, unified memory); GPU jobs run under flock + guard.sh")])
end
function load_compute()
    isfile(COMPUTE_FILE) || return default_compute()
    try
        JSON.parsefile(COMPUTE_FILE)
    catch e
        @warn "compute.json unreadable, using defaults" exception = e
        default_compute()
    end
end
save_compute(c) = open(io -> JSON.print(io, c, 2), COMPUTE_FILE, "w")
function node_cfg(name)
    for n in load_compute()["nodes"]
        n["name"] == name && return n
    end
    throw(ApiError(400, "no compute node named $(name)"))
end

# ---------------------------------------------------------------- jobs
# RUNS_ROOT is defined in core.jl (MS_RUNS_ROOT overrides it; the tests use a temporary directory)
const JOBS_DIR = joinpath(RUNS_ROOT, "jobs")
mutable struct Job
    id::String
    solver::String
    node::String
    dir::String
    state::String            # queued | running | done | failed | cancelled
    started::Float64
    finished::Float64
    proc::Union{Nothing,Base.Process}
    label::String
    group::String            # jobs started together for a comparison share a group id
end
const JOBS = Job[]
const JOBS_LOCK = ReentrantLock()

newid() = Dates.format(now(), "yyyymmdd-HHMMSS") * "-" * bytes2hex(rand(UInt8, 3))
shq(s) = "'" * replace(string(s), "'" => "'\\''") * "'"

function interpreter(sv, node)
    if sv["lang"] == "julia"
        return string(get(node, "julia", "julia")), ["--project=" * (node["kind"] == "local" ? METAFD_ROOT : joinpath(node["repo"], "julia", "MetaFD"))]
    end
    py = get(node, "python", Dict{String,Any}())
    exe = get(py, isempty(sv["python"]) ? "default" : sv["python"], nothing)
    exe === nothing && throw(ApiError(400, "node $(node["name"]) has no python environment `$(sv["python"])` for $(sv["name"]); add it under Compute nodes"))
    string(exe), String[]
end

"Shell script that runs one job (local or over ssh) and leaves result.json + log in the local job dir."
function job_script(j::Job, sv, node)
    exe, pre = interpreter(sv, node)
    T = Int(sv["timeout_s"])
    if node["kind"] == "local"
        script = joinpath(GUI_ROOT, "jobs", sv["script"])
        cmd = join(shq.([exe; pre; script; joinpath(j.dir, "job.json"); joinpath(j.dir, "result.json")]), " ")
        return "cd $(shq(METAFD_ROOT)) && echo \$\$ > $(shq(joinpath(j.dir, "pid"))) && if command -v timeout >/dev/null 2>&1; then exec timeout $(T) $(cmd); else exec perl -e 'alarm shift @ARGV; exec @ARGV or die \"exec failed\"' $(T) $(cmd); fi"
    end
    host = node["host"]; repo = node["repo"]; rruns = node["runs"]
    rmf = joinpath(repo, "julia", "MetaFD"); rjob = joinpath(rruns, j.id)
    script = joinpath(rmf, "gui", "jobs", sv["script"])
    inner = join(shq.([exe; pre; script; joinpath(rjob, "job.json"); joinpath(rjob, "result.json")]), " ")
    wrap = sv["gpu"] && get(node, "gpu", false) ?
        "flock $(node["gpu_lock"]) scripts/guard.sh $(node["guard_gb"]) timeout $(T) $(inner)" :
        "scripts/guard.sh $(node["guard_gb"]) timeout $(T) $(inner)"
    remote = "mkdir -p $(rjob) && cd $(rmf) && echo \$\$ > $(rjob)/pid && $(wrap)"
    """
    set -o pipefail
    echo "[studio] syncing runners to $(host)"
    ssh -o BatchMode=yes $(host) 'mkdir -p $(rjob) $(rmf)/gui/jobs' || exit 3
    rsync -a $(shq(joinpath(GUI_ROOT, "jobs") * "/")) $(host):$(shq(joinpath(rmf, "gui", "jobs") * "/")) || exit 3
    rsync -a --update $(shq(joinpath(METAFD_ROOT, "src") * "/")) $(host):$(shq(joinpath(rmf, "src") * "/")) || exit 3
    rsync -a $(shq(joinpath(j.dir, "job.json"))) $(host):$(shq(rjob * "/")) || exit 3
    echo "[studio] running on $(host): $(sv["label"])"
    ssh -o BatchMode=yes $(host) $(shq(remote))
    rc=\$?
    rsync -a $(host):$(shq(rjob * "/")) $(shq(j.dir * "/remote/")) 2>/dev/null
    [ -f $(shq(joinpath(j.dir, "remote", "result.json"))) ] && cp $(shq(joinpath(j.dir, "remote", "result.json"))) $(shq(joinpath(j.dir, "result.json")))
    exit \$rc
    """
end

function start_job(solver::AbstractString, nodename::AbstractString, structure, params; group = "", label = "")
    sv = get(SOLVERS, solver, nothing)
    sv === nothing && throw(ApiError(400, "unknown solver $(solver)"))
    sv["available"] || throw(ApiError(400, "solver $(solver) is not available: $(sv["description"])"))
    node = node_cfg(nodename)
    (nodename in sv["nodes"] || "any" in sv["nodes"]) ||
        throw(ApiError(400, "$(sv["label"]) runs on $(join(sv["nodes"], ", ")), not on $(nodename)"))
    id = newid()
    dir = joinpath(JOBS_DIR, id); mkpath(dir)
    j = Job(id, solver, nodename, dir, "queued", time(), 0.0, nothing, isempty(label) ? sv["label"] : label, group)
    open(io -> JSON.print(io, Dict("id" => id, "solver" => solver, "node" => nodename, "group" => group, "label" => j.label,
                                   "structure" => structure, "params" => params, "created" => string(now())), 2),
         joinpath(dir, "job.json"), "w")
    sh = job_script(j, sv, node)
    write(joinpath(dir, "run.sh"), sh)
    logio = open(joinpath(dir, "log.txt"), "w")
    j.proc = run(pipeline(`bash $(joinpath(dir, "run.sh"))`; stdout = logio, stderr = logio); wait = false)
    j.state = "running"
    lock(() -> push!(JOBS, j), JOBS_LOCK)
    @async begin
        try
            wait(j.proc)
        catch
        end
        close(logio)
        j.finished = time()
        if j.state != "cancelled"
            ok = isfile(joinpath(dir, "result.json")) && success(j.proc)
            j.state = ok ? "done" : "failed"
        end
        open(io -> JSON.print(io, job_dict(j)), joinpath(dir, "status.json"), "w")
    end
    j
end

job_dict(j::Job) = Dict("id" => j.id, "solver" => j.solver, "label" => j.label, "node" => j.node, "state" => j.state,
    "group" => j.group, "elapsed" => (j.finished > 0 ? j.finished : time()) - j.started,
    "started" => Dates.format(unix2datetime(j.started) + (now() - now(UTC)), "HH:MM:SS"))

function find_job(id)
    lock(JOBS_LOCK) do
        k = findfirst(j -> j.id == id, JOBS)
        k === nothing ? nothing : JOBS[k]
    end
end

"Jobs of earlier server sessions (status.json on disk) are listed too, read-only."
function all_jobs()
    live = lock(() -> copy(JOBS), JOBS_LOCK)
    ids = Set(j.id for j in live)
    out = Any[job_dict(j) for j in live]
    isdir(JOBS_DIR) || return out
    for id in readdir(JOBS_DIR)
        id in ids && continue
        st = joinpath(JOBS_DIR, id, "status.json")
        if isfile(st)
            push!(out, try JSON.parsefile(st) catch; Dict("id" => id, "state" => "unknown") end)
        elseif isfile(joinpath(JOBS_DIR, id, "job.json"))
            jj = try JSON.parsefile(joinpath(JOBS_DIR, id, "job.json")) catch; Dict() end
            push!(out, Dict("id" => id, "solver" => get(jj, "solver", "?"), "label" => get(jj, "label", ""), "node" => get(jj, "node", "?"),
                            "group" => get(jj, "group", ""), "state" => isfile(joinpath(JOBS_DIR, id, "result.json")) ? "done" : "interrupted"))
        end
    end
    sort!(out; by = d -> d["id"], rev = true)
end

function job_result(id)
    occursin(r"^[0-9A-Za-z-]+$", id) || throw(ApiError(400, "bad job id"))
    dir = joinpath(JOBS_DIR, id)
    isdir(dir) || throw(ApiError(404, "no job $(id)"))
    j = find_job(id)
    res = isfile(joinpath(dir, "result.json")) ? JSON.parsefile(joinpath(dir, "result.json")) : nothing
    log = isfile(joinpath(dir, "log.txt")) ? read(joinpath(dir, "log.txt"), String) : ""
    length(log) > 200_000 && (log = "…\n" * log[end-199_000:end])
    meta = isfile(joinpath(dir, "job.json")) ? JSON.parsefile(joinpath(dir, "job.json")) : Dict()
    st = j !== nothing ? job_dict(j) : isfile(joinpath(dir, "status.json")) ? JSON.parsefile(joinpath(dir, "status.json")) :
         Dict("id" => id, "state" => res === nothing ? "interrupted" : "done")
    Dict("status" => st, "result" => res, "log" => log, "job" => meta)
end

function cancel_job(id)
    j = find_job(id)
    j === nothing && throw(ApiError(404, "no running job $(id)"))
    j.state == "running" || return job_dict(j)
    j.state = "cancelled"
    node = node_cfg(j.node)
    if node["kind"] == "ssh"
        # the remote shell wrote its own pid; kill that process group (our own job only)
        rpid = joinpath(node["runs"], j.id, "pid")
        try
            run(`ssh -o BatchMode=yes $(node["host"]) "test -f $(rpid) && kill -TERM -- -\$(ps -o pgid= \$(cat $(rpid)) | tr -d ' ') 2>/dev/null; true"`; wait = true)
        catch
        end
    end
    j.proc !== nothing && process_running(j.proc) && kill(j.proc)
    job_dict(j)
end

function test_node(name)
    node = node_cfg(name)
    if node["kind"] == "local"
        return Dict("ok" => true, "detail" => "local: Julia $(VERSION), $(Sys.CPU_THREADS) CPU threads, $(Sys.MACHINE)")
    end
    out = IOBuffer()
    ok = try
        run(pipeline(`ssh -o BatchMode=yes -o ConnectTimeout=6 $(node["host"]) "uname -m; nproc; $(node["julia"]) --version; nvidia-smi --query-gpu=name,memory.used,memory.total --format=csv,noheader 2>/dev/null; ls -d $(node["repo"])"`; stdout = out, stderr = out))
        true
    catch
        false
    end
    Dict("ok" => ok, "detail" => String(take!(out)))
end

route!("GET", "/api/solvers", q -> Dict("solvers" => sort!(collect(values(SOLVERS)); by = s -> s["label"])))
route!("GET", "/api/compute", q -> load_compute())
route!("POST", "/api/compute", (q, b) -> (haskey(b, "nodes") || throw(ApiError(400, "nodes missing")); save_compute(b); load_compute()))
route!("GET", "/api/compute/test", q -> test_node(get(q, "node", "local")))
route!("GET", "/api/jobs", q -> Dict("jobs" => all_jobs()))
route!("GET", "/api/job", q -> job_result(get(q, "id", "")))
route!("POST", "/api/job/cancel", (q, b) -> cancel_job(getstr(b, "id", "")))
route!("POST", "/api/jobs", function (q, b)
    b === nothing && throw(ApiError(400, "body missing"))
    runs = get(b, "runs", nothing)          # [{solver, node, params?}] for several solvers on one structure
    runs === nothing && (runs = [Dict("solver" => getstr(b, "solver", ""), "node" => getstr(b, "node", "local"))])
    group = length(runs) > 1 ? newid() : ""
    st = get(b, "structure", Dict()); pa = get(b, "params", Dict())
    js = [start_job(r["solver"], get(r, "node", "local"), st, merge(pa, get(r, "params", Dict())); group = group,
                    label = get(r, "label", "")) for r in runs]
    Dict("jobs" => [job_dict(j) for j in js], "group" => group)
end)
