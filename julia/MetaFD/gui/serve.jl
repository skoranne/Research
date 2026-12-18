#!/usr/bin/env julia
# MetaFD Studio: local web GUI for nonlinear metamaterial / metalens design, solver comparison,
# vacuum QED (Hadamard / Lifshitz invariants), SPDC and squeezed light, and photonic quantum-circuit design.
# Same architecture as the JuliaXLS GUI: HTTP.jl + JSON.jl server, no-build browser front end in static/.
#
#   julia -t auto,1 --project=gui gui/serve.jl [--port 8790] [--host 127.0.0.1] [--open]
#   (run from julia/MetaFD; or use gui/run.sh)
#
# Every /api call needs the session token embedded in the served page. Server-side modules live in
# server/*.jl and register their routes with `route!`; heavy solvers run as jobs (server/jobs.jl), locally
# or on a compute node over ssh, through the runner scripts in jobs/.

const GUI_ROOT = @__DIR__
const METAFD_ROOT = normpath(joinpath(GUI_ROOT, ".."))
const REPO_ROOT = normpath(joinpath(METAFD_ROOT, "..", ".."))

using HTTP, JSON, Random, SHA, Dates, Printf, LinearAlgebra

include(joinpath(GUI_ROOT, "server", "core.jl"))
# every other server/*.jl, in name order (each one only defines functions and calls route!)
for f in sort(readdir(joinpath(GUI_ROOT, "server")))
    (endswith(f, ".jl") && f != "core.jl") || continue
    try
        include(joinpath(GUI_ROOT, "server", f))
    catch e
        @error "server module $(f) failed to load; its routes are unavailable" exception = (e, catch_backtrace())
        push!(MODULE_ERRORS, f => sprint(showerror, e))
    end
end

function main(args)
    port = 8790; host = "127.0.0.1"; openb = false
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--port"; port = parse(Int, args[i+1]); i += 1
        elseif a == "--host"; host = args[i+1]; i += 1
        elseif a == "--open"; openb = true
        end
        i += 1
    end
    TOKEN[] = bytes2hex(rand(RandomDevice(), UInt8, 16))
    SERVER_STARTED[] = string(now())
    url = "http://$(host == "0.0.0.0" ? "127.0.0.1" : host):$(port)/"
    println("MetaFD Studio: $(url)  ($(length(ROUTES)) routes, $(Threads.nthreads()) threads)")
    isempty(MODULE_ERRORS) || println("  modules that failed to load: ", join(first.(MODULE_ERRORS), ", "))
    openb && Sys.isapple() && run(`open $(url)`; wait = false)
    Threads.@spawn warmup()
    HTTP.serve(handle, host, port; verbose = false)
end

# run only as a script (tests include this file to load the server modules without serving)
abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
