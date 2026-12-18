#!/usr/bin/env julia
# Headless QASM -> metafd-photonic/1 compiler (the MetaFD Studio QC compiler without the web server).
#
# CLI (run from julia/MetaFD):
#   julia --project=gui gui/tools/qc_compile.jl PROGRAM.qasm [--name NAME] [--cz-kind auto|ralph|knill] [--M 0|8|16|...]
#                                               [--round-gadgets] [--out DIR] [--budget budget.json]
#   --M rounds the logical (DAC-driven) phases only; --round-gadgets also rounds gadget-internal (Knill mesh) phases.
#   writes DIR/NAME.{before.qasm,after.qasm,photonic.json,noise.json}  (DIR default: gui/jobs/minspm/in)
#   and prints a JSON summary (written files, equivalence, warnings, postselection_composes, p_success_ideal).
#
# Library (from another Julia program, using the gui project or any env with HTTP, JSON, SHA):
#   include("<Research>/julia/MetaFD/gui/tools/qc_compile.jl")
#   r = metafd_qc_compile(read("prog.qasm", String); cz_kind = "auto", M = 0, name = "prog", round_gadgets = false)
#   r.after_qasm, r.photonic_json, r.noise_json, r.before_qasm :: String;  r.summary :: Dict;  r.full :: Dict (all of /api/qc/compile)
# Errors in the program raise ApiError(400, msg) (fields .status, .msg).
# Loads server/core.jl, 00_physics.jl + spdc_api.jl (for the CV modality estimate) and the qc_*.jl files; no server.

if !@isdefined(GUI_ROOT)
    const GUI_ROOT = normpath(joinpath(@__DIR__, ".."))
    const METAFD_ROOT = normpath(joinpath(GUI_ROOT, ".."))
    const REPO_ROOT = normpath(joinpath(METAFD_ROOT, "..", ".."))
    using HTTP, JSON, Random, SHA, Dates, Printf, LinearAlgebra
    include(joinpath(GUI_ROOT, "server", "core.jl"))
    for f in ("00_physics.jl", "spdc_api.jl", "qc_qasm.jl", "qc_photonic.jl", "qc_api.jl")   # spdc_api: CV squeezing estimate
        include(joinpath(GUI_ROOT, "server", f))
    end
end

"Compile a QASM 2.0 program to the MINSPM hand-off files (as strings). See the file header."
function metafd_qc_compile(qasm::AbstractString; cz_kind::AbstractString = "auto", M::Integer = 0,
                           name::AbstractString = "circuit", budget = nothing, round_gadgets::Bool = false)
    b = Dict{String,Any}("qasm" => qasm, "cz_kind" => cz_kind, "M" => M, "name" => name, "round_gadgets" => round_gadgets)
    budget === nothing || (b["budget"] = budget)
    r = qc_compile_route(b)
    js(x) = sprint(io -> JSON.print(io, sanitize(x), 1))
    net = r["netlist"]
    summary = Dict("name" => r["name"], "cz_kind" => r["cz_kind"], "M" => M, "equivalence" => r["equivalence"],
                   "warnings" => r["warnings"], "netlist_warnings" => r["netlist_warnings"],
                   "postselection_composes" => r["postselection_composes"], "gadget_kinds" => r["gadget_kinds"],
                   "p_success_ideal" => net["p_success_ideal"], "photons" => net["photons"], "modes" => net["modes"],
                   "round_gadgets" => round_gadgets)
    (name = r["name"], before_qasm = r["qasm_before"], after_qasm = r["qasm_after"], photonic_json = js(net),
     noise_json = js(r["noise_sidecar"]), summary = sanitize(summary), full = r)
end

function qc_compile_main(args)
    isempty(args) && (println(stderr, "usage: qc_compile.jl PROGRAM.qasm [--name N] [--cz-kind auto|ralph|knill] [--M m] [--round-gadgets] [--out DIR] [--budget f.json]"); return 2)
    src = args[1]; name = splitext(basename(src))[1]; kind = "auto"; M = 0; rg = false
    out = joinpath(GUI_ROOT, "jobs", "minspm", "in"); budget = nothing
    i = 2
    while i <= length(args)
        a, v = args[i], get(args, i + 1, "")
        a == "--round-gadgets" && (rg = true; i += 1; continue)
        a == "--name" ? (name = v) : a == "--cz-kind" ? (kind = v) : a == "--M" ? (M = parse(Int, v)) :
        a == "--out" ? (out = v) : a == "--budget" ? (budget = JSON.parsefile(v)) :
        (println(stderr, "unknown option $(a)"); return 2)
        i += 2
    end
    r = try
        metafd_qc_compile(read(src, String); cz_kind = kind, M, name, budget, round_gadgets = rg)
    catch e
        e isa ApiError || rethrow()
        println(stderr, "error: ", e.msg); return 1
    end
    mkpath(out)
    files = ["$(r.name).before.qasm" => r.before_qasm, "$(r.name).after.qasm" => r.after_qasm,
             "$(r.name).photonic.json" => r.photonic_json, "$(r.name).noise.json" => r.noise_json]
    for (f, s) in files; write(joinpath(out, f), s); end
    JSON.print(stdout, merge(r.summary, Dict("written" => [joinpath(out, f) for (f, _) in files])), 1); println()
    0
end

abspath(PROGRAM_FILE) == @__FILE__() && exit(qc_compile_main(ARGS))
