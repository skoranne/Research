# Gallery & comparison page: the 39 studies of the Kronos gallery (kronosai.co/gallery) against the solvers at hand
# (MetaFD, the NESL/VCODE kernel, MEEP, Khronos.jl, PALACE), in the order completeness, functionality, accuracy,
# performance, ease of use, GUI.
#
#   GET /api/gallery            the study list with one status per solver, the feature matrix, ease-of-use and GUI
#                               rows (all from data/gallery/kronos_gallery.json), plus what is computed from files:
#                               status counts, the Bragg-mirror accuracy table and spectra, the throughput table
#   solver `gallery_bragg`      (jobs/run_gallery_bragg.jl) the MetaFD 1D FDTD of the Bragg mirror, run on request
#
# Status of a solver on a study: "ran" (run here and compared with the published or exact value), "can" (the solver
# has every feature the study needs; not run here), "partial" (part of the study, or a reduced model), "no".
# Accuracy is measured, never quoted: each row of the Bragg table is one CSV spectrum (lambda,R,T,R_exact,T_exact)
# written by a run of that solver: results/gallery/bragg_metafd_*.csv, meep/, khronos/, palace/.
# Throughput rows are nesl/results/yee3d_bench_*.csv (see yee3d_api.jl).

const GAL_FILE = joinpath(GUI_ROOT, "data", "gallery", "kronos_gallery.json")
gal_data() = JSON.parsefile(GAL_FILE)
const GAL_BRAGG = (λ0 = 0.55, nH = 2.32, nL = 1.38, ns = 1.5, n0 = 1.0, pairs = 5)
const GAL_REFS = [("metafd", "MetaFD 1D FDTD", joinpath(METAFD_ROOT, "results", "gallery")), ("meep", "MEEP 1.36", joinpath(METAFD_ROOT, "meep")),
                  ("khronos", "Khronos.jl", joinpath(METAFD_ROOT, "khronos")), ("palace", "PALACE 0.14", joinpath(METAFD_ROOT, "palace"))]

register_solver!("gallery_bragg"; label = "Gallery: Bragg mirror, MetaFD 1D FDTD", lang = :julia, script = "run_gallery_bragg.jl",
    nodes = ["local", "spark"], kinds = ["gallery"], timeout_s = 900, outputs = ["R550", "ratio", "max_dR"], applies = ["gallery"],
    description = "src/gallery.jl bragg_fdtd: broadband 1D FDTD (NLMaxwell1D, CPML) of the Kronos gallery Bragg mirror, R and T at 71 " *
                  "wavelengths against the characteristic-matrix result. Started from the Gallery & comparison page.",
    params = [_sp("h_nm", "cell size (nm)", 2.0), _sp("scheme", "scheme", "compact4"; options = ["compact4", "yee2"]),
              _sp("subcell", "cell-mean permittivity", true)])

"exact (R, T) of the gallery Bragg mirror at wavelength λ (µm): characteristic matrices, as src/gallery.jl bragg_tmm"
function gal_bragg_exact(λ; λ0 = GAL_BRAGG.λ0, nH = GAL_BRAGG.nH, nL = GAL_BRAGG.nL, ns = GAL_BRAGG.ns, n0 = GAL_BRAGG.n0, pairs = GAL_BRAGG.pairs)
    M = ComplexF64[1 0; 0 1]
    for _ in 1:pairs, n in (nH, nL)
        δ = 2π * n * (λ0 / 4n) / λ
        M = M * ComplexF64[cos(δ) im*sin(δ)/n; im*n*sin(δ) cos(δ)]
    end
    B = M[1, 1] + M[1, 2] * ns; C = M[2, 1] + M[2, 2] * ns
    abs2((n0 * B - C) / (n0 * B + C)), 4n0 * ns / abs2(n0 * B + C)
end
"quarter-wave design numbers of the mirror (thicknesses in nm, admittance-formula reflectance)"
function gal_bragg_design()
    b = GAL_BRAGG; Y = b.ns * (b.nH / b.nL)^(2b.pairs)
    Dict("dH_nm" => 1e3 * b.λ0 / 4b.nH, "dL_nm" => 1e3 * b.λ0 / 4b.nL, "total_nm" => 1e3 * b.pairs * (b.λ0 / 4b.nH + b.λ0 / 4b.nL),
         "R0" => ((Y - b.n0) / (Y + b.n0))^2)
end

"statistics of one spectrum file against the exact result (recomputed here, not taken from the file)"
function gal_bragg_stats(path)
    rows = [parse.(Float64, split(l, ",")) for l in readlines(path)[2:end] if !isempty(strip(l))]
    isempty(rows) && return nothing
    λ = [r[1] for r in rows]; R = [r[2] for r in rows]; T = [r[3] for r in rows]
    ex = [gal_bragg_exact(x) for x in λ]; Re = first.(ex)
    i0 = argmin(abs.(λ .- GAL_BRAGG.λ0))
    Dict{String,Any}("points" => length(λ), "R550" => R[i0], "ratio" => R[i0] / Re[i0], "max_dR" => maximum(abs.(R .- Re)),
        "max_RT1" => maximum(abs.(R .+ T .- 1)), "lambda" => λ, "R" => R, "T" => T,
        "file_exact_dev" => length(rows[1]) >= 4 ? maximum(abs(rows[k][4] - Re[k]) for k in eachindex(rows)) : nothing)
end
function gal_bragg_runs()
    out = Dict{String,Any}[]
    for (tool, label, dir) in GAL_REFS
        isdir(dir) || continue
        pre = "bragg_$(tool)_"
        for f in sort(filter(x -> startswith(x, pre) && endswith(x, ".csv"), readdir(dir)); by = x -> (length(x), x))
            s = gal_bragg_stats(joinpath(dir, f)); s === nothing && continue
            s["tool"] = tool; s["label"] = label; s["run"] = replace(f, pre => "", ".csv" => ""); s["file"] = relpath(joinpath(dir, f), REPO_ROOT)
            push!(out, s)
        end
    end
    out
end

"""best valid rate per code and precision: on its largest grid, and on one reference grid, the grid the most codes ran
(from 128^3 up when two or more codes share such a grid: smaller grids sit in the GPU cache), the largest on a tie"""
function gal_perf(rows = yee_bench_rows())
    v = filter(r -> r["valid"], rows)
    isempty(v) && return Dict("rows" => Any[], "common_cells" => nothing)
    labels = sort(unique(r["label"] for r in v))
    sizes(l) = Set(r["cells"] for r in v if r["label"] == l)
    nlab(c) = count(l -> c in sizes(l), labels)
    all_sizes = sort(unique(r["cells"] for r in v))
    big = filter(c -> c >= 128^3 && nlab(c) >= 2, all_sizes)
    cand = isempty(big) ? all_sizes : big
    cc = cand[argmax([(nlab(c), c) for c in cand])]
    best(l, p, cells) = (c = [r["rate_gcs"] for r in v if r["label"] == l && r["prec"] == p && r["cells"] == cells]; isempty(c) ? nothing : maximum(c))
    out = Any[]
    for l in labels
        big = maximum(sizes(l))
        push!(out, Dict("label" => l, "largest_cells" => big, "fp32_largest" => best(l, "fp32", big), "fp64_largest" => best(l, "fp64", big),
                        "fp32_common" => cc === nothing ? nothing : best(l, "fp32", cc), "fp64_common" => cc === nothing ? nothing : best(l, "fp64", cc)))
    end
    Dict("rows" => out, "common_cells" => cc)
end

function gal_counts(d)
    tools = [t["id"] for t in d["tools"]]
    cnt(pred) = Dict(t => Dict(s => count(x -> pred(x) && get(get(x, "status", Dict()), t, "no") == s, d["studies"]) for s in ("ran", "can", "partial", "no")) for t in tools)
    Dict("all" => cnt(x -> true), "em" => cnt(x -> get(x, "em", false)), "n_all" => length(d["studies"]), "n_em" => count(x -> get(x, "em", false), d["studies"]))
end

route!("GET", "/api/gallery", function (q)
    d = gal_data()
    λ = collect(0.40:0.0025:0.75); ex = [gal_bragg_exact(x) for x in λ]
    f = yee_facts()
    d["counts"] = gal_counts(d)
    d["bragg"] = Dict("design" => gal_bragg_design(), "published" => Dict("R550" => 0.9853, "ratio" => 0.9999, "cells" => 5400),
                      "exact" => Dict("lambda" => λ, "R" => first.(ex), "T" => last.(ex)), "runs" => gal_bragg_runs())
    d["perf"] = merge(gal_perf(), Dict("kronos" => f["kronos"], "gb10_tbs" => f["node"]["memory_bandwidth_tbs"]))
    d
end)
warmup!(() -> (gal_bragg_runs(); gal_perf(); nothing))
