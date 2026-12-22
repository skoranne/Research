# OCS CAD: design an optical circuit switch on a projective plane from a JSON specification (src/ocs_cad.jl).
#   julia -t auto --project=. scripts/87_ocs_cad.jl COMMAND [args]
# COMMAND:
#   example [OUTDIR]                     write OUTDIR/spec.json: a 136-port Palomar-class specification whose technology
#                                        numbers come from results/pg_ocs/components.toml when that file exists
#   design  SPEC.json [OUTDIR]           design the switch: OUTDIR/design.json (netlist, routing table, floorplan, loss,
#                                        verdict), report.txt, fabric.svg, fabric.tikz, plane.tikz, il_histogram.dat
#   route   DESIGN.json REQUEST.json [OUT.json]   compile {"connections": [[input, output], ...]} into element programs
#   tex     DESIGN.json LATEXDIR         write the figure inputs of LaTeX/pg_ocs.tex (pgocs_*.tikz, data/pgocs_*.dat)
#   demo                                 example + design + a sample request + route + tex, in results/ocs_cad/palomar136
# OUTDIR defaults to results/ocs_cad/<name>. The JSON formats are described in the header of src/ocs_cad.jl.
using Printf, Statistics, Random, TOML
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
using .PGOCS, .OCSCAD
const ROOT = normpath(joinpath(@__DIR__, ".."))
const COMPF = joinpath(ROOT, "results", "pg_ocs", "components.toml")
outdir(name) = joinpath(ROOT, "results", "ocs_cad", name)

"Specification with the FDTD component numbers of results/pg_ocs (1.2 um layer gap) when they are available."
function example_spec()
    spec = default_spec(136)
    if isfile(COMPF)
        C = TOML.parsefile(COMPF); t = spec["technology"]
        g = findfirst(v -> abs(v - 1.2) < 1e-9, C["x_sin_sin_gaps"])
        x = max(C["x_sin_sin_dB"][g], 1e-4)
        t["il_stage_dB"] = round(max(maximum(C["mzi_il_cross_dB"]), maximum(C["mzi_il_bar_dB"]), 0.15); digits = 4)
        t["il_crossing_hub_dB"] = round(x; digits = 5); t["il_crossing_longhaul_dB"] = round(x; digits = 5)
        t["coupler_reflection_dB"] = round(C["dc_R_dB"]; digits = 1)
    end
    spec
end

function cmd_example(dir)
    mkpath(dir); f = joinpath(dir, "spec.json")
    write(f, json_string(example_spec())); println("wrote ", f); f
end

function report(d)
    io = IOBuffer(); pl = dget(d, "plane"); fa = dget(d, "fabric"); lo = dget(d, "loss"); fp = dget(d, "floorplan"); w = dget(lo, "worst_connection")
    println(io, "design ", dget(d, "name"), ": ", dget(d, "ports"), " x ", dget(d, "ports"), " optical circuit switch on PG(2,", dget(pl, "q"), ")")
    println(io, "  plane: ", dget(pl, "points"), " points and lines, ", dget(pl, "points_per_line"), " points per line, difference set ", dget(pl, "difference_set"))
    println(io, "  fabric: ", dget(fa, "ports_per_point"), " port(s) per point, ", dget(fa, "ports_built"), " ports built (", dget(fa, "spare_ports"),
            " spare), ", dget(fa, "hubs"), " hubs of ", dget(fa, "hub_size"), " x ", dget(fa, "hub_size"), " (", dget(fa, "hub"), "), ",
            dget(dget(fa, "elements"), "total"), " switch elements, ", dget(fa, "longhaul_waveguides"), " long-haul waveguides")
    println(io, @sprintf("  floorplan: %.0f mm^2, %.1f mm square, hub blocks %.1f mm square", dget(fp, "area_mm2"), dget(fp, "side_mm"), dget(fp, "hub_side_mm")))
    println(io, @sprintf("  insertion loss over %d connections: min %.2f, median %.2f, mean %.2f, 95 %% %.2f, max %.2f dB", dget(lo, "connections"),
                         dget(lo, "il_min_dB"), dget(lo, "il_median_dB"), dget(lo, "il_mean_dB"), dget(lo, "il_p95_dB"), dget(lo, "il_max_dB")))
    b = dget(w, "breakdown_dB")
    println(io, @sprintf("  worst connection %d -> %d through hub %d: %d stages %.2f dB, %d crossings %.2f dB, %d transitions %.2f dB, propagation %.2f dB, facets %.2f dB",
                         dget(w, "input"), dget(w, "output"), dget(w, "hub"), dget(w, "stages"), dget(b, "stages"),
                         dget(w, "crossings_hub") + dget(w, "crossings_longhaul"), dget(b, "crossings"), dget(w, "transitions"), dget(b, "transitions"),
                         dget(b, "propagation_switch") + dget(b, "propagation_routing"), dget(b, "facets")))
    rl = dget(d, "return_loss")
    rl === nothing || println(io, @sprintf("  return loss (on-chip couplers): %d couplers at %.1f dB: %.1f dB incoherent, %.1f dB coherent worst case",
                                           dget(rl, "couplers_per_path"), dget(rl, "coupler_reflection_dB"), dget(rl, "incoherent_sum_dB"), dget(rl, "coherent_worst_dB")))
    println(io, "  targets:")
    for t in dget(d, "targets")
        v = dget(t, "value")
        println(io, @sprintf("    %-16s limit %8.2f   value %8s   %s", dget(t, "target"), dget(t, "limit"), v === nothing ? "-" : @sprintf("%.2f", v),
                             dget(t, "met") ? "met" : "NOT met"))
    end
    println(io, "  meets all targets: ", dget(d, "meets_targets"))
    println(io, "  candidates evaluated:")
    println(io, "     q   g   hub    N    H   IL max  IL mean   elements   chip mm")
    for c in dget(d, "candidates")
        println(io, @sprintf("    %2d  %2d   %-4s %4d  %3d   %6.2f   %6.2f   %8d   %7.1f", dget(c, "q"), dget(c, "ports_per_point"), dget(c, "hub"),
                             dget(c, "ports_built"), dget(c, "hub_size"), dget(c, "il_max_dB"), dget(c, "il_mean_dB"), dget(c, "elements"), dget(c, "chip_side_mm")))
    end
    String(take!(io))
end

"Highlighted connection of the pictures: the worst connection of the design."
highlight(d) = (w = dget(dget(d, "loss"), "worst_connection"); (dget(w, "input"), dget(w, "output")))

function write_hist(f, d)
    h = dget(dget(d, "loss"), "histogram"); e = dget(h, "edges_dB"); c = dget(h, "counts")
    open(f, "w") do io
        println(io, "# il_dB(bin centre)  connections   (", dget(d, "name"), ")")
        for j in eachindex(c); @printf(io, "%.4f %d\n", (e[j] + e[j+1]) / 2, c[j]); end
    end
end

function cmd_design(specf, dir = nothing)
    spec = json_parse(read(specf, String))
    dir = dir === nothing ? outdir(get(spec, "name", "ocs")) : dir; mkpath(dir)
    t = @elapsed d = design(spec; log = println)
    F = fabric_of(d)
    write(joinpath(dir, "design.json"), json_string(d))
    write(joinpath(dir, "report.txt"), report(d))
    write(joinpath(dir, "fabric.svg"), fabric_svg(F; highlight = highlight(d)))
    write(joinpath(dir, "fabric.tikz"), fabric_tikz(F; highlight = highlight(d)))
    write(joinpath(dir, "plane.tikz"), plane_tikz(F.P))
    write_hist(joinpath(dir, "il_histogram.dat"), d)
    print(report(d)); @printf("[designed in %.1f s; files in %s]\n", t, dir)
    joinpath(dir, "design.json")
end

function cmd_route(designf, reqf, outf = nothing)
    d = json_parse(read(designf, String)); req = json_parse(read(reqf, String))
    pr = route_request(d, req)
    outf = outf === nothing ? joinpath(dirname(reqf), "program.json") : outf
    write(outf, json_string(pr))
    println("compiled ", length(dget(pr, "connections")), " connections, verified: ", dget(pr, "verified"), ", hubs in use: ", dget(pr, "hubs_in_use"),
            "; wrote ", outf)
    outf
end

"Figure inputs of LaTeX/pg_ocs.tex."
function cmd_tex(designf, texdir)
    d = json_parse(read(designf, String)); F = fabric_of(d); mkpath(joinpath(texdir, "data"))
    write(joinpath(texdir, "pgocs_fabric.tikz"), fabric_tikz(F; highlight = highlight(d), height = 10.5, width = 11.0))
    write(joinpath(texdir, "pgocs_plane.tikz"), plane_tikz(F.P; lines = (0, 1), radius = 2.6))
    write(joinpath(texdir, "pgocs_fano.tikz"), plane_tikz(Plane(2); lines = (0, 1, 2), radius = 1.5))
    write_hist(joinpath(texdir, "data", "pgocs_hist.dat"), d)
    if isfile(COMPF)
        C = TOML.parsefile(COMPF)
        open(joinpath(texdir, "data", "pgocs_gap.dat"), "w") do io
            println(io, "# gap_um  loss_dB: SiN over SiN, SiN over Si   (results/pg_ocs/interlayer.txt, worst CWDM4 wavelength)")
            for (j, g) in enumerate(C["x_sin_sin_gaps"]); @printf(io, "%.2f %.6f %.6f\n", g, C["x_sin_sin_dB"][j], max(C["x_sin_si_dB"][j], 1e-5)); end
        end
        open(joinpath(texdir, "data", "pgocs_dc.dat"), "w") do io
            println(io, "# lambda_um  kappa  IL_cross_dB  IL_bar_dB   (results/pg_ocs/dc.txt)")
            for (j, l) in enumerate((1.271, 1.291, 1.311, 1.331)); @printf(io, "%.3f %.4f %.4f %.4f\n", l, C["dc_kappa"][j], C["mzi_il_cross_dB"][j], C["mzi_il_bar_dB"][j]); end
        end
    end
    println("wrote figure inputs in ", texdir)
end

function cmd_demo()
    dir = outdir("palomar136")
    df = cmd_design(cmd_example(dir), dir)
    d = json_parse(read(df, String)); used = dget(d, "used_ports")
    rng = MersenneTwister(2208); ins = shuffle(rng, Int.(dget(used, "inputs")))[1:8]; outs = shuffle(rng, Int.(dget(used, "outputs")))[1:8]
    reqf = joinpath(dir, "request.json")
    write(reqf, json_string(Dict{String,Any}("format" => REQUEST_FORMAT, "connections" => [[a, b] for (a, b) in zip(ins, outs)])))
    cmd_route(df, reqf)
    cmd_tex(df, normpath(joinpath(ROOT, "..", "..", "LaTeX")))
end

if abspath(PROGRAM_FILE) == @__FILE__
    c = isempty(ARGS) ? "demo" : ARGS[1]; a = ARGS[2:end]
    c == "example" ? cmd_example(isempty(a) ? outdir("palomar136") : a[1]) :
    c == "design" ? cmd_design(a...) :
    c == "route" ? cmd_route(a...) :
    c == "tex" ? cmd_tex(a...) :
    c == "demo" ? cmd_demo() : error("unknown command $c; see the header of this script")
end
