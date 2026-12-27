#!/usr/bin/env julia
# Pure-Julia publication-quality multi-panel GDSII layout renderer for the PRAMATRA v2 4x4 Photonic QPU ASIC.
# Reads the binary .gds directly via GDSII.jl and renders full-die + 4 zoomed architectural panels using Plots.jl.
#
# Usage:
#   julia --project=julia/MetaFD pramatra_asic/draw_asic.jl pramatra_asic/out/pramatra_4x4_sin810 pramatra_asic/out/pramatra_asic_layout.png

ENV["GKSwstype"] = "100"
include(joinpath(@__DIR__, "gdsii.jl"))
include(joinpath(@__DIR__, "..", "julia", "MetaFD", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "julia", "MetaFD", "src", "ocs_cad.jl"))
using .GDSII, .OCSCAD, Plots, Printf
gr()

# Layer drawing styles: (layer, dt) => (fillcolor, linecolor, lw, alpha, zorder)
const STYLES = [
    ((Int16(99), Int16(0)),  ("#f8fafc", "#334155", 1.0, 0.40)), # DIE
    ((Int16(68), Int16(0)),  ("#e0f2fe", "#0284c7", 0.5, 0.16)), # DEVREC
    ((Int16(20), Int16(0)),  ("#fef3c7", "#d97706", 0.6, 0.35)), # EO window
    ((Int16(18), Int16(0)),  ("#cbd5e1", "#64748b", 0.4, 0.55)), # Thermal trench
    ((Int16(1),  Int16(20)), ("#bfdbfe", "#3b82f6", 0.4, 0.25)), # Coupler marker
    ((Int16(1),  Int16(30)), ("#a7f3d0", "#059669", 0.5, 0.45)), # 90-deg crossing
    ((Int16(1),  Int16(0)),  ("#1d4ed8", "#1d4ed8", 0.7, 0.95)), # Waveguide core
    ((Int16(5),  Int16(0)),  ("#b45309", "#78350f", 0.8, 0.95)), # Sinai Cu mirror wall
    ((Int16(10), Int16(0)),  ("#dc2626", "#991b1b", 0.7, 0.92)), # TiN heater
    ((Int16(30), Int16(0)),  ("#7c3aed", "#5b21b6", 0.8, 0.88)), # Photodiode
    ((Int16(11), Int16(0)),  ("#0f766e", "#115e59", 0.3, 0.50)), # M1
    ((Int16(13), Int16(0)),  ("#0ea5e9", "#0369a1", 0.3, 0.45)), # M2
    ((Int16(14), Int16(0)),  ("#f59e0b", "#b45309", 0.7, 0.92)), # Bond pads
]

function draw_region(P, xlim::Tuple{Float64,Float64}, ylim::Tuple{Float64,Float64}, title_str::AbstractString; lw_scale::Float64 = 1.0)
    x0, x1 = xlim; y0, y1 = ylim
    plt = plot(; xlims = xlim, ylims = ylim, aspect_ratio = :equal, legend = false,
        title = title_str, titlefontsize = 9, titlelocation = :left,
        xlabel = "x (um)", ylabel = "y (um)", guidefontsize = 8, tickfontsize = 7,
        gridalpha = 0.16, foreground_color_text = "#1e293b", foreground_color_guide = "#1e293b",
        framestyle = :box)
    for (ly, (fc, ec, lw, alpha)) in STYLES
        ps = get(P, ly, GdsPolygon[])
        isempty(ps) && continue
        shapes = Shape[]
        for p in ps
            bx0, by0, bx1, by1 = GDSII.bbox(p.pts)
            (bx1 >= x0 && bx0 <= x1 && by1 >= y0 && by0 <= y1) || continue
            xs = [pt[1] for pt in p.pts]
            ys = [pt[2] for pt in p.pts]
            push!(shapes, Shape(xs, ys))
        end
        if !isempty(shapes)
            plot!(plt, shapes; fillcolor = fc, linecolor = ec, linewidth = lw * lw_scale, fillalpha = alpha, linealpha = alpha, label = "")
        end
    end
    plt
end

function main()
    length(ARGS) >= 2 || error("Usage: julia --project=julia/MetaFD draw_asic.jl <prefix> <out.png>")
    prefix = ARGS[1]; out_png = ARGS[2]
    gds_path = endswith(prefix, ".gds") ? prefix : prefix * ".gds"
    json_path = endswith(prefix, ".gds") ? prefix[1:end-4] * ".json" : prefix * ".json"
    J = OCSCAD.json_parse(read(json_path, String))
    cell = read_gds(gds_path)[1]
    P = Dict{Tuple{Int16,Int16},Vector{GdsPolygon}}()
    for p in cell.polys
        push!(get!(P, (p.layer, p.datatype), GdsPolygon[]), p)
    end

    p_full = draw_region(P, (-80.0, 5080.0), (-80.0, 5080.0),
        @sprintf("(a) 5.0 x 5.0 mm PRAMATRA v2 ASIC (%d nm, %d pads)", Int(J["wavelength_nm"]), Int(J["pads"]));
        lw_scale = 0.65)
    for (x, y, txt) in (
        (2500.0, 4290.0, "Macro 5: 26 mm Loss-Cal Loop (R=45um)"),
        (2500.0, 3570.0, "Macro 4: Push-Pull Read MZI"),
        (2500.0, 3315.0, "Macro 3: True Grice 8-Mode 75% Tile"),
        (2500.0, 2295.0, "Macro 2: FDTD Path-Matched Link Tile"),
        (2500.0, 1795.0, "Macro 1: 4x4 Benes WINC OCS"),
        (880.0,  1050.0, "Zone D: Sinai QRNG"),
        (3150.0, 1050.0, "Zone E: PCM Test Strip"),
    )
        annotate!(p_full, x, y, text(txt, 7, "#0f172a", :center))
    end

    # Zoomed panels (balanced aspect ratios + crisp non-clipped titles):
    p_link = draw_region(P, (1810.0, 1930.0), (2015.0, 2075.0),
        "(b) FDTD Path-Matched Link Core"; lw_scale = 1.1)

    p_grice = draw_region(P, (840.0, 2020.0), (2490.0, 3130.0),
        "(c) Grice 8-Mode Even/Odd Shuffle + H4"; lw_scale = 0.9)

    p_sinai = draw_region(P, (715.0, 855.0), (745.0, 875.0),
        "(d) Sinai Billiard QRNG (a=30, r=22.8 um)"; lw_scale = 1.0)

    p_ocs = draw_region(P, (430.0, 1780.0), (1380.0, 1700.0),
        "(e) 4x4 Benes WINC OCS + 90-deg XING"; lw_scale = 0.85)

    lay = @layout([a{0.46w} grid(2, 2)])
    fig = plot(p_full, p_link, p_grice, p_sinai, p_ocs;
        layout = lay, size = (1720, 1060), dpi = 150,
        left_margin = 5Plots.mm, right_margin = 6Plots.mm, bottom_margin = 5Plots.mm, top_margin = 4Plots.mm)
    mkpath(dirname(abspath(out_png)))
    savefig(fig, out_png)
    println("Wrote $out_png")
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
