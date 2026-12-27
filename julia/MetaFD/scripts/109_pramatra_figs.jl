# Figure for the paper and page: FDTD |Hz| of the link tile (light into each guide) and of the GHZ tile with read tiles, convergence of the link tile over three grids, Shor kept fraction against loss, and the 4x4 ladder.
#   julia --project=. scripts/109_pramatra_figs.jl        -> results/pramatra/pramatra_fdtd.png (needs field_*.bin from scripts/103_tiles2.jl fields, shor.json, qpu44.json)
ENV["GKSwstype"] = "100"; using Plots, Printf; include(joinpath(@__DIR__, "..", "src", "pgocs.jl")); include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
const PRA = joinpath(@__DIR__, "..", "results", "pramatra")
fieldmap(name) = (io = open(joinpath(PRA, name)); d = read!(io, zeros(Int32, 2)); F = read!(io, zeros(UInt8, d...)) ./ 255; close(io); size(F, 1) > size(F, 2) ? permutedims(F) : F)
gr(); ink = "#52514e"; fr = (; titlefontsize = 9, guidefontsize = 8, tickfontsize = 7, foreground_color_text = ink, foreground_color_guide = ink, titlelocation = :left, grid = false)
cm = cgrad(["#fcfcfb", "#86b6ef", "#256abf", "#0d366b"])
P = [heatmap(fieldmap("field_link_$g.bin"); c = cm, clims = (0, 1), colorbar = false, yflip = true, ticks = false, title = "link tile, light into guide $g (2D FDTD, |H|)", fr...) for g in 1:4]
push!(P, heatmap(fieldmap("field_ghz.bin"); c = cm, clims = (0, 1), colorbar = false, yflip = true, ticks = false, title = "GHZ tile and read couplers, light into one guide", fr...))
J = OCSCAD.json_parse(read(joinpath(PRA, "qpu44.json"), String)); hs = [0.032, 0.02, 0.016]
c = plot(hs, [J["link_$(h)_2"][1] for h in hs]; m = :circle, ms = 6, msw = 0, c = "#2a78d6", lw = 2, yscale = :log10, xflip = true, label = "1.310 um", xlabel = "grid step h (um)", ylabel = "link infidelity", title = "link tile on three grids, trim solved", legend = :right, fr...)
plot!(c, hs, [J["link_$(h)_1"][1] for h in hs]; m = :circle, ms = 6, msw = 0, c = "#e0702a", lw = 2, label = "1.308 um")
S = OCSCAD.json_parse(read(joinpath(PRA, "shor.json"), String)); s = plot(; xlabel = "photon loss", ylabel = "runs kept", yscale = :log10, title = "Shor, guarded leaves: runs kept against loss", legend = :topright, fr...)
for (f, nm, col) in (("shor15.qasm", "15, a = 7", "#2a78d6"), ("shor21.qasm", "21, a = 4", "#e0702a"))
    x = [r for r in S if r["file"] == f && startswith(r["case"], "FDTD") && occursin("0.0025", r["case"]) && r["kept"] > 0]; isempty(x) && continue
    plot!(s, [parse(Float64, match(r"loss +([\d.]+)", r["case"])[1]) / 100 for r in x], [r["kept"] / r["runs"] for r in x]; m = :circle, ms = 6, msw = 0, c = col, lw = 2, label = nm)
end
savefig(plot(P..., c, s; layout = @layout([a b; c d; e{0.3h}; f g]), size = (1300, 1250), dpi = 120, left_margin = 5Plots.mm, bottom_margin = 5Plots.mm), joinpath(PRA, "pramatra_fdtd.png")); println("pramatra_fdtd.png")
