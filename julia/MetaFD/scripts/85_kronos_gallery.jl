# Studies of the Kronos gallery (kronosai.co/gallery) on the MetaFD solvers; src/gallery.jl has the models.
#   julia --project=. scripts/85_kronos_gallery.jl [bragg|all]
# Sections:
#   bragg   Bragg Mirror Reflectance: ZnS/MgF2 x 5 quarter-wave stack on glass, 400-750 nm.
#           Writes results/gallery/bragg.txt, bragg.png and one bragg_metafd_*.csv spectrum per FDTD run.
ENV["GKSwstype"] = "100"
using MetaFD, Printf, Plots
include(joinpath(@__DIR__, "..", "src", "gallery.jl"))
using .KronosGallery

const OUT = mkpath(joinpath(@__DIR__, "..", "results", "gallery"))
section(name) = isempty(ARGS) || "all" in ARGS || name in ARGS

if section("bragg")
    io = open(joinpath(OUT, "bragg.txt"), "w")
    out(s = "") = (println(s); println(io, s))
    d = bragg_design()
    out("Bragg Mirror Reflectance (gallery.kronosai.co/s/bragg-mirror-reflectance-q2lfh)")
    out("air | (ZnS 2.32 / MgF2 1.38) x 5, quarter-wave at 550 nm | glass 1.5, normal incidence, lossless")
    out()
    out("quantity                     MetaFD        Kronos gallery")
    out(@sprintf("ZnS thickness (nm)           %-12.2f  59.27", 1e3d.dH))
    out(@sprintf("MgF2 thickness (nm)          %-12.2f  99.64", 1e3d.dL))
    out(@sprintf("coating (nm)                 %-12.1f  794.5", 1e3d.total))
    out(@sprintf("R(550 nm), admittance (%%)    %-12.4f  98.53", 100d.R0))
    out()
    out("1D FDTD (NLMaxwell1D, CPML, broadband pulse, R and T by running Fourier sums at 71 wavelengths, 400-750 nm)")
    out("  h (nm)  scheme    permittivity  cells  steps   R(550) %   R/R_exact  max|R-R_tmm|  max|R+T-1|  time (s)")
    best = Ref{Any}(nothing)
    for (h, s, sub) in ((0.004, :compact4, true), (0.002, :compact4, true), (0.001, :compact4, true), (0.002, :yee2, true),
                        (0.001, :yee2, true), (0.002, :compact4, false), (0.002, :yee2, false))
        t = @elapsed r = bragg_fdtd(h = h, scheme = s, subcell = sub)
        i0 = argmin(abs.(r.λ .- 0.55))
        out(@sprintf("  %-6.0f  %-8s  %-12s  %5d  %6d  %9.4f   %.5f    %.2e      %.2e    %.1f", 1e3h, s, sub ? "cell mean" : "staircase",
                     r.cells, r.steps, 100r.R[i0], r.R[i0] / d.R0, maximum(abs.(r.R .- r.Rtmm)), maximum(abs.(r.R .+ r.T .- 1)), t))
        h == 0.002 && s === :compact4 && sub && (best[] = r)
        # the spectrum in the format of the reference runs (meep/, khronos/, palace/), read by the Studio gallery page
        open(joinpath(OUT, @sprintf("bragg_metafd_%s_h%gnm_%s.csv", s, 1e3h, sub ? "cellmean" : "staircase")), "w") do f
            println(f, "lambda,R,T,R_exact,T_exact")
            for k in eachindex(r.λ)
                @printf(f, "%.6f,%.12g,%.12g,%.12g,%.12g\n", r.λ[k], r.R[k], r.T[k], r.Rtmm[k], r.Ttmm[k])
            end
        end
    end
    out()
    out("Independent runs of the same stack with other solvers (scripts and CSVs in meep/, khronos/, palace/)")
    out("  solver       run            R(550) %   R/R_exact  max|R-R_tmm|  max|R+T-1|")
    for (tool, lab) in (("meep", "MEEP 1.36"), ("khronos", "Khronos.jl"), ("palace", "PALACE 0.14"))
        dir = joinpath(@__DIR__, "..", tool)
        isdir(dir) || continue
        for fn in sort(filter(x -> startswith(x, "bragg_$(tool)_") && endswith(x, ".csv"), readdir(dir)); by = x -> (length(x), x))
            m = [parse.(Float64, split(l, ",")) for l in readlines(joinpath(dir, fn))[2:end] if !isempty(strip(l))]
            isempty(m) && continue
            i0 = argmin([abs(r[1] - 0.55) for r in m])
            out(@sprintf("  %-11s  %-13s  %9.4f   %.5f    %.2e      %.2e", lab, replace(fn, "bragg_$(tool)_" => "", ".csv" => ""), 100m[i0][2],
                         m[i0][2] / d.R0, maximum(abs(r[2] - r[4]) for r in m), maximum(abs(r[2] + r[3] - 1) for r in m)))
        end
    end
    out()
    out("Kronos reports a numerical-to-analytic ratio of 0.9999 on an estimated 5,400 cells.")
    close(io)
    best = best[]
    plot(1e3 .* best.λ, 100 .* best.Rtmm; label = "transfer matrix (exact)", lw = 2, xlabel = "wavelength (nm)", ylabel = "reflectance (%)",
         title = "Five ZnS/MgF2 pairs on glass, normal incidence", legend = :bottom)
    scatter!(1e3 .* best.λ, 100 .* best.R; label = "MetaFD FDTD, compact4, h = 2 nm", ms = 3)
    savefig(joinpath(OUT, "bragg.png"))
end
