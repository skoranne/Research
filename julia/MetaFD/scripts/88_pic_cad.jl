# Photonic studies of the Kronos gallery (kronosai.co/gallery) with the PIC component CAD of src/pic_cad.jl.
#   julia -t auto --project=. scripts/88_pic_cad.jl SECTION [h_um ...]
# SECTION (each writes results/pic_cad/<section>.txt and a PNG):
#   yjunction   Silicon Y Junction Splitter: arm and excess loss, 1500-1600 nm (published, 3D: 3.14 / 3.164 dB, 0.1413 dB)
#   mmi         SOI Multimode Interference Splitter: excess loss against box length (published, 3D: 7.3 um, 0.6333 dB)
#   crossing    O-Band Cosine Waveguide Crossing: through loss and crosstalk, 1260-1360 nm (published, 3D: 0.6304 dB)
#   ring        Heated Silicon Ring Tuning: resonance shift under a 1500 W/m heater (published, planar: 7.614 nm, 89.6 K)
#   summary     concatenate the section files into summary.txt
# The first three are solved in the chip plane with the effective index of the silicon slab (see src/pic_cad.jl): the
# published values are 3D and include out-of-plane scattering, which this model leaves out. The ring study is planar
# in the gallery as well. Grid sizes after the section name override the defaults (first = coarse, last = fine).
# CPU only; the fine grids take 10 to 40 minutes each on 16 threads.
ENV["GKSwstype"] = "100"
using MetaFD, KernelAbstractions, LinearAlgebra, Printf, Plots
include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))
include(joinpath(@__DIR__, "..", "src", "pic2d.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_cad.jl"))

const OUT = mkpath(joinpath(@__DIR__, "..", "results", "pic_cad"))
const SEC = isempty(ARGS) ? "summary" : ARGS[1]
const HS = [parse(Float64, a) for a in ARGS[2:end]]
grids(default) = isempty(HS) ? default : HS
function writer(name)
    io = open(joinpath(OUT, name * ".txt"), "w")
    (s = "") -> (println(s); println(io, s); flush(io)), io
end

if SEC == "yjunction"
    out, io = writer("yjunction")
    out("Silicon Y Junction Splitter (gallery.kronosai.co/s/silicon-y-junction-splitter-n45w4)")
    out("220 nm Si in SiO2, 13-width spline junction of Zhang et al. 2013 over 2 um, 0.5 um guides, 0.2 um gap, quasi-TE")
    out(@sprintf("top-view effective-index model: core index %.4f (TE0 slab mode at 1550 nm), cladding %.3f; arms 2.4 um apart after 8 um S-bends", pcad_core(), PCAD_N_SIO2_1550))
    out("published (3D FDTD): arm losses 3.14 and 3.164 dB at 1550 nm, excess loss 0.1413 dB, 3.136-3.201 dB over 1500-1600 nm")
    out()
    local last = nothing
    for h in grids([0.04, 0.02])
        t = @elapsed r = pcad_yjunction(h = h)
        i0 = argmin(abs.(r.lams .- 1.55))
        out(@sprintf("h = %g nm (%d x %d cells, %.0f s): at 1550 nm arm losses %.4f / %.4f dB, excess %.4f dB, imbalance %.1e dB, reflection %.1e, residual %.0e",
                     1e3h, r.sim.nx, r.sim.ny, t, r.arm1_dB[i0], r.arm2_dB[i0], r.excess_dB[i0], r.imbalance_dB[i0], r.R[i0], r.residual))
        last = r
    end
    out()
    out("finest grid, across the band:")
    out("  lambda (nm)  arm loss (dB)  excess loss (dB)  reflection")
    for (k, l) in enumerate(last.lams)
        out(@sprintf("  %-11.0f  %-13.4f  %-16.4f  %.2e", 1e3l, last.arm1_dB[k], last.excess_dB[k], last.R[k]))
    end
    out(@sprintf("  arm loss spans %.3f to %.3f dB (published 3.136 to 3.201 dB); lossless limit 3.0103 dB", extrema(last.arm1_dB)...))
    close(io)
    plot(1e3 .* last.lams, last.arm1_dB; marker = :circle, label = "arm loss, 2D effective index", xlabel = "wavelength (nm)", ylabel = "dB", title = "Y junction")
    hline!([3.0103]; ls = :dash, label = "lossless 3.01 dB"); scatter!([1550], [3.14]; label = "published 3D, 1550 nm")
    savefig(joinpath(OUT, "yjunction.png"))

elseif SEC == "mmi"
    out, io = writer("mmi")
    out("SOI Multimode Interference Splitter (gallery.kronosai.co/s/soi-multimode-interference-splitter-f6zhf)")
    out("220 nm Si in SiO2, box 3.0 um wide, 0.5 um guides, outputs at +-0.75 um, abrupt junctions, 1550 nm, quasi-TE")
    out(@sprintf("top-view effective-index model: core index %.4f; two-image estimate 3 L_pi / 8 = %.2f um (published estimate 8.56 um)", pcad_core(), pcad_mmi_estimate(3.0)))
    out("published (3D FDTD): best sampled length 7.3 um, excess loss 0.6333 dB, imbalance 0.017 dB")
    out()
    hs = grids([0.04, 0.02])
    sweep = pcad_mmi(collect(6.3:0.2:9.1); h = hs[1], Tmult = 4.0)
    out(@sprintf("length sweep at h = %g nm (%d lengths in one batch, residual %.0e):", 1e3hs[1], length(sweep.Ls), sweep.residual))
    out("  L (um)  excess loss (dB)  imbalance (dB)  reflection")
    for (k, L) in enumerate(sweep.Ls)
        out(@sprintf("  %-6.1f  %-16.4f  %-14.1e  %.2e%s", L, sweep.excess_dB[1, k], sweep.imbalance_dB[1, k], sweep.R[1, k], k == sweep.best ? "   <- best" : ""))
    end
    Lb = sweep.Ls[sweep.best]; coarse = sweep
    if length(hs) > 1
        fine = pcad_mmi(collect(Lb-0.2:0.2:Lb+0.2); h = hs[end], Tmult = 4.0)
        out()
        out(@sprintf("around the best length at h = %g nm (residual %.0e):", 1e3hs[end], fine.residual))
        for (k, L) in enumerate(fine.Ls)
            out(@sprintf("  %-6.1f  %-16.4f  %-14.1e  %.2e%s", L, fine.excess_dB[1, k], fine.imbalance_dB[1, k], fine.R[1, k], k == fine.best ? "   <- best" : ""))
        end
        out(@sprintf("best length %.1f um with %.4f dB excess loss; at the published length 7.3 um: %.4f dB (coarse sweep)",
                     fine.Ls[fine.best], fine.excess_dB[1, fine.best], coarse.excess_dB[1, argmin(abs.(coarse.Ls .- 7.3))]))
    end
    out("the loss alternates between neighbouring lengths: in this lossless planar model the end walls of the box reflect the light the outputs do not collect, which gives fringes of period lambda / (2 n) = 0.27 um that a 0.2 um step undersamples (the runs are converged in time: see the residuals)")
    close(io)
    plot(coarse.Ls, coarse.excess_dB[1, :]; marker = :circle, label = "2D effective index", xlabel = "box length (um)", ylabel = "excess loss (dB)", title = "1 x 2 MMI, 1550 nm")
    scatter!([7.3], [0.6333]; label = "published 3D"); savefig(joinpath(OUT, "mmi.png"))

elseif SEC == "crossing"
    out, io = writer("crossing")
    out("O-Band Cosine Waveguide Crossing (gallery.kronosai.co/s/o-band-cosine-waveguide-crossing-o52hz)")
    out("161 nm Si in SiO2, arms w(s) = 0.35 + 0.75 (1 - cos(pi s / 5.3)) / 2 um into a 1.1 um centre square, box +-7.8 um, quasi-TE")
    out("published (3D FDTD, stated as not grid-converged): through loss 0.6304 dB at 1310 nm, 0.6304-0.7241 dB over 1260-1360 nm")
    out()
    local last = nothing
    for h in grids([0.04, 0.02])
        t = @elapsed r = pcad_crossing(h = h)
        i0 = argmin(abs.(r.lams .- 1.31))
        out(@sprintf("h = %g nm (%d^2 cells, %.0f s, core index %.4f): at 1310 nm through loss %.4f dB, side arm %.1f dB, reflection %.1e, residual %.0e",
                     1e3h, r.sim.nx, t, r.n_core, r.loss_dB[i0], r.xtalk_dB[i0], r.R[i0], r.residual))
        last = r
    end
    out()
    out("finest grid, across the band:")
    out("  lambda (nm)  through loss (dB)  side arm (dB)  reflection")
    for (k, l) in enumerate(last.lams)
        out(@sprintf("  %-11.0f  %-17.4f  %-13.1f  %.2e", 1e3l, last.loss_dB[k], last.xtalk_dB[k], last.R[k]))
    end
    close(io)
    plot(1e3 .* last.lams, last.loss_dB; marker = :circle, label = "2D effective index", xlabel = "wavelength (nm)", ylabel = "through loss (dB)", title = "cosine crossing")
    scatter!([1310], [0.6304]; label = "published 3D"); savefig(joinpath(OUT, "crossing.png"))

elseif SEC == "ring"
    out, io = writer("ring")
    out("Heated Silicon Ring Tuning (gallery.kronosai.co/s/heated-silicon-ring-tuning-thib3)")
    out("planar ring, centre-line radius 2 um, 450 nm guides, 80 nm bus gap, bulk Si 3.478 in SiO2 1.444, heater 1500 W/m, 300 K held 2 um outside the optical grid")
    out("published (planar FDTD + thermal FEM): resonance 1555 -> 1563 nm, shift 7.614 nm, mean ring rise 89.6 K (0.0850 nm/K); first-order estimate 7.14 nm, ratio 1.066")
    out("assumed here (not given on the gallery page): the heater is a titanium disc of radius 1.0 um at the ring centre; dn/dT 1.8e-4 (Si), 1.0e-5 (SiO2); k 148, 1.38, 21.9 W/(m K)")
    out()
    local last = nothing
    for h in grids([0.04, 0.03])
        t = @elapsed r = pcad_ring(h = h)
        out(@sprintf("h = %g nm (%d x %d cells, %.0f s, field residual %.0e, heat solve %d iterations to %.0e):", 1e3h, r.sim.nx, r.sim.ny, t, r.residual, r.cg[1], r.cg[2]))
        out(@sprintf("  cold resonances (nm): %s", join([@sprintf("%.2f", 1e3x) for x in r.resonances[1]], ", ")))
        out(@sprintf("  resonance nearest 1555 nm: cold %.3f nm, heated %.3f nm, shift %.3f nm", 1e3r.lam_cold, 1e3r.lam_hot, r.shift_nm))
        out(@sprintf("  ring temperature rise: mean %.2f K, largest %.2f K", r.dT_mean, r.dT_max))
        out(@sprintf("  tuning %.4f nm/K (published 0.0850 nm/K); first-order estimate %.3f nm with n_g = %.3f: solved / estimated = %.3f (published 1.066)",
                     r.shift_nm / r.dT_mean, r.estimate_nm, r.n_g, r.shift_nm / r.estimate_nm))
        last = r
    end
    close(io)
    plot(1e3 .* last.lams, last.T[:, 1]; label = "cold", xlabel = "wavelength (nm)", ylabel = "through transmission", title = "ring, 1500 W/m heater")
    plot!(1e3 .* last.lams, last.T[:, 2]; label = "heated"); savefig(joinpath(OUT, "ring.png"))
    heatmap(permutedims(last.Tmap); aspect_ratio = 1, title = "temperature rise (K)", c = :inferno); savefig(joinpath(OUT, "ring_temperature.png"))

elseif SEC == "summary"
    open(joinpath(OUT, "summary.txt"), "w") do io
        for s in ("yjunction", "mmi", "crossing", "ring")
            f = joinpath(OUT, s * ".txt")
            isfile(f) && (print(io, read(f, String)); println(io))
        end
    end
    print(read(joinpath(OUT, "summary.txt"), String))
else
    error("unknown section $(SEC)")
end
