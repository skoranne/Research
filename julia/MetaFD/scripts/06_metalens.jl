# Surrogate-based metalens design + full-wave GPU FDTD verification.
#   julia --project=. scripts/06_metalens.jl
ENV["GKSwstype"] = "100"
using MetaFD, CUDA, KernelAbstractions, Flux, JLD2, Printf, Plots, DelimitedFiles, Statistics
const OUT = joinpath(@__DIR__, "..", "results", "metalens"); mkpath(OUT)
log = open(joinpath(OUT, "summary.txt"), "w")
say(a...) = (s = string(a...); println(s); println(log, s); flush(log))
JLD2.@load joinpath(@__DIR__, "..", "results", "surrogate", "surrogate.jld2") model lo hi
sur(w, H, λ) = (y = model(Float32.(2 .* ([w, H, λ] .- lo) ./ (hi .- lo) .- 1)); complex(Float64(y[1]), Float64(y[2])))
λ0 = 0.6; P = 0.3
# ---- choose the height: >= 2 pi phase coverage with the best worst-case transmission
wgrid = range(0.05, 0.26; length = 300)
best = (0.0, 0.0, 0.0)
for H in 0.40:0.01:0.90
    t = sur.(wgrid, H, λ0)
    ph = unwrap = angle.(t)
    for i in 2:length(ph); while ph[i] - ph[i-1] > π; ph[i] -= 2π; end; while ph[i] - ph[i-1] < -π; ph[i] += 2π; end; end
    cov = maximum(ph) - minimum(ph)
    q = quantile(abs.(t), 0.1)
    if cov >= 2π && q > best[3]; global best = (H, cov, q); end
end
H = best[1]
say(@sprintf("design height H = %.2f um (phase coverage %.2f rad, 10%%-quantile |t| = %.3f) at lambda = %.2f um", best...,  λ0))
tlib = sur.(wgrid, H, λ0)
function design(D, f)
    M = round(Int, D / P); xs = [(-D / 2 + (m - 0.5) * P) for m in 1:M]
    ws = [wgrid[argmax(real.(tlib .* cis(-lens_phase(x, f, λ0))))] for x in xs]
    ws, xs
end
be = CUDA.functional() ? CUDABackend() : CPU()
for (D, f, zair, tag) in ((20.0, 10.0, 14.0, "D20"), (60.0, 30.0, 36.0, "D60"))
    ws, xs = design(D, f)
    writedlm(joinpath(OUT, "widths_$(tag).csv"), [xs ws], ',')
    Ly = LensLayout(H = H, z_air = zair, res = 60)
    rref = run_lens(be, Float32, Ly, zeros(length(ws)), λ0)
    r = run_lens(be, Float32, Ly, ws, λ0)
    m = focal_metrics(r, rref, Ly, λ0, f)
    say(@sprintf("\n[%s] D=%.0f um f=%.0f um NA=%.3f, %d pillars, grid %dx%d (%.1f Mcells), %d steps, GPU %.1f s (%.0f Mcell-upd/s)",
                 tag, D, f, m.NA, length(ws), r.g.nx, r.g.ny, r.cells / 1e6, r.nsteps, r.elapsed, r.cells * r.nsteps / r.elapsed / 1e6))
    say(@sprintf("   focal distance %.3f um (design %.1f), FWHM %.3f um (diffraction limit 0.886*lambda/2NA = %.3f), Strehl-like FWHM ratio %.2f",
                 m.focal_distance, f, m.fwhm, m.fwhm_dl, m.fwhm / m.fwhm_dl))
    say(@sprintf("   focusing efficiency (power in 3xFWHM / incident through aperture) %.1f%%, total transmission %.1f%%",
                 100m.eff_focus, 100m.transmission))
    if tag == "D20"   # like-for-like with meep/lens_meep.py, which illuminates the full width
        rrf = run_lens(be, Float32, Ly, zeros(length(ws)), λ0; aperture_source = false)
        rf = run_lens(be, Float32, Ly, ws, λ0; aperture_source = false)
        mf = focal_metrics(rf, rrf, Ly, λ0, f)
        say(@sprintf("   full-width illumination (as in the MEEP check): focal distance %.3f um, FWHM %.3f um, eff(3xFWHM / aperture) %.1f%% (includes margin background)",
                     mf.focal_distance, mf.fwhm, 100mf.eff_focus))
    end
    # surrogate + angular-spectrum prediction (local periodic approximation)
    h = r.g.h; xg = r.g.xs .- r.g.x0
    # aperture-limited illumination: zero field outside the lens (matches run_lens(aperture_source=true))
    u = [abs(x) <= D / 2 ? sur(ws[clamp(floor(Int, (x + D / 2) / P) + 1, 1, length(ws))], H, λ0) : 0.0 + 0im for x in xg]
    zf = (m.jf - 1) * h - (r.g.y0 + H)
    upred = angular_spectrum(u, h, zf, λ0)
    Ipred = abs2.(upred); Ifd = m.Iline
    sel = abs.(xg) .<= 3
    corr = cor(Ipred[sel] ./ maximum(Ipred[sel]), Ifd[sel] ./ maximum(Ifd[sel]))
    say(@sprintf("   surrogate+angular-spectrum focal-line profile vs FDTD: correlation %.3f", corr))
    zs = range(1.0, 1.6f; length = 300)
    Ia_pred = [abs2(angular_spectrum(u, h, z, λ0)[m.i0]) for z in zs[1:3:end]]
    say(@sprintf("   predicted focal distance (surrogate+AS) %.3f um", zs[1:3:end][argmax(Ia_pred)]))
    # plots
    jlo = round(Int, (r.g.y0 - 0.5) / h); I = abs2.(r.Ez[:, jlo:end])
    p1 = heatmap(xg, ((jlo:r.g.ny) .- 1) .* h .- (r.g.y0 + H), permutedims(I); xlabel = "x (um)", ylabel = "y above pillars (um)",
                 title = "|Ez|^2, $tag", c = :inferno, aspect_ratio = :equal, clims = (0, quantile(vec(I), 0.999)))
    p2 = plot(xg[sel], Ifd[sel] ./ maximum(Ifd[sel]); lw = 2, label = "FDTD", xlabel = "x (um)", title = "focal line")
    plot!(p2, xg[sel], Ipred[sel] ./ maximum(Ipred[sel]); ls = :dash, lw = 2, label = "surrogate + angular spectrum")
    p3 = bar(xs, ws; xlabel = "x (um)", ylabel = "w (um)", label = "", title = "ridge widths (H=$(H))")
    savefig(plot(p1, plot(p2, p3; layout = (2, 1)); layout = (1, 2), size = (1500, 650)), joinpath(OUT, "lens_$(tag).png"))
end
close(log)
