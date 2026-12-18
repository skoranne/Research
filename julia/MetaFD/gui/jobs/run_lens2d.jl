# Runner for solver `metafd_lens2d`: 2D metalens FDTD of src/metalens.jl (`run_lens` + `focal_metrics`), the setup of
# scripts/06_metalens.jl: ridges of widths pattern.lens.widths_um on the pitch pattern.period_um[1], height = thickness of
# the patterned layer, constant indices at the run wavelength, CW plane wave from the substrate (aperture-limited), CPML.
#   julia --project=julia/MetaFD gui/jobs/run_lens2d.jl job.json result.json
# params: res (pixels / µm), z_air (µm above the ridges, 0 = auto), cpu (force CPU), lambda_um (override)
# lens.harmonic = "SH": the widths are a phase map at λ0/2, so the linear lens is run at λ0/2 (SH focusing only; the χ2
# generation itself is not part of this 2D linear model).
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
job, out = load_job()
ensure_threads!()
using MetaFD, KernelAbstractions
using CUDA
include(joinpath(@__DIR__, "lib", "structure_rcwa.jl"))
using .StructureRCWA

run_job(job, out) do R
    s = job["structure"]
    p = s["pattern"]
    string(get(p, "type", "")) == "metalens" || error("metafd_lens2d: pattern.type must be metalens")
    lens = get(p, "lens", Dict{String,Any}())
    ws = Float64.(collect(get(lens, "widths_um", Any[])))
    isempty(ws) && error("pattern.lens.widths_um is empty: lay out the lens on the Metalens page first")
    Pp = Float64(p["period_um"][1])
    D = length(ws) * Pp
    fL = Float64(get(lens, "f_um", 10.0))
    λ0 = Float64(s["source"]["lambda_um"])
    harm = string(get(lens, "harmonic", "FF"))
    λ = param(job, "lambda_um", harm == "SH" ? λ0 / 2 : λ0)
    harm == "SH" && note!(R, @sprintf("lens.harmonic = SH: linear lens run at λ0/2 = %.4f µm (SH focusing; χ2 generation not modelled in 2D)", λ))
    L1 = s["layers"][something(findfirst(L -> Bool(get(L, "patterned", false)), s["layers"]), 1)]
    H = Float64(L1["thickness_um"])
    pol = string(get(s["source"], "pol", "y")); ax = pol in ("x", "s") ? 1 : 2
    ax == 1 && warn!(R, "2D lens FDTD is Ez (E along the ridges = lab y); x-pol requested, running y-pol")
    npil = real(sqrt(material_eps(get(L1, "material", "TiO2"), s)(λ)[2]))
    nsub = real(sqrt(material_eps(get(s, "substrate", "SiO2"), s)(λ)[2]))
    string(get(s, "superstrate", "air")) == "air" || warn!(R, "superstrate treated as air")
    res = param(job, "res", 60)
    zair = param(job, "z_air", 0.0); zair = zair > 0 ? zair : max(1.4fL, fL + 4.0)
    Ly = MetaFD.LensLayout(P = Pp, res = res, n_sub = nsub, n_pil = npil, H = H, z_air = zair)
    use_gpu = CUDA.functional() && !param(job, "cpu", false)
    be = use_gpu ? CUDABackend() : CPU()
    T = use_gpu ? Float32 : Float64
    g = MetaFD.lens_geometry(Ly, ws)
    progress(@sprintf("metafd_lens2d: D = %.1f µm (%d ridges, pitch %.3f), f = %.1f, H = %.3f, n = %.3f on %.3f, λ = %.4f, grid %d × %d (%.1f Mcells), %s",
                      D, length(ws), Pp, fL, H, npil, nsub, λ, g.nx, g.ny, g.nx * g.ny / 1e6, use_gpu ? "GPU" : "CPU"))
    g.nx * g.ny > 2^24 && error("grid too large ($(g.nx) × $(g.ny)); lower res or D")
    rref = MetaFD.run_lens(be, T, Ly, zeros(length(ws)), λ)
    progress(@sprintf("reference run (bare substrate): %.1f s", rref.elapsed))
    r = MetaFD.run_lens(be, T, Ly, ws, λ)
    progress(@sprintf("lens run: %.1f s, %d steps", r.elapsed, r.nsteps))
    m = MetaFD.focal_metrics(r, rref, Ly, λ, fL)
    M_ = R["metrics"]
    M_["focal_um"] = m.focal_distance; M_["fwhm_um"] = m.fwhm; M_["eff_focus"] = m.eff_focus; M_["T"] = m.transmission
    M_["NA"] = m.NA; M_["fwhm_dl_um"] = m.fwhm_dl; M_["fwhm_ratio"] = m.fwhm / m.fwhm_dl; M_["lambda_run_um"] = λ
    h = g.h; xs = collect(g.xs .- g.x0)
    sel = findall(x -> abs(x) <= min(D / 2, 6.0), xs)
    Il = m.Iline[sel]; Il = Il ./ maximum(Il)
    R["spectra"] = Dict("x" => xs[sel], "xlabel" => "x (µm), focal line", "series" => Dict("I_focal" => Il))
    jtop = round(Int, (g.y0 + H) / h) + 1
    I = abs2.(r.Ez[:, jtop:end])
    d, mx, my = field_map(I; nmax = 240)
    R["fields"] = Dict("I_lens" => Dict("nx" => mx, "ny" => my, "x" => [xs[1], xs[end]], "y" => [0.0, (size(I, 2) - 1) * h],
                                        "data" => d, "label" => "|Ez|² above the ridges", "xlabel" => "x (µm)", "ylabel" => "y above lens (µm)"))
    R["axial"] = Dict("y" => collect(((jtop:g.ny) .- jtop) .* h), "I" => m.I_axis[jtop:end] ./ maximum(m.I_axis[jtop:end]))
    note!(R, @sprintf("2D compact-4 FDTD (%s, %s), res %d px/µm, aperture-limited CW source; focal distance from the ridge tops", use_gpu ? "GPU" : "CPU", T, res))
    progress(@sprintf("focal %.3f µm (design %.1f), FWHM %.3f µm (DL %.3f), efficiency %.1f %%, T %.1f %%", m.focal_distance, fL, m.fwhm, m.fwhm_dl, 100m.eff_focus, 100m.transmission))
end
