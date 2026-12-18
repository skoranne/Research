# Metalens designer: meta-atom phase library by in-process RCWA (local periodic approximation), hyperbolic lens layout at
# the FF or at the SH, and angular-spectrum focal prediction.
#
#   POST /api/metalens/library {structure, P_um, H_um, material, geometry, nw}  -> per width: FF t (complex), SH amplitude C
#   POST /api/metalens/design  {structure, P_um, H_um, material, geometry, D_um, f_um, harmonic, nw}
#        -> widths, achieved / target phase, |E|² x–z map, axial and focal-line intensity, focal distance, FWHM, NA, efficiency
#
# Meta-atom: one ridge (1D grating, lines along y; matches the 2D FDTD lens of src/metalens.jl, E along the ridges) or one
# square pillar (2D) of width w, height H, pitch P, on the structure's substrate, lit at normal incidence FROM THE SUBSTRATE
# with the structure's polarisation (as run_lens); output into the superstrate.
#   FF library: t(w) = zeroth-order co-polarised transmitted amplitude (unit incident amplitude in the substrate).
#   SH library: C(w) = complex reciprocity amplitude (m/V) of the SH radiated into the superstrate, order 0, same polarisation
#               (SR.shg_eff with side_in = :bottom, sides = (:top,)); its phase is the phase the meta-atom imprints on the SH.
# SH lens ("harmonic": "SH"): the hyperbolic phase is imposed on the SH, φ(x) = 2π/λ_SH (f − sqrt(x² + f²)), using arg C(w):
# under uniform FF illumination each cell radiates SH ∝ C(w(x)) E0², so the SH wavefront is focused directly (nonlinear
# metalens).  FF lens: the same with t(w) at λ_FF.  Focal prediction: 1D angular spectrum of the exit-plane field (cylindrical
# lens; local periodic approximation, no inter-cell coupling) — confirm with the full-wave job.

const LENS_LIB_CACHE = LRU(32)

"Structure document of one lens meta-atom."
function lens_cell(s, P, H, w, mat, geometry)
    c = Dict{String,Any}("schema" => "metafd-structure/1", "name" => "lens cell",
        "source" => Dict{String,Any}("lambda_um" => s["source"]["lambda_um"], "pol" => get(s["source"], "pol", "y"),
                                     "theta_deg" => 0, "phi_deg" => 0, "side" => "bottom"),
        "superstrate" => get(s, "superstrate", "air"), "substrate" => get(s, "substrate", "SiO2"),
        "layers" => Any[Dict{String,Any}("name" => "pillar", "material" => mat, "thickness_um" => H, "patterned" => true,
                                         "nonlinear" => SR.is_ln(mat))],
        "pattern" => geometry == "pillars" ?
            Dict{String,Any}("type" => "pillar_array", "period_um" => [P, P], "etch_um" => H, "w_um" => w, "d_um" => w, "shape" => "square") :
            Dict{String,Any}("type" => "grating", "period_um" => [P, P], "etch_um" => H, "fill" => w / P),
        "crystal" => get(s, "crystal", Dict{String,Any}()), "loss_Q" => get(s, "loss_Q", nothing))
    c
end

function lens_library(s, P, H, mat, geometry; nw = 41, M = nothing)
    λ = Float64(s["source"]["lambda_um"])
    ws = collect(range(0.06P, 0.94P, length = nw))
    Mv = M === nothing ? (geometry == "pillars" ? 3 : 12) : M
    rows = tmap(ws) do w
        m = SR.rcwa_model(lens_cell(s, P, H, w, mat, geometry); M = Mv)
        S, o = m.S, m.o
        N = length(o)
        sp = SP.pump_solution(S, o, λ, :bottom, m.pol)
        et = sp.m0.W * sp.b0
        pv = m.pol
        t = abs(pv[2]) >= abs(pv[1]) ? et[N+1] : et[1]
        R, T, _, _ = SR.order_flux(sp)
        nsup = sqrt(real(S.sup(λ)[1])); nsub = sqrt(real(S.sub(λ)[1]))
        C = 0.0im; ηsh = 0.0
        if m.nl_t > 0
            _, ch = SR.shg_eff(S, o, λ, m.χ; M = Mv, side_in = :bottom, pol = pv, only0 = true, sides = (:top,))
            for c in ch
                pol_match = abs(pv[2]) >= abs(pv[1]) ? abs(c.pol[2]) > 0.5 : abs(c.pol[1]) > 0.5
                pol_match && (C = c.C; ηsh = c.ηI)
            end
        end
        (t = t, T0 = abs2(t) * nsup / nsub, Ttot = T, C = C, ηsh = ηsh)
    end
    unwrap(φ) = (u = copy(φ); for i in 2:length(u); while u[i] - u[i-1] > π; u[i] -= 2π; end; while u[i] - u[i-1] < -π; u[i] += 2π; end; end; u)
    φff = unwrap([angle(r.t) for r in rows]); φsh = unwrap([angle(r.C) for r in rows])
    Cmax = maximum(abs(r.C) for r in rows)
    Dict("w" => ws, "lambda_ff" => λ, "P" => P, "H" => H, "material" => mat, "geometry" => geometry, "M" => Mv,
         "ff" => Dict("re" => [real(r.t) for r in rows], "im" => [imag(r.t) for r in rows], "amp" => [abs(r.t) for r in rows],
                      "phase" => φff, "T0" => [r.T0 for r in rows], "T" => [r.Ttot for r in rows],
                      "coverage_rad" => maximum(φff) - minimum(φff)),
         "sh" => Dict("re" => [real(r.C) for r in rows], "im" => [imag(r.C) for r in rows],
                      "amp" => [Cmax > 0 ? abs(r.C) / Cmax : 0.0 for r in rows], "amp_m_V" => [abs(r.C) for r in rows],
                      "phase" => φsh, "eta0_cm2_W" => [r.ηsh for r in rows],
                      "coverage_rad" => Cmax > 0 ? maximum(φsh) - minimum(φsh) : 0.0),
         "nonlinear" => Cmax > 0)
end

"Hyperbolic lens phase (e^{-iωt}, propagation e^{+ikz}), as src/metalens.jl."
lens_phase_um(x, f, λ) = 2π / λ * (f - sqrt(x^2 + f^2))

"Angular-spectrum propagation of u(x) (spacing dx) to the distances zs in a medium of index 1 (as src/metalens.jl, pad 3N)."
function as_propagate(u, dx, zs, λ; pad = 3)
    N0 = length(u); N = N0 * (1 + pad); k0 = 2π / λ
    up = zeros(ComplexF64, N); o = pad * N0 ÷ 2; up[o+1:o+N0] .= u
    kx = 2π .* [i <= N ÷ 2 ? i - 1 : i - 1 - N for i in 1:N] ./ (N * dx)
    kz = sqrt.(complex.(k0^2 .- kx .^ 2))
    U = fft(up)
    out = Matrix{ComplexF64}(undef, length(zs), N0)
    for (j, z) in enumerate(zs)
        out[j, :] = ifft(U .* cis.(kz .* z))[o+1:o+N0]
    end
    out
end

function lens_design(s, lib, D, f, harmonic)
    λff = lib["lambda_ff"]; P = lib["P"]
    sh = harmonic == "SH"
    sh && !lib["nonlinear"] && throw(ApiError(400, "SH lens needs a χ2 (LiNbO3) meta-atom material"))
    λd = sh ? λff / 2 : λff
    ws = lib["w"]; L = sh ? lib["sh"] : lib["ff"]
    tl = [complex(L["re"][i], L["im"][i]) for i in eachindex(ws)]
    sh && (tl ./= maximum(abs, tl))
    Mc = max(1, round(Int, D / P)); Dact = Mc * P
    Mc <= 4000 || throw(ApiError(400, "D/P = $(Mc) meta-atoms: limit 4000 in-process"))
    xc = [-Dact / 2 + (m - 0.5) * P for m in 1:Mc]
    target = [lens_phase_um(x, f, λd) for x in xc]
    pick = [argmax(real.(tl .* cis(-φ))) for φ in target]
    widths = ws[pick]; tsel = tl[pick]
    # exit-plane field on a fine grid, zero outside the aperture
    ns = 8; dx = P / ns
    margin = max(0.5Dact, 8λd)
    W = Dact + 2margin; nxg = round(Int, W / dx)
    xg = [(i - 0.5) * dx - W / 2 for i in 1:nxg]
    u = [abs(x) <= Dact / 2 ? tsel[clamp(floor(Int, (x + Dact / 2) / P) + 1, 1, Mc)] : 0.0im for x in xg]
    zs = collect(range(0.02f, 2.0f, length = 220))
    F = as_propagate(u, dx, zs, λd)
    I = abs2.(F)
    i0 = argmin(abs.(xg))
    Iax = I[:, i0]
    jf = argmax(Iax); zf = zs[jf]
    line = I[jf, :]; pk = line[i0]; half = pk / 2
    il = i0; while il > 1 && line[il] > half; il -= 1; end
    ir = i0; while ir < nxg && line[ir] > half; ir += 1; end
    xl = xg[il] + (half - line[il]) / (line[il+1] - line[il]) * dx
    xr = xg[ir-1] + (line[ir-1] - half) / (line[ir-1] - line[ir]) * dx
    fwhm = xr - xl
    NA = sin(atan(Dact / 2 / f))
    w3 = 1.5fwhm
    Pin = sum(abs2, u) * dx
    Pspot = sum(line[i] for i in eachindex(xg) if abs(xg[i]) <= w3) * dx
    # downsample the map for the page
    keep = [i for i in eachindex(xg) if abs(xg[i]) <= Dact / 2 + 0.5margin]
    stepx = max(1, length(keep) ÷ 300)
    kx = keep[1:stepx:end]
    achieved = [angle(t) for t in tsel]
    err = [angle(cis(achieved[m] - target[m] - (achieved[Mc÷2+1] - target[Mc÷2+1]))) for m in 1:Mc]
    Dict("harmonic" => harmonic, "lambda_design_um" => λd, "D_um" => Dact, "f_um" => f, "n_atoms" => Mc, "x_um" => xc,
         "widths_um" => widths, "target_phase" => target, "achieved_phase" => achieved, "amp" => abs.(tsel),
         "phase_err_rms_rad" => sqrt(sum(abs2, err) / Mc),
         "map" => Dict("x" => [xg[kx[1]], xg[kx[end]]], "z" => [zs[1], zs[end]], "nx" => length(kx), "nz" => length(zs),
                       "I" => [x < 1e-9 ? 0.0f0 : Float32(round(x, sigdigits = 4)) for x in vec(permutedims(I[:, kx] ./ maximum(I)))]),
         "axial" => Dict("z" => zs, "I" => Iax ./ maximum(Iax)),
         "focal_line" => Dict("x" => xg[kx], "I" => line[kx] ./ pk),
         "metrics" => Dict("focal_um" => zf, "fwhm_um" => fwhm, "NA" => NA, "fwhm_dl_um" => 0.886 * λd / (2NA),
                           "fwhm_ratio" => fwhm / (0.886 * λd / (2NA)), "eff_focus" => Pspot / Pin,
                           "focal_shift_pct" => 100 * (zf - f) / f),
         "notes" => ["Local periodic approximation + 1D angular spectrum (cylindrical lens, line focus): diffraction limit 0.886 λ/(2NA).",
                     "eff_focus = power within ±1.5 FWHM of the focal line / power leaving the aperture (relative to the meta-atom output, not to the incident power).",
                     sh ? "SH lens: the target phase is imposed on the SH (λ_SH = λ_FF/2) through arg C(w), the meta-atom's SH emission phase from the reciprocity amplitude (uniform FF illumination assumed)." :
                          "FF lens: target phase imposed on the zeroth-order transmitted FF."])
end

function lens_params(b, s)
    lens = get(get(s, "pattern", Dict()), "lens", Dict())
    lay = first(get(s, "layers", Any[Dict("material" => "LiNbO3", "thickness_um" => 0.3)]))
    P = getnum(b, "P_um", Float64(get(lens, "P_um", 0.4)); lo = 0.05, hi = 5)
    H = getnum(b, "H_um", Float64(get(lens, "H_um", get(lay, "thickness_um", 0.6))); lo = 0.01, hi = 5)
    mat = getstr(b, "material", string(get(lens, "material", get(lay, "material", "LiNbO3"))))
    geom = getstr(b, "geometry", string(get(lens, "geometry", "ridges")))
    geom in ("ridges", "pillars") || throw(ApiError(400, "geometry must be ridges or pillars"))
    nw = getint(b, "nw", 41; lo = 5, hi = 201)
    _mat_ok(mat, s, "meta-atom material")
    P, H, mat, geom, nw
end
function cached_library(s, P, H, mat, geom, nw)
    sk = Dict("src" => s["source"], "sup" => get(s, "superstrate", "air"), "sub" => get(s, "substrate", "SiO2"),
              "cr" => get(s, "crystal", nothing), "Q" => get(s, "loss_Q", nothing))
    lru_get!(LENS_LIB_CACHE, struct_key("lenslib", sk, P, H, mat, geom, nw), () -> physics(() -> lens_library(s, P, H, mat, geom; nw)))
end

route!("POST", "/api/metalens/library", function (q, b)
    s = as_structure(b)
    P, H, mat, geom, nw = lens_params(b, s)
    t0 = time()
    lib, hit = cached_library(s, P, H, mat, geom, nw)
    merge(lib, Dict("cached" => hit, "timing_s" => time() - t0))
end)
route!("POST", "/api/metalens/design", function (q, b)
    s = as_structure(b)
    P, H, mat, geom, nw = lens_params(b, s)
    lens = get(get(s, "pattern", Dict()), "lens", Dict())
    D = getnum(b, "D_um", Float64(get(lens, "D_um", 20)); lo = 1, hi = 2000)
    f = getnum(b, "f_um", Float64(get(lens, "f_um", 10)); lo = 0.5, hi = 5000)
    harmonic = getstr(b, "harmonic", string(get(lens, "harmonic", "SH")))
    t0 = time()
    lib, _ = cached_library(s, P, H, mat, geom, nw)
    d = physics(() -> lens_design(s, lib, D, f, harmonic))
    merge(d, Dict("library" => lib, "timing_s" => time() - t0))
end)
