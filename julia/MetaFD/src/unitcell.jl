# Batched periodic unit cells: dielectric ridge ("2D micro-pillar") of width w and height H on a
# substrate, periodic along x (period P), normal-incidence broadband pulse along +y, zeroth-order
# complex transmission t(f) relative to the bare substrate (pillar-library / meta-atom data).

Base.@kwdef struct CellLayout
    P::Float64 = 0.3          # period (um)
    res::Int = 60             # pixels per um
    n_sub::Float64 = 1.46     # SiO2
    n_pil::Float64 = 2.40     # TiO2
    t_pml::Float64 = 0.5
    t_sub::Float64 = 0.6      # substrate between PML and pillar base
    Hmax::Float64 = 0.9       # room reserved for the tallest pillar
    t_air::Float64 = 0.8      # air between Hmax and the PML
    gap_mon::Float64 = 0.5    # monitor distance above Hmax
end
cell_h(L::CellLayout) = 1 / L.res
cell_nx(L::CellLayout) = round(Int, L.P * L.res)
cell_ny(L::CellLayout) = round(Int, (2L.t_pml + L.t_sub + L.Hmax + L.t_air) * L.res)
cell_y0(L::CellLayout) = L.t_pml + L.t_sub        # pillar base (y measured from the bottom node)
cell_jsrc(L::CellLayout) = round(Int, (L.t_pml + 0.15) * L.res) + 1
cell_jmon(L::CellLayout) = round(Int, (cell_y0(L) + L.Hmax + L.gap_mon) * L.res) + 1

"Pixel-averaged permittivity (exact area fractions; Ez is tangential to every interface in TM_z)."
function rect_eps!(eps, xs, ys, h, rects, eps_bg)
    for (j, y) in enumerate(ys), (i, x) in enumerate(xs)
        e = eps_bg(y, h)                       # background (layered) contribution, area averaged in y
        for (x1, x2, y1, y2, er, eunder) in rects
            fx = max(0.0, min(x2, x + h / 2) - max(x1, x - h / 2)) / h
            fy = max(0.0, min(y2, y + h / 2) - max(y1, y - h / 2)) / h
            e += fx * fy * (er - eunder)
        end
        eps[i, j] = e
    end
    eps
end
"Layered background: substrate below y0, air above (area averaged across the pixel)."
function layered_bg(y0, n_sub)
    (y, h) -> begin
        fs = clamp((y0 - (y - h / 2)) / h, 0, 1)
        fs * n_sub^2 + (1 - fs)
    end
end

"Build eps (nx, ny, nb) for widths ws[k], heights Hs[k] (w=0 -> reference, w=P -> slab)."
function cell_eps(L::CellLayout, ws, Hs)
    h = cell_h(L); nx = cell_nx(L); ny = cell_ny(L); nb = length(ws)
    xs = ((1:nx) .- 0.5) .* h; ys = (0:ny-1) .* h
    y0 = cell_y0(L); xc = L.P / 2
    eps = zeros(nx, ny, nb); bg = layered_bg(y0, L.n_sub)
    for k in 1:nb
        rects = ws[k] > 0 ? [(xc - ws[k] / 2, xc + ws[k] / 2, y0, y0 + Hs[k], L.n_pil^2, 1.0)] : []
        rect_eps!(view(eps, :, :, k), xs, ys, h, rects, bg)
    end
    eps
end

"""
    run_cells(backend, T, L, ws, Hs, freqs; scheme=:compact4, fcen=1/0.6, fwidth=0.9, Trun=80)

Runs all cells (plus one reference w=0 member) in one batched FDTD and returns
`t[k, m]` = zeroth-order transmission of cell k at frequency freqs[m] relative to the bare
substrate, plus timing info.
"""
function run_cells(backend, ::Type{T}, L::CellLayout, ws, Hs, freqs; scheme = :compact4, fcen = 1 / 0.6,
                   fwidth = 0.9, Trun = 80.0, courant = nothing) where {T}
    ws2 = vcat(0.0, ws); Hs2 = vcat(0.0, Hs)
    eps = cell_eps(L, ws2, Hs2)
    npml = round(Int, L.t_pml * L.res)
    st = FDTD2D(backend, T, eps, cell_h(L); scheme = scheme, periodic_x = true, npml_y = npml, courant = courant,
                nref_pml = 1.0)
    nsteps = ceil(Int, Trun / st.dt)
    series = KernelAbstractions.zeros(backend, T, nsteps, st.nb)
    prof = todev(backend, T, ones(st.nx))
    js = cell_jsrc(L); jm = cell_jmon(L)
    τ = 1 / (π * fwidth / 2); t0 = 5τ
    t_start = time()
    for n in 1:nsteps
        update_H!(st)
        update_E!(st)
        st.t += st.dt
        ts = st.t - st.dt / 2            # source current centred between E updates
        amp = exp(-((ts - t0) / τ)^2) * sin(2π * fcen * (ts - t0))
        add_line_source!(st, prof, js, amp)
        record_line_avg!(st, series, jm, n)
    end
    KernelAbstractions.synchronize(backend)
    elapsed = time() - t_start
    S = Array{Float64}(Array(series))
    tt = (1:nsteps) .* Float64(st.dt)
    C = [cis(2π * f * t) * Float64(st.dt) for t in tt, f in freqs]
    A = transpose(S) * C
    tr = A[2:end, :] ./ reshape(A[1, :], 1, :)
    # residual field at the end (pulse must have left): relative to peak
    tail = maximum(abs.(S[end-50:end, :])) / maximum(abs.(S))
    return (t = tr, Aref = A[1, :], elapsed = elapsed, nsteps = nsteps, cells = st.nx * st.ny * st.nb,
            tail = tail, dt = st.dt, nx = st.nx, ny = st.ny)
end

"Normal-incidence TMM: substrate n1 -> film n2 (thickness d) -> air n3, field transmission (e^{-iwt})."
function tmm_film(n1, n2, n3, d, λ)
    k0 = 2π / λ; δ = n2 * k0 * d
    t12 = 2n1 / (n1 + n2); t23 = 2n2 / (n2 + n3); r12 = (n1 - n2) / (n1 + n2); r23 = (n2 - n3) / (n2 + n3)
    t12 * t23 * cis(δ) / (1 + r12 * r23 * cis(2δ))
end
"Expected run_cells result for a full-width pillar (slab): t_slab e^{-i k0 H} / t_interface."
slab_trel(L::CellLayout, H, λ) = tmm_film(L.n_sub, L.n_pil, 1.0, H, λ) * cis(-2π / λ * H) / (2L.n_sub / (L.n_sub + 1))
