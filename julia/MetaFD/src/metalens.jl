# Full-wave simulation of a 2D (cylindrical) micro-pillar metalens with the GPU FDTD:
# ridges of width w_m on a pitch P, height H, on a substrate, CW plane-wave illumination
# from the substrate, CPML on all sides, running DFT of Ez and Hx at the design frequency.

Base.@kwdef struct LensLayout
    P::Float64 = 0.3
    res::Int = 60
    n_sub::Float64 = 1.46
    n_pil::Float64 = 2.40
    H::Float64 = 0.6
    t_pml::Float64 = 1.0
    t_sub::Float64 = 0.8
    margin::Float64 = 2.0          # air margin left/right of the aperture
    z_air::Float64 = 14.0          # air above the pillar tops (must exceed f)
end

"Target hyperbolic phase (e^{-i w t} convention, propagation e^{+i k y})."
lens_phase(x, f, λ) = 2π / λ * (f - sqrt(x^2 + f^2))

function lens_geometry(Ly::LensLayout, widths)
    h = 1 / Ly.res; M = length(widths); D = M * Ly.P
    Wx = D + 2Ly.margin + 2Ly.t_pml
    Wy = 2Ly.t_pml + Ly.t_sub + Ly.H + Ly.z_air
    nx = round(Int, Wx * Ly.res); ny = round(Int, Wy * Ly.res)
    x0 = Wx / 2                                   # optical axis
    y0 = Ly.t_pml + Ly.t_sub                      # pillar base
    xs = ((1:nx) .- 0.5) .* h; ys = (0:ny-1) .* h
    xc = [x0 - D / 2 + (m - 0.5) * Ly.P for m in 1:M]
    rects = [(xc[m] - widths[m] / 2, xc[m] + widths[m] / 2, y0, y0 + Ly.H, Ly.n_pil^2, 1.0) for m in 1:M if widths[m] > 0]
    eps = zeros(nx, ny)
    # only pixels near the pillar layer need the rectangle loop
    bg = layered_bg(y0, Ly.n_sub)
    for (j, y) in enumerate(ys), (i, x) in enumerate(xs)
        eps[i, j] = bg(y, h)
    end
    jlo = max(1, floor(Int, (y0 - h) * Ly.res)); jhi = min(ny, ceil(Int, (y0 + Ly.H + h) * Ly.res) + 1)
    for r in rects
        ilo = max(1, floor(Int, (r[1] - h) * Ly.res)); ihi = min(nx, ceil(Int, (r[2] + h) * Ly.res) + 1)
        for j in jlo:jhi, i in ilo:ihi
            x = xs[i]; y = ys[j]
            fx = max(0.0, min(r[2], x + h / 2) - max(r[1], x - h / 2)) / h
            fy = max(0.0, min(r[4], y + h / 2) - max(r[3], y - h / 2)) / h
            eps[i, j] += fx * fy * (r[5] - r[6])
        end
    end
    (eps = eps, nx = nx, ny = ny, h = h, x0 = x0, y0 = y0, D = D, xs = xs, ys = ys)
end

"""
    run_lens(backend, T, Ly, widths, λ; scheme=:compact4, nper_ramp=8, nper_dft=6)

Returns DFT fields Ez(x,y), Hx(x,y) (complex, host arrays) and geometry info.
"""
function run_lens(backend, ::Type{T}, Ly::LensLayout, widths, λ; scheme = :compact4, nper_ramp = 8, nper_dft = 6,
                  extra_time = 0.0) where {T}
    g = lens_geometry(Ly, widths)
    npml = round(Int, Ly.t_pml * Ly.res)
    st = FDTD2D(backend, T, reshape(g.eps, g.nx, g.ny, 1), g.h; scheme = scheme, periodic_x = false,
                npml_x = npml, npml_y = npml)
    f = 1 / λ; ω = 2π * f
    js = round(Int, (Ly.t_pml + 0.2) * Ly.res) + 1
    prof = todev(backend, T, ones(g.nx))
    # time: ramp + transit (substrate + pillars + z_air, at n_sub for the substrate part) + DFT window
    Ttransit = Ly.t_sub * Ly.n_sub + Ly.H * Ly.n_pil + Ly.z_air + 2.0
    Tramp = nper_ramp / f
    Tdft = nper_dft / f
    T0 = Tramp + Ttransit + 6 / f + extra_time
    n0 = ceil(Int, T0 / st.dt); ndft = ceil(Int, Tdft / st.dt)
    # make the DFT window an integer number of periods
    st_dt = Float64(st.dt)
    ReE = KernelAbstractions.zeros(backend, T, size(st.Ez)); ImE = similar(ReE); fill!(ImE, 0)
    ReH = similar(ReE); fill!(ReH, 0); ImH = similar(ReE); fill!(ImH, 0)
    tstart = time()
    for n in 1:(n0 + ndft)
        update_H!(st)
        if n > n0
            dft_accumulate!(st, ReH, ImH, st.Hx, ω, st.t + st_dt / 2)
        end
        update_E!(st); st.t += st_dt
        ts = st.t - st_dt / 2
        amp = 0.5 * (1 + tanh(2 * (ts - Tramp / 2) / (Tramp / 3))) * sin(ω * ts)
        add_line_source!(st, prof, js, amp)
        n > n0 && dft_accumulate!(st, ReE, ImE, st.Ez, ω, st.t)
    end
    KernelAbstractions.synchronize(backend)
    el = time() - tstart
    Ez = complex.(Array{Float64}(Array(ReE))[:, :, 1], Array{Float64}(Array(ImE))[:, :, 1])
    Hx = complex.(Array{Float64}(Array(ReH))[:, :, 1], Array{Float64}(Array(ImH))[:, :, 1])
    (Ez = Ez, Hx = Hx, g = g, elapsed = el, nsteps = n0 + ndft, cells = g.nx * g.ny, dt = st_dt)
end

"Focal metrics from DFT fields: focal plane (max on-axis |Ez|^2 above the lens), FWHM, efficiency."
function focal_metrics(r, rref, Ly::LensLayout, λ, f)
    g = r.g; h = g.h
    i0 = round(Int, g.x0 / h + 0.5)
    jtop = round(Int, (g.y0 + Ly.H) / h) + 1
    jmax = g.ny - round(Int, Ly.t_pml / h) - 2
    I_axis = abs2.(r.Ez[i0, jtop+5:jmax])
    jf = jtop + 4 + argmax(I_axis)
    yf = (jf - 1) * h - (g.y0 + Ly.H)                  # focal distance from the pillar tops
    Iline = abs2.(r.Ez[:, jf])
    pk = Iline[i0]; half = pk / 2
    il = i0; while il > 1 && Iline[il] > half; il -= 1; end
    ir = i0; while ir < g.nx && Iline[ir] > half; ir += 1; end
    # linear interpolation of the half-maximum crossings
    xl = (il - 1 + (half - Iline[il]) / (Iline[il+1] - Iline[il])) * h
    xr = (ir - 2 + (Iline[ir-1] - half) / (Iline[ir-1] - Iline[ir])) * h
    fwhm = xr - xl
    Sy(rr, j, irange) = sum(0.5 * real(rr.Ez[i, j] * conj(rr.Hx[i, j])) for i in irange) * h
    w3 = round(Int, 1.5fwhm / h)
    Pspot = Sy(r, jf, i0-w3:i0+w3)
    # incident power through the aperture just above the (bare) substrate in the reference run
    jref = jtop + round(Int, 0.5 / h)
    ia = round(Int, (g.x0 - g.D / 2) / h):round(Int, (g.x0 + g.D / 2) / h)
    Pinc = Sy(rref, jref, ia)
    Ptrans = Sy(r, jref, 1:g.nx)
    NA = sin(atan(g.D / 2 / f))
    (focal_distance = yf, fwhm = fwhm, fwhm_dl = 0.886 * λ / (2NA), NA = NA, eff_focus = Pspot / Pinc,
     transmission = Ptrans / Pinc, jf = jf, i0 = i0, Iline = Iline, I_axis = abs2.(r.Ez[i0, :]))
end

"Angular-spectrum propagation of an exit-plane field u(x) (spacing dx) by distance z in air."
function angular_spectrum(u, dx, z, λ)
    N = length(u); k0 = 2π / λ
    kx = 2π .* [i <= N ÷ 2 ? i - 1 : i - 1 - N for i in 1:N] ./ (N * dx)
    kz = sqrt.(complex.(k0^2 .- kx .^ 2))
    ifft(fft(u) .* cis.(kz .* z))
end
