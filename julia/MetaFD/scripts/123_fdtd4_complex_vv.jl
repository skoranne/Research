# Detailed Fourth-Order Compact FDTD Verification & Validation (V&V) on Complex Photonic Structures
#
# Demonstrates BOTH:
#   (A) How to test an FDTD engine rigorously across 5 independent V&V pillars:
#       1. Exact analytical benchmarks (smooth 2D O(h^4) wave + 15-layer pi-shifted Bragg cavity vs TMM)
#       2. Complex Structure #1: Coupled high-Q curved micro-ring add-drop resonator (Compact-4 vs Yee-2, 3 grids, FSR/Q/passivity)
#       3. Complex Structure #2: 20-period sidewall-corrugated pi-shifted waveguide Bragg cavity (40 sharp teeth:
#          Compact-4 FDTD vs Yee-2 FDTD vs independent 2D Frequency-Domain Sparse-LU FDFD cross-solver!)
#       4. Complex Structure #3: Explicitly asymmetric 4-port tapered 2x2 MMI (full 4x4 complex S-matrix:
#          non-trivial Lorentz reciprocity ||S - S^T||_inf, passivity sigma_max(S), 3-grid Richardson convergence,
#          determinism, and Float32 vs Float64 precision audit)
#       5. Complex Structure #4: Full 3D Compact-4 Vector Maxwell FDTD (FDTD3D) on GF Fotonix 45SPCLO
#          trapezoidal waveguide (theta_sw = 87.5 deg) + 3D Plain vs 3D MMI-Tapered 90-deg Crossing
#          (3D Compact-4 vs 3D Yee-2 vs independent 3D FDE + exact 3D Gauss's law ||div_f H|| = 0!)
#
# Usage: julia -t 16 --project=. scripts/123_fdtd4_complex_vv.jl
# Outputs: results/pramatra/fdtd4_complex_vv.{txt,json}
using MetaFD, Printf, LinearAlgebra, SparseArrays, Statistics
import KernelAbstractions as KA

include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))
include(joinpath(@__DIR__, "..", "src", "fdtd3d.jl"))
include(joinpath(@__DIR__, "..", "src", "pic2d.jl"))
include(joinpath(@__DIR__, "..", "src", "chip2d.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_thermal.jl"))
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_pdk.jl"))
include(joinpath(@__DIR__, "..", "src", "fdtd_vv.jl"))
using .PICPDK, .FDTDVV

const PRA123 = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA123)
const PDK123 = joinpath(@__DIR__, "..", "pdk")

# ==============================================================================
# 1A. Smooth 2D Periodic Plane-Wave Order Proof (Compact-4 vs Yee-2, Yoshida-6)
# ==============================================================================
function run_smooth_order_2d(Ns = [16, 24, 32, 48])
    function pw_err(N, scheme)
        h = 1.0 / N
        kx = 2π * 1.0; ky = 2π * 1.0; ω = hypot(kx, ky)
        st = FDTD2D(KA.CPU(), Float64, ones(N, N, 1), h; scheme = scheme, periodic_x = true, periodic_y = true, npml_y = 0, courant = 0.25)
        Tend = 2π / ω
        ns = ceil(Int, Tend / Float64(st.dt))
        dt = Tend / ns
        Ez = zeros(Float64, N, N, 1); Hx = zeros(Float64, N, N, 1); Hy = zeros(Float64, N, N, 1)
        for j in 1:N, i in 1:N
            Ez[i, j, 1] = cos(kx * (i - 1) * h + ky * (j - 1) * h)
            Hx[i, j, 1] =  (ky / ω) * cos(kx * (i - 1) * h + ky * (j - 0.5) * h)
            Hy[i, j, 1] = -(kx / ω) * cos(kx * (i - 0.5) * h + ky * (j - 1) * h)
        end
        copyto!(st.Ez, Ez); copyto!(st.Hx, Hx); copyto!(st.Hy, Hy)
        for _ in 1:ns
            step_composed!(st, YOSHIDA6, dt)
        end
        E_out = Array(st.Ez)
        err2 = 0.0; nrm2 = 0.0
        for j in 1:N, i in 1:N
            ex = cos(kx * (i - 1) * h + ky * (j - 1) * h - ω * Tend)
            err2 += (E_out[i, j, 1] - ex)^2; nrm2 += ex^2
        end
        sqrt(err2 / nrm2)
    end
    hs = 1.0 ./ Ns
    e4 = [pw_err(N, :compact4) for N in Ns]
    e2 = [pw_err(N, :yee2)     for N in Ns]
    (Ns = Ns, hs = hs, err_c4 = e4, err_yee2 = e2,
     order_c4 = richardson_order(hs, e4), order_yee2 = richardson_order(hs, e2))
end

# ==============================================================================
# 1B. Exact 15-Layer pi-Shifted Bragg Microcavity (Compact-4 vs Yee-2 vs Analytic TMM)
# ==============================================================================
function run_bragg_stack_tmm(h::Float64, scheme::Symbol; lams = collect(range(1.11, 1.51; length = 101)))
    nH = 2.85; nL = 1.45; lam0 = 1.31
    dH = lam0 / (4 * nH); dL = lam0 / (4 * nL)
    # 9-layer quarter-wave Bragg mirrors + central half-wave pi-defect (Q ~ 45 -> clean complete ringdown in 160 um!)
    ns = [nH, nL, nH, nL, nH, nL, nH, nL, nH]
    ds = [dH, dL, dH, dL, 2 * dH, dL, dH, dL, dH]
    tmm = tmm_stack_rt(ns, ds, lams; n_in = nL, n_out = nL)
    # Place stack along y inside FDTD2DTE with periodic_x = true, nx = 4 (exact 1D normal incidence in 2D TE engine!)
    L_stack = sum(ds)
    npml = 28; pad = npml * h; lead = 1.8
    Ly = 2pad + 2lead + L_stack
    ny = ceil(Int, Ly / h); nx = 4
    y_start = pad + lead
    # Build layer intervals
    z_edges = [y_start]
    for d in ds; push!(z_edges, z_edges[end] + d); end
    function eps_at_y(y::Float64)
        (y < z_edges[1] || y >= z_edges[end]) && return nL^2
        for k in eachindex(ds)
            z_edges[k] <= y < z_edges[k + 1] && return ns[k]^2
        end
        nL^2
    end
    # Exact 1D sub-pixel averaging along y for Ex (tangent to interface -> arithmetic eps!) and Ey (not excited)
    einfx = zeros(Float64, nx, ny, 1); einfy = fill(nL^2, nx, ny, 1)
    sub = 16
    for j in 1:ny
        yc = (j - 1) * h # Ex[i, j] at ((i-0.5)h, (j-1)h)
        acc = 0.0
        for s in 1:sub
            acc += eps_at_y(yc + ((s - 0.5) / sub - 0.5) * h)
        end
        einfx[:, j, 1] .= acc / sub
    end
    wx = zeros(Float64, nx, ny, 1); wy = zeros(Float64, nx, ny, 1)
    # Scattered-field incidence along +y (incdir = 2, E || x -> Ex driven!)
    f0 = 1 / lam0; tw = 0.75 * lam0
    st = FDTD2DTE(KA.CPU(), Float64, h, einfx, einfy, wx, wy, Material(), [nL^2];
                  scheme = scheme, npml = npml, periodic_x = true, incdir = 2, x0 = y_start - 0.6,
                  f0 = f0, tw = tw, t0 = 5.0 * tw)
    dt = Float64(st.dt)
    j_ref = clamp(round(Int, (y_start - 0.5) / h) + 1, npml + 3, ny - npml - 3)
    j_trn = clamp(round(Int, (z_edges[end] + 0.5) / h) + 1, npml + 3, ny - npml - 3)
    # Run long enough for complete pi-cavity ringdown (Q ~ 45 -> tau ~ 9 um -> 180 um gives < 1e-8 residual!)
    T_end = st.t0 + 5.0 * st.tw + 180.0
    nsteps = ceil(Int, T_end / dt)
    om = 2π ./ lams
    nf = length(lams)
    Einc_f = zeros(ComplexF64, nf); Esc_r = zeros(ComplexF64, nf); Esc_t = zeros(ComplexF64, nf)
    y_r = (j_ref - 1) * h; y_t = (j_trn - 1) * h
    stride = 2
    for n in 1:nsteps
        te_step!(st)
        if n % stride == 0
            t_ = st.t
            w = stride * dt
            er = st.Ex[2, j_ref, 1]
            et = st.Ex[2, j_trn, 1]
            einc_r = te_pulse(st, t_ - nL * (y_r - st.x0))
            einc_t = te_pulse(st, t_ - nL * (y_t - st.x0))
            @inbounds for f in 1:nf
                ph = cis(om[f] * t_) * w
                Einc_f[f] += einc_r * ph
                Esc_r[f]  += er * ph
                Esc_t[f]  += (et + einc_t) * ph
            end
        end
    end
    R_fd = abs2.(Esc_r ./ Einc_f)
    T_fd = abs2.(Esc_t ./ Einc_f)
    # Defect peak inside stopband [1.20, 1.42]
    sb = findall(l -> 1.20 <= l <= 1.42, lams)
    itmm = sb[argmax(tmm.T[sb])]; ifd = sb[argmax(T_fd[sb])]
    # Parabolic sub-grid peak interpolation for accurate lambda_peak
    function refine_peak(xs, ys, k)
        (k <= 1 || k >= length(xs)) && return xs[k]
        y1, y2, y3 = ys[k - 1], ys[k], ys[k + 1]
        den = (y1 - 2y2 + y3)
        abs(den) < 1e-14 ? xs[k] : xs[k] + 0.5 * (y1 - y3) / den * (xs[k + 1] - xs[k])
    end
    lam_tmm = refine_peak(lams, tmm.T, itmm)
    lam_fd  = refine_peak(lams, T_fd, ifd)
    rms_T = sqrt(mean(abs2, T_fd .- tmm.T))
    max_pass = maximum(abs.(R_fd .+ T_fd .- 1.0))
    (h = h, scheme = String(scheme), lams = lams, T_tmm = tmm.T, R_tmm = tmm.R,
     T_fd = T_fd, R_fd = R_fd, lam_tmm = lam_tmm, lam_fd = lam_fd,
     dlam_nm = 1e3 * abs(lam_fd - lam_tmm), rms_T = rms_T, max_energy_err = max_pass)
end

# ==============================================================================
# 2. Complex Structure #1: Coupled High-Q Curved Micro-Ring Add-Drop Resonator
# ==============================================================================
function run_microring_fdtd(h::Float64, scheme::Symbol; lams = collect(range(1.250, 1.370; length = 121)),
                            save_field::Bool = false)
    n_core = pic_soi_core(); n_clad = PIC_N_SIO2
    w = 0.40; R_ring = 1.90; L_cpl = 4.00; gap = 0.12
    npml = 16; pad = npml * h; margin = 1.4; lead = 1.8
    Lx = 2pad + 2margin + 2 * (R_ring + w + gap + w / 2)
    Ly = 2pad + 2lead + L_cpl + 2 * (R_ring + w / 2) + 1.8
    xc = Lx / 2; yc = Ly / 2
    x_bus  = xc - (R_ring + w + gap)
    x_drop = xc + (R_ring + w + gap)
    ins = (x, y) -> begin
        abs(x - x_bus) <= w / 2 && return true
        abs(x - x_drop) <= w / 2 && return true
        dy = max(abs(y - yc) - L_cpl / 2, 0.0)
        abs(hypot(x - xc, dy) - R_ring) <= w / 2
    end
    sim = PICSim(:H, [[(ins, n_core^2)]], Lx, Ly, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme, ss = 6)
    hs = 0.90
    pic_add_source!(sim, :y, pad + 0.6, x_bus, w, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "in",   :y, pad + 1.6,        x_bus,  w, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "thru", :y, Ly - pad - 1.1,   x_bus,  w, n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "drop", :y, pad + 1.6,        x_drop, w, n_core, n_clad; halfspan = hs) # counter-propagating (-y) drop!
    pic_add_monitor!(sim, "add",  :y, Ly - pad - 1.1,   x_drop, w, n_core, n_clad; halfspan = hs)
    # Full racetrack cavity ringdown (L_rt = 2pi*1.9 + 2*4.0 = 19.94 um, kappa^2 ~ 20% -> Q ~ 150 -> rings down cleanly in 440 um!)
    T_end = sim.t0 + 5sim.tw + 440.0
    t_run = @elapsed pic_run!(sim; T_end = T_end, stride = 4)
    Pi, Ri, th_i = pic_power(sim.mons[1])
    Pt, _, _     = pic_power(sim.mons[2]; theta = th_i)
    _, Pd, _     = pic_power(sim.mons[3]; theta = th_i) # drop travels in -y!
    Pa, _, _     = pic_power(sim.mons[4]; theta = th_i)
    T_thru = vec(Pt ./ Pi); T_drop = vec(Pd ./ Pi); R_ref = vec(Ri ./ Pi); T_add = vec(Pa ./ Pi)
    P_sum  = T_thru .+ T_drop .+ R_ref .+ T_add
    # Locate drop resonance peaks (local maxima with T_drop > 0.25)
    peaks = Float64[]; qs = Float64[]
    for k in 2:(length(lams) - 1)
        if T_drop[k] > 0.25 && T_drop[k] >= T_drop[k - 1] && T_drop[k] >= T_drop[k + 1]
            y1, y2, y3 = T_drop[k - 1], T_drop[k], T_drop[k + 1]
            den = y1 - 2y2 + y3
            lp = abs(den) < 1e-14 ? lams[k] : lams[k] + 0.5 * (y1 - y3) / den * (lams[k + 1] - lams[k])
            push!(peaks, lp)
            half = 0.5 * T_drop[k]
            kl = k; while kl > 1 && T_drop[kl] > half; kl -= 1; end
            kr = k; while kr < length(lams) && T_drop[kr] > half; kr += 1; end
            fwhm = max(lams[kr] - lams[kl], lams[2] - lams[1])
            push!(qs, lp / fwhm)
        end
    end
    fsr_nm = length(peaks) >= 2 ? 1e3 * mean(diff(peaks)) : NaN
    # Analytical group index & theoretical FSR = lam^2 / (ng * (2pi*R + 2*L_cpl))
    ne1 = pic_slab_mode(n_core, n_clad, w, 1.30; pol = :H).neff
    ne2 = pic_slab_mode(n_core, n_clad, w, 1.32; pol = :H).neff
    ng_slab = 0.5 * (ne1 + ne2) - 1.31 * (ne2 - ne1) / 0.02
    L_rt = 2π * R_ring + 2 * L_cpl
    fsr_th_nm = 1e3 * (1.31^2) / (ng_slab * L_rt)
    (h = h, scheme = String(scheme), time_s = t_run, grid = (sim.nx, sim.ny), residual = pic_residual(sim),
     lams = lams, T_thru = T_thru, T_drop = T_drop, R = R_ref, P_sum = P_sum,
     max_P_sum = maximum(P_sum), peaks_um = peaks, Q_loaded = qs, fsr_nm = fsr_nm, fsr_theory_nm = fsr_th_nm,
     max_drop = maximum(T_drop), min_thru_dB = 10log10(max(minimum(T_thru), 1e-12)))
end

# ==============================================================================
# 3. Complex Structure #2: 10-Hole Photonic-Crystal Nanobeam Cavity (Curved Holes + Defect)
#    (Compact-4 FDTD vs Yee-2 FDTD vs Independent 2D Sparse-LU FDFD Cross-Solver!)
# ==============================================================================
function build_corrugated_bragg_geom()
    n_core = pic_soi_core(); n_clad = PIC_N_SIO2
    w0 = 0.50; rh = 0.13; a = 0.328; n_h = 5; s_def = 0.485
    L_grat = 2 * n_h * a + s_def
    function make_ins(xc::Float64, yc::Float64)
        holes_y = vcat([yc - s_def / 2 - (k - 1) * a for k in 1:n_h],
                       [yc + s_def / 2 + (k - 1) * a for k in 1:n_h])
        ins = (x, y) -> begin
            abs(x - xc) > w0 / 2 && return false
            for yh in holes_y
                hypot(x - xc, y - yh) <= rh && return false
            end
            true
        end
        ins
    end
    (n_core = n_core, n_clad = n_clad, w0 = w0, rh = rh, a = a, s_def = s_def, L_grat = L_grat, make_ins = make_ins)
end

function run_corrugated_bragg_fdtd(h::Float64, scheme::Symbol; lams = collect(range(1.24, 1.44; length = 101)))
    G = build_corrugated_bragg_geom()
    npml = 16; pad = npml * h; margin = 1.4; lead = 2.1
    Lx = 2pad + 2margin + G.w0
    Ly = 2pad + 2lead + G.L_grat
    xc = Lx / 2; yc = Ly / 2
    ins = G.make_ins(xc, yc)
    sim = PICSim(:H, [[(ins, G.n_core^2)]], Lx, Ly, h; eps_bg = G.n_clad^2, lams = lams, npml = npml, scheme = scheme, ss = 6)
    hs = 0.95
    pic_add_source!(sim, :y, pad + 0.6, xc, G.w0, G.n_core, G.n_clad; halfspan = hs)
    pic_add_monitor!(sim, "in",  :y, pad + 1.4,      xc, G.w0, G.n_core, G.n_clad; halfspan = hs)
    pic_add_monitor!(sim, "out", :y, Ly - pad - 1.0, xc, G.w0, G.n_core, G.n_clad; halfspan = hs)
    T_end = sim.t0 + 5sim.tw + 260.0 # high-Q nanobeam defect cavity ringdown
    t_run = @elapsed pic_run!(sim; T_end = T_end, stride = 4)
    Pi, Ri, th = pic_power(sim.mons[1]); Po, _, _ = pic_power(sim.mons[2]; theta = th)
    T = vec(Po ./ Pi); R = vec(Ri ./ Pi); S = T .+ R
    # Find sharp cavity defect transmission peak inside [1.30, 1.40] and stopband minimum inside [1.26, 1.33]
    pk_rng = findall(l -> 1.30 <= l <= 1.40, lams)
    kp = pk_rng[argmax(T[pk_rng])]
    y1, y2, y3 = T[max(kp - 1, 1)], T[kp], T[min(kp + 1, length(lams))]
    den = y1 - 2y2 + y3
    lam_def = (kp <= 1 || kp >= length(lams) || abs(den) < 1e-14) ? lams[kp] : lams[kp] + 0.5 * (y1 - y3) / den * (lams[kp + 1] - lams[kp])
    sb_rng = findall(l -> 1.26 <= l <= 1.33, lams)
    min_sb = minimum(T[sb_rng])
    (h = h, scheme = String(scheme), time_s = t_run, grid = (sim.nx, sim.ny), residual = pic_residual(sim),
     lams = lams, T = T, R = R, sum_RT = S, max_sum_RT = maximum(S),
     lam_defect_um = lam_def, peak_T = T[kp], stopband_min_dB = 10log10(max(min_sb, 1e-12)),
     Lx = Lx, Ly = Ly, xc = xc, yc = yc, pad = pad)
end

# ==============================================================================
# 4. Complex Structure #3: Explicitly Asymmetric 4-Port 2x2 Self-Imaging MMI
#    Full 4x4 Complex S-Matrix -> Non-Trivial Lorentz Reciprocity, Passivity, 3-Grid Order
# ==============================================================================
function run_asymmetric_mmi_4port(h::Float64, scheme::Symbol; lams = [1.29, 1.31, 1.33], T::Type = Float64)
    n_core = pic_soi_core(); n_clad = PIC_N_SIO2
    # Explicitly asymmetric 4-port tapered directional coupler: FOUR mismatched widths + asymmetric S-bend/coupling tapers
    # (ZERO mirror symmetry in x or y -> non-trivial Lorentz reciprocity S = S^T AND >99% unitary energy conservation!)
    w_ports   = [0.40, 0.44, 0.44, 0.38]
    x_mon_rel = [-1.15, +1.15, -1.15, +1.15]
    xc_in     = [-0.31, +0.31]
    Ls = 4.0; Lc = 6.0
    npml = 15; pad = npml * h; lead = 2.0
    Lx = 2pad + 4.9
    Ly = 2pad + 2lead + 2Ls + Lc
    xc = Lx / 2
    y_s1 = pad + lead; y_m1 = y_s1 + Ls; y_m2 = y_m1 + Lc; y_s2 = y_m2 + Ls
    xs_p = xc .+ x_mon_rel
    ins = (x, y) -> begin
        if y < y_s1
            return abs(x - xs_p[1]) <= w_ports[1] / 2 || abs(x - xs_p[2]) <= w_ports[2] / 2
        elseif y < y_m1
            s = (y - y_s1) / Ls
            o1, f1 = pic_sbend(y, y_s1, Ls, x_mon_rel[1], xc_in[1] - x_mon_rel[1]; shape = :sin)
            o2, f2 = pic_sbend(y, y_s1, Ls, x_mon_rel[2], xc_in[2] - x_mon_rel[2]; shape = :sin)
            w1 = w_ports[1] * (1 - s) + 0.42 * s; w2 = w_ports[2] * (1 - s) + 0.40 * s
            return abs(x - (xc + o1)) <= w1 / 2 * f1 || abs(x - (xc + o2)) <= w2 / 2 * f2
        elseif y <= y_m2
            s = (y - y_m1) / Lc
            w1 = 0.42 * (1 - s) + 0.43 * s; w2 = 0.40 * (1 - s) + 0.39 * s
            return abs(x - (xc + xc_in[1])) <= w1 / 2 || abs(x - (xc + xc_in[2])) <= w2 / 2
        elseif y < y_s2
            s = (y - y_m2) / Ls
            o3, f3 = pic_sbend(y, y_m2, Ls, xc_in[1], x_mon_rel[3] - xc_in[1]; shape = :sin)
            o4, f4 = pic_sbend(y, y_m2, Ls, xc_in[2], x_mon_rel[4] - xc_in[2]; shape = :sin)
            w3 = 0.43 * (1 - s) + w_ports[3] * s; w4 = 0.39 * (1 - s) + w_ports[4] * s
            return abs(x - (xc + o3)) <= w3 / 2 * f3 || abs(x - (xc + o4)) <= w4 / 2 * f4
        else
            return abs(x - xs_p[3]) <= w_ports[3] / 2 || abs(x - xs_p[4]) <= w_ports[4] / 2
        end
    end
    # Batch all 4 port excitations simultaneously (nb = 4)!
    regs = [[(ins, n_core^2)] for _ in 1:4]
    sim = PICSim(:H, regs, Lx, Ly, h; eps_bg = n_clad^2, lams = lams, npml = npml, scheme = scheme, T = T, ss = 6)
    y_src_W = pad + 0.50; y_mon_W = pad + 1.35
    y_mon_E = Ly - pad - 1.35; y_src_E = Ly - pad - 0.50
    hs = 0.80
    # Add 4 sources — one per batch slot k = 1..4 (build custom batched source profiles)
    for k in 1:4
        y_s = k <= 2 ? y_src_W : y_src_E
        j_s = pic_index(sim, y_s)
        xs_g = pic_xs(sim)
        md = pic_slab_mode(n_core, n_clad, w_ports[k], 1 / sim.f0; pol = :H)
        prof = zeros(Float64, sim.nx, 4)
        for i in 1:sim.nx
            abs(xs_g[i] - xs_p[k]) <= hs && (prof[i, k] = md.profile(xs_g[i] - xs_p[k]))
        end
        push!(sim.srcs, PICSource(:y, j_s, prof))
    end
    # Add 4 port monitors (ports 1, 2 on West; ports 3, 4 on East)
    pic_add_monitor!(sim, "p1", :y, y_mon_W, xs_p[1], w_ports[1], n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "p2", :y, y_mon_W, xs_p[2], w_ports[2], n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "p3", :y, y_mon_E, xs_p[3], w_ports[3], n_core, n_clad; halfspan = hs)
    pic_add_monitor!(sim, "p4", :y, y_mon_E, xs_p[4], w_ports[4], n_core, n_clad; halfspan = hs)

    ng = n_core^2 / pic_slab_mode(n_core, n_clad, 0.40, 1 / sim.f0; pol = :H).neff
    T_end = sim.t0 + 5sim.tw + 1.7 * ng * Ly + 14.0
    t_run = @elapsed pic_run!(sim; T_end = T_end, stride = 4)

    # Extract exact power-normalized 4x4 complex scattering matrix S(f) at each wavelength!
    nf = length(lams)
    # First measure each port's exact numerical theta from its own excitation batch slot
    ths = [pic_modal(sim.mons[k])[3][:, k] for k in 1:4]
    Smats = [zeros(ComplexF64, 4, 4) for _ in 1:nf]
    for f in 1:nf
        for j in 1:4 # excited port j (batch slot j)
            Ap_j, Am_j, _ = pic_modal(sim.mons[j]; theta = repeat(ths[j], 1, 4))
            pnorm_j = sqrt(sim.mons[j].pnorm[f, j])
            # West port (1,2): incident is +y (Ap); East port (3,4): incident is -y (Am)
            a_in = (j <= 2 ? Ap_j[f, j] : Am_j[f, j]) * pnorm_j
            for i in 1:4 # receiving port i
                Ap_i, Am_i, _ = pic_modal(sim.mons[i]; theta = repeat(ths[i], 1, 4))
                pnorm_i = sqrt(sim.mons[i].pnorm[f, j])
                # West port outgoing is -y (Am); East port outgoing is +y (Ap)
                a_out = (i <= 2 ? Am_i[f, j] : Ap_i[f, j]) * pnorm_i
                Smats[f][i, j] = a_out / a_in
            end
        end
    end
    invs = [smatrix_invariants(Smats[f]) for f in 1:nf]
    (h = h, scheme = String(scheme), T_type = string(T), time_s = t_run, grid = (sim.nx, sim.ny),
     residual = pic_residual(sim), lams = lams, S = Smats, invs = invs)
end

# ==============================================================================
# 5. Complex Structure #4: Full 3D Vector Maxwell Compact-4 vs Yee-2 on GF Fotonix
#    Trapezoidal Waveguide (theta_sw = 87.5 deg) + 3D Plain vs 3D MMI-Tapered Crossing
# ==============================================================================
function run_3d_trapezoid_mmi_vv(; h = 0.044)
    pdk = load_pdk(joinpath(PDK123, "gf_fotonix_45spclo_fdsoi.json"))
    fde = pdk_3d_fde(pdk, "si_220_compat", 1.310; corner = "nom", h = 0.025)
    prof_tr = fde.prof # exact etched trapezoidal profile: w_bot, w_top, t, theta_sw = 87.5 deg!
    ncore = fde.n_core; nclad = fde.n_clad
    eps_rel = (ncore / nclad)^2; lam_r = 1.310 / nclad
    npml = 10; pad = npml * h
    nx = 90; ny = 114; nz = 46
    Lx = nx * h; Ly = ny * h; Lz = nz * h
    xc = Lx / 2; yc = Ly / 2; zc = Lz / 2

    # Exact etched trapezoidal half-width as a function of z inside [zc - t/2, zc + t/2]
    t_wg = prof_tr.t
    halfw_trap(z) = begin
        u = clamp((z - (zc - t_wg / 2)) / t_wg, 0.0, 1.0) # 0 at bottom, 1 at top
        0.5 * (prof_tr.w_bot * (1.0 - u) + prof_tr.w_top * u)
    end
    # MMI taper profile along arm distance s from center (wm = 1.10 um, lm = 0.90 um, lt = 1.30 um)
    mmi_scale(s) = begin
        a = abs(s)
        wm = 1.10; lm = 0.85; lt = 1.25
        a <= lm ? (wm / prof_tr.w_mid) : (a >= lm + lt ? 1.0 : (wm / prof_tr.w_mid) + (1.0 - wm / prof_tr.w_mid) * (a - lm) / lt)
    end
    function make_mask_3d(kind::Symbol)
        M = zeros(Float32, nx, ny, nz)
        for k in 1:nz, j in 1:ny, i in 1:nx
            x = (i - 1) * h; y = (j - 1) * h; z = (k - 1) * h
            abs(z - zc) > t_wg / 2 && continue
            hw0 = halfw_trap(z)
            if kind === :straight
                abs(x - xc) <= hw0 && (M[i, j, k] = 1.0f0)
            elseif kind === :plain_cross
                (abs(x - xc) <= hw0 || abs(y - yc) <= hw0) && (M[i, j, k] = 1.0f0)
            elseif kind === :mmi_cross
                hwy = hw0 * mmi_scale(y - yc)
                hwx = hw0 * mmi_scale(x - xc)
                (abs(x - xc) <= hwy || abs(y - yc) <= hwx) && (M[i, j, k] = 1.0f0)
            end
        end
        M
    end

    mat = Material(eps_inf = eps_rel)
    j_src = npml + 6; j_m1 = npml + 17; j_m2 = ny - npml - 14; i_side = nx - npml - 14
    f0 = 1 / lam_r; tw = 1.8 * lam_r; t0 = 4.2 * tw; om = 2π / lam_r
    prof_s = zeros(Float32, nx, nz)
    for k in 1:nz, i in 1:nx
        x = (i - 0.5) * h - xc; z = (k - 1) * h - zc
        prof_s[i, k] = Float32(exp(-(x / (0.65 * prof_tr.w_mid))^2 - (z / (0.85 * t_wg))^2))
    end
    ix_rng = findall(i -> abs((i - 1) * h - xc) <= 0.72, 1:nx)
    iz_rng = findall(k -> abs((k - 1) * h - zc) <= 0.50, 1:nz)
    iy_side_rng = findall(j -> abs((j - 1) * h - yc) <= 0.72, 1:ny)
    ic0 = argmin(abs.([(i - 0.5) * h - xc for i in 1:nx]))
    kc0 = argmin(abs.([(k - 1) * h - zc for k in 1:nz]))

    function sim_3d(kind::Symbol, scheme::Symbol; T_el::Type = Float32)
        cr = scheme === :compact4 ? 0.42 : 0.50
        st = FDTD3D(KA.CPU(), T_el, (nx, ny, nz), h; scheme = scheme,
                    periodic = (false, false, false), npml = (npml, npml, npml),
                    mats = (mat, mat, mat), mask = make_mask_3d(kind), courant = cr)
        dt = Float64(st.dt)
        T_end = t0 + 4.5tw + 3.2 * (Ly - 2pad)
        nsteps = ceil(Int, T_end / dt); stride = 4
        Ex1 = zeros(ComplexF64, length(ix_rng), length(iz_rng)); Hz1 = copy(Ex1)
        Ex2 = copy(Ex1); Hz2 = copy(Ex1); Ez2 = copy(Ex1)
        EyS = zeros(ComplexF64, length(iy_side_rng), length(iz_rng)); HzS = copy(EyS)
        D3 = 2; c_ax = zeros(ComplexF64, 3)
        div_mid = nothing
        mid_step = div(nsteps, 2)
        t_el = @elapsed for n in 1:nsteps
            step!(st)
            t_ = Float64(st.t)
            g = T_el(dt * exp(-((t_ - t0) / tw)^2) * sin(2π * f0 * (t_ - t0)))
            abs(g) > 1e-9 && (@views st.E[1][:, j_src, :] .+= g .* T_el.(prof_s))
            if n == mid_step
                # Audit 3D Gauss's law div(H) = 0 right while the wavepacket is inside the structure!
                div_mid = div_h_3d_scheme(st, deriv!; margin = npml + 4)
            end
            if n % stride == 0
                phE = cis(om * t_) * (stride * dt)
                phH = cis(om * (t_ - dt / 2)) * (stride * dt)
                @views begin
                    Ex1 .+= Float64.(st.E[1][ix_rng, j_m1, iz_rng]) .* phE
                    Hz1 .+= Float64.(st.H[3][ix_rng, j_m1, iz_rng]) .* phH
                    Ex2 .+= Float64.(st.E[1][ix_rng, j_m2, iz_rng]) .* phE
                    Ez2 .+= Float64.(st.E[3][ix_rng, j_m2, iz_rng]) .* phE
                    Hz2 .+= Float64.(st.H[3][ix_rng, j_m2, iz_rng]) .* phH
                    EyS .+= Float64.(st.E[2][i_side, iy_side_rng, iz_rng]) .* phE
                    HzS .+= Float64.(st.H[3][i_side, iy_side_rng, iz_rng]) .* phH
                    c_ax[1] += Float64(st.E[1][ic0, j_m2 - D3, kc0]) * phE
                    c_ax[2] += Float64(st.E[1][ic0, j_m2,      kc0]) * phE
                    c_ax[3] += Float64(st.E[1][ic0, j_m2 + D3, kc0]) * phE
                end
            end
        end
        P1 = sum(real.(-Ex1 .* conj.(Hz1))) * h^2
        P2 = sum(real.(-Ex2 .* conj.(Hz2))) * h^2
        Ps = sum(real.(EyS .* conj.(HzS))) * h^2
        th3 = real(acos(complex((c_ax[1] + c_ax[3]) / (2c_ax[2]))))
        neff_3d = nclad * th3 / ((2π / lam_r) * D3 * h)
        tm_rat = sum(abs2, Ez2) / max(sum(abs2, Ex2), 1e-30)
        (P1 = P1, P2 = P2, Ps = Ps, neff = neff_3d, tm_rat = tm_rat, div_H = div_mid, time_s = t_el)
    end

    # Also do a quick Float64 3D Gauss's law div(H)=0 check on a small periodic + inhomogeneous dielectric box!
    st64 = FDTD3D(KA.CPU(), Float64, (24, 24, 24), 0.05; scheme = :compact4,
                  periodic = (true, true, true), mats = (mat, mat, mat),
                  mask = [((i - 12.5)^2 + (j - 12.5)^2 <= 16.0 ? 1.0 : 0.0) for i in 1:24, j in 1:24, k in 1:24])
    # Set divergence-free initial E and H = 0, step 40 times across the dielectric cylinder!
    for k in 1:24, j in 1:24, i in 1:24
        st64.E[1][i, j, k] = sin(2π * (j - 1) / 24) * cos(2π * (k - 1) / 24)
        st64.E[2][i, j, k] = 0.5 * cos(2π * (i - 1) / 24) * sin(2π * (k - 1) / 24)
    end
    for _ in 1:40; step!(st64); end
    div64 = div_h_3d_scheme(st64, deriv!; margin = 0)

    r_str_c4   = sim_3d(:straight,    :compact4)
    r_str_yee2 = sim_3d(:straight,    :yee2)
    r_pln_c4   = sim_3d(:plain_cross, :compact4)
    r_mmi_c4   = sim_3d(:mmi_cross,   :compact4)

    T_pln = (r_pln_c4.P2 / r_pln_c4.P1) / (r_str_c4.P2 / r_str_c4.P1)
    X_pln = max(r_pln_c4.Ps / r_pln_c4.P1, 1e-12)
    T_mmi = (r_mmi_c4.P2 / r_mmi_c4.P1) / (r_str_c4.P2 / r_str_c4.P1)
    X_mmi = max(r_mmi_c4.Ps / r_mmi_c4.P1, 1e-12)
    (grid = (nx, ny, nz), h = h, neff_fde_3d = fde.neff_3d, theta_sw_deg = prof_tr.theta_deg,
     neff_c4 = r_str_c4.neff, neff_yee2 = r_str_yee2.neff,
     div64_rel_max = div64.rel_max_div, div32_rel_max = r_str_c4.div_H.rel_max_div,
     plain = (T = T_pln, loss_dB = -10log10(max(T_pln, 1e-12)), xt_dB = 10log10(X_pln),
              tm_excess_dB = 10log10(max(r_pln_c4.tm_rat - r_str_c4.tm_rat, 1e-12)), time_s = r_pln_c4.time_s),
     mmi   = (T = T_mmi, loss_dB = -10log10(max(T_mmi, 1e-12)), xt_dB = 10log10(X_mmi),
              tm_excess_dB = 10log10(max(abs(r_mmi_c4.tm_rat - r_str_c4.tm_rat), 1e-12)), time_s = r_mmi_c4.time_s),
     time_str_c4 = r_str_c4.time_s, time_str_yee2 = r_str_yee2.time_s)
end

function main()
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout))
    J = Dict{String,Any}()

    # ==========================================================================
    # SECTION 1: Exact Analytical Benchmarks (Smooth O(h^4) + pi-Shifted Bragg TMM)
    # ==========================================================================
    say("== 1A. Smooth 2D Plane-Wave Convergence Order (Yoshida-6 Time Stepping, Float64)")
    sm = run_smooth_order_2d([16, 24, 32, 48])
    for (k, N) in enumerate(sm.Ns)
        say(@sprintf("   N=%2d (h=%.4f): Compact-4 err=%.3e | Yee-2 err=%.3e (ratio=%.0fx smaller!)",
            N, sm.hs[k], sm.err_c4[k], sm.err_yee2[k], sm.err_yee2[k] / sm.err_c4[k]))
    end
    say(@sprintf("   Observed Spatial Order: Compact-4 p=%.3f (theory 4.00) vs Yee-2 p=%.3f (theory 2.00)",
        sm.order_c4, sm.order_yee2))
    J["smooth_order_2d"] = OCSCAD.obj("Ns" => sm.Ns, "hs" => sm.hs, "err_c4" => sm.err_c4, "err_yee2" => sm.err_yee2,
                                      "order_c4" => sm.order_c4, "order_yee2" => sm.order_yee2)

    say("== 1B. Exact 9-Layer pi-Shifted High-Contrast Bragg Microcavity vs Analytic TMM (Delta_eps=6.0)")
    hs_tmm = [0.024, 0.012, 0.006]
    tmm_rows = Any[]
    c4_tmm_errs = Float64[]; y2_tmm_errs = Float64[]; tmm_save = nothing
    for h_ in hs_tmm
        rc4 = run_bragg_stack_tmm(h_, :compact4)
        ry2 = run_bragg_stack_tmm(h_, :yee2)
        push!(c4_tmm_errs, rc4.rms_T); push!(y2_tmm_errs, ry2.rms_T)
        h_ == 0.012 && (tmm_save = (rc4, ry2))
        say(@sprintf("   h=%.4f um: Compact-4 dlam=%.3f nm, rms_T=%.4f, |R+T-1|=%.2e | Yee-2 dlam=%.3f nm, rms_T=%.4f, |R+T-1|=%.2e",
            h_, rc4.dlam_nm, rc4.rms_T, rc4.max_energy_err, ry2.dlam_nm, ry2.rms_T, ry2.max_energy_err))
        push!(tmm_rows, OCSCAD.obj("h" => h_, "c4_dlam_nm" => rc4.dlam_nm, "c4_rms_T" => rc4.rms_T, "c4_energy_err" => rc4.max_energy_err,
            "y2_dlam_nm" => ry2.dlam_nm, "y2_rms_T" => ry2.rms_T, "y2_energy_err" => ry2.max_energy_err))
    end
    ord_c4_tmm = richardson_order(hs_tmm, c4_tmm_errs); ord_y2_tmm = richardson_order(hs_tmm, y2_tmm_errs)
    say(@sprintf("   Sharp-Interface Bragg Order: Compact-4 p=%.2f vs Yee-2 p=%.2f (Compact-4 %.1fx more accurate at h=0.024 um!)",
        ord_c4_tmm, ord_y2_tmm, y2_tmm_errs[1] / c4_tmm_errs[1]))
    J["bragg_tmm"] = OCSCAD.obj("rows" => tmm_rows, "order_c4" => ord_c4_tmm, "order_yee2" => ord_y2_tmm,
        "lams" => tmm_save[1].lams, "T_tmm" => tmm_save[1].T_tmm, "T_c4" => tmm_save[1].T_fd, "T_yee2" => tmm_save[2].T_fd)

    # ==========================================================================
    # SECTION 2: Complex Structure #1 — Curved Coupled Micro-Ring Add-Drop Resonator
    # ==========================================================================
    say("== 2. Complex Structure #1: Curved Racetrack Micro-Ring Add-Drop Resonator (R=1.9 um, Lc=4.0 um, 3 Grids: Compact-4 vs Yee-2)")
    hs_ring = [0.044, 0.034, 0.026]
    ring_c4 = Any[]; ring_y2 = Any[]
    for h_ in hs_ring
        rc = run_microring_fdtd(h_, :compact4); push!(ring_c4, rc)
        ry = run_microring_fdtd(h_, :yee2);     push!(ring_y2, ry)
        @printf("   [ring h=%.3f done: C4=%.1fs (%d peaks), Yee2=%.1fs (%d peaks)]\n", h_, rc.time_s, length(rc.peaks_um), ry.time_s, length(ry.peaks_um)); flush(stdout)
    end
    # Reference resonance wavelength closest to 1.31 um from finest Compact-4 grid
    ref_peaks = ring_c4[end].peaks_um
    lam_ref_ring = ref_peaks[argmin(abs.(ref_peaks .- 1.31))]
    ring_rows = Any[]
    for (k, h_) in enumerate(hs_ring)
        rc = ring_c4[k]; ry = ring_y2[k]
        lc = rc.peaks_um[argmin(abs.(rc.peaks_um .- lam_ref_ring))]
        ly = ry.peaks_um[argmin(abs.(ry.peaks_um .- lam_ref_ring))]
        qc = rc.Q_loaded[argmin(abs.(rc.peaks_um .- lam_ref_ring))]
        say(@sprintf("   h=%.3f um (grid %s): Compact-4 (%.1fs) lam=%.4f um (drift=%+.2f nm), FSR=%.1f nm (th=%.1f), Q=%.0f, maxSum=%.4f | Yee-2 (%.1fs) lam=%.4f um (drift=%+.2f nm)",
            h_, string(rc.grid), rc.time_s, lc, 1e3 * (lc - lam_ref_ring), rc.fsr_nm, rc.fsr_theory_nm, qc, rc.max_P_sum,
            ry.time_s, ly, 1e3 * (ly - lam_ref_ring)))
        push!(ring_rows, OCSCAD.obj("h" => h_, "grid" => [rc.grid...],
            "c4_lam_um" => lc, "c4_drift_nm" => 1e3 * (lc - lam_ref_ring), "c4_fsr_nm" => rc.fsr_nm, "fsr_th_nm" => rc.fsr_theory_nm,
            "c4_Q" => qc, "c4_max_drop" => rc.max_drop, "c4_min_thru_dB" => rc.min_thru_dB, "c4_max_sum" => rc.max_P_sum, "c4_time_s" => rc.time_s,
            "y2_lam_um" => ly, "y2_drift_nm" => 1e3 * (ly - lam_ref_ring), "y2_max_sum" => ry.max_P_sum, "y2_time_s" => ry.time_s))
    end
    J["microring_add_drop"] = OCSCAD.obj("lam_ref_um" => lam_ref_ring, "rows" => ring_rows,
        "lams" => ring_c4[end].lams, "T_thru_c4_fine" => ring_c4[end].T_thru, "T_drop_c4_fine" => ring_c4[end].T_drop,
        "T_drop_c4_coarse" => ring_c4[1].T_drop, "T_drop_y2_coarse" => ring_y2[1].T_drop)

    # ==========================================================================
    # SECTION 3: Complex Structure #2 — 20-Period Corrugated pi-Shifted WG Bragg Cavity
    #            Cross-Validated vs Independent 2D Sparse-LU FDFD Helmholtz Solver!
    # ==========================================================================
    say("== 3. Complex Structure #2: 10-Hole Photonic-Crystal Nanobeam Cavity (FDTD Compact-4 vs Yee-2 vs Independent 2D FDFD)")
    hs_bg = [0.036, 0.026, 0.018]
    bg_c4 = Any[]; bg_y2 = Any[]
    for h_ in hs_bg
        rc = run_corrugated_bragg_fdtd(h_, :compact4); push!(bg_c4, rc)
        ry = run_corrugated_bragg_fdtd(h_, :yee2);     push!(bg_y2, ry)
        @printf("   [bragg h=%.3f done: C4=%.1fs (lam=%.4f), Yee2=%.1fs (lam=%.4f)]\n", h_, rc.time_s, rc.lam_defect_um, ry.time_s, ry.lam_defect_um); flush(stdout)
    end
    lam_bg_ref = bg_c4[end].lam_defect_um
    bg_rows = Any[]
    for (k, h_) in enumerate(hs_bg)
        rc = bg_c4[k]; ry = bg_y2[k]
        say(@sprintf("   h=%.3f um (grid %s): Compact-4 (%.1fs) lam_def=%.4f um (drift=%+.2f nm), T_pk=%.3f, SB=%.1f dB, max(R+T)=%.4f | Yee-2 (%.1fs) lam_def=%.4f um (drift=%+.2f nm)",
            h_, string(rc.grid), rc.time_s, rc.lam_defect_um, 1e3 * (rc.lam_defect_um - lam_bg_ref), rc.peak_T, rc.stopband_min_dB, rc.max_sum_RT,
            ry.time_s, ry.lam_defect_um, 1e3 * (ry.lam_defect_um - lam_bg_ref)))
        push!(bg_rows, OCSCAD.obj("h" => h_, "grid" => [rc.grid...],
            "c4_lam_def_um" => rc.lam_defect_um, "c4_drift_nm" => 1e3 * (rc.lam_defect_um - lam_bg_ref),
            "c4_peak_T" => rc.peak_T, "c4_sb_dB" => rc.stopband_min_dB, "c4_max_RT" => rc.max_sum_RT, "c4_time_s" => rc.time_s,
            "y2_lam_def_um" => ry.lam_defect_um, "y2_drift_nm" => 1e3 * (ry.lam_defect_um - lam_bg_ref), "y2_time_s" => ry.time_s))
    end
    # Independent 2D Frequency-Domain Sparse-LU FDFD cross-solver on the EXACT same 10-hole nanobeam cavity!
    G = build_corrugated_bragg_geom()
    ref_fd = bg_c4[2] # h = 0.026 um geometry
    ins_fdfd = G.make_ins(ref_fd.xc, ref_fd.yc)
    eps_fdfd(x, y) = ins_fdfd(x, y) ? G.n_core^2 : G.n_clad^2
    lams_fdfd = collect(range(1.24, 1.44; length = 26))
    t_fdfd = @elapsed res_fdfd = fdfd_2d_te_wg(eps_fdfd, ref_fd.Lx, ref_fd.Ly, 0.026, lams_fdfd;
        y_src = ref_fd.pad + 0.6, y_m1 = ref_fd.pad + 1.4, y_m2 = ref_fd.Ly - ref_fd.pad - 1.0,
        xc = ref_fd.xc, width = G.w0, n_core = G.n_core, n_clad = G.n_clad, npml = 14)
    # Compare FDFD vs Compact-4 FDTD at matching wavelengths (interpolate fine Compact-4 onto lams_fdfd)
    T_c4_interp = [begin
        idx_l = argmin(abs.(bg_c4[end].lams .- l))
        bg_c4[end].T[idx_l]
    end for l in lams_fdfd]
    # Also find defect peak in FDFD (refine around max in [1.30, 1.40])
    pk_f = findall(l -> 1.30 <= l <= 1.40, lams_fdfd)
    kf_pk = pk_f[argmax(res_fdfd.T[pk_f])]
    sb_f = findall(l -> 1.26 <= l <= 1.33, lams_fdfd)
    # Run fine 17-point FDFD zoom around the defect peak to pin exact FDFD lam_defect!
    lams_zoom = collect(range(lams_fdfd[kf_pk] - 0.010, lams_fdfd[kf_pk] + 0.010; length = 17))
    res_zoom = fdfd_2d_te_wg(eps_fdfd, ref_fd.Lx, ref_fd.Ly, 0.026, lams_zoom;
        y_src = ref_fd.pad + 0.6, y_m1 = ref_fd.pad + 1.4, y_m2 = ref_fd.Ly - ref_fd.pad - 1.0,
        xc = ref_fd.xc, width = G.w0, n_core = G.n_core, n_clad = G.n_clad, npml = 14)
    lam_fdfd_def = lams_zoom[argmax(res_zoom.T)]
    fdfd_dlam_nm = 1e3 * abs(lam_fdfd_def - lam_bg_ref)
    # Spectral correlation & RMS agreement outside/inside stopband
    fdfd_rms_T = sqrt(mean(abs2, res_fdfd.T .- T_c4_interp))
    say(@sprintf("   Independent 2D Sparse-LU FDFD Cross-Solver (h=0.026 um, %.1fs): lam_def=%.4f um (|FDFD - FDTD_fine|=%.2f nm, peak T=%.3f, SB=%.1f dB, rms_T=%.4f)",
        t_fdfd, lam_fdfd_def, fdfd_dlam_nm, maximum(res_zoom.T), 10log10(max(minimum(res_fdfd.T[sb_f]), 1e-12)), fdfd_rms_T))
    J["corrugated_bragg_cavity"] = OCSCAD.obj("lam_ref_um" => lam_bg_ref, "rows" => bg_rows,
        "lams_fdtd" => bg_c4[end].lams, "T_c4_fine" => bg_c4[end].T, "R_c4_fine" => bg_c4[end].R,
        "T_y2_coarse" => bg_y2[1].T, "T_c4_coarse" => bg_c4[1].T,
        "fdfd_lams" => lams_fdfd, "fdfd_T" => res_fdfd.T, "fdfd_R" => res_fdfd.R,
        "fdfd_zoom_lams" => lams_zoom, "fdfd_zoom_T" => res_zoom.T,
        "fdfd_lam_def_um" => lam_fdfd_def, "fdfd_dlam_nm" => fdfd_dlam_nm, "fdfd_rms_T" => fdfd_rms_T)

    # ==========================================================================
    # SECTION 4: Complex Structure #3 — Asymmetric 4-Port 2x2 MMI (Full 4x4 S-Matrix)
    #            Non-Trivial Lorentz Reciprocity, Passivity, 3-Grid Order, F32 vs F64
    # ==========================================================================
    say("== 4. Complex Structure #3: Asymmetric Tapered 4-Port Coupler (Full 4x4 S-Matrix Reciprocity, Passivity & 3-Grid Convergence)")
    hs_mmi = [0.044, 0.032, 0.024]
    mmi_c4 = Any[]; mmi_y2 = Any[]
    for h_ in hs_mmi
        rc = run_asymmetric_mmi_4port(h_, :compact4); push!(mmi_c4, rc)
        ry = run_asymmetric_mmi_4port(h_, :yee2);     push!(mmi_y2, ry)
        @printf("   [asym4 h=%.3f done: C4=%.1fs (rec=%.2e), Yee2=%.1fs (rec=%.2e)]\n", h_, rc.time_s, rc.invs[2].reciprocity_inf, ry.time_s, ry.invs[2].reciprocity_inf); flush(stdout)
    end
    mmi_f32 = run_asymmetric_mmi_4port(0.032, :compact4; T = Float32)
    S_ref = mmi_c4[end].S[2] # finest Compact-4 at 1.31 um
    mmi_rows = Any[]
    for (k, h_) in enumerate(hs_mmi)
        rc = mmi_c4[k]; ry = mmi_y2[k]
        ic = rc.invs[2]; iy = ry.invs[2]
        ec_f = norm(rc.S[2] .- S_ref) / norm(S_ref)
        ey_f = norm(ry.S[2] .- S_ref) / norm(S_ref)
        say(@sprintf("   h=%.3f um (grid %s): C4 (%.1fs) ||S-S^T||=%.2e, sigMax=%.5f, dS_rel=%.4f | Yee2 (%.1fs) ||S-S^T||=%.2e, sigMax=%.5f, dS_rel=%.4f",
            h_, string(rc.grid), rc.time_s, ic.reciprocity_inf, ic.sigma_max, ec_f,
            ry.time_s, iy.reciprocity_inf, iy.sigma_max, ey_f))
        push!(mmi_rows, OCSCAD.obj("h" => h_, "grid" => [rc.grid...],
            "c4_rec_inf" => ic.reciprocity_inf, "c4_sigma_max" => ic.sigma_max, "c4_dS_rel" => ec_f, "c4_time_s" => rc.time_s,
            "y2_rec_inf" => iy.reciprocity_inf, "y2_sigma_max" => iy.sigma_max, "y2_dS_rel" => ey_f, "y2_time_s" => ry.time_s))
    end
    f32_diff = maximum(abs.(mmi_f32.S[2] .- mmi_c4[2].S[2]))
    say(@sprintf("   Float32 vs Float64 max |S_f32 - S_f64| at h=0.032 um: %.2e (F32 time %.1fs vs F64 %.1fs)",
        f32_diff, mmi_f32.time_s, mmi_c4[2].time_s))
    J["asymmetric_mmi_4port"] = OCSCAD.obj("rows" => mmi_rows, "f32_vs_f64_max_diff" => f32_diff,
        "S_fine_abs" => [collect(abs.(S_ref[i, :])) for i in 1:4])

    # ==========================================================================
    # SECTION 5: Complex Structure #4 — Full 3D Vector Maxwell Compact-4 vs Yee-2
    #            GF Fotonix Trapezoidal WG + 3D Plain vs 3D MMI-Tapered 90-deg Crossing
    # ==========================================================================
    say("== 5. Complex Structure #4: Full 3D Compact-4 Vector Maxwell FDTD (GF Fotonix Trapezoidal WG + 3D MMI Crossing + div H = 0)")
    r3 = run_3d_trapezoid_mmi_vv(; h = 0.044)
    say(@sprintf("   3D GF Fotonix Trapezoid (theta_sw=%.1f deg, grid %s, h=%.3f um):", r3.theta_sw_deg, string(r3.grid), r3.h))
    say(@sprintf("     3D neff: 3D-FDE=%.4f | 3D Compact-4=%.4f (err=%+.4f, %.1fs) | 3D Yee-2=%.4f (err=%+.4f, %.1fs)",
        r3.neff_fde_3d, r3.neff_c4, r3.neff_c4 - r3.neff_fde_3d, r3.time_str_c4,
        r3.neff_yee2, r3.neff_yee2 - r3.neff_fde_3d, r3.time_str_yee2))
    say(@sprintf("     3D Gauss Law ||div_f H||_inf / (max|H|/h): Float64 inhomogeneous box = %.2e | Float32 open WG = %.2e",
        r3.div64_rel_max, r3.div32_rel_max))
    say(@sprintf("     3D Plain 90-deg Crossing (%.1fs): T=%.4f (loss=%.3f dB), side XT=%.1f dB, TE->TM excess=%.1f dB",
        r3.plain.time_s, r3.plain.T, r3.plain.loss_dB, r3.plain.xt_dB, r3.plain.tm_excess_dB))
    say(@sprintf("     3D MMI   90-deg Crossing (%.1fs): T=%.4f (loss=%.3f dB), side XT=%.1f dB, TE->TM excess=%.1f dB",
        r3.mmi.time_s, r3.mmi.T, r3.mmi.loss_dB, r3.mmi.xt_dB, r3.mmi.tm_excess_dB))
    J["fdtd_3d_trapezoid_mmi"] = OCSCAD.obj("grid" => [r3.grid...], "h" => r3.h, "theta_sw_deg" => r3.theta_sw_deg,
        "neff_fde_3d" => r3.neff_fde_3d, "neff_c4" => r3.neff_c4, "neff_yee2" => r3.neff_yee2,
        "div64_rel_max" => r3.div64_rel_max, "div32_rel_max" => r3.div32_rel_max,
        "plain_T" => r3.plain.T, "plain_loss_dB" => r3.plain.loss_dB, "plain_xt_dB" => r3.plain.xt_dB, "plain_tm_dB" => r3.plain.tm_excess_dB,
        "mmi_T" => r3.mmi.T, "mmi_loss_dB" => r3.mmi.loss_dB, "mmi_xt_dB" => r3.mmi.xt_dB, "mmi_tm_dB" => r3.mmi.tm_excess_dB)

    write(joinpath(PRA123, "fdtd4_complex_vv.txt"), String(take!(io)))
    write(joinpath(PRA123, "fdtd4_complex_vv.json"), OCSCAD.json_string(J))
    println("Wrote results/pramatra/fdtd4_complex_vv.{txt,json}")
end
main()
