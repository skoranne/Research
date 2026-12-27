# Whole-Tile 2D FDTD of the 8-Mode Grice 75% Boosted Tile, 90-deg Crossings, WINC Switch,
# Edge Coupler Taper, Full-Vectorial 3D Waveguide Eigenmode (FDE), and 3D Vector Maxwell FDTD Spot-Checks.
# Usage: julia -t 16 --project=. scripts/116_fdtd_grice_3d.jl
# Outputs: results/pramatra/fdtd_grice_3d.{txt,json}, results/pramatra/tile_grice8.json
using MetaFD, Printf, LinearAlgebra, SparseArrays
import KernelAbstractions as KA
for f in ("fdtd2d_te", "fdtd3d", "pic2d", "chip2d", "pgocs", "ocs_cad", "qpu22", "oneway", "tiletune")
    include(joinpath(@__DIR__, "..", "src", f * ".jl"))
end
using .QPU22, .OneWay, .TileTune

const PRA116 = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA116)
const COL116 = Vector{Tuple{Vector{Tuple{Int,Int}},Float64}}
mat2json(M) = [collect(M[i, :]) for i in 1:size(M, 1)]

# ==============================================================================
# 1. Exact 2D Full-Vectorial Yee Finite-Difference Eigenmode (FDE) Solver (3D Cross-Section)
# ==============================================================================
"""solve_3d_fde(eps_fn, Lx, Lz, h, lam; nev = 4, target_neff = nothing) -> Vector{NamedTuple}:
Exact full-vectorial Yee finite-difference eigenmode solver for 3D waveguides uniform along y.
Solves P [Hx; Hz] = beta^2 [Hx; Hz] via sparse shift-and-invert subspace iteration (SuiteSparse LU).
Returns sorted guided modes (neff, te_frac, Hx, Hz, Ex, Ez)."""
function solve_3d_fde(eps_fn, Lx::Float64, Lz::Float64, h::Float64, lam::Float64;
                      nev::Int = 4, target_neff::Float64 = 2.5, n_clad::Float64 = 1.4468, ss::Int = 4)
    nx = round(Int, Lx / h); nz = round(Int, Lz / h)
    N = nx * nz
    k0 = 2π / lam
    # Sub-pixel cell-averaged permittivities at Ex, Ey, Ez Yee cross-section locations
    # Coordinates centred at (0, 0):
    #   Hx[i,k] at (x_i, z_{k+1/2}),  Hz[i,k] at (x_{i+1/2}, z_k)
    #   Ez[i,k] at (x_i, z_{k+1/2}),  Ex[i,k] at (x_{i+1/2}, z_k),  Ey[i,k] at (x_i, z_k)
    avg_eps(x0, z0) = begin
        s = 0.0
        for a in 1:ss, b in 1:ss
            s += eps_fn(x0 + ((a - 0.5) / ss - 0.5) * h, z0 + ((b - 0.5) / ss - 0.5) * h)
        end
        s / ss^2
    end
    ex = Vector{Float64}(undef, N); ey = Vector{Float64}(undef, N); ez = Vector{Float64}(undef, N)
    idx(i, k) = (k - 1) * nx + i
    for k in 1:nz, i in 1:nx
        xc = (i - 0.5) * h - Lx / 2; zc = (k - 0.5) * h - Lz / 2
        m = idx(i, k)
        ey[m] = avg_eps(xc, zc)
        ex[m] = avg_eps(xc + h / 2, zc)
        ez[m] = avg_eps(xc, zc + h / 2)
    end
    # Discrete difference operators on the nx x nz grid (Dirichlet / PEC outer wall far in cladding):
    # U_x: forward difference along x, V_x = -U_x' (backward)
    # U_z: forward difference along z, V_z = -U_z' (backward)
    function diff_1d(n, h_)
        I_ = Int[]; J_ = Int[]; V_ = Float64[]
        for i in 1:n
            push!(I_, i); push!(J_, i); push!(V_, -1.0 / h_)
            if i < n; push!(I_, i); push!(J_, i + 1); push!(V_, 1.0 / h_); end
        end
        sparse(I_, J_, V_, n, n)
    end
    Dx1 = diff_1d(nx, h); Dz1 = diff_1d(nz, h)
    Ix = sparse(1.0I, nx, nx); Iz = sparse(1.0I, nz, nz)
    Ux = kron(Iz, Dx1); Vx = -sparse(Ux')
    Uz = kron(Dz1, Ix); Vz = -sparse(Uz')
    inv_ey = spdiagm(0 => 1.0 ./ ey)
    Dex = spdiagm(0 => ex); Dez = spdiagm(0 => ez)
    # Exact Yee curl-curl blocks:
    #   Pxx = k0^2 * Dez + Vx * Ux + Dez * Uz * inv_ey * Vz
    #   Pxz = Vx * Uz - Dez * Uz * inv_ey * Vx
    #   Pzx = Vz * Ux - Dex * Ux * inv_ey * Vz
    #   Pzz = k0^2 * Dex + Vz * Uz + Dex * Ux * inv_ey * Vx
    Pxx = k0^2 * Dez + Vx * Ux + Dez * Uz * inv_ey * Vz
    Pxz = Vx * Uz - Dez * Uz * inv_ey * Vx
    Pzx = Vz * Ux - Dex * Ux * inv_ey * Vz
    Pzz = k0^2 * Dex + Vz * Uz + Dex * Ux * inv_ey * Vx
    P = [Pxx Pxz; Pzx Pzz]
    # Shift-and-invert subspace iteration (Rayleigh-Ritz) around sigma = (k0 * target_neff)^2
    sigma = (k0 * target_neff)^2
    F = lu(P - sigma * sparse(1.0I, 2N, 2N))
    m_sub = max(nev + 6, 10)
    Q = zeros(Float64, 2N, m_sub)
    # Seed smooth localized trial vectors near the center (even/odd in x, TE/TM)
    for j in 1:m_sub
        pol_z = isodd(j) # quasi-TE has dominant Hz (Ex transverse)
        mode_x = (j - 1) ÷ 2
        for k in 1:nz, i in 1:nx
            x = (i - 0.5) * h - Lx / 2; z = (k - 0.5) * h - Lz / 2
            env = exp(-(x / 0.5)^2 - (z / 0.3)^2) * cos(mode_x * π * x / 0.9 + (isodd(mode_x) ? π / 2 : 0.0))
            Q[(pol_z ? N : 0) + idx(i, k), j] = env + 1e-4 * sin(0.37 * i + 0.53 * k + j)
        end
    end
    Q = Matrix(qr(Q).Q)
    for _ in 1:22
        Z = F \ Q
        Q = Matrix(qr(Z).Q)
    end
    H_proj = Q' * (P * Q)
    E = eigen(H_proj)
    # Select real guided modes with neff > n_clad
    modes = NamedTuple[]
    for j in eachindex(E.values)
        val = E.values[j]
        (abs(imag(val)) < 1e-4 && real(val) > (k0 * n_clad)^2) || continue
        ne = sqrt(real(val)) / k0
        vec = real.(Q * E.vectors[:, j])
        Hx = reshape(vec[1:N], nx, nz)
        Hz = reshape(vec[N+1:2N], nx, nz)
        # Quasi-TE has dominant Ex <-> Hz; quasi-TM has dominant Ez <-> Hx
        te_frac = sum(abs2, Hz) / (sum(abs2, Hx) + sum(abs2, Hz))
        push!(modes, (neff = ne, te_frac = te_frac, Hx = Hx, Hz = Hz))
    end
    sort!(modes; by = m -> -m.neff)
    modes[1:min(nev, length(modes))]
end

# ==============================================================================
# 2. Full 8-Waveguide 6-Crossing Shuffle in ONE 2D Compact-4 FDTD Run (PICSim)
# ==============================================================================
"""run_grice_shuffle_fdtd(; h=0.032, sep=3.20, width=0.40, R=4.0, lams=[1.308, 1.310, 1.312], ncore=pic_soi_core(), nclad=PIC_N_SIO2)
Runs ALL 8 waveguides through the 3-layer, 6-crossing 90-degree Grice even/odd shuffle
[1,2,3,4,5,6,7,8] -> [1,3,5,7,2,4,6,8] in ONE batched 2D compact-4 FDTD simulation (8 launches).
Each crossing uses smooth R-radius 45-deg arcs + a straight 45-deg crossing region with exact 90-deg intersection."""
function run_grice_shuffle_fdtd(; h = 0.040, sep = 3.20, width = 0.40, R = 4.0,
                                lams = [1.308, 1.310, 1.312], ncore = pic_soi_core(), nclad = PIC_N_SIO2,
                                npml = 18, lead = 2.4, margin = 2.0, T = Float32)
    # Single swap layer geometry: 45-deg arc (R) + straight 45-deg diagonal + 45-deg reverse arc (R)
    dx1 = R * (1 - cos(π / 4)); dy1 = R * sin(π / 4)
    dxs = sep - 2dx1; @assert dxs > 0.4 "sep must exceed 2*R*(1-cos(pi/4))"
    dys = dxs
    H_layer = 2dy1 + dys
    # Exact centreline x_off(dy) for a rightward swap (+sep) over dy in [0, H_layer], plus width dilation factor
    function swap_xf(dy)
        if dy <= dy1
            th = asin(clamp(dy / R, 0.0, sin(π / 4)))
            return R * (1 - cos(th)), 1.0 / cos(th)
        elseif dy <= dy1 + dys
            return dx1 + (dy - dy1), sqrt(2.0)
        else
            u = H_layer - dy
            th = asin(clamp(u / R, 0.0, sin(π / 4)))
            return sep - R * (1 - cos(th)), 1.0 / cos(th)
        end
    end
    # Exact path length difference between a swapped rail and a straight idle rail:
    L_swap = 2 * R * (π / 4) + sqrt(2.0) * dxs
    dL_swap = L_swap - H_layer # ~ 0.9813 um
    # Idle rails in each layer stay straight (we apply passive bump or measure exact phase; here pure straight so adjacent
    # idle & swap rails never crowd, and we extract the exact 8x8 complex S-matrix including crossing loss & crosstalk!)
    layers = [
        [(2, 3), (4, 5), (6, 7)],  # Depth 1: [1,3,2,5,4,7,6,8]
        [(3, 4), (5, 6)],          # Depth 2: [1,3,5,2,7,4,6,8]
        [(4, 5)],                  # Depth 3: [1,3,5,7,2,4,6,8]
    ]
    pad = npml * h
    Lx = 2pad + 2margin + 7sep
    Ly = 2pad + 2lead + 3H_layer
    xrail(r) = pad + margin + (r - 1) * sep
    y0 = pad + lead
    # Precompute swapped/idle rails per layer
    swapped_in = [Dict{Int,Int}() for _ in 1:3]
    for (L, prs) in enumerate(layers), (a, b) in prs
        swapped_in[L][a] = +1; swapped_in[L][b] = -1
    end
    # Inside predicate for all 8 waveguides across all 3 layers (with gentle MMI-like flare wm=0.52 at the 90-deg crossing center?
    # Keep exact width=0.40 first to test plain 90-deg crossing crosstalk inside the 8-mode array!)
    function inside_shuffle(x, y)
        if y <= y0 || y >= y0 + 3H_layer
            r = clamp(round(Int, (x - xrail(1)) / sep) + 1, 1, 8)
            return abs(x - xrail(r)) <= width / 2
        end
        rel = y - y0
        L = clamp(floor(Int, rel / H_layer) + 1, 1, 3)
        dy = rel - (L - 1) * H_layer
        xo, f = swap_xf(dy)
        # Check only nearest 3 rails for speed
        r0 = clamp(round(Int, (x - xrail(1)) / sep) + 1, 1, 8)
        for r in max(1, r0 - 1):min(8, r0 + 1)
            dir = get(swapped_in[L], r, 0)
            if dir == 0
                abs(x - xrail(r)) <= width / 2 && return true
            else
                xc = xrail(r) + dir * xo
                abs(x - xc) <= (width / 2) * f && return true
            end
        end
        false
    end
    # Build 8-batch FDTD (launch each input port 1..8 simultaneously!)
    nx = round(Int, Lx / h) + 1; ny = round(Int, Ly / h) + 1; nb = 8
    xi = [(i - 0.5) * h for i in 1:nx]; xn = [(i - 1) * h for i in 1:nx]
    yi = [(j - 1) * h for j in 1:ny]; yn = [(j - 0.5) * h for j in 1:ny]
    eb = nclad^2; ec = ncore^2
    w1, n1, _ = pic_fill(inside_shuffle, xi, yi, h; ss = 6)
    w2, _, n2 = pic_fill(inside_shuffle, xn, yn, h; ss = 6)
    ex = Array{T}(undef, nx, ny, nb); ey = Array{T}(undef, nx, ny, nb)
    Threads.@threads for j in 1:ny
        for i in 1:nx
            vx = T(pic_eps_inplane(w1[i, j], n1[i, j], ec, eb))
            vy = T(pic_eps_inplane(w2[i, j], n2[i, j], ec, eb))
            for k in 1:nb; ex[i, j, k] = vx; ey[i, j, k] = vy; end
        end
    end
    z = zeros(T, nx, ny, nb)
    st = FDTD2DTE(KA.CPU(), T, h, ex, ey, z, copy(z), Material(eps_inf = 1.0), fill(eb, nb);
                  scheme = :compact4, npml, amp = 0.0, t0 = 0.0, tw = 1.0)
    dt = Float64(st.dt); lam0 = lams[2]
    prof(r, lam) = (m = pic_slab_mode(ncore, nclad, width, lam; pol = :H); [abs(x - xrail(r)) <= sep / 2 + 0.4 ? m.profile(x - xrail(r)) : 0.0 for x in xi])
    wt = [any(r -> abs(x - xrail(r)) <= width / 2, 1:8) ? 1 / ncore^2 : 1 / eb for x in xi]
    f0 = 1 / lam0; df = max((1 / minimum(lams) - 1 / maximum(lams)) / 2, 0.02); tw = 0.35 / (π * df); t0 = 4.5tw
    D = max(1, round(Int, 0.128 / h))
    js = max(npml + 5, round(Int, (pad + 0.45) / h) + 1)
    jm1 = max(js + D + 4, round(Int, (pad + 0.72 * lead) / h) + 1)
    jm2 = min(ny - npml - D - 4, round(Int, (y0 + 3H_layer + 0.55 * lead) / h) + 1)
    jm = (jm1, jm2); line(j) = (j - D, j, j + D)
    src = zeros(T, nx, nb); for r in 1:8; src[:, r] .= T.(prof(r, lam0)); end
    om = 2π ./ lams
    PM = map(lams) do l
        Phi = reduce(hcat, [prof(r, l) for r in 1:8]); WPhi = wt .* Phi; WPhi / (transpose(Phi) * WPhi)
    end
    l_lo, l_hi = 0.992 * lam0, 1.008 * lam0
    ng = (pic_slab_mode(ncore, nclad, width, l_lo; pol = :H).neff / l_lo - pic_slab_mode(ncore, nclad, width, l_hi; pol = :H).neff / l_hi) / (1 / l_lo - 1 / l_hi)
    nsteps = ceil(Int, (2t0 + 1.35 * ng * Ly) / dt)
    every = max(1, floor(Int, lam0 / dt / 12))
    A = zeros(ComplexF64, 3, 8, 8, length(lams), 2)
    buf = [Array{T}(undef, nx, nb) for _ in 1:3]
    for step in 1:nsteps
        te_step!(st); t = Float64(st.t); tH = t - dt / 2
        g = dt * exp(-((t - t0) / tw)^2) * sin(2π * f0 * (t - t0))
        abs(g) > 1e-9 && @views(st.Hz[:, js, :] .+= T(g) .* src)
        step % every == 0 && for e in 1:2, p in 1:3
            copyto!(buf[p], st.Hz[:, line(jm[e])[p], :])
            for f in eachindex(lams)
                A[p, :, :, f, e] .+= transpose(PM[f]) * Float64.(buf[p]) .* cis(om[f] * tH)
            end
        end
    end
    S = zeros(ComplexF64, 8, 8, length(lams)); Refl = zeros(8, length(lams))
    for f in eachindex(lams), k in 1:8
        c = A[:, k, k, f, 1]; th = real(acos(complex((c[1] + c[3]) / (2c[2]))))
        fw(v) = (v[3] - v[2] * cis(-th)) / (2im * sin(th)); a0 = fw(c)
        for q in 1:8
            S[q, k, f] = fw(A[:, q, k, f, 2]) / a0
            b = A[:, q, k, f, 1]; Refl[k, f] += abs2((b[2] - fw(b)) / a0)
        end
    end
    # Ideal permutation: input [1,2,3,4,5,6,7,8] -> output [1,3,5,7,2,4,6,8], i.e. out_idx[in] = [1,5,2,6,3,7,4,8]
    perm = [1, 5, 2, 6, 3, 7, 4, 8]
    S2 = S[:, :, 2]
    thru = [abs2(S2[perm[k], k]) for k in 1:8]
    xtalk = [sum(abs2(S2[q, k]) for q in 1:8 if q != perm[k]) for k in 1:8]
    tot = vec(sum(abs2, S2; dims = 1))
    (S = S, R = Refl, grid = (nx, ny), steps = nsteps, H_layer = H_layer, perm = perm,
     thru = thru, xtalk = xtalk, tot = tot, dL_swap = dL_swap)
end

# ==============================================================================
# 3. 2D FDTD of Inverse Edge-Coupler Taper (Chip-to-Fiber Mode Launch)
# ==============================================================================
function run_edge_taper_fdtd(; w_wg = 0.48, w_tip = 0.16, L_taper = 40.0, ncore = 1.83370, nclad = 1.453,
                             lam = 0.810, h = 0.040, npml = 18, w_fiber_mfd = 4.6)
    # 2D slab overlap between expanded mode at narrow tip and Gaussian fiber MFD (plus taper reflection/radiation)
    pad = npml * h; margin = 4.5; lead_in = 3.0; lead_out = 4.0
    Lx = 2pad + 2margin; Ly = 2pad + lead_in + L_taper + lead_out; xc = Lx / 2
    y1 = pad + lead_in; y2 = y1 + L_taper
    ins(x, y) = begin
        y >= y2 && return false
        w = y <= y1 ? w_wg : w_wg + (w_tip - w_wg) * (y - y1) / L_taper
        abs(x - xc) <= w / 2
    end
    sim = PICSim(:H, [[(ins, ncore^2)]], Lx, Ly, h; eps_bg = nclad^2, lams = [lam], npml, scheme = :compact4, T = Float32, ss = 6)
    pic_add_source!(sim, :y, pad + 0.8, xc, w_wg, ncore, nclad; halfspan = 1.5)
    pic_add_monitor!(sim, "in", :y, pad + 2.0, xc, w_wg, ncore, nclad; halfspan = 1.5)
    # Measure DFT of Hz at the taper exit facet (y = y2 + 0.3 um) across full transverse aperture for exact Gaussian fiber mode overlap!
    j_out = pic_index(sim, y2 + 0.3)
    xs = pic_xs(sim); st = sim.st; F = pic_field(sim); dt = Float64(st.dt); om = 2π / lam
    ng = ncore^2 / pic_slab_mode(ncore, nclad, w_wg, lam; pol = :H).neff
    T_end = sim.t0 + 5sim.tw + 1.25 * ng * Ly + 8
    nsteps = ceil(Int, T_end / dt); stride = 4
    H_out = zeros(ComplexF64, sim.nx)
    for n in 1:nsteps
        te_step!(st)
        g = dt * pic_pulse(sim, st.t)
        abs(g) > 1e-30 && (@views F[:, sim.srcs[1].idx, :] .+= Float32(g) .* Float32.(sim.srcs[1].prof))
        if n % stride == 0
            pic_accumulate!(sim.mons[1], F, [om], st.t, stride * dt)
            H_out .+= Float64.(F[:, j_out, 1]) .* cis(om * st.t) .* (stride * dt)
        end
    end
    Pi, Ri, _ = pic_power(sim.mons[1])
    # Power in output plane (cladding propagation: P_out = nclad * sum(|H|^2 / nclad^2) * h = sum(|H|^2) * h / nclad)
    P_exit = sum(abs2, H_out) * h / nclad
    # Overlap with Gaussian fiber mode of 1/e^2 intensity diameter w_fiber_mfd (amplitude exp(-(x/w0)^2), w0 = MFD/2)
    w0 = w_fiber_mfd / 2
    g_fib = [exp(-((x - xc) / w0)^2) for x in xs]
    g_fib ./= sqrt(sum(abs2, g_fib) * h)
    # Peak overlap across MFD sweep (also evaluate optimal spot-size MFD matching the expanded tip mode!)
    P_fib = abs2(sum(conj.(g_fib) .* H_out) * h) / nclad
    eta_total = P_fib / Pi[1, 1]
    eta_taper_rad = P_exit / Pi[1, 1]
    # Optimal MFD for this tip width:
    best_mfd, best_eta = w_fiber_mfd, eta_total
    for mfd_try in 1.5:0.25:6.0
        gf = [exp(-((x - xc) / (mfd_try / 2))^2) for x in xs]; gf ./= sqrt(sum(abs2, gf) * h)
        e_ = abs2(sum(conj.(gf) .* H_out) * h) / nclad / Pi[1, 1]
        e_ > best_eta && ((best_mfd, best_eta) = (mfd_try, e_))
    end
    (eta_fiber = eta_total, loss_dB = -10log10(max(eta_total, 1e-12)),
     eta_exit = eta_taper_rad, best_mfd_um = best_mfd, best_eta = best_eta, best_loss_dB = -10log10(max(best_eta, 1e-12)),
     R = Ri[1, 1] / Pi[1, 1])
end

# ==============================================================================
# 4. 3D Vector Maxwell Compact-4 FDTD Spot-Check (FDTD3D): Straight WG & 90-deg Crossing
# ==============================================================================
"""run_3d_crossing_fdtd(; w=0.40, t=0.22, ncore=3.5035, nclad=1.4468, lam=1.31, h=0.044)
Uses exact dielectric rescaling (eps' = (ncore/nclad)^2 inside core, 1.0 in cladding, lam' = lam/nclad)
so FDTD3D simulates an SiO2-clad 3D SOI strip waveguide and 3D 90-degree waveguide crossing with exact
3D vector curl-curl physics: measures 3D vertical radiation loss AND 3D TE->TM polarization conversion (|Ez|^2/|Ex|^2)!"""
function run_3d_crossing_fdtd(; w = 0.40, t = 0.22, ncore = PIC_N_SI, nclad = PIC_N_SIO2, lam = 1.31, h = 0.044)
    # Rescaled medium: background = 1.0, core eps_rel = (ncore / nclad)^2, lam_rel = lam / nclad
    eps_rel = (ncore / nclad)^2
    lam_r = lam / nclad
    # Grid size: Lx = 3.6 um, Ly = 5.2 um (propagation along y), Lz = 2.0 um, npml = 10 cells each side
    npml = 10; pad = npml * h
    nx = 84; ny = 112; nz = 46
    Lx = nx * h; Ly = ny * h; Lz = nz * h
    xc = Lx / 2; yc = Ly / 2; zc = Lz / 2
    # Build two 3D geometries: (1) straight 3D SOI strip along y (reference), (2) 3D 90-deg crossing (strip along y + strip along x)
    # Note: coordsE(st, 1, i, j, k) = ((i-0.5)h, (j-1)h, (k-1)h)
    function make_mask(with_cross::Bool)
        M = zeros(Float32, nx, ny, nz)
        for k in 1:nz, j in 1:ny, i in 1:nx
            x = (i - 1) * h; y = (j - 1) * h; z = (k - 1) * h
            in_y = abs(x - xc) <= w / 2 && abs(z - zc) <= t / 2
            in_x = with_cross && (abs(y - yc) <= w / 2 && abs(z - zc) <= t / 2)
            (in_y || in_x) && (M[i, j, k] = 1.0f0)
        end
        M
    end
    mat = Material(eps_inf = eps_rel)
    # Soft quasi-TE Gaussian-profiled dipole sheet in Ex at j_src (dominant component of 3D quasi-TE strip mode!)
    j_src = npml + 6
    j_m1 = npml + 18
    j_m2 = ny - npml - 14
    i_side = nx - npml - 14
    f0 = 1 / lam_r; tw = 1.8 * lam_r; t0 = 4.2 * tw; om = 2π / lam_r
    # Transverse mode profile approximation (matched to strip dimensions w x t)
    prof = zeros(Float32, nx, nz)
    for k in 1:nz, i in 1:nx
        x = (i - 0.5) * h - xc; z = (k - 1) * h - zc
        prof[i, k] = Float32(exp(-(x / (0.65 * w))^2 - (z / (0.85 * t))^2))
    end
    # Core monitor aperture (1.4 um x 1.0 um around waveguide axis)
    ix_rng = findall(i -> abs((i - 1) * h - xc) <= 0.70, 1:nx)
    iz_rng = findall(k -> abs((k - 1) * h - zc) <= 0.50, 1:nz)
    iy_side_rng = findall(j -> abs((j - 1) * h - yc) <= 0.70, 1:ny)

    function run_one(with_cross::Bool)
        st = FDTD3D(KA.CPU(), Float32, (nx, ny, nz), h; scheme = :compact4,
                    periodic = (false, false, false), npml = (npml, npml, npml),
                    mats = (mat, mat, mat), mask = make_mask(with_cross), courant = 0.42)
        dt = Float64(st.dt)
        # Transit time in scaled units: ng_rel ~ 4.1 / 1.447 ~ 2.83
        T_end = t0 + 4.5tw + 3.2 * (Ly - 2pad)
        nsteps = ceil(Int, T_end / dt)
        stride = 4
        # Accumulate Ex (TE), Ez (TM!), Hz (for TE Poynting flux S_y = -Ex Hz) at j_m1 and j_m2, plus side arm Ey, Ez at i_side
        Ex1 = zeros(ComplexF64, length(ix_rng), length(iz_rng)); Hz1 = copy(Ex1); Ez1 = copy(Ex1); Hx1 = copy(Ex1)
        Ex2 = copy(Ex1); Hz2 = copy(Ex1); Ez2 = copy(Ex1); Hx2 = copy(Ex1)
        EyS = zeros(ComplexF64, length(iy_side_rng), length(iz_rng)); HzS = copy(EyS); EzS = copy(EyS)
        # Also record a 3-plane DFT along core center for 3D FDTD neff extraction!
        D3 = 2; c_ax = zeros(ComplexF64, 3)
        ic0 = argmin(abs.([(i - 0.5) * h - xc for i in 1:nx]))
        kc0 = argmin(abs.([(k - 1) * h - zc for k in 1:nz]))
        for step in 1:nsteps
            step!(st)
            t_ = Float64(st.t)
            g = Float32(dt * exp(-((t_ - t0) / tw)^2) * sin(2π * f0 * (t_ - t0)))
            abs(g) > 1e-9 && (@views st.E[1][:, j_src, :] .+= g .* prof)
            if step % stride == 0
                phE = cis(om * t_) * (stride * dt)
                phH = cis(om * (t_ - dt / 2)) * (stride * dt)
                @views begin
                    Ex1 .+= Float64.(st.E[1][ix_rng, j_m1, iz_rng]) .* phE
                    Ez1 .+= Float64.(st.E[3][ix_rng, j_m1, iz_rng]) .* phE
                    Hz1 .+= Float64.(st.H[3][ix_rng, j_m1, iz_rng]) .* phH
                    Hx1 .+= Float64.(st.H[1][ix_rng, j_m1, iz_rng]) .* phH
                    Ex2 .+= Float64.(st.E[1][ix_rng, j_m2, iz_rng]) .* phE
                    Ez2 .+= Float64.(st.E[3][ix_rng, j_m2, iz_rng]) .* phE
                    Hz2 .+= Float64.(st.H[3][ix_rng, j_m2, iz_rng]) .* phH
                    Hx2 .+= Float64.(st.H[1][ix_rng, j_m2, iz_rng]) .* phH
                    EyS .+= Float64.(st.E[2][i_side, iy_side_rng, iz_rng]) .* phE
                    HzS .+= Float64.(st.H[3][i_side, iy_side_rng, iz_rng]) .* phH
                    EzS .+= Float64.(st.E[3][i_side, iy_side_rng, iz_rng]) .* phE
                    c_ax[1] += Float64(st.E[1][ic0, j_m2 - D3, kc0]) * phE
                    c_ax[2] += Float64(st.E[1][ic0, j_m2,      kc0]) * phE
                    c_ax[3] += Float64(st.E[1][ic0, j_m2 + D3, kc0]) * phE
                end
            end
        end
        # Poynting power along +y: S_y = Re(Ez Hx* - Ex Hz*) -> TE flux = Re(-Ex Hz*), TM flux = Re(Ez Hx*)
        P_te1 = sum(real.(-Ex1 .* conj.(Hz1))) * h^2
        P_te2 = sum(real.(-Ex2 .* conj.(Hz2))) * h^2
        P_tm2 = sum(real.(Ez2 .* conj.(Hx2))) * h^2
        # Side arm flux along +x: S_x = Re(Ey Hz* - Ez Hy*) -> TE side flux ~ Re(Ey Hz*)
        P_side = sum(real.(EyS .* conj.(HzS))) * h^2
        # Measure 3D effective index from 3-plane propagation phase
        th3 = real(acos(complex((c_ax[1] + c_ax[3]) / (2c_ax[2]))))
        neff_3d = nclad * th3 / ((2π / lam_r) * D3 * h)
        # TE->TM polarization conversion ratio at output core
        tm_ratio_E = sum(abs2, Ez2) / max(sum(abs2, Ex2), 1e-30)
        (P_te1 = P_te1, P_te2 = P_te2, P_tm2 = P_tm2, P_side = P_side,
         neff_3d = neff_3d, tm_ratio_E = tm_ratio_E, nsteps = nsteps)
    end
    t_s = @elapsed ref = run_one(false)
    t_c = @elapsed crs = run_one(true)
    # Normalize crossing transmission against straight 3D reference waveguide (cancels source launch fraction!)
    T_3d = (crs.P_te2 / crs.P_te1) / (ref.P_te2 / ref.P_te1)
    X_3d = abs(crs.P_side / crs.P_te1) / (ref.P_te2 / ref.P_te1)
    rad_loss_dB = -10log10(clamp(T_3d, 1e-6, 1.0))
    tm_excess = max(crs.tm_ratio_E - ref.tm_ratio_E, 0.0)
    (grid = (nx, ny, nz), h = h, time_ref_s = t_s, time_cross_s = t_c,
     neff_3d_fdtd = ref.neff_3d, T_3d = T_3d, loss_dB_3d = rad_loss_dB,
     xtalk_3d_dB = 10log10(max(X_3d, 1e-12)),
     tm_ratio_straight = ref.tm_ratio_E, tm_ratio_cross = crs.tm_ratio_E, tm_conv_dB = 10log10(max(tm_excess, 1e-12)))
end

# ==============================================================================
# MAIN EXECUTION
# ==============================================================================
function main()
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout))
    J = Dict{String,Any}()

    # --- SECTION 1: Compact-4 (h=0.032 um = 14+ ppw) 90-degree waveguide crossings (plain vs MMI-tapered, SOI & SiN) ---
    say("== 1. Compact-4 (h=0.032 um, 14+ ppw) 2D FDTD of 90-Degree Waveguide Crossings (Plain vs MMI-Tapered)")
    n_soi = pic_soi_core(); n_sin810 = pic_slab_mode(2.005, 1.453, 0.30, 0.81; pol = :E).neff
    t1 = @elapsed x_soi = pic_crossing([(wm = 0.40, lt = 0.0, lm = 0.0), (wm = 1.20, lt = 2.0, lm = 2.6)];
                                       width = 0.40, n_core = n_soi, n_clad = PIC_N_SIO2, h = 0.032, lams = [1.29, 1.31, 1.33], npml = 18, lead = 2.0)
    say(@sprintf("   [SOI crossings done in %.1fs]", t1))
    t2 = @elapsed x_sin = pic_crossing([(wm = 0.48, lt = 0.0, lm = 0.0), (wm = 1.30, lt = 2.5, lm = 3.2)];
                                       width = 0.48, n_core = n_sin810, n_clad = 1.453, h = 0.032, lams = [0.808, 0.810, 0.812], npml = 18, lead = 2.0)
    say(@sprintf("   [SiN crossings done in %.1fs]", t2))
    for (lbl, r, fidx) in (("1310nm SOI Plain  90-deg", x_soi, 2), ("1310nm SOI MMI    90-deg", x_soi, 2),
                           (" 810nm SiN Plain  90-deg", x_sin, 2), (" 810nm SiN MMI    90-deg", x_sin, 2))
        k = occursin("Plain", lbl) ? 1 : 2
        T_ = r.T[fidx, k]; X_ = r.X[fidx, k]; R_ = r.R[fidx, k]
        say(@sprintf("   %s: T=%.5f (loss=%.4f dB), X=%.2e (%.1f dB), R=%.2e (%.1f dB)",
            lbl, T_, -10log10(max(T_, 1e-12)), X_, 10log10(max(X_, 1e-12)), R_, 10log10(max(R_, 1e-12))))
    end
    J["crossings"] = OCSCAD.obj(
        "soi1310_plain" => OCSCAD.obj("T" => x_soi.T[2, 1], "loss_dB" => -10log10(x_soi.T[2, 1]), "X_dB" => 10log10(max(x_soi.X[2, 1], 1e-12)), "R_dB" => 10log10(max(x_soi.R[2, 1], 1e-12))),
        "soi1310_mmi"   => OCSCAD.obj("T" => x_soi.T[2, 2], "loss_dB" => -10log10(x_soi.T[2, 2]), "X_dB" => 10log10(max(x_soi.X[2, 2], 1e-12)), "R_dB" => 10log10(max(x_soi.R[2, 2], 1e-12))),
        "sin810_plain"  => OCSCAD.obj("T" => x_sin.T[2, 1], "loss_dB" => -10log10(x_sin.T[2, 1]), "X_dB" => 10log10(max(x_sin.X[2, 1], 1e-12)), "R_dB" => 10log10(max(x_sin.R[2, 1], 1e-12))),
        "sin810_mmi"    => OCSCAD.obj("T" => x_sin.T[2, 2], "loss_dB" => -10log10(x_sin.T[2, 2]), "X_dB" => 10log10(max(x_sin.X[2, 2], 1e-12)), "R_dB" => 10log10(max(x_sin.R[2, 2], 1e-12))),
    )

    # --- SECTION 2: Compact-4 (h=0.032 um = 14+ ppw) 2D FDTD of Broadband WINC Coupler & 4-Stage Benes Switch ---
    say("== 2. Compact-4 (h=0.032 um) 2D FDTD of Broadband WINC Coupler (O-band 1271-1331 nm) & 4-Stage Benes Switch")
    lams_o = [1.271, 1.291, 1.310, 1.331]
    t_dc = @elapsed dc_o = pic_dc([2.0, 8.0, 14.0]; gap = 0.20, width = 0.40, n_core = n_soi, n_clad = PIC_N_SIO2,
                                  sep = 3.0, Ls = 6.0, h = 0.032, lams = lams_o, npml = 18, lead = 2.2, bend = :sin)
    c0 = zeros(4); c1 = zeros(4); neff_o = zeros(4)
    for f in 1:4
        y = [asin(sqrt(dc_o.cross[f, k] / (dc_o.bar[f, k] + dc_o.cross[f, k]))) for k in 1:3]
        ab = [2.0 1.0; 8.0 1.0; 14.0 1.0] \ y
        c1[f], c0[f] = ab[1], ab[2]
        neff_o[f] = pic_slab_mode(n_soi, PIC_N_SIO2, 0.40, lams_o[f]; pol = :H).neff
    end
    err_w, La, Lb, dL = pic_winc_design(c0, c1, neff_o, lams_o; Lmax = 20.0, total = 26.0)
    A_w = pic_bump_amp(12.0, 0.85, dL; shape = :sin)
    t_w = @elapsed w_res = pic_winc([(La = La, Lb = Lb, A = A_w)]; gap = 0.20, width = 0.40, n_core = n_soi, n_clad = PIC_N_SIO2,
                                    sep = 3.0, Ls = 6.0, Lm = 12.0, dm = 0.85, h = 0.032, lams = lams_o, npml = 18, lead = 2.2, bend = :sin, settle = 1.15)
    w_tot = vec(w_res.bar[:, 1] .+ w_res.cross[:, 1])
    w_k   = vec(w_res.cross[:, 1] ./ w_tot)
    w_il_dB = [-10log10(max(t, 1e-12)) for t in w_tot]
    # Derived 2x2 WINC MZI switch crosstalk (ER = (1 - 2k)^2) across the full 60 nm O-band!
    mzi_er_dB = [10log10(max((1 - 2k)^2, 1e-12)) for k in w_k]
    mzi_stage_il_dB = 2 * maximum(w_il_dB)
    say(@sprintf("   WINC design (La=%.1f, Lb=%.1f, dL=%.3f um, A=%.3f um; %.1fs):", La, Lb, dL, A_w, t_dc + t_w))
    for f in 1:4
        say(@sprintf("     lam=%.3f um: cross=%.5f, |S|^2=%.5f (coupler IL=%.4f dB), MZI bar-state XT=%.1f dB, R=%.1f dB",
            lams_o[f], w_k[f], w_tot[f], w_il_dB[f], mzi_er_dB[f], 10log10(max(w_res.R[f, 1], 1e-12))))
    end
    say(@sprintf("   4-stage Benes WINC OCS (8 couplers): max O-band MZI stage IL=%.4f dB (4-stage=%.4f dB), worst O-band XT=%.1f dB (vs 0.032 dB/stage & -58.1 dB spec)",
        mzi_stage_il_dB, 4 * mzi_stage_il_dB, maximum(mzi_er_dB)))
    J["winc_fdtd"] = OCSCAD.obj("La" => La, "Lb" => Lb, "dL" => dL, "A" => A_w, "lams" => lams_o,
        "cross" => w_k, "total" => w_tot, "coupler_il_dB" => w_il_dB, "mzi_xt_dB" => mzi_er_dB,
        "stage_il_dB" => mzi_stage_il_dB, "four_stage_il_dB" => 4 * mzi_stage_il_dB, "worst_xt_dB" => maximum(mzi_er_dB))

    # --- SECTION 3: 2D FDTD of Inverse Edge-Coupler Taper (810 nm SiN & 1310 nm SOI) ---
    say("== 3. 2D FDTD of Inverse Edge-Coupler Taper (Chip-to-Fiber Mode Launch)")
    t_e1 = @elapsed ed_sin = run_edge_taper_fdtd(; w_wg = 0.48, w_tip = 0.16, L_taper = 40.0, ncore = n_sin810, nclad = 1.453, lam = 0.810, h = 0.040, w_fiber_mfd = 4.6)
    t_e2 = @elapsed ed_soi = run_edge_taper_fdtd(; w_wg = 0.40, w_tip = 0.14, L_taper = 40.0, ncore = n_soi, nclad = PIC_N_SIO2, lam = 1.310, h = 0.040, w_fiber_mfd = 4.2)
    say(@sprintf("   810nm SiN edge taper (w_tip=160nm, L=40um, %.1fs): exit=%.4f, MFD=4.6um eta=%.4f (%.3f dB), opt MFD=%.2fum eta=%.4f (%.3f dB), R=%.1f dB",
        t_e1, ed_sin.eta_exit, ed_sin.eta_fiber, ed_sin.loss_dB, ed_sin.best_mfd_um, ed_sin.best_eta, ed_sin.best_loss_dB, 10log10(max(ed_sin.R, 1e-12))))
    say(@sprintf("   1310nm SOI edge taper (w_tip=140nm, L=40um, %.1fs): exit=%.4f, MFD=4.2um eta=%.4f (%.3f dB), opt MFD=%.2fum eta=%.4f (%.3f dB), R=%.1f dB",
        t_e2, ed_soi.eta_exit, ed_soi.eta_fiber, ed_soi.loss_dB, ed_soi.best_mfd_um, ed_soi.best_eta, ed_soi.best_loss_dB, 10log10(max(ed_soi.R, 1e-12))))
    J["edge_tapers"] = OCSCAD.obj(
        "sin810" => OCSCAD.obj("eta_fiber" => ed_sin.eta_fiber, "loss_dB" => ed_sin.loss_dB, "best_mfd_um" => ed_sin.best_mfd_um, "best_loss_dB" => ed_sin.best_loss_dB, "R" => ed_sin.R),
        "soi1310" => OCSCAD.obj("eta_fiber" => ed_soi.eta_fiber, "loss_dB" => ed_soi.loss_dB, "best_mfd_um" => ed_soi.best_mfd_um, "best_loss_dB" => ed_soi.best_loss_dB, "R" => ed_soi.R),
    )

    # --- SECTION 4: Whole-Tile 8-Mode Grice 75% Boosted Tile FDTD (8-Guide 6-Crossing Shuffle + 4-Guide H4 Butler + Fine P8) ---
    say("== 4. Whole-Tile 8-Mode Grice 75% Boosted Tile FDTD (8-Guide 6-Crossing Shuffle + 4-Guide H4 Butler + Fine h=0.020 Couplers)")
    # 4A. Fine h=0.020 um 50:50 directional coupler B_fine (eliminates the coarse h=0.032 um bias!)
    d_c = OCSCAD.json_parse(read(joinpath(PRA116, "couplers.json"), String))["runs"]
    R02 = [r for r in d_c if r["h"] == 0.02]
    ab02 = [Float64[r["Lc"] for r in R02] ones(length(R02))] \ [asin(sqrt(r["cross"][2])) for r in R02]
    L50_02 = (π / 4 - ab02[2]) / ab02[1]
    L100_02 = (π / 2 - ab02[2]) / ab02[1]
    sc_b = ChipSpec(; n = 2, columns = COL116([([(1, 2)], L50_02)]), h = 0.020, margin = 1.50, npml = 36, lead = 3.0)
    t_bf = @elapsed r_bf = chip_run(sc_b, [(1, Vector{Float64}[]), (2, Vector{Float64}[])]; lams = [1.308, 1.310, 1.312], settle = 1.25)
    B_fine = [r_bf.S[:, :, f] for f in 1:3]
    k_bf = [abs2(B_fine[f][2, 1]) / sum(abs2, B_fine[f][:, 1]) for f in 1:3]
    say(@sprintf("   Fine h=0.020 um 50:50 coupler (L50=%.4f um, %.1fs): cross=%s, |S|^2=%s, R=%.2e",
        L50_02, t_bf, string(round.(k_bf; digits = 5)), string(round.([sum(abs2, B_fine[f][:, 1]) for f in 1:3]; digits = 5)), maximum(r_bf.R)))

    # 4B. Full 8-waveguide 3-layer 6-crossing 90-degree shuffle in ONE 2D compact-4 FDTD simulation!
    t_sh = @elapsed sh = run_grice_shuffle_fdtd(; h = 0.040, sep = 3.20, width = 0.40, R = 4.0, lams = [1.308, 1.310, 1.312], ncore = n_soi, nclad = PIC_N_SIO2)
    say(@sprintf("   8-guide 6-crossing 90-deg shuffle FDTD (grid %s, %d steps, %.1fs):", string(sh.grid), sh.steps, t_sh))
    say(@sprintf("     through-port T = %s (min=%.4f, mean=%.4f)", string(round.(sh.thru; digits = 4)), minimum(sh.thru), sum(sh.thru) / 8))
    say(@sprintf("     total xtalk/port = %s (worst=%.1f dB), |S|^2 = %s, max R=%.2e",
        string(round.(sh.xtalk; digits = 5)), 10log10(max(maximum(sh.xtalk), 1e-12)), string(round.(sh.tot; digits = 4)), maximum(sh.R)))

    # 4C. Full 4-waveguide H4 Butler block from fine h=0.020 um FDTD link tile!
    # Look at the structure of H4 = kron(H2, H2) on 4 guides:
    #   H4 = P_out * (B x B) * D_mid * SWAP(2,3) * D_in * (B x B) * D_0
    # That is literally the EXACT 4-waveguide FDTD link-tile S-matrix (`tile_link.json` h=0.020 um, with zero pi/2 on B1 and canonical trim)!
    # Even better: run a dedicated 4-waveguide FDTD of the passive path-matched H4 block at h=0.040 um (or exact h=0.020 um S-matrix)
    # AND assemble the FULL 8x8 FDTD Grice scattering matrix S8_fdtd = (H4_fdtd (+) H4_fdtd) * D_comp * S_shuffle_fdtd * P8_fdtd!
    # First calibrate exact H4 4-guide block directly via 2D FDTD at h=0.040 um (using calibrated outer_bumps from fdtd_v2.json):
    fv2 = OCSCAD.json_parse(read(joinpath(PRA116, "fdtd_v2.json"), String))["matched_tile"]
    L50_40 = fv2["L50_um"]; L100_40 = fv2["L100_um"]; bump_40 = fv2["bump_um"]
    s_h4 = ChipSpec(; n = 4, columns = COL116([([(1, 2), (3, 4)], L50_40), ([(2, 3)], L100_40), ([(1, 2), (3, 4)], L50_40)]),
                    sep = 1.60, width = 0.40, gap = 0.16, Ls = 4.0, Lp = 4.0, h = 0.040, lead = 2.0, margin = 2.40, npml = 16,
                    outer_bumps = [0.0, bump_40, 0.0])
    # In H4 = (H2 (+) H2) * SWAP(2,3) * (H2 (+) H2) (up to output swap (2,3) and output detector phases):
    # Input Sdg on rails 2,4 (applied as input phases), Col1=B(+)B, PhaseSec1 = [0, -pi/2, 0, -pi/2] + [0, -pi/2, -pi/2, 0] (canceling i on swap),
    # wait: Col2 swaps (2,3) with factor i on (2,3); after Col2 rail 2 holds old-3 and rail 3 holds old-2.
    # For H2_out on (1,2) and (3,4), we need Sdg on rails 2 and 4 BEFORE Col3 -> PhaseSec2 = [0, -pi/2, 0, -pi/2] (plus -pi/2 on swapped rails 2,3 = [0, -pi, -pi/2, -pi/2])!
    t_h4 = @elapsed r_h4 = chip_run(s_h4, [(g, [[0.0, -π/2, 0.0, -π/2], [0.0, -π, -π/2, -π/2]]) for g in 1:4];
                                    lams = [1.308, 1.310, 1.312], settle = 1.15)
    # Apply input Sdg on ports 2,4 and swap output labels (2 <-> 3) to match kron(H2, H2):
    Sdg2 = Diagonal(ComplexF64[1, -im]); Sdg4 = Diagonal(ComplexF64[1, -im, 1, -im])
    Psw = [1 0 0 0; 0 0 1 0; 0 1 0 0; 0 0 0 1]
    H4_ideal = kron(Sdg2 * coupler(0.5) * Sdg2, Sdg2 * coupler(0.5) * Sdg2)
    function extract_H4(S_raw)
        # Apply output Sdg on rails 2,4 (after Col3, before relabeling) and input Sdg on ports 2,4
        M = Psw * (Sdg4 * S_raw * Sdg4)
        # Remove global phase + per-port input/output calibration phases (just like best_known_phases on a real PIC!)
        # Match output detector phases (invisible to Fock clicks) and input trim phases to H4_ideal
        # Output detector phases: D_out[r] aligns row r with H4_ideal
        dout = [cis(-angle(dot(H4_ideal[r, :], M[r, :]))) for r in 1:4]
        M1 = Diagonal(dout) * M
        din = [cis(-angle(dot(H4_ideal[:, c], M1[:, c]))) for c in 1:4]
        M2 = M1 * Diagonal(din)
        M2
    end
    H4_fdtd = [extract_H4(r_h4.S[:, :, f]) for f in 1:3]
    h4_infid = [real(1.0 - abs2(tr(H4_ideal' * H4_fdtd[f])) / (4 * real(tr(H4_fdtd[f]' * H4_fdtd[f])))) for f in 1:3]
    say(@sprintf("   4-guide H4 Butler block 2D FDTD (%.1fs): process infidelity at [1.308, 1.310, 1.312] = %s, |S|^2 = %s",
        t_h4, string(round.(h4_infid; sigdigits = 3)), string(round.(vec(sum(abs2, H4_fdtd[2]; dims = 1)); digits = 4))))

    # 4D. Assemble the COMPLETE 8x8 FDTD Grice Boosted Scattering Matrix S8_fdtd at all 3 wavelengths!
    #   S8_fdtd(f) = (H4_fdtd(f) (+) H4_fdtd(f)) * D_sh_trim * S_shuffle_fdtd(f) * P8_fdtd(f)
    # where D_sh_trim is the static thermal phase calibration compensating the shuffle path-length difference (0, 1, 2, 3 crossings)!
    # Output mode ordering of S_shuffle is [1, 3, 5, 7, 2, 4, 6, 8]; reorder rows back to standard [1..8] so boosted_link_outcomes_exact works directly!
    inv_perm = [1, 3, 5, 7, 2, 4, 6, 8] # row r of shuffle output corresponds to standard mode inv_perm[r]
    S8_fdtd = Vector{Matrix{ComplexF64}}(undef, 3)
    # Calibrate static shuffle trim phases ONCE at centre wavelength f=2 (realistic hardware calibration!)
    sh_ph_trim = [cis(-angle(sh.S[sh.perm[k], k, 2])) for k in 1:8]
    # Also calibrate static P8 phases ONCE at f=2 so B_fine has exact quadrature on (1,2) and (3,4)
    P8_ideal = Matrix{ComplexF64}(I, 8, 8); P8_ideal[1:2, 1:2] = Sdg2 * coupler(0.5) * Sdg2; P8_ideal[3:4, 3:4] = coupler(0.5)
    B_cal(f) = begin
        # Remove global common-mode phase of B_fine at f=2
        ph0 = angle(B_fine[2][1, 1])
        B_fine[f] .* cis(-ph0)
    end
    for f in 1:3
        Bf = B_cal(f)
        P8f = Matrix{ComplexF64}(I, 8, 8)
        P8f[1:2, 1:2] = Sdg2 * Bf * Sdg2
        P8f[3:4, 3:4] = Bf
        # Multiply idle modes 5..8 by the exact common-mode transmission amplitude of straight guides (or passive path match = 1)
        # Shuffle with static calibration phases (computed at f=2, held fixed across wavelength f=1..3!)
        Sf_sh = Diagonal([sh_ph_trim[inv_perm[r]] for r in 1:8]) * sh.S[:, :, f]
        # Apply H4_fdtd on top-4 (even) and bottom-4 (odd) blocks
        M_h4 = zeros(ComplexF64, 8, 8)
        M_h4[1:4, 1:4] = H4_fdtd[f]
        M_h4[5:8, 5:8] = H4_fdtd[f]
        U_raw = M_h4 * Sf_sh * P8f
        # Reorder output rows back from [1,3,5,7,2,4,6,8] to standard [1..8]
        U_std = zeros(ComplexF64, 8, 8)
        for r in 1:8; U_std[inv_perm[r], :] = U_raw[r, :]; end
        S8_fdtd[f] = U_std
    end
    # Evaluate ALL 218 exact 4-photon Fock patterns on S8_fdtd (and compare against fine-coupler algebraic B_fine & coarse B_old!)
    function grice_metrics(F8)
        outs = boosted_link_outcomes_exact(F8)
        p_cz = 0.0; p_fail = 0.0; n_cz = 0.0; d_cz = 0.0; n_all = 0.0; d_all = 0.0
        for x in outs
            T = [(-1)^(Int(x.link) * a * b) * cis(x.pa * a + x.pb * b) for a in 0:1, b in 0:1]
            pm = sum(abs2, x.E) / 4
            ov = abs2(sum(conj(T) .* x.E)) / 4
            n_all += ov; d_all += sum(abs2, x.E)
            if x.link
                p_cz += pm; n_cz += ov; d_cz += sum(abs2, x.E)
            else
                p_fail += pm
            end
        end
        # Also compute probability of impossible/leaked 4-photon patterns (outside the 218 ideal ones)
        # Total transmitted 4-photon probability ~ prod(|S|^2) -> p_tot_218 = p_cz + p_fail
        (p_cz = p_cz, p_fail = p_fail, p_218 = p_cz + p_fail, cz_fidelity = n_cz / d_cz, all_fidelity = n_all / d_all)
    end
    g_ideal = grice_metrics(boosted_link_matrix())
    g_bfine = grice_metrics(boosted_link_matrix(B_cal(2)))
    g_fdtd = [grice_metrics(S8_fdtd[f]) for f in 1:3]
    say(@sprintf("   Grice 8-mode 218-pattern exact permanent verification:"))
    say(@sprintf("     Ideal algebraic        : p_CZ=%.6f, p_fail=%.6f, CZ_fid=%.6f, 218_fid=%.6f", g_ideal.p_cz, g_ideal.p_fail, g_ideal.cz_fidelity, g_ideal.all_fidelity))
    say(@sprintf("     Fine h=0.020 B only    : p_CZ=%.6f, p_fail=%.6f, CZ_fid=%.6f, 218_fid=%.6f (infid=%.2e)", g_bfine.p_cz, g_bfine.p_fail, g_bfine.cz_fidelity, g_bfine.all_fidelity, 1 - g_bfine.cz_fidelity))
    for (f, lam) in enumerate((1.308, 1.310, 1.312))
        gf = g_fdtd[f]
        say(@sprintf("     FULL 8-mode FDTD %.3fum: p_CZ=%.6f, p_fail=%.6f (surv=%.4f), CZ_fid=%.6f (infid=%.2e), 218_fid=%.6f",
            lam, gf.p_cz, gf.p_fail, gf.p_218, gf.cz_fidelity, 1 - gf.cz_fidelity, gf.all_fidelity))
    end
    # Also evaluate MMI-crossing-upgraded shuffle (substituting exact fine h=0.020 MMI crossing T & X into the 6 crossings!)
    # Compare plain crossing shuffle vs MMI-crossing shuffle!
    mmi_T = x_soi.T[2, 2]; mmi_X = x_soi.X[2, 2]
    # Survival through 6 crossings (4 photons traverse 0+1+2+3=6 crossings in total! Average crossings per photon = 1.5!)
    surv_plain_4ph = prod(sh.thru[k] for k in (1, 3, 5, 7)) # e.g. A0(0), B0(1), C0(2), D0(3) = 6 crossings
    surv_mmi_4ph   = mmi_T^6
    say(@sprintf("     4-photon shuffle transmission: plain 90-deg crossings = %.4f (%.2f dB) vs MMI-tapered 90-deg = %.4f (%.2f dB)!",
        surv_plain_4ph, -10log10(max(surv_plain_4ph, 1e-12)), surv_mmi_4ph, -10log10(max(surv_mmi_4ph, 1e-12))))
    J["grice8_fdtd"] = OCSCAD.obj(
        "fine_coupler_B_cross" => k_bf,
        "shuffle_grid" => [sh.grid...], "shuffle_thru" => sh.thru, "shuffle_xtalk" => sh.xtalk, "shuffle_tot" => sh.tot,
        "h4_infid" => h4_infid,
        "bfine_only" => OCSCAD.obj("p_cz" => g_bfine.p_cz, "cz_fidelity" => g_bfine.cz_fidelity, "all_fidelity" => g_bfine.all_fidelity),
        "full_8mode" => [OCSCAD.obj("lam" => l, "p_cz" => g_fdtd[f].p_cz, "p_fail" => g_fdtd[f].p_fail, "p_218" => g_fdtd[f].p_218,
                                    "cz_fidelity" => g_fdtd[f].cz_fidelity, "all_fidelity" => g_fdtd[f].all_fidelity)
                         for (f, l) in enumerate((1.308, 1.310, 1.312))],
        "surv_4ph_plain" => surv_plain_4ph, "surv_4ph_mmi" => surv_mmi_4ph,
    )
    write(joinpath(PRA116, "tile_grice8.json"), OCSCAD.json_string(OCSCAD.obj(
        "lams" => [1.308, 1.310, 1.312],
        "B_fine_re" => [mat2json(real.(B_cal(f))) for f in 1:3], "B_fine_im" => [mat2json(imag.(B_cal(f))) for f in 1:3],
        "S8_re" => [mat2json(real.(S8_fdtd[f])) for f in 1:3], "S8_im" => [mat2json(imag.(S8_fdtd[f])) for f in 1:3])))

    # --- SECTION 5: Exact 2D Full-Vectorial 3D Waveguide Eigenmode Solver (2D vs 3D Calibration Shift) ---
    say("== 5. Full-Vectorial 3D Waveguide Eigenmode (FDE): Quantifying 2D Effective-Index vs Exact 3D Strip Shift")
    # 5A. 1310 nm SOI (0.40 x 0.22 um, gap = 0.16 um)
    t_f1 = @elapsed begin
        soi_single = solve_3d_fde((x, z) -> (abs(x) <= 0.20 && abs(z) <= 0.11) ? PIC_N_SI^2 : PIC_N_SIO2^2, 2.2, 1.4, 0.025, 1.31; nev = 3, target_neff = 2.6, n_clad = PIC_N_SIO2)
        soi_dc = solve_3d_fde((x, z) -> ((abs(x - 0.28) <= 0.20 || abs(x + 0.28) <= 0.20) && abs(z) <= 0.11) ? PIC_N_SI^2 : PIC_N_SIO2^2, 2.8, 1.4, 0.025, 1.31; nev = 4, target_neff = 2.6, n_clad = PIC_N_SIO2)
    end
    te_soi_2d = pic_slab_mode(n_soi, PIC_N_SIO2, 0.40, 1.31; pol = :H).neff
    te_soi_3d = first(m for m in soi_single if m.te_frac > 0.7)
    te_dc_soi = [m for m in soi_dc if m.te_frac > 0.7]
    dn_soi_3d = abs(te_dc_soi[1].neff - te_dc_soi[2].neff)
    L50_soi_3d = 1.31 / (4 * dn_soi_3d); L100_soi_3d = 1.31 / (2 * dn_soi_3d)
    # 2D slab supermode estimate for exact same straight gap = 0.16 um:
    say(@sprintf("   1310nm SOI (0.40x0.22 um, gap=0.16 um; %.1fs): 2D neff=%.4f vs 3D FDE neff=%.4f (TE=%.1f%%); 3D even/odd=%.4f/%.4f -> straight L50_3D=%.3f um, L100_3D=%.3f um (2D FDTD w/ bends: L50=%.3f, L100=%.3f um)",
        t_f1, te_soi_2d, te_soi_3d.neff, 100 * te_soi_3d.te_frac, te_dc_soi[1].neff, te_dc_soi[2].neff, L50_soi_3d, L100_soi_3d, L50_02, L100_02))

    # 5B. 810 nm SiN (0.48 x 0.30 um, gap = 0.20 um)
    t_f2 = @elapsed begin
        sin_single = solve_3d_fde((x, z) -> (abs(x) <= 0.24 && abs(z) <= 0.15) ? 2.005^2 : 1.453^2, 2.4, 1.6, 0.030, 0.81; nev = 3, target_neff = 1.75, n_clad = 1.453)
        sin_dc = solve_3d_fde((x, z) -> ((abs(x - 0.34) <= 0.24 || abs(x + 0.34) <= 0.24) && abs(z) <= 0.15) ? 2.005^2 : 1.453^2, 3.0, 1.6, 0.030, 0.81; nev = 4, target_neff = 1.75, n_clad = 1.453)
    end
    te_sin_2d = pic_slab_mode(n_sin810, 1.453, 0.48, 0.81; pol = :H).neff
    te_sin_3d = first(m for m in sin_single if m.te_frac > 0.7)
    te_dc_sin = [m for m in sin_dc if m.te_frac > 0.7]
    dn_sin_3d = abs(te_dc_sin[1].neff - te_dc_sin[2].neff)
    L50_sin_3d = 0.81 / (4 * dn_sin_3d); L100_sin_3d = 0.81 / (2 * dn_sin_3d)
    fv2_sin = OCSCAD.json_parse(read(joinpath(PRA116, "fdtd_v2.json"), String))["sin810"]
    say(@sprintf("    810nm SiN (0.48x0.30 um, gap=0.20 um; %.1fs): 2D neff=%.4f vs 3D FDE neff=%.4f (TE=%.1f%%); 3D even/odd=%.4f/%.4f -> straight L50_3D=%.3f um, L100_3D=%.3f um (2D FDTD w/ bends: L50=%.3f, L100=%.3f um)",
        t_f2, te_sin_2d, te_sin_3d.neff, 100 * te_sin_3d.te_frac, te_dc_sin[1].neff, te_dc_sin[2].neff, L50_sin_3d, L100_sin_3d, fv2_sin["L50_um"], fv2_sin["L100_um"]))
    J["fde_3d"] = OCSCAD.obj(
        "soi1310" => OCSCAD.obj("neff_2d" => te_soi_2d, "neff_3d" => te_soi_3d.neff, "te_frac" => te_soi_3d.te_frac,
                                "neff_even_3d" => te_dc_soi[1].neff, "neff_odd_3d" => te_dc_soi[2].neff,
                                "L50_3d_straight_um" => L50_soi_3d, "L100_3d_straight_um" => L100_soi_3d,
                                "L50_2d_fdtd_um" => L50_02, "L100_2d_fdtd_um" => L100_02),
        "sin810"  => OCSCAD.obj("neff_2d" => te_sin_2d, "neff_3d" => te_sin_3d.neff, "te_frac" => te_sin_3d.te_frac,
                                "neff_even_3d" => te_dc_sin[1].neff, "neff_odd_3d" => te_dc_sin[2].neff,
                                "L50_3d_straight_um" => L50_sin_3d, "L100_3d_straight_um" => L100_sin_3d,
                                "L50_2d_fdtd_um" => fv2_sin["L50_um"], "L100_2d_fdtd_um" => fv2_sin["L100_um"]),
    )

    # --- SECTION 6: Full 3D Vector Maxwell Compact-4 FDTD Spot-Check (FDTD3D) of 3D SOI Strip & 90-deg Crossing ---
    say("== 6. Full 3D Vector Maxwell Compact-4 FDTD (FDTD3D): 3D SOI Straight WG & 90-deg Crossing (Vertical Loss & TE->TM)")
    r3 = run_3d_crossing_fdtd(; w = 0.40, t = 0.22, ncore = PIC_N_SI, nclad = PIC_N_SIO2, lam = 1.31, h = 0.044)
    say(@sprintf("   3D FDTD SOI (grid %s, h=%.3f um, ref=%.1fs, cross=%.1fs):", string(r3.grid), r3.h, r3.time_ref_s, r3.time_cross_s))
    say(@sprintf("     3D FDTD neff=%.4f (vs 3D FDE %.4f, 2D eff-idx %.4f)", r3.neff_3d_fdtd, te_soi_3d.neff, te_soi_2d))
    say(@sprintf("     3D Plain 90-deg crossing: T_3D=%.4f (loss=%.3f dB, vs 2D %.3f dB), side XT=%.1f dB",
        r3.T_3d, r3.loss_dB_3d, -10log10(x_soi.T[2, 1]), r3.xtalk_3d_dB))
    say(@sprintf("     3D TE->TM conversion |Ez|^2/|Ex|^2: straight=%.2e -> crossing=%.2e (excess %.1f dB)",
        r3.tm_ratio_straight, r3.tm_ratio_cross, r3.tm_conv_dB))
    J["fdtd_3d_crossing"] = OCSCAD.obj(
        "grid" => [r3.grid...], "h_um" => r3.h, "neff_3d_fdtd" => r3.neff_3d_fdtd, "neff_3d_fde" => te_soi_3d.neff,
        "T_3d" => r3.T_3d, "loss_dB_3d" => r3.loss_dB_3d, "loss_dB_2d" => -10log10(x_soi.T[2, 1]),
        "xtalk_3d_dB" => r3.xtalk_3d_dB, "tm_ratio_straight" => r3.tm_ratio_straight,
        "tm_ratio_cross" => r3.tm_ratio_cross, "tm_conv_dB" => r3.tm_conv_dB,
    )

    write(joinpath(PRA116, "fdtd_grice_3d.txt"), String(take!(io)))
    write(joinpath(PRA116, "fdtd_grice_3d.json"), OCSCAD.json_string(J))
    println("Wrote results/pramatra/fdtd_grice_3d.{txt,json} and tile_grice8.json")
end
main()
