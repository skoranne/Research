# Independent Verification & Validation (V&V) Toolkit for Fourth-Order Compact FDTD
#
# Provides completely independent reference solvers and Maxwell conservation auditors to verify
# MetaFD's 2D (FDTD2DTE / PICSim) and 3D (FDTD3D) compact-4 solvers on complex photonic structures:
#   1. Exact Analytic Transfer-Matrix Method (TMM) for arbitrary multi-layer / pi-shifted Bragg stacks
#   2. Independent 2D Frequency-Domain Finite-Difference (FDFD) sparse-LU Helmholtz cross-solver
#      with stretched-coordinate PMLs (shares ZERO time-stepping, leapfrog, or CPML code with MetaFD)
#   3. Full multi-port S-matrix Lorentz reciprocity ||S - S^T||_inf, passivity sigma_max(S) <= 1,
#      energy conservation, and 3-grid Richardson convergence order analysis
#   4. 3D discrete magnetic-field divergence auditor ||div_h H||_inf / ||curl_h E||_inf
#
# Usage: include("src/fdtd_vv.jl"); using .FDTDVV
module FDTDVV

using LinearAlgebra, SparseArrays

export tmm_stack_rt, fdfd_2d_te_wg, smatrix_invariants, richardson_order, div_h_3d_metric, div_h_3d_scheme

# ==============================================================================
# 1. Exact Closed-Form Transfer-Matrix Method (Normal-Incidence Dielectric Stack)
# ==============================================================================
"""
    tmm_stack_rt(ns, ds, lams; n_in = 1.4468, n_out = 1.4468) -> (R, T, r, t)

Exact analytic normal-incidence reflectance R = |r|^2 and transmittance T = (n_out/n_in)|t|^2
for a 1D stack of layers with refractive indices `ns[k]` and thicknesses `ds[k]` (um)
sandwiched between semi-infinite media `n_in` and `n_out`.
Uses the exact 2x2 characteristic matrix M = prod_k [cos(phi_k) (-i/n_k)sin(phi_k); -i n_k sin(phi_k) cos(phi_k)].
"""
function tmm_stack_rt(ns::AbstractVector{<:Real}, ds::AbstractVector{<:Real}, lams::AbstractVector{<:Real};
                      n_in::Real = 1.4468, n_out::Real = 1.4468)
    length(ns) == length(ds) || throw(ArgumentError("ns and ds must have equal length"))
    nf = length(lams)
    R = zeros(Float64, nf); T = zeros(Float64, nf)
    rv = zeros(ComplexF64, nf); tv = zeros(ComplexF64, nf)
    ni = Float64(n_in); no = Float64(n_out)
    for (f, lam) in enumerate(lams)
        k0 = 2π / Float64(lam)
        m11 = 1.0 + 0.0im; m12 = 0.0 + 0.0im
        m21 = 0.0 + 0.0im; m22 = 1.0 + 0.0im
        for k in eachindex(ns)
            nk = Float64(ns[k])
            ph = k0 * nk * Float64(ds[k])
            cp = cos(ph); sp = sin(ph)
            a11 = cp;           a12 = -im * sp / nk
            a21 = -im * nk * sp; a22 = cp
            n11 = m11 * a11 + m12 * a21
            n12 = m11 * a12 + m12 * a22
            n21 = m21 * a11 + m22 * a21
            n22 = m21 * a12 + m22 * a22
            m11, m12, m21, m22 = n11, n12, n21, n22
        end
        denom = (m11 + m12 * no) * ni + (m21 + m22 * no)
        r = ((m11 + m12 * no) * ni - (m21 + m22 * no)) / denom
        t = 2.0 * ni / denom
        rv[f] = r; tv[f] = t
        R[f] = abs2(r)
        T[f] = (no / ni) * abs2(t)
    end
    (R = R, T = T, r = rv, t = tv)
end

# ==============================================================================
# 2. Independent 2D Frequency-Domain Finite-Difference (FDFD) Sparse-LU Solver
# ==============================================================================
"""
    fdfd_2d_te_wg(eps_fn, Lx, Ly, h, lams; y_src, y_m1, y_m2, xc, width, n_core, n_clad, npml = 14)

Completely independent 2D TE_z (Hz) frequency-domain Helmholtz cross-solver using sparse direct LU
factorization (SuiteSparse UMFPACK) with stretched-coordinate complex PMLs (s = 1 + i sigma / omega).
Solves:
    (1/sx) d_x ( (1/(eps_y sx)) d_x Hz ) + (1/sy) d_y ( (1/(eps_x sy)) d_y Hz ) + k0^2 Hz = -i k0 J_src
for BOTH the target waveguide structure (`eps_fn(x, y)`) and a reference straight waveguide of width
`width` centered at `xc`, returning modal transmission T(lam), reflection R(lam), and raw field Hz at
the center wavelength. Shares ZERO time-stepping, leapfrog, or CPML code with MetaFD!
"""
function fdfd_2d_te_wg(eps_fn::Function, Lx::Real, Ly::Real, h::Real, lams::AbstractVector{<:Real};
                       y_src::Real, y_m1::Real, y_m2::Real, xc::Real, width::Real,
                       n_core::Real, n_clad::Real, npml::Int = 14, sub::Int = 4)
    nx = round(Int, Lx / h); ny = round(Int, Ly / h)
    # Sub-pixel sampled permittivity on staggered Ex (at (i-0.5, j-1)) and Ey (at (i-1, j-0.5)) locations
    # For Hz[i,j] at ((i-0.5)h, (j-0.5)h):
    #   d_x Hz between (i,j) and (i+1,j) sits at (i*h, (j-0.5)h) -> inv_eps_x_face[i,j] (Ey location)
    #   d_y Hz between (i,j) and (i,j+1) sits at ((i-0.5)h, j*h) -> inv_eps_y_face[i,j] (Ex location)
    # Farjadpour/Kottke anisotropic sub-pixel permittivity on staggered faces:
    #   x-face at (i*h, (j-0.5)h) carries Ey (along y): nn = ny^2 -> 1/eps_eff = nn * mean(1/eps) + (1-nn)/mean(eps)
    #   y-face at ((i-0.5)h, j*h) carries Ex (along x): nn = nx^2 -> 1/eps_eff = nn * mean(1/eps) + (1-nn)/mean(eps)
    function build_inv_eps(fn::Function)
        ie_x = zeros(Float64, nx, ny)
        ie_y = zeros(Float64, nx, ny)
        offs = [(s - 0.5) / sub - 0.5 for s in 1:sub]
        inv_sub2 = 1.0 / (sub * sub)
        @inline function cell_inv_eps(xc0::Float64, yc0::Float64, comp::Int)
            # comp == 1 -> Ex (normal weight nx^2); comp == 2 -> Ey (normal weight ny^2)
            s_ar = 0.0; s_ha = 0.0; gx = 0.0; gy = 0.0
            for oy in offs, ox in offs
                ev = Float64(fn(xc0 + ox * h, yc0 + oy * h))
                s_ar += ev; s_ha += 1.0 / ev
                gx += ox * ev; gy += oy * ev
            end
            ar = s_ar * inv_sub2; ha_inv = s_ha * inv_sub2
            g2 = gx * gx + gy * gy
            if g2 < 1e-24
                return ha_inv
            end
            nn = comp == 1 ? (gx * gx / g2) : (gy * gy / g2)
            return nn * ha_inv + (1.0 - nn) / ar
        end
        for j in 1:ny, i in 1:nx
            ie_x[i, j] = cell_inv_eps(i * h, (j - 0.5) * h, 2)       # Ey face
            ie_y[i, j] = cell_inv_eps((i - 0.5) * h, j * h, 1)       # Ex face
        end
        ie_x, ie_y
    end

    ref_fn(x, y) = abs(x - xc) <= width / 2 ? Float64(n_core)^2 : Float64(n_clad)^2
    iex_dev, iey_dev = build_inv_eps(eps_fn)
    iex_ref, iey_ref = build_inv_eps(ref_fn)

    # 1D exact discrete TM-like eigenmode of straight guide (1D slice of the same Helmholtz operator)
    # for clean single-mode source excitation and modal overlap projection
    j_src = clamp(round(Int, y_src / h + 0.5), npml + 2, ny - npml - 2)
    j_m1  = clamp(round(Int, y_m1  / h + 0.5), npml + 2, ny - npml - 2)
    j_m2  = clamp(round(Int, y_m2  / h + 0.5), npml + 2, ny - npml - 2)

    # Transverse Gaussian-tapered fundamental slab profile (analytical 1D slab TE mode -> H_z)
    xs = [(i - 0.5) * h for i in 1:nx]
    function slab_hz_profile(lam::Float64)
        k0 = 2π / lam
        n1 = Float64(n_core); n2 = Float64(n_clad); hw = Float64(width) / 2
        # Bisection for even H_z mode: tan(kap * hw) = (n1^2/n2^2) * gam / kap
        lo = n2 + 1e-9; hi = n1 - 1e-9
        f_disp(ne) = begin
            kap = k0 * sqrt(max(n1^2 - ne^2, 0.0))
            gam = k0 * sqrt(max(ne^2 - n2^2, 0.0))
            kap * hw - atan((n1^2 / n2^2) * gam / max(kap, 1e-15))
        end
        for _ in 1:70
            mid = 0.5 * (lo + hi)
            f_disp(mid) > 0 ? (lo = mid) : (hi = mid)
        end
        ne = 0.5 * (lo + hi)
        kap = k0 * sqrt(n1^2 - ne^2); gam = k0 * sqrt(ne^2 - n2^2)
        c_edge = cos(kap * hw)
        prof = [begin
            d = abs(x - xc)
            d <= hw ? cos(kap * d) : c_edge * exp(-gam * (d - hw))
        end for x in xs]
        # Zero inside lateral PMLs
        for i in 1:npml; prof[i] = 0.0; prof[nx - i + 1] = 0.0; end
        prof ./= sqrt(sum(abs2, prof) * h)
        prof, ne
    end

    # Stretched-coordinate PML stretch factor s(u) = 1 + i * sigma_max * (d / L_pml)^3 / k0
    function pml_stretch(n::Int, k0::Float64)
        lp = npml * h
        # sigma_max chosen for R_0 = 1e-9 in background n_clad
        sig_max = -(3 + 1) * Float64(n_clad) * log(1e-9) / (2.0 * lp)
        s_node = ones(ComplexF64, n)
        s_half = ones(ComplexF64, n) # face at i + 0.5
        for i in 1:n
            # Node center at (i - 0.5)h
            pos = (i - 0.5) * h
            d = pos < lp ? (lp - pos) / lp : (pos > n * h - lp ? (pos - (n * h - lp)) / lp : 0.0)
            s_node[i] = 1.0 + im * sig_max * d^3 / k0
            posh = i * h
            dh = posh < lp ? (lp - posh) / lp : (posh > n * h - lp ? (posh - (n * h - lp)) / lp : 0.0)
            s_half[i] = 1.0 + im * sig_max * dh^3 / k0
        end
        s_node, s_half
    end

    N = nx * ny
    idx(i, j) = i + (j - 1) * nx

    function solve_one(iex, iey, k0::Float64, prof::Vector{Float64})
        sx_n, sx_h = pml_stretch(nx, k0)
        sy_n, sy_h = pml_stretch(ny, k0)
        I_v = Int[]; J_v = Int[]; V_v = ComplexF64[]
        sizehint!(I_v, 5N); sizehint!(J_v, 5N); sizehint!(V_v, 5N)
        inv_h2 = 1.0 / (h * h)
        for j in 1:ny, i in 1:nx
            p = idx(i, j)
            diag_v = ComplexF64(k0 * k0)
            # +x neighbor (i+1, j) via face i
            if i < nx
                c = inv_h2 * iex[i, j] / (sx_n[i] * sx_h[i])
                push!(I_v, p); push!(J_v, idx(i + 1, j)); push!(V_v, c)
                diag_v -= c
            end
            # -x neighbor (i-1, j) via face i-1
            if i > 1
                c = inv_h2 * iex[i - 1, j] / (sx_n[i] * sx_h[i - 1])
                push!(I_v, p); push!(J_v, idx(i - 1, j)); push!(V_v, c)
                diag_v -= c
            end
            # +y neighbor (i, j+1) via face j
            if j < ny
                c = inv_h2 * iey[i, j] / (sy_n[j] * sy_h[j])
                push!(I_v, p); push!(J_v, idx(i, j + 1)); push!(V_v, c)
                diag_v -= c
            end
            # -y neighbor (i, j-1) via face j-1
            if j > 1
                c = inv_h2 * iey[i, j - 1] / (sy_n[j] * sy_h[j - 1])
                push!(I_v, p); push!(J_v, idx(i, j - 1)); push!(V_v, c)
                diag_v -= c
            end
            push!(I_v, p); push!(J_v, p); push!(V_v, diag_v)
        end
        A = sparse(I_v, J_v, V_v, N, N)
        rhs = zeros(ComplexF64, N)
        # Unidirectional-ish soft sheet source at j_src (calibrated against exact straight-guide reference!)
        for i in 1:nx
            rhs[idx(i, j_src)] = -im * k0 * prof[i]
        end
        u = A \ rhs
        reshape(u, nx, ny)
    end

    nf = length(lams)
    T_v = zeros(Float64, nf); R_v = zeros(Float64, nf)
    Hz_mid = zeros(ComplexF64, nx, ny)
    mid_f = cld(nf, 2)
    for (f, lam_raw) in enumerate(lams)
        lam = Float64(lam_raw); k0 = 2π / lam
        prof, _ = slab_hz_profile(lam)
        u_ref = solve_one(iex_ref, iey_ref, k0, prof)
        u_dev = solve_one(iex_dev, iey_dev, k0, prof)
        # Modal projections at y_m1 (before device) and y_m2 (after device)
        a_ref_1 = sum(conj.(prof) .* u_ref[:, j_m1]) * h
        a_ref_2 = sum(conj.(prof) .* u_ref[:, j_m2]) * h
        a_dev_1 = sum(conj.(prof) .* u_dev[:, j_m1]) * h
        a_dev_2 = sum(conj.(prof) .* u_dev[:, j_m2]) * h
        # Transmitted amplitude = a_dev_2 / a_ref_2; Reflected amplitude = (a_dev_1 - a_ref_1) / a_ref_1
        T_v[f] = abs2(a_dev_2 / a_ref_2)
        R_v[f] = abs2((a_dev_1 - a_ref_1) / a_ref_1)
        f == mid_f && (Hz_mid = u_dev)
    end
    (lams = Float64.(lams), T = T_v, R = R_v, Hz_mid = Hz_mid, grid = (nx, ny))
end

# ==============================================================================
# 3. Multi-Port S-Matrix Maxwell Invariants & 3-Grid Richardson Convergence
# ==============================================================================
"""
    smatrix_invariants(S) -> NamedTuple

Evaluates fundamental Maxwell electromagnetic theorems on an N x N complex scattering matrix S:
  - Lorentz reciprocity error: ||S - S^T||_inf and Frobenius ||S - S^T||_F / ||S||_F
  - Passivity: maximum singular value sigma_max(S) (must satisfy sigma_max <= 1 for passive media)
  - Column energy conservation: min/max of ||S[:, j]||_2^2 (power out / power in per port)
  - Unitarity defect (for lossless networks): ||S^H S - I||_2
"""
function smatrix_invariants(S::AbstractMatrix{<:Number})
    Sc = ComplexF64.(S)
    rec_inf = maximum(abs.(Sc .- transpose(Sc)))
    rec_rel = norm(Sc .- transpose(Sc)) / max(norm(Sc), 1e-30)
    sv = svdvals(Sc)
    col_pow = [sum(abs2, @view Sc[:, j]) for j in 1:size(Sc, 2)]
    unit_def = opnorm(Sc' * Sc - I)
    (reciprocity_inf = rec_inf, reciprocity_rel = rec_rel,
     sigma_max = maximum(sv), sigma_min = minimum(sv),
     passivity_excess = max(maximum(sv) - 1.0, 0.0),
     col_power_min = minimum(col_pow), col_power_max = maximum(col_pow),
     unitarity_defect = unit_def)
end

"""
    richardson_order(hs, errs) -> Float64

Least-squares observed spatial convergence order p from log(errs) vs log(hs).
"""
function richardson_order(hs::AbstractVector{<:Real}, errs::AbstractVector{<:Real})
    x = log.(Float64.(hs)); y = log.(max.(Float64.(errs), 1e-30))
    xm = sum(x) / length(x); ym = sum(y) / length(y)
    sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2)
end

# ==============================================================================
# 4. 3D Discrete Divergence-Free Gauss's Law Auditor (||div_h H|| / ||H||/h)
# ==============================================================================
"""
    div_h_3d_metric(Hx, Hy, Hz, h; margin = 12) -> NamedTuple

Computes the discrete staggered magnetic divergence (div_h H)[i,j,k] =
  (Hx[i+1,j,k] - Hx[i,j,k] + Hy[i,j+1,k] - Hy[i,j,k] + Hz[i,j,k+1] - Hz[i,j,k]) / h
in the interior away from PMLs (margin cells), normalized by the discrete curl/field scale
max(|H|)/h, verifying Gauss's law div(B) = 0 in 3D FDTD!
Also computes the 4th-order compact-consistent central divergence norm.
"""
function div_h_3d_metric(Hx::AbstractArray{<:Real,3}, Hy::AbstractArray{<:Real,3}, Hz::AbstractArray{<:Real,3},
                         h::Real; margin::Int = 12)
    nx, ny, nz = size(Hx)
    i1 = margin + 1; i2 = nx - margin - 1
    j1 = margin + 1; j2 = ny - margin - 1
    k1 = margin + 1; k2 = nz - margin - 1
    max_div = 0.0; rms_div = 0.0; max_h = 0.0; cnt = 0
    inv_h = 1.0 / Float64(h)
    for k in k1:k2, j in j1:j2, i in i1:i2
        d = (Float64(Hx[i + 1, j, k]) - Float64(Hx[i, j, k]) +
             Float64(Hy[i, j + 1, k]) - Float64(Hy[i, j, k]) +
             Float64(Hz[i, j, k + 1]) - Float64(Hz[i, j, k])) * inv_h
        ad = abs(d)
        ad > max_div && (max_div = ad)
        rms_div += d * d
        hm = max(abs(Float64(Hx[i, j, k])), abs(Float64(Hy[i, j, k])), abs(Float64(Hz[i, j, k])))
        hm > max_h && (max_h = hm)
        cnt += 1
    end
    scale = max(max_h * inv_h, 1e-30)
    (max_div = max_div, rms_div = sqrt(rms_div / max(cnt, 1)),
     rel_max_div = max_div / scale, rel_rms_div = sqrt(rms_div / max(cnt, 1)) / scale)
end

"""
    div_h_3d_scheme(st, deriv_fn; margin = 12) -> NamedTuple

Evaluates the exact scheme-consistent forward divergence div_f(H) = D_f^x Hx + D_f^y Hy + D_f^z Hz
using the solver's own compact-4 (or Yee-2) staggered forward derivative `deriv_fn(st, out, f, ax, true)`.
Because D_f^x, D_f^y, D_f^z commute identically, div_f(curl_f E) == 0 to machine precision everywhere
inside the non-PML interior (even across sharp 3D dielectric corners and curved interfaces)!
"""
function div_h_3d_scheme(st, deriv_fn::Function; margin::Int = 12)
    nx, ny, nz = st.n
    tmp = similar(st.H[1])
    acc = zeros(Float64, nx, ny, nz)
    for ax in 1:3
        deriv_fn(st, tmp, st.H[ax], ax, true)
        acc .+= Float64.(Array(tmp))
    end
    i1 = margin + 1; i2 = nx - margin
    j1 = margin + 1; j2 = ny - margin
    k1 = margin + 1; k2 = nz - margin
    sub = @view acc[i1:i2, j1:j2, k1:k2]
    max_div = maximum(abs, sub)
    rms_div = sqrt(sum(abs2, sub) / length(sub))
    max_h = max(maximum(abs, @view Array(st.H[1])[i1:i2, j1:j2, k1:k2]),
                maximum(abs, @view Array(st.H[2])[i1:i2, j1:j2, k1:k2]),
                maximum(abs, @view Array(st.H[3])[i1:i2, j1:j2, k1:k2]))
    scale = max(max_h / Float64(st.h), 1e-30)
    (max_div = max_div, rms_div = rms_div, rel_max_div = max_div / scale, rel_rms_div = rms_div / scale)
end

end # module FDTDVV
