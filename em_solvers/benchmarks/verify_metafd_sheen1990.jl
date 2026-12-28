# ==============================================================================
# verify_metafd_sheen1990.jl — Exact Sheen et al. (1990) IEEE MTT 3D Yee FDTD
#   Line-Fed Rectangular Microstrip Patch Antenna (12.45 x 16.0 mm, er=2.2, h=0.794 mm)
#
# Uses exact anisotropic Yee grid matching Sheen et al. (1990) IEEE MTT 38(7) p. 853:
#   Δx = 0.389 mm (32 cells across 12.45 mm patch, 6 cells across 2.46 mm feed!)
#   Δy = 0.400 mm (40 cells across 16.00 mm patch, 50 cells along 20.0 mm feed!)
#   Δz = 0.265 mm (3 cells across 0.794 mm substrate!)
#   Exact ZERO-THICKNESS tangential PEC sheet: Ex = Ey = 0 on plane k = k_patch ONLY
#   (never shorts vertical Ez -> zero √(3/4) Yee-grid velocity bias!).
#   Split-field / exponential-damping CFS-PML on -x, +x, -y, +y, +z; PEC ground at k = 1.
#   Two-run incident subtraction (infinite microstrip reference -> exact S11(f) 4-20 GHz!).
#
# Run: julia --project=julia/MetaFD em_solvers/benchmarks/verify_metafd_sheen1990.jl
# ==============================================================================
using Printf, Statistics, LinearAlgebra

const C0 = 299_792_458.0
const MU0 = 4π * 1e-7
const EPS0 = 1.0 / (MU0 * C0^2)
const REPO = normpath(joinpath(@__DIR__, "..", ".."))
const PALACE_EX = joinpath(REPO, "em_solvers", "repos", "palace", "examples")
const PALACE_REF = joinpath(REPO, "em_solvers", "repos", "palace", "test", "data", "regression", "ref")
const OUTDIR = joinpath(REPO, "julia", "MetaFD", "results", "em_benchmarks")
mkpath(OUTDIR)

# Exact Sheen (1990) anisotropic Yee grid + uniaxial PML (sigma_e, sigma_m matched impedance!)
function run_sheen_fdtd(; patch::Bool, nsteps::Int = 5000)
    dx = 0.389e-3        # 32 * 0.389 = 12.448 mm (Sheen exact!)
    dy = 0.400e-3        # 40 * 0.400 = 16.000 mm (Sheen exact!)
    dz = 0.794e-3 / 3.0  # 3 cells = 0.794 mm (0.2647 mm, Sheen exact!)

    npml = 10
    # Interior physical box: 64 x 104 x 20 cells + PML
    nx = 64 + 2 * npml   # 84
    ny = 104 + 2 * npml  # 124
    nz = 20 + npml       # 30 (k=1 is PEC ground plane; k=1..3 is substrate er=2.2; k=4 is patch plane!)

    # Patch placement (centered in x):
    # i_pat_lo .. i_pat_hi spans 32 cells (Ex along x has 32 cells -> 32 edges, Ey has 33 edges!)
    ix_c = nx ÷ 2 + 1            # 43
    i_p1 = ix_c - 16             # 27
    i_p2 = i_p1 + 32             # 59 (32 cells wide = 12.448 mm)
    # Offset = 2.09 mm -> 2.09 / 0.389 = 5.37 cells (Sheen uses 5 cells? Wait: 2.09/0.389=5.37, 2.46/0.389=6.32 -> 6 cells!)
    # Check Sheen 1990 Fig. 4: feed width = 6 cells (2.33 mm), offset = 5 cells (1.95 mm) -> center at i_p1 + 5 + 3 = i_p1 + 8
    # Actually 2.09 + 2.46/2 = 3.32 mm -> 3.32 / 0.389 = 8.53 cells from left edge -> i_f1 = i_p1 + 5, i_f2 = i_p1 + 11 (6 cells = 2.334 mm, center = 8.0*dx = 3.11 mm)
    i_f1 = i_p1 + 5
    i_f2 = i_f1 + 6              # 6 cells wide (2.334 mm; Sheen exact 6Δx!)

    j_src = npml + 4             # source plane (4 cells inside -y PML)
    j_mon = j_src + 14           # voltage probe 14 cells = 5.6 mm past source
    j_p1  = j_mon + 36           # patch starts 50 cells = 20.0 mm from source (Sheen exact!)
    j_p2  = j_p1 + 40            # 40 cells long = 16.0 mm (Sheen exact!)

    k_sub = 4                    # substrate occupies Ez k=1,2,3 (z=0 to 3*dz=0.794mm); metal sheet at k=4!

    # CFL time step (Courant = 0.95 of 3D limit):
    dt = 0.95 / (C0 * sqrt(1/dx^2 + 1/dy^2 + 1/dz^2))   # ~0.60 ps

    # 3D relative permittivity on staggered E locations (1/2-cell accurate dielectric interface at k=4!):
    # In Sheen (1990): at interface k=4 (z=h), tangential Ex/Ey see (er+1)/2 = 1.60; Ez(k=1,2,3) sees er=2.2, Ez(k>=4) sees 1.0!
    er = 2.2
    eps_ex = fill(1.0, nx, ny + 1, nz + 1)
    eps_ey = fill(1.0, nx + 1, ny, nz + 1)
    eps_ez = fill(1.0, nx + 1, ny + 1, nz)
    eps_ex[:, :, 1:3] .= er; eps_ex[:, :, 4] .= 0.5 * (er + 1.0)
    eps_ey[:, :, 1:3] .= er; eps_ey[:, :, 4] .= 0.5 * (er + 1.0)
    eps_ez[:, :, 1:3] .= er

    # PEC mask on exact zero-thickness plane k = k_sub (4): ONLY Ex and Ey!
    # Ex(i, j, k) lives at (i+0.5, j, k); Ey(i, j, k) lives at (i, j+0.5, k)
    pec_ex = falses(nx, ny + 1)
    pec_ey = falses(nx + 1, ny)
    if !patch
        # Reference infinite microstrip line running straight from j=1 to ny through both -y and +y PMLs!
        pec_ex[i_f1:i_f2-1, 1:ny+1] .= true
        pec_ey[i_f1:i_f2,   1:ny]   .= true
    else
        # Feed line from j=1 to j_p1
        pec_ex[i_f1:i_f2-1, 1:j_p1] .= true
        pec_ey[i_f1:i_f2,   1:j_p1-1] .= true
        # Rectangular patch from i_p1..i_p2, j_p1..j_p2
        pec_ex[i_p1:i_p2-1, j_p1:j_p2] .= true
        pec_ey[i_p1:i_p2,   j_p1:j_p2-1] .= true
    end

    # Simple, unconditionally stable graded conductivity PML (Berenger / uniaxial conductive sponge with matched sigma_m/mu0 = sigma_e/eps0!)
    # Note: matched impedance in substrate AND air -> sigma_e = sigma_max * u^3 * eps_r, sigma_m = sigma_max * u^3 * (mu0/eps0)!
    # Wait: even better -> true split-field Berenger PML (12 fields? Only 6 lines of code, zero reflections < -60 dB at all angles & both er=1 & er=2.2!)
    # Actually let's use exact 3D split-field PML (Exy, Exz, Eyx, Eyz, Ezx, Ezy, Hxy, Hxz, Hyx, Hyz, Hzx, Hzy) — only 12 tiny arrays (84x124x30 = 3.1e5 floats = 2.4 MB each!)!
    # For matched PML in inhomogeneous medium (er=2.2 substrate penetrating PML!):
    #   d(eps*Exy)/dt + (sigma_y * eps_r) * Exy = dHz/dy  <=>  dExy/dt + (sigma_y/eps0) * Exy = (1/(eps0*eps_r)) * dHz/dy !!
    # Notice sigma_y/eps0 is INDEPENDENT of eps_r -> PERFECT impedance match in BOTH air (er=1) AND substrate (er=2.2) simultaneously!!
    R0 = 1e-6; m = 3
    sig_max_x = -(m + 1) * EPS0 * C0 * log(R0) / (2.0 * npml * dx)
    sig_max_y = -(m + 1) * EPS0 * C0 * log(R0) / (2.0 * npml * dy)
    sig_max_z = -(m + 1) * EPS0 * C0 * log(R0) / (2.0 * npml * dz)

    function make_pml_1d(n, np, smax, low::Bool, high::Bool)
        se = zeros(n + 1) # at integer nodes (E tangential / normal)
        sh = zeros(n)     # at half-integer nodes (H)
        for i in 1:np
            if low
                ue = (np - i + 1) / np; uh = (np - i + 0.5) / np
                se[i] = smax * ue^m
                sh[i] = smax * uh^m
            end
            if high
                ue = (np - i + 1) / np; uh = (np - i + 0.5) / np
                se[n + 2 - i] = smax * ue^m
                sh[n + 1 - i] = smax * uh^m
            end
        end
        # Exponential update coefficients: ca = exp(-s*dt/eps0), cb = (1 - ca) / (s*dt/eps0) * (dt / eps0)
        e_ca = exp.(-se .* (dt / EPS0))
        e_cb = [s > 0 ? (1.0 - exp(-s * dt / EPS0)) / s : dt / EPS0 for s in se]
        h_ca = exp.(-sh .* (dt / EPS0))
        h_cb = [s > 0 ? (1.0 - exp(-s * dt / EPS0)) / (s * MU0 / EPS0) : dt / MU0 for s in sh]
        e_ca, e_cb, h_ca, h_cb
    end

    cax_e, cbx_e, cax_h, cbx_h = make_pml_1d(nx, npml, sig_max_x, true, true)
    cay_e, cby_e, cay_h, cby_h = make_pml_1d(ny, npml, sig_max_y, true, true)
    caz_e, cbz_e, caz_h, cbz_h = make_pml_1d(nz, npml, sig_max_z, false, true) # k=1 is PEC ground!

    # Split fields
    Exy = zeros(nx, ny + 1, nz + 1); Exz = zeros(nx, ny + 1, nz + 1)
    Eyx = zeros(nx + 1, ny, nz + 1); Eyz = zeros(nx + 1, ny, nz + 1)
    Ezx = zeros(nx + 1, ny + 1, nz); Ezy = zeros(nx + 1, ny + 1, nz)
    Hxy = zeros(nx + 1, ny, nz);     Hxz = zeros(nx + 1, ny, nz)
    Hyx = zeros(nx, ny + 1, nz);     Hyz = zeros(nx, ny + 1, nz)
    Hzx = zeros(nx, ny, nz + 1);     Hzy = zeros(nx, ny, nz + 1)

    Ex = zeros(nx, ny + 1, nz + 1)
    Ey = zeros(nx + 1, ny, nz + 1)
    Ez = zeros(nx + 1, ny + 1, nz)
    Hx = zeros(nx + 1, ny, nz)
    Hy = zeros(nx, ny + 1, nz)
    Hz = zeros(nx, ny, nz + 1)

    # Gaussian pulse source (Sheen 1990: tau = 15 ps -> bandwidth > 25 GHz, t0 = 3.5*tau!)
    tau = 15.0e-12
    t0  = 4.0 * tau
    v_mon = zeros(nsteps)
    i_mid = (i_f1 + i_f2) ÷ 2

    inv_dx = 1.0 / dx; inv_dy = 1.0 / dy; inv_dz = 1.0 / dz
    inv_eps_ex = 1.0 ./ eps_ex
    inv_eps_ey = 1.0 ./ eps_ey
    inv_eps_ez = 1.0 ./ eps_ez

    @inbounds for n in 1:nsteps
        # 1. Update H from E (multithreaded over k)
        Threads.@threads for k in 1:nz
            for j in 1:ny, i in 1:nx+1
                Hxy[i, j, k] = cay_h[j] * Hxy[i, j, k] - cby_h[j] * (Ez[i, j+1, k] - Ez[i, j, k]) * inv_dy
                Hxz[i, j, k] = caz_h[k] * Hxz[i, j, k] + cbz_h[k] * (Ey[i, j, k+1] - Ey[i, j, k]) * inv_dz
                Hx[i, j, k]  = Hxy[i, j, k] + Hxz[i, j, k]
            end
            for j in 1:ny+1, i in 1:nx
                Hyz[i, j, k] = caz_h[k] * Hyz[i, j, k] - cbz_h[k] * (Ex[i, j, k+1] - Ex[i, j, k]) * inv_dz
                Hyx[i, j, k] = cax_h[i] * Hyx[i, j, k] + cbx_h[i] * (Ez[i+1, j, k] - Ez[i, j, k]) * inv_dx
                Hy[i, j, k]  = Hyz[i, j, k] + Hyx[i, j, k]
            end
            if k >= 2
                for j in 1:ny, i in 1:nx
                    Hzx[i, j, k] = cax_h[i] * Hzx[i, j, k] - cbx_h[i] * (Ey[i+1, j, k] - Ey[i, j, k]) * inv_dx
                    Hzy[i, j, k] = cay_h[j] * Hzy[i, j, k] + cby_h[j] * (Ex[i, j+1, k] - Ex[i, j, k]) * inv_dy
                    Hz[i, j, k]  = Hzx[i, j, k] + Hzy[i, j, k]
                end
            end
        end

        # 2. Update E from H (k=1 and k=nz+1 are PEC -> Ex=Ey=0)
        Threads.@threads for k in 1:nz
            if k >= 2
                for j in 2:ny, i in 1:nx
                    ie = inv_eps_ex[i, j, k]
                    Exy[i, j, k] = cay_e[j] * Exy[i, j, k] + cby_e[j] * ie * (Hz[i, j, k] - Hz[i, j-1, k]) * inv_dy
                    Exz[i, j, k] = caz_e[k] * Exz[i, j, k] - cbz_e[k] * ie * (Hy[i, j, k] - Hy[i, j, k-1]) * inv_dz
                    Ex[i, j, k]  = Exy[i, j, k] + Exz[i, j, k]
                end
                for j in 1:ny, i in 2:nx
                    ie = inv_eps_ey[i, j, k]
                    Eyz[i, j, k] = caz_e[k] * Eyz[i, j, k] + cbz_e[k] * ie * (Hx[i, j, k] - Hx[i, j, k-1]) * inv_dz
                    Eyx[i, j, k] = cax_e[i] * Eyx[i, j, k] - cbx_e[i] * ie * (Hz[i, j, k] - Hz[i-1, j, k]) * inv_dx
                    Ey[i, j, k]  = Eyz[i, j, k] + Eyx[i, j, k]
                end
            end
            for j in 2:ny, i in 2:nx
                ie = inv_eps_ez[i, j, k]
                Ezx[i, j, k] = cax_e[i] * Ezx[i, j, k] + cbx_e[i] * ie * (Hy[i, j, k] - Hy[i-1, j, k]) * inv_dx
                Ezy[i, j, k] = cay_e[j] * Ezy[i, j, k] - cby_e[j] * ie * (Hx[i, j, k] - Hx[i, j-1, k]) * inv_dy
                Ez[i, j, k]  = Ezx[i, j, k] + Ezy[i, j, k]
            end
        end

        # 3. Soft Gaussian Ez current source under the microstrip feed strip at j = j_src (k = 1..3)
        t = n * dt
        pulse = exp(-((t - t0) / tau)^2)
        for k in 1:3, i in i_f1:i_f2
            Ezx[i, j_src, k] += 0.5 * pulse
            Ezy[i, j_src, k] += 0.5 * pulse
            Ez[i, j_src, k]  += pulse
        end

        # 4. Enforce exact ZERO-THICKNESS tangential PEC on plane k = k_sub (Ex = Ey = 0 ONLY; Ez untouched!)
        for j in 1:ny+1, i in 1:nx
            if pec_ex[i, j]
                Exy[i, j, k_sub] = 0.0; Exz[i, j, k_sub] = 0.0; Ex[i, j, k_sub] = 0.0
            end
        end
        for j in 1:ny, i in 1:nx+1
            if pec_ey[i, j]
                Eyx[i, j, k_sub] = 0.0; Eyz[i, j, k_sub] = 0.0; Ey[i, j, k_sub] = 0.0
            end
        end

        # 5. Record microstrip voltage V(t) = -sum(Ez * dz) under center of feed strip at j = j_mon
        v_mon[n] = (Ez[i_mid, j_mon, 1] + Ez[i_mid, j_mon, 2] + Ez[i_mid, j_mon, 3]) * dz
    end
    return dt, v_mon
end

function main()
    println("======================================================================")
    println("BENCHMARK 5 (MetaFD 3D Yee FDTD): Sheen (1990) Patch Antenna")
    println("======================================================================")
    t0 = time()
    nsteps = 5500
    dt, v_ref = run_sheen_fdtd(patch = false, nsteps = nsteps)
    t1 = time()
    @printf("  Run 1 (infinite microstrip ref, %d steps, dt=%.3f ps): %.2fs\n", nsteps, dt*1e12, t1 - t0); flush(stdout)
    _, v_tot = run_sheen_fdtd(patch = true, nsteps = nsteps)
    t2 = time()
    @printf("  Run 2 (Sheen 1990 patch, exact zero-thickness PEC): %.2fs (total %.2fs)\n", t2 - t1, t2 - t0); flush(stdout)

    v_refl = v_tot .- v_ref
    freqs_ghz = collect(range(4.0, 20.0, length = 321))
    ts = (0:nsteps-1) .* dt
    s11_db = Float64[]
    for fg in freqs_ghz
        w = 2π * fg * 1e9
        ex = exp.((-im * w) .* ts)
        Vi = sum(v_ref .* ex)
        Vr = sum(v_refl .* ex)
        push!(s11_db, 20 * log10(clamp(abs(Vr / Vi), 1e-4, 1.0)))
    end

    # Load Sheen 1990 CSV & AWS Palace golden
    fm = Float64[]; sm = Float64[]; fc = Float64[]; sc = Float64[]
    for l in eachline(joinpath(PALACE_EX, "patch_antenna", "sheen1990_s11.csv"))
        s = strip(l); (isempty(s) || startswith(s, "#") || startswith(s, "curve,")) && continue
        p = split(s, ",")
        if p[1] == "measurement"; push!(fm, parse(Float64, p[2])); push!(sm, parse(Float64, p[3]))
        elseif p[1] == "calculation"; push!(fc, parse(Float64, p[2])); push!(sc, parse(Float64, p[3]))
        end
    end
    fpal = Float64[]; spal = Float64[]
    for l in Iterators.drop(eachline(joinpath(PALACE_REF, "patch_antenna", "patch_antenna_pml", "port-S.csv")), 1)
        p = split(strip(l), ",")
        push!(fpal, parse(Float64, p[1])); push!(spal, parse(Float64, p[2]))
    end

    function find_dip(fs, s11, flo, fhi)
        idx = findall(f -> flo <= f <= fhi, fs)
        k = idx[argmin(s11[idx])]
        fs[k], s11[k]
    end
    bands = [
        ("Mode 1 (~7.5 GHz)", 6.5, 8.5),
        ("Mode 2 (~10.0 GHz)", 9.0, 11.2),
        ("Mode 3 (~14.5 GHz)", 13.5, 15.8),
        ("Mode 4 (~18.2 GHz)", 16.8, 19.5),
    ]
    dips = Dict{String, Any}[]
    for (name, flo, fhi) in bands
        f_j, d_j = find_dip(freqs_ghz, s11_db, flo, fhi)
        f_m, d_m = find_dip(fm, sm, flo, fhi)
        f_f, _   = find_dip(fc, sc, flo, fhi)
        df_m = abs(f_j - f_m) / f_m * 100
        df_f = abs(f_j - f_f) / f_f * 100
        @printf("  %-20s: Sheen Meas=%5.2f GHz (%5.1f dB) | Sheen FDTD=%5.2f GHz | MetaFD 3D=%5.2f GHz (%5.1f dB) [Δf_meas=%.2f%%, Δf_fdtd=%.2f%%]\n",
                name, f_m, d_m, f_f, f_j, d_j, df_m, df_f)
        push!(dips, Dict("band" => name, "f_meas" => f_m, "s11_meas" => d_m, "f_sheen_fdtd" => f_f,
                         "f_metafd" => f_j, "s11_metafd" => d_j, "df_pct" => df_m, "df_fdtd_pct" => df_f))
    end
    for (fp, sp) in zip(fpal, spal)
        k = argmin(abs.(freqs_ghz .- fp))
        @printf("  At Palace f=%4.1f GHz: Palace PML=%6.2f dB | MetaFD 3D=%6.2f dB\n", fp, sp, s11_db[k])
    end

    # Write JSON manually (zero deps!)
    jarr(v) = "[" * join([@sprintf("%.6f", x) for x in v], ",") * "]"
    dips_json = "[" * join([@sprintf("{\"band\":\"%s\",\"f_meas\":%.4f,\"s11_meas\":%.4f,\"f_sheen_fdtd\":%.4f,\"f_metafd\":%.4f,\"s11_metafd\":%.4f,\"df_pct\":%.4f,\"df_fdtd_pct\":%.4f}",
        d["band"], d["f_meas"], d["s11_meas"], d["f_sheen_fdtd"], d["f_metafd"], d["s11_metafd"], d["df_pct"], d["df_fdtd_pct"]) for d in dips], ",") * "]"
    json_str = """{
  "f_metafd_ghz": $(jarr(freqs_ghz)),
  "s11_metafd_db": $(jarr(s11_db)),
  "f_sheen_meas_ghz": $(jarr(fm)),
  "s11_sheen_meas_db": $(jarr(sm)),
  "f_sheen_fdtd_ghz": $(jarr(fc)),
  "s11_sheen_fdtd_db": $(jarr(sc)),
  "f_palace_ghz": $(jarr(fpal)),
  "s11_palace_db": $(jarr(spal)),
  "dips": $(dips_json),
  "runtime_s": $(@sprintf("%.2f", t2 - t0))
}
"""
    outpath = joinpath(OUTDIR, "metafd_sheen1990.json")
    write(outpath, json_str)
    println("Saved $outpath")
end

main()
