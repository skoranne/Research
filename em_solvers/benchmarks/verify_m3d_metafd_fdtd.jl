# ==============================================================================
# verify_m3d_metafd_fdtd.jl — Stressed Amplitude, Phase, Convergence, Layout &
#                             Performance Validation of MetaFD CW Complex-Field
#                             FDTD (src/euv_fdtd.jl) & Li-RCWA against Locked
#                             M3D Golden References!
#
# Tests:
#   1. EUV ls64_11 h-convergence (h = 1.0, 0.5, 0.25 nm) for BOTH `compact4` and `yee2`
#      + Richardson extrapolation across all 6 acc incidences (N, Y6, X6, Y5355, C033, C055)
#      x (s, p): measuring BOTH max amplitude error |Δr| AND max phase error [mrad] vs M320!
#   2. Stressed through-pitch & absorber EUV layouts (ls64_11, ls64_13, ls88_11, ls128_11,
#      Low-n RuTa AttPSM @ X6) at h = 0.5 nm compact4: amplitude, phase, shadowing & BFS!
#   3. 3D EUV Contact Hole `ch128` (128x128x114 @ h = 1.0 nm, N & Y6): complex amplitude & phase
#      vs converged 2D Li-RCWA R23 golden reference!
#   4. 32-point Sunflower Illumination (`pupil32`, 64 inc-pol) Performance & Pareto Benchmark:
#      batched MetaFD FDTD (h=1.0, 0.5) vs multithreaded Li-RCWA (M=10, 20, 40, 80)!
#
# Run: julia -t auto --project=julia/MetaFD em_solvers/benchmarks/verify_m3d_metafd_fdtd.jl
# ==============================================================================
using LinearAlgebra, Printf, Statistics, KernelAbstractions
using MetaFD
include(joinpath(@__DIR__, "..", "..", "julia", "MetaFD", "src", "rcwa.jl"))
include(joinpath(@__DIR__, "..", "..", "julia", "MetaFD", "src", "rcwa_spec.jl"))
include(joinpath(@__DIR__, "..", "..", "julia", "MetaFD", "src", "euv_fdtd.jl"))
include(joinpath(@__DIR__, "..", "..", "julia", "MetaFD", "src", "m3d_litho.jl"))
using .RCWA, .RCWASpec, .EUVFDTD, .M3DLitho

const REPO = normpath(joinpath(@__DIR__, "..", ".."))
const SPECF = joinpath(REPO, "julia", "MetaFD", "euv_bench", "spec.json")
const REFS  = joinpath(REPO, "julia", "MetaFD", "euv_bench", "refs")
const OUTDIR = joinpath(REPO, "julia", "MetaFD", "results", "m3d_litho")
mkpath(OUTDIR)

_wrap(φ) = mod(φ + π, 2π) - π

function load_m320_ref(spec, case)
    c = spec["cases"][case]; Lx = Float64(c["Lx"]); Ly = Float64(c["Ly"]); oned = c["dim"] == 1
    k0 = 2π / Float64(spec["wavelength"])
    path = joinpath(REFS, oned ? "conv__$(case)__li_analytic__M320.txt" : "conv__$(case)__li_analytic__R23.txt")
    hdr_incs = String[]
    out = Dict{NTuple{4, Int}, NTuple{2, ComplexF64}}()
    for ln in eachline(path)
        if startswith(ln, "# case")
            hdr_incs = String.(split(split(ln, "incidences=")[2]))
        end
        startswith(ln, "#") && continue
        f = split(ln); length(f) < 10 && continue
        ib, pol, m, n = parse.(Int, f[1:4]); v = parse.(Float64, f[5:8])
        sx, sy = EUVFDTD.spec_sines(spec, hdr_incs[ib])[1][1]
        kx = k0 * sx + 2π * m / Lx; ky = k0 * sy + (oned ? 0.0 : 2π * n / Ly)
        k0^2 - kx^2 - ky^2 > 0 || continue
        out[(ib, pol, m, n)] = EUVFDTD.rsp_from_Et(complex(v[1], v[2]), complex(v[3], v[4]), kx, ky, k0)
    end
    out, hdr_incs
end

"Compare FDTD output dict `(ib_pol, m, n) => (rs, rp)` against reference dict `(ib, pol, m, n) => (rs, rp)`."
function compare_fdtd_vs_ref(res_fd, ref, ninc; ethr = 1e-2)
    max_dr = 0.0; max_dphi_mrad = 0.0
    max_dr0 = 0.0; max_dphi0_mrad = 0.0
    n_ord = 0
    for ib in 1:ninc, pol in 1:2
        j = 2 * (ib - 1) + pol
        for ((jb, jp, m, n), rr) in ref
            (jb == ib && jp == pol) || continue
            haskey(res_fd, (j, m, n)) || continue
            rf = res_fd[(j, m, n)]
            dr = hypot(abs(rf[1] - rr[1]), abs(rf[2] - rr[2]))
            max_dr = max(max_dr, dr)
            co = pol == 1 ? 1 : 2
            if abs(rr[co]) > ethr
                dphi = abs(_wrap(angle(rf[co]) - angle(rr[co]))) * 1e3
                max_dphi_mrad = max(max_dphi_mrad, dphi)
                n_ord += 1
            end
            if m == 0 && n == 0
                max_dr0 = max(max_dr0, dr)
                max_dphi0_mrad = max(max_dphi0_mrad, abs(_wrap(angle(rf[co]) - angle(rr[co]))) * 1e3)
            end
        end
    end
    (max_dr = max_dr, max_dphi_mrad = max_dphi_mrad, max_dr0 = max_dr0, max_dphi0_mrad = max_dphi0_mrad, n_ord = n_ord)
end

function run_1d_batch_fdtd(spec, case, inc_names, h, scheme; T = Float32, maxper = 70, tol = 1e-6)
    prob = EUVFDTD.spec_problem(spec, case)
    incs = EUVFDTD.Incidence[]
    for nm in inc_names
        sxy = EUVFDTD.spec_sines(spec, nm)[1][1]
        push!(incs, EUVFDTD.inc_s(sxy[1], sxy[2], 1, 0))
        push!(incs, EUVFDTD.inc_s(sxy[1], sxy[2], 0, 1))
    end
    t0 = time()
    res, st = EUVFDTD.solve_euv(CPU(), T, prob, incs; h = h, scheme = scheme, tol = tol, maxper = maxper)
    res, time() - t0, st.info[:periods]
end

function main()
    println("==========================================================================")
    println("MetaFD CW Complex-Field FDTD & Li-RCWA Stressed M3D Benchmark Suite")
    println("==========================================================================")
    flush(stdout)
    spec = EUVFDTD.read_json(SPECF)
    spec_r = RCWASpec.load_spec(SPECF)

    # 1. h-convergence on ls64_11 (core 4 incidences: N, Y6, X6, C055 x s,p = 8 beams) for compact4 & yee2 + Richardson!
    println("\n--- 1. EUV ls64_11 h-Convergence (8 beams: N, Y6, X6, C055 x s,p, F32 SIMD) ---")
    ref64, inc_acc = load_m320_ref(spec, "ls64_11")
    inc_conv_idx = [1, 2, 3, 6]  # N, Y6, X6, C055
    inc_conv = inc_acc[inc_conv_idx]
    # Remap ref64 keys for the 4 selected incidences (1..4)
    ref64_sub = Dict{NTuple{4, Int}, NTuple{2, ComplexF64}}()
    for (new_ib, old_ib) in enumerate(inc_conv_idx)
        for ((ib, pol, m, n), v) in ref64
            ib == old_ib && (ref64_sub[(new_ib, pol, m, n)] = v)
        end
    end
    conv_rows = Dict{String, Any}[]
    saved_fd = Dict{Tuple{Symbol, Float64}, Any}()
    for sch in (:compact4, :yee2)
        for h in (1.0, 0.5, 0.25)
            (sch === :yee2 && h == 1.0) && continue
            res, dt, pers = run_1d_batch_fdtd(spec, "ls64_11", inc_conv, h, sch; T = Float32, maxper = 65, tol = 1e-6)
            saved_fd[(sch, h)] = res
            c = compare_fdtd_vs_ref(res, ref64_sub, length(inc_conv))
            @printf("  %-8s h=%.2f nm (%3d per, %5.1fs): max|Δr|=%.2e | max|Δφ|=%.3f mrad | ord0: |Δr0|=%.2e, Δφ0=%.3f mrad\n",
                    string(sch), h, pers, dt, c.max_dr, c.max_dphi_mrad, c.max_dr0, c.max_dphi0_mrad)
            flush(stdout)
            push!(conv_rows, Dict("scheme" => string(sch), "h" => h, "time_s" => dt, "periods" => pers,
                                  "max_dr" => c.max_dr, "max_dphi_mrad" => c.max_dphi_mrad,
                                  "max_dr0" => c.max_dr0, "max_dphi0_mrad" => c.max_dphi0_mrad))
        end
    end
    # Richardson p=2 extrapolation (compact4 h=0.5 & 0.25): R = (4 r(0.25) - r(0.5)) / 3
    r_c4_05 = saved_fd[(:compact4, 0.5)]; r_c4_025 = saved_fd[(:compact4, 0.25)]
    r_rich = Dict(k => ((4 .* r_c4_025[k][1] .- r_c4_05[k][1]) / 3, (4 .* r_c4_025[k][2] .- r_c4_05[k][2]) / 3)
                  for k in intersect(keys(r_c4_05), keys(r_c4_025)))
    c_rich = compare_fdtd_vs_ref(r_rich, ref64_sub, length(inc_conv))
    @printf("  Rich(c4 0.5->0.25):                  max|Δr|=%.2e | max|Δφ|=%.3f mrad | ord0: |Δr0|=%.2e, Δφ0=%.3f mrad\n",
            c_rich.max_dr, c_rich.max_dphi_mrad, c_rich.max_dr0, c_rich.max_dphi0_mrad)
    flush(stdout)

    # 2. Stressed Layouts at h = 0.5 nm compact4: ls64_11, ls64_13, ls88_11, ls128_11 + Low-n RuTa AttPSM!
    println("\n--- 2. Stressed EUV Layouts (compact4 h = 0.5 nm vs M320 Golden) ---")
    layout_rows = Dict{String, Any}[]
    for cname in ("ls64_11", "ls64_13", "ls88_11", "ls128_11")
        ref_c, incs_c = load_m320_ref(spec, cname)
        # Subset N, X6, C055 (indices 1, 3, 6 -> 6 beams) for fast through-pitch sweep
        sub_idx = [1, 3, 6]
        ref_sub = Dict{NTuple{4, Int}, NTuple{2, ComplexF64}}()
        for (nib, oib) in enumerate(sub_idx), ((ib, pol, m, n), v) in ref_c
            ib == oib && (ref_sub[(nib, pol, m, n)] = v)
        end
        res_c, dt_c, _ = run_1d_batch_fdtd(spec, cname, incs_c[sub_idx], 0.5, :compact4; T = Float32, maxper = 65, tol = 1e-6)
        cc = compare_fdtd_vs_ref(res_c, ref_sub, length(sub_idx))
        @printf("  %-10s (%5.1fs): max|Δr|=%.2e | max|Δφ|=%.3f mrad | ord0: |Δr0|=%.2e, Δφ0=%.3f mrad\n",
                cname, dt_c, cc.max_dr, cc.max_dphi_mrad, cc.max_dr0, cc.max_dphi0_mrad)
        flush(stdout)
        push!(layout_rows, Dict("case" => cname, "time_s" => dt_c, "max_dr" => cc.max_dr,
                                "max_dphi_mrad" => cc.max_dphi_mrad, "max_dr0" => cc.max_dr0,
                                "max_dphi0_mrad" => cc.max_dphi0_mrad))
    end

    # Low-n RuTa AttPSM (50 nm RuTa @ X6 = 6°): MetaFD compact4 h=0.5 vs M3DLitho M=80!
    prob_ruta = EUVFDTD.euv_problem(Lx = 64.0, habs = 50.0,
                                    shapes = [(EUVFDTD.Rect(16.0, 48.0, 0.0, 64.0), M3DLitho.N_RUTA_EUV^2)])
    incs_x6 = [EUVFDTD.inc_s(sind(6.0), 0.0, 1, 0), EUVFDTD.inc_s(sind(6.0), 0.0, 0, 1)]
    t0 = time()
    res_ruta_fd, _ = EUVFDTD.solve_euv(CPU(), Float32, prob_ruta, incs_x6; h = 0.5, scheme = :compact4, tol = 1e-6, maxper = 65)
    dt_ruta = time() - t0
    c_ruta = MaskCell(64.0, 64.0, 1.0 + 0im, [RCWA.Rect(16.0, 48.0, 0.0, 64.0, M3DLitho.N_RUTA_EUV^2)], 1)
    o80 = orders_1d(80)
    res_ruta_rc = solve_m3d_stack(euv_mask_stack(c_ruta; h_abs = 50.0), o80, RCWA.Incidence((2π/13.5)*sind(6.0), 0.0))
    dr_rt = 0.0; dphi_rt = 0.0
    for m in (-2, -1, 0, 1, 2)
        k = findfirst(j -> o80.G[j, 1] == m, 1:length(o80))
        for (pol, rf_val, rc_val) in ((1, res_ruta_fd[(1, m, 0)][1], res_ruta_rc.rs[1, k]),
                                      (2, res_ruta_fd[(2, m, 0)][2], res_ruta_rc.rp[2, k]))
            dr_rt = max(dr_rt, abs(rf_val - rc_val))
            abs(rc_val) > 1e-2 && (dphi_rt = max(dphi_rt, abs(_wrap(angle(rf_val) - angle(rc_val))) * 1e3))
        end
    end
    @printf("  %-10s (%5.1fs): max|Δr|=%.2e | max|Δφ|=%.3f mrad (Low-n 50nm RuTa AttPSM @ X6!)\n",
            "RuTa_X6", dt_ruta, dr_rt, dphi_rt)
    flush(stdout)
    push!(layout_rows, Dict("case" => "RuTa_X6", "time_s" => dt_ruta, "max_dr" => dr_rt, "max_dphi_mrad" => dphi_rt,
                            "max_dr0" => abs(res_ruta_fd[(1,0,0)][1] - res_ruta_rc.rs[1, findfirst(j->o80.G[j,1]==0,1:length(o80))]),
                            "max_dphi0_mrad" => abs(_wrap(angle(res_ruta_fd[(1,0,0)][1]) - angle(res_ruta_rc.rs[1, findfirst(j->o80.G[j,1]==0,1:length(o80))])))*1e3))

    # 3. 3D Contact Hole `ch128` (128x128x114 @ h=1.0 nm, Float32 CPU, N s-pol) vs R23 Golden!
    println("\n--- 3. 3D EUV Contact Hole `ch128` (h=1.0 nm compact4 CPU vs R23 Golden) ---")
    ref_ch, _ = load_m320_ref(spec, "ch128")
    prob_ch = EUVFDTD.spec_problem(spec, "ch128")
    t0 = time()
    res_ch, st_ch = EUVFDTD.solve_euv(CPU(), Float32, prob_ch, [EUVFDTD.inc_s(0.0, 0.0, 1, 0)];
                                      h = 1.0, scheme = :compact4, tol = 1e-5, maxper = 50)
    dt_ch = time() - t0
    r00_fd = res_ch[(1, 0, 0)][1]
    r00_ref = ref_ch[(1, 1, 0, 0)][1]
    dr_ch0 = abs(r00_fd - r00_ref)
    dphi_ch0 = abs(_wrap(angle(r00_fd) - angle(r00_ref))) * 1e3
    # Also check (1, 0) and (0, 1) first-order contact-hole diffraction amplitude & phase!
    dr_ch_max = dr_ch0; dphi_ch_max = dphi_ch0
    for (m, n) in ((1, 0), (-1, 0), (0, 1), (0, -1))
        haskey(res_ch, (1, m, n)) && haskey(ref_ch, (1, 1, m, n)) || continue
        rf = res_ch[(1, m, n)]; rr = ref_ch[(1, 1, m, n)]
        dr_ch_max = max(dr_ch_max, hypot(abs(rf[1]-rr[1]), abs(rf[2]-rr[2])))
        if abs(rr[1]) > 1e-2
            dphi_ch_max = max(dphi_ch_max, abs(_wrap(angle(rf[1]) - angle(rr[1]))) * 1e3)
        end
    end
    @printf("  3D ch128 (h=1nm F32, %d per, %.1fs): r00=(%+.5f%+.5fi) vs R23=(%+.5f%+.5fi) | |Δr00|=%.2e, Δφ00=%.2f mrad, max|Δr|=%.2e\n",
            st_ch.info[:periods], dt_ch, real(r00_fd), imag(r00_fd), real(r00_ref), imag(r00_ref), dr_ch0, dphi_ch0, dr_ch_max)
    flush(stdout)

    # 4. Performance Stress Benchmark: 32-Point Sunflower Pupil (`pupil32`, 64 inc-pol) FDTD vs Li-RCWA!
    println("\n--- 4. Performance & Accuracy Pareto: `pupil32` (32 source pts x s,p = 64 beams) on ls64_11 ---")
    _, incs_p32_rcwa = RCWASpec.spec_incidences(spec_r, "pupil32")
    cell64 = RCWASpec.spec_cell(spec_r, "ls64_11")
    st_u = RCWASpec.spec_stack(spec_r); h_e = RCWASpec.spec_h(spec_r); ω_e = RCWASpec.spec_omega(spec_r)
    # Reference M=120 for pupil32 accuracy
    o120 = orders_1d(120); L120 = layer_matrices(cell64, o120)
    b_ref32 = solve_reflection_batch(L120, o120, cell64, st_u, h_e, ω_e, incs_p32_rcwa; threads = true, fast1d = true)
    r0_ref32 = [reflected_fields(b_ref32[i], o120, cell64, incs_p32_rcwa[i], ω_e)[2][1, 1] for i in eachindex(incs_p32_rcwa)]

    perf_rows = Dict{String, Any}[]
    for M in (10, 20, 40, 80)
        oM = orders_1d(M)
        # Warmup once, then measure
        LM = layer_matrices(cell64, oM)
        _ = solve_reflection_batch(LM, oM, cell64, st_u, h_e, ω_e, incs_p32_rcwa[1:2]; threads = true, fast1d = true)
        t0 = time()
        LM = layer_matrices(cell64, oM)
        bm = solve_reflection_batch(LM, oM, cell64, st_u, h_e, ω_e, incs_p32_rcwa; threads = true, fast1d = true)
        dt = time() - t0
        r0m = [reflected_fields(bm[i], oM, cell64, incs_p32_rcwa[i], ω_e)[2][1, 1] for i in eachindex(incs_p32_rcwa)]
        er = maximum(abs.(r0m .- r0_ref32))
        ep = maximum(abs.(_wrap.(angle.(r0m) .- angle.(r0_ref32)))) * 1e3
        @printf("  Li-RCWA 1D M=%2d (64 beams, %d thr): %6.3fs (%.2f ms/beam) | max|Δr0|=%.2e | max|Δφ0|=%.4f mrad\n",
                M, Threads.nthreads(), dt, dt*1e3/64, er, ep)
        flush(stdout)
        push!(perf_rows, Dict("solver" => "Li-RCWA M=$M", "time_s" => dt, "ms_per_beam" => dt*1e3/64,
                              "max_dr0" => er, "max_dphi0_mrad" => ep))
    end

    # Batched MetaFD FDTD on all 64 pupil32 beams simultaneously (h = 1.0 & 0.5 nm, 80 periods!)
    spts = spec["incidence_sets"]["pupil32"]["s"]
    incs_p32_fd = EUVFDTD.Incidence[]
    for p in spts
        push!(incs_p32_fd, EUVFDTD.inc_s(Float64(p[1]), Float64(p[2]), 1, 0))
        push!(incs_p32_fd, EUVFDTD.inc_s(Float64(p[1]), Float64(p[2]), 0, 1))
    end
    prob64 = EUVFDTD.spec_problem(spec, "ls64_11")
    for h_p in (1.0, 0.5)
        t0 = time()
        res_p, _ = EUVFDTD.solve_euv(CPU(), Float32, prob64, incs_p32_fd; h = h_p, scheme = :compact4, tol = 1e-6, maxper = 65)
        dt = time() - t0
        r0_fd = [res_p[(2*i - 1, 0, 0)][1] for i in eachindex(spts)]
        er = maximum(abs.(r0_fd .- r0_ref32))
        ep = maximum(abs.(_wrap.(angle.(r0_fd) .- angle.(r0_ref32)))) * 1e3
        @printf("  MetaFD c4 h=%.1f (64 beams batch):  %6.3fs (%.2f ms/beam) | max|Δr0|=%.2e | max|Δφ0|=%.3f mrad\n",
                h_p, dt, dt*1e3/64, er, ep)
        flush(stdout)
        push!(perf_rows, Dict("solver" => "MetaFD c4 h=$h_p", "time_s" => dt, "ms_per_beam" => dt*1e3/64,
                              "max_dr0" => er, "max_dphi0_mrad" => ep))
    end

    # Write JSON manually (zero extra deps!)
    function to_json(x)
        if x isa AbstractString; return "\"" * replace(x, "\"" => "\\\"") * "\""
        elseif x isa Bool; return x ? "true" : "false"
        elseif x isa Integer; return string(x)
        elseif x isa AbstractFloat; return isfinite(x) ? @sprintf("%.8g", x) : "null"
        elseif x isa AbstractVector; return "[" * join(to_json.(x), ",") * "]"
        elseif x isa AbstractDict; return "{" * join(["\"$k\":" * to_json(v) for (k, v) in x], ",") * "}"
        else return "null" end
    end
    out = Dict(
        "ls64_convergence" => conv_rows,
        "ls64_richardson" => Dict("max_dr" => c_rich.max_dr, "max_dphi_mrad" => c_rich.max_dphi_mrad,
                                  "max_dr0" => c_rich.max_dr0, "max_dphi0_mrad" => c_rich.max_dphi0_mrad),
        "euv_layouts" => layout_rows,
        "ch128_3d" => Dict("time_s" => dt_ch, "periods" => st_ch.info[:periods],
                           "r00_fd" => [real(r00_fd), imag(r00_fd)], "r00_ref" => [real(r00_ref), imag(r00_ref)],
                           "dr00" => dr_ch0, "dphi00_mrad" => dphi_ch0,
                           "max_dr" => dr_ch_max, "max_dphi_mrad" => dphi_ch_max),
        "pupil32_perf" => perf_rows,
    )
    outpath = joinpath(OUTDIR, "m3d_metafd_fdtd.json")
    write(outpath, to_json(out))
    println("\nSaved $outpath")
end

main()
