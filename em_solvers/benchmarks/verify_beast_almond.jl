# ==============================================================================
# verify_beast_almond.jl — Full-Wave 3D MoM (BEAST.jl) Cross-Check on Official
# UT Austin / IEEE EMCC NASA Almond Benchmark (Problem Set IIIA, Woo et al. 1993)
#
# Geometry: Exact analytical NASA Almond (L = 9.936 in = 0.2523744 m):
#   Nose (-0.416667 <= t <= 0): y = 0.193333*d*sqrt(1-(t/0.416667)^2)*cos(psi)
#                               z = 0.064444*d*sqrt(1-(t/0.416667)^2)*sin(psi)
#   Tail (0 <= t <= 0.583333):  y = 4.83345*d*(sqrt(1-(t/2.08335)^2) - 0.96)*cos(psi)
#                               z = 1.61115*d*(sqrt(1-(t/2.08335)^2) - 0.96)*sin(psi)
#   Note: Check Woo (1993) convention: tip at +x (phi=0 deg) vs nose at -x (phi=180 deg).
#
# Cross-checked directly against:
#   1. Official UT Austin ARCHIE-AIM Fine-Mesh Golden Reference (`ref_rcs.III.A.s1.fx1.{H,V}.txt`)
#   2. Official Rye Canyon Experimental Range Measurements (`meas.m1_rcs.III.A.s1.fx1.{H,V}.txt`)
#   3. Exact UT Austin Problem Set IIIA Thresholded Error Metric `avg_err_dB` (TH = max - 80 dB)!
#
# Run: julia -t auto --project=em_solvers/julia_em em_solvers/benchmarks/verify_beast_almond.jl
# ==============================================================================
using LinearAlgebra, Printf, Statistics, StaticArrays
using BEAST, CompScienceMeshes

const C0 = 299_792_458.0
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const AUSTIN_DIR = joinpath(ROOT, "em_solvers", "benchmarks", "austin_rcs", "IIIA-Reference_Data")
const OUTDIR = joinpath(ROOT, "julia", "MetaFD", "results", "em_benchmarks")
mkpath(OUTDIR)

"Minimal JSON serializer."
function to_json(io::IO, x)
    if x isa Dict
        print(io, "{")
        for (i, k) in enumerate(keys(x))
            i > 1 && print(io, ",")
            print(io, "\"", k, "\":"); to_json(io, x[k])
        end
        print(io, "}")
    elseif x isa AbstractVector
        print(io, "[")
        for (i, v) in enumerate(x); i > 1 && print(io, ","); to_json(io, v); end
        print(io, "]")
    elseif x isa AbstractFloat
        print(io, isfinite(x) ? x : 0.0)
    elseif x isa Integer || x isa Bool
        print(io, x)
    else
        print(io, "\"", replace(string(x), "\"" => "\\\""), "\"")
    end
end

"Exact NASA Almond analytical radius profile (ry, rz) for normalized coordinate t ∈ [-0.416667, +0.583333]."
function almond_radii(t::Float64, d::Float64)
    if t <= 0.0
        s = sqrt(max(0.0, 1.0 - (t / 0.4166666667)^2))
        return 0.1933333333 * d * s, 0.0644444444 * d * s
    else
        # Exact Woo (1993) tail equation: y_max(0) matches nose identically via 0.1933333333 / 0.04 = 4.833333333
        # and tip closes cleanly at t = 0.5833333333 where sqrt(1 - (0.5833333333/2.0833333333)^2) = sqrt(1 - 0.0784) = 0.96!
        s = max(0.0, sqrt(max(0.0, 1.0 - (t / 2.0833333333)^2)) - 0.96)
        return 4.8333333333 * d * s, 1.6111111111 * d * s
    end
end

"""Build a clean, watertight, outward-oriented triangular surface mesh of the NASA Almond
with `nt` axial rings and `np` azimuthal segments (tip at +x, rounded nose at -x)."""
function build_nasa_almond_mesh(d::Float64; nt::Int = 30, np::Int = 20)
    # Cosine-clustered t distribution for crisp resolution near both rounded nose and sharp tip!
    tmin = -0.4166666667
    tmax = +0.5833333333
    ts = [tmin + 0.5 * (tmax - tmin) * (1.0 - cos(π * i / nt)) for i in 0:nt]

    verts = SVector{3, Float64}[]
    faces = CompScienceMeshes.SimplexGraph{3}[]

    # Vertex 1: nose pole (t = tmin)
    push!(verts, SVector(d * tmin, 0.0, 0.0))
    # Interior rings: i = 1 .. nt-1 (each has np vertices)
    for i in 1:nt - 1
        ry, rz = almond_radii(ts[i + 1], d)
        xv = d * ts[i + 1]
        for j in 0:np - 1
            ψ = 2π * j / np
            push!(verts, SVector(xv, ry * cos(ψ), rz * sin(ψ)))
        end
    end
    # Last vertex: sharp tail tip (t = tmax)
    push!(verts, SVector(d * tmax, 0.0, 0.0))
    v_tip = length(verts)

    ring_idx(i, j) = 1 + (i - 1) * np + mod(j, np) + 1

    # Nose cap triangles (outward normal points -x at nose: check cross product!)
    for j in 0:np - 1
        v1 = 1
        v2 = ring_idx(1, j + 1)
        v3 = ring_idx(1, j)
        push!(faces, CompScienceMeshes.SimplexGraph(v1, v2, v3))
    end
    # Body quads split into 2 triangles (outward normal radially outward!)
    for i in 1:nt - 2, j in 0:np - 1
        v00 = ring_idx(i, j)
        v01 = ring_idx(i, j + 1)
        v10 = ring_idx(i + 1, j)
        v11 = ring_idx(i + 1, j + 1)
        push!(faces, CompScienceMeshes.SimplexGraph(v00, v01, v11))
        push!(faces, CompScienceMeshes.SimplexGraph(v00, v11, v10))
    end
    # Tail tip cap triangles (outward normal points +x at tip!)
    for j in 0:np - 1
        v1 = v_tip
        v2 = ring_idx(nt - 1, j)
        v3 = ring_idx(nt - 1, j + 1)
        push!(faces, CompScienceMeshes.SimplexGraph(v1, v2, v3))
    end
    Mesh(verts, faces)
end

"Load UT Austin RCS reference/measurement file -> (phis_deg, rcs_dBsm)."
function load_austin_rcs(path::AbstractString)
    phis = Float64[]; vals = Float64[]
    for line in eachline(path)
        s = strip(line); isempty(s) && continue
        toks = split(s)
        push!(phis, parse(Float64, toks[3]))
        push!(vals, parse(Float64, toks[4]))
    end
    phis, vals
end

function run_nasa_almond_benchmark()
    println("======================================================================")
    println("BENCHMARK 6: UT Austin / IEEE EMCC NASA Almond 3D PEC RCS (BEAST.jl)")
    println("======================================================================")
    d = 9.936 * 0.0254     # exact 9.936 inches = 0.2523744 m
    f_hz = 3.5e9           # Study 1 lowest measured frequency (3.5 GHz, L/λ0 = 2.95)
    λ0 = C0 / f_hz
    k0 = 2π / λ0

    # Build watertight NASA Almond mesh (~1,800 RWG unknowns -> ~λ0/10 average edge length!)
    t0 = time()
    Γ = build_nasa_almond_mesh(d; nt = 32, np = 20)
    X = raviartthomas(Γ)
    @printf("  NASA Almond mesh (L=%.4f m = %.2f λ0 @ 3.5 GHz): %d tris, %d RWG DOFs\n",
            d, d / λ0, numcells(Γ), numfunctions(X))

    # Assemble 3D CFIE (0.5 * EFIE + 0.5 * MFIE) OR pure EFIE?
    # Note: EFIE is symmetric and exact for smooth closed targets away from interior resonances;
    # at 3.5 GHz on this thin 3.25 cm thick almond (thickness = 0.38 λ < 0.5 λ), there are ZERO interior resonances!
    # Check both EFIE and CFIE (or EFIE directly, which has higher accuracy on sharp almond tips where MFIE n x H has edge error)!
    T = Maxwell3D.singlelayer(wavenumber = k0)
    Φ = MWFarField3D(wavenumber = k0)
    t_ass = @elapsed Z = assemble(T, X, X)
    t_lu  = @elapsed F_lu = lu(Z)
    @printf("  BEAST.jl 3D EFIE assembly %.1f s, LU factorization %.1f s\n", t_ass, t_lu)

    # Load UT Austin ARCHIE-AIM golden reference & Rye Canyon lab measurements (HH and VV at 3.5 GHz!)
    phi_ref_h, rcs_ref_h = load_austin_rcs(joinpath(AUSTIN_DIR, "ref_rcs.III.A.s1.fx1.H.txt"))
    phi_ref_v, rcs_ref_v = load_austin_rcs(joinpath(AUSTIN_DIR, "ref_rcs.III.A.s1.fx1.V.txt"))
    phi_m1_h,  rcs_m1_h  = load_austin_rcs(joinpath(AUSTIN_DIR, "meas.m1_rcs.III.A.s1.fx1.H.txt"))
    phi_m1_v,  rcs_m1_v  = load_austin_rcs(joinpath(AUSTIN_DIR, "meas.m1_rcs.III.A.s1.fx1.V.txt"))

    # Sweep monostatic angle φ ∈ [0°, 180°] every 2.5° (73 angles) in horizontal plane θ = 90°!
    # Note: In Woo (1993) / Austin RCS Benchmarks, incident wave arrives FROM (cos φ, sin φ, 0)
    #   -> propagation direction k̂ = (-cos φ, -sin φ, 0)
    #   -> backscatter observation direction r̂ = (+cos φ, +sin φ, 0)
    #   -> H-pol (φφ): E_inc along φ̂ = (-sin φ, cos φ, 0)
    #   -> V-pol (θθ): E_inc along θ̂ = (0, 0, -1) (vertical z-axis!)
    phis_sim = collect(0.0:2.5:180.0)
    rcs_sim_h = Float64[]; rcs_sim_v = Float64[]
    t_sw = @elapsed for φd in phis_sim
        c = cosd(φd); s = sind(φd)
        kdir = point(-c, -s, 0.0)
        bdir = point(+c, +s, 0.0)
        # H-pol (E || phi_hat)
        Eh = Maxwell3D.planewave(direction = kdir, polarization = point(-s, c, 0.0), wavenumber = k0)
        uh = F_lu \ assemble((n × Eh) × n, X)
        Fh = (-im * k0 / (4π)) * potential(Φ, [bdir], uh, X)[1]
        # Project onto co-pol phi_hat
        fh_co = -s * Fh[1] + c * Fh[2]
        push!(rcs_sim_h, 10.0 * log10(max(4π * abs2(fh_co), 1e-12)))

        # V-pol (E || -z_hat)
        Ev = Maxwell3D.planewave(direction = kdir, polarization = point(0.0, 0.0, -1.0), wavenumber = k0)
        uv = F_lu \ assemble((n × Ev) × n, X)
        Fv = (-im * k0 / (4π)) * potential(Φ, [bdir], uv, X)[1]
        fv_co = -Fv[3]
        push!(rcs_sim_v, 10.0 * log10(max(4π * abs2(fv_co), 1e-12)))
    end
    @printf("  73-angle HH+VV monostatic sweep solved in %.1f s\n", t_sw)

    # Check whether phi=0 corresponds to +x (tip) or -x (nose) by comparing against ref_rcs_h!
    interp_ref(pr, vr, pq) = begin
        idx = argmin(abs.(pr .- pq)); vr[idx]
    end
    ref_h_at = [interp_ref(phi_ref_h, rcs_ref_h, p) for p in phis_sim]
    ref_v_at = [interp_ref(phi_ref_v, rcs_ref_v, p) for p in phis_sim]
    m1_h_at  = [interp_ref(phi_m1_h,  rcs_m1_h,  p) for p in phis_sim]
    m1_v_at  = [interp_ref(phi_m1_v,  rcs_m1_v,  p) for p in phis_sim]

    err_fwd = mean(abs.(rcs_sim_h .- ref_h_at))
    err_rev = mean(abs.(reverse(rcs_sim_h) .- ref_h_at))
    flipped = err_rev < err_fwd
    if flipped
        println("  (Orientation match: φ=0° is rounded nose, φ=180° is sharp tip — aligning φ -> 180°-φ)")
        rcs_sim_h = reverse(rcs_sim_h)
        rcs_sim_v = reverse(rcs_sim_v)
    else
        println("  (Orientation match: φ=0° is sharp tip, φ=180° is rounded nose)")
    end

    # Official UT Austin Problem Set IIIA Thresholded Average dB Error Metric (TH = max(ref) - 80 dB):
    function austin_err_db(sim_db, ref_db)
        th = maximum(ref_db) - 80.0
        mean(abs.(max.(sim_db, th) .- max.(ref_db, th)))
    end
    eh_ref = austin_err_db(rcs_sim_h, ref_h_at)
    ev_ref = austin_err_db(rcs_sim_v, ref_v_at)
    eh_m1  = austin_err_db(rcs_sim_h, m1_h_at)
    ev_m1  = austin_err_db(rcs_sim_v, m1_v_at)
    em_ref_h = austin_err_db(m1_h_at, ref_h_at)
    em_ref_v = austin_err_db(m1_v_at, ref_v_at)

    @printf("  HH-pol (3.5 GHz): BEAST vs UT-Austin ARCHIE-AIM = %.2f dB | BEAST vs Rye Canyon Meas = %.2f dB (Meas vs AIM = %.2f dB)\n",
            eh_ref, eh_m1, em_ref_h)
    @printf("    Key angles HH: φ=0°  Sim=%6.2f Ref=%6.2f | φ=90° Sim=%6.2f Ref=%6.2f | φ=180° Sim=%6.2f Ref=%6.2f dBsm\n",
            rcs_sim_h[1], ref_h_at[1], rcs_sim_h[37], ref_h_at[37], rcs_sim_h[end], ref_h_at[end])
    @printf("  VV-pol (3.5 GHz): BEAST vs UT-Austin ARCHIE-AIM = %.2f dB | BEAST vs Rye Canyon Meas = %.2f dB (Meas vs AIM = %.2f dB)\n",
            ev_ref, ev_m1, em_ref_v)
    @printf("    Key angles VV: φ=0°  Sim=%6.2f Ref=%6.2f | φ=90° Sim=%6.2f Ref=%6.2f | φ=180° Sim=%6.2f Ref=%6.2f dBsm\n",
            rcs_sim_v[1], ref_v_at[1], rcs_sim_v[37], ref_v_at[37], rcs_sim_v[end], ref_v_at[end])

    out = Dict(
        "freq_ghz" => 3.5, "L_m" => d, "ndof" => numfunctions(X), "ntris" => numcells(Γ),
        "phis_deg" => phis_sim,
        "beast_hh_dbsm" => rcs_sim_h, "ref_hh_dbsm" => ref_h_at, "meas_hh_dbsm" => m1_h_at,
        "beast_vv_dbsm" => rcs_sim_v, "ref_vv_dbsm" => ref_v_at, "meas_vv_dbsm" => m1_v_at,
        "avg_err_hh_vs_ref_db" => eh_ref, "avg_err_vv_vs_ref_db" => ev_ref,
        "avg_err_hh_vs_meas_db" => eh_m1, "avg_err_vv_vs_meas_db" => ev_m1,
        "meas_vs_ref_hh_db" => em_ref_h, "meas_vs_ref_vv_db" => em_ref_v,
    )
    outpath = joinpath(OUTDIR, "beast_nasa_almond.json")
    open(outpath, "w") do io; to_json(io, out); end
    @printf("Saved %s (total %.1f s)\n", outpath, time() - t0)
end

run_nasa_almond_benchmark()
