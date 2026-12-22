# bragg_khronos.jl -- independent Khronos.jl run of the Kronos gallery Bragg mirror
# (src/gallery.jl, scripts/85_kronos_gallery.jl; the same problem as meep/bragg_meep.py).
#
# Khronos.jl is Meta's open-source Julia GPU FDTD (github.com/facebookresearch/Khronos.jl); it is
# not the commercial Kronos solver. It has no 1D mode, so the 1D problem is run as a 3D column:
#   air | (ZnS 2.32 / MgF2 1.38) x 5, quarter-wave at 550 nm | glass 1.5, lossless, normal incidence,
#   stack along z, NXY x NXY cells in x and y with Periodic() faces, PML at both z ends;
#   the glass runs into its PML, so there is no back surface.
# Source: PlaneWaveSource (J and M sheets, k = +z, E along x), 0.3 um in front of the coating, with a
# Gaussian pulse, fcen = 1/0.55, fwidth = 1.6, cutoff_scale = 10.
# Monitors: two FluxMonitor planes, 0.2 um in front of the coating and 0.2 um behind it (71 wavelengths).
# Two runs: an empty one (air only) and one with the coating.
#   R = -(flux of the reflected field) / (empty-run flux), front monitor. Khronos has no
#       load_minus_flux_data, so the empty-run DFT fields of the four tangential components are
#       subtracted in place from the front monitor's DFT arrays before Khronos.get_flux is called.
#   T = (flux behind the coating) / (empty-run flux of the same monitor).
# Each run steps in blocks of 5 time units until max|Ex| over the grid is below KB_DECAY (1e-5) times
# its running peak, or until KB_TMAX. A residual of about 1e-6 of the peak stays for hundreds of time
# units; stopping at t = 30, 150 or 400 changed R(550 nm) by less than 1e-6.
# The exact spectrum is the characteristic-matrix result. Output CSV: lambda,R,T,R_exact,T_exact.
# A second estimate from the Ex DFT fields alone (the method of Khronos' examples/fresnel_reflectance.jl)
# is printed as a cross-check, not written.
#
# Differences from bragg_meep.py, and settings this commit of Khronos needs:
#   - PML 3.0 um instead of 0.5 um (KB_DPML). The Khronos PML reflects about 1 % of the amplitude at
#     0.5 um and 125 cells/um, and that reflection falls only linearly with the cell size.
#   - VolumeAveraging() subpixel smoothing. It is the correct average here, because E is parallel to
#     every interface. AnisotropicSmoothing() has its two averages swapped at this commit (Geometry.jl,
#     _smooth_component_yrange!: the harmonic mean goes to the parallel components) and is worse.
#   - num_chunks = 1. The default PML-slab chunking is unstable with Periodic() faces.
#   - KHRONOS_CUDA_GRAPHS=0 (set below). With graph replay the CPU run stops stepping when the source
#     ends (step! replays an empty CUDA graph), and the CUDA run gave R + T - 1 up to 1.0e-1, 5.1e-2
#     and 2.2e-2 at 125, 250 and 500 cells/um. KB_GRAPHS=1 leaves graph replay on for the CUDA backend.
#     The CUDA run with graph replay off had not been checked when this was written (GPU lock busy);
#     the CSVs next to this script are from the CPU backend.
#   - The cell is rounded up to a whole number of cells; the extra length is glass.
#
# usage (spark-bc08, from a directory that holds this script and a writable ./depot):
#   JULIA_DEPOT_PATH=$PWD/depot:/scratch1/skoranne/khronos/depot: julia +1.10 -t 2 \
#       --project=/scratch1/skoranne/khronos/env110 bragg_khronos.jl RES OUT.csv [cpu|gpu] [volume|aniso|none] [NXY]
#   RES in cells per um (125, 250, 500); defaults: cpu, volume, NXY = 4. Float64 on both backends.
#   Environment: KB_DPML (3.0), KB_PADL (0.4, air between the -z PML and the coating), KB_DECAY (1e-5),
#   KB_TMAX (200), KB_DECIM (1 = Khronos' automatic DFT decimation), KB_VERBOSE (print the decay),
#   KB_GRAPHS (0).
#   A GPU run goes through the lock and the memory guard:
#   flock /tmp/metafd_gpu.lock <repo>/julia/MetaFD/scripts/guard.sh 25 timeout 900 <the line above with gpu>
#
# Khronos.jl commit f8371f1f124dfa4a9c6cbe09bfa51da7ecf2d918 (2026-04-09, "Revamp (#23)", v0.2.0),
# Julia 1.10.14, CUDA.jl 5.11.3, KernelAbstractions 0.9.48.
import Khronos
using CUDA, KernelAbstractions, GeometryPrimitives, Printf, LinearAlgebra

const RES = parse(Int, ARGS[1])
const OUT = ARGS[2]
const DEV = get(ARGS, 3, "cpu")
const SMOOTH = get(ARGS, 4, "volume")
const NXY = parse(Int, get(ARGS, 5, "4"))
const DECAY = parse(Float64, get(ENV, "KB_DECAY", "1e-5"))
const TMAX = parse(Float64, get(ENV, "KB_TMAX", "200"))

const lam0, nH, nL, ns, n0, pairs = 0.55, 2.32, 1.38, 1.5, 1.0, 5
const dH, dL = lam0 / 4 / nH, lam0 / 4 / nL
const total = pairs * (dH + dL)
const dpml = parse(Float64, get(ENV, "KB_DPML", "3.0"))
const pad = 0.4
const padl = parse(Float64, get(ENV, "KB_PADL", "0.4"))     # air between the -z PML and the coating
const DECIM = parse(Int, get(ENV, "KB_DECIM", "1"))          # 1 = Khronos' automatic DFT decimation
const lams = round.(collect(0.40:0.005:0.7501), digits = 4)
const freqs = 1.0 ./ lams

# cell: a whole number of cells in every direction (Khronos takes N = floor(size * resolution) and
# h = size / N, so a size that is not a multiple of 1/RES would change h)
function whole(n, res)
    s = n / res
    while floor(Int, s * res) < n
        s = nextfloat(s)
    end
    s
end
const NZ = ceil(Int, (dpml + padl + total + pad + dpml) * RES - 1e-9)
const sz = whole(NZ, RES)
const sxy = whole(NXY, RES)
const z0 = -sz / 2 + dpml + padl                 # air side of the coating
const z_src = z0 - 0.75 * pad
const z_refl = z0 - 0.5 * pad
const z_tran = z0 + total + 0.5 * pad

function exact(lam)
    M = ComplexF64[1 0; 0 1]
    for _ in 1:pairs, (n, t) in ((nH, dH), (nL, dL))
        d = 2pi * n * t / lam
        M = M * ComplexF64[cos(d) im*sin(d)/n; im*n*sin(d) cos(d)]
    end
    B = M[1, 1] + M[1, 2] * ns
    C = M[2, 1] + M[2, 2] * ns
    abs2((n0 * B - C) / (n0 * B + C)), 4 * n0 * ns / abs2(n0 * B + C)
end

smoothing() = SMOOTH == "aniso" ? Khronos.AnisotropicSmoothing() :
              SMOOTH == "volume" ? Khronos.VolumeAveraging() :
              SMOOTH == "none" ? Khronos.NoSmoothing() : error("smoothing must be aniso, volume or none")

function build(structure::Bool)
    geom = Khronos.Object[]
    if structure
        z = z0
        for _ in 1:pairs, (n, t) in ((nH, dH), (nL, dL))
            push!(geom, Khronos.Object(Cuboid([0.0, 0.0, z + t / 2], [sxy + 1.0, sxy + 1.0, t]), Khronos.Material(ε = n^2)))
            z += t
        end
        zend = sz / 2 + 1.0                       # the glass goes through the PML and past the cell
        push!(geom, Khronos.Object(Cuboid([0.0, 0.0, (z + zend) / 2], [sxy + 1.0, sxy + 1.0, zend - z]), Khronos.Material(ε = ns^2)))
    end
    src = [Khronos.PlaneWaveSource(time_profile = Khronos.GaussianPulseSource(fcen = 1 / lam0, fwidth = 1.6, cutoff_scale = 10.0),
                                   center = [0.0, 0.0, z_src], size = [Inf, Inf, 0.0], k_vector = [0.0, 0.0, 1.0],
                                   polarization_angle = 0.0)]
    mons = Khronos.Monitor[Khronos.FluxMonitor(center = [0.0, 0.0, z_refl], size = [sxy, sxy, 0.0], frequencies = collect(freqs), decimation = DECIM),
                           Khronos.FluxMonitor(center = [0.0, 0.0, z_tran], size = [sxy, sxy, 0.0], frequencies = collect(freqs), decimation = DECIM)]
    per = [Khronos.Periodic(), Khronos.Periodic()]
    sim = Khronos.Simulation(cell_size = [sxy, sxy, sz], cell_center = [0.0, 0.0, 0.0], resolution = RES,
        geometry = structure ? geom : nothing, sources = src, monitors = mons,
        boundaries = [[0.0, 0.0], [0.0, 0.0], [dpml, dpml]],
        boundary_conditions = [per, per, [Khronos.PML(), Khronos.PML()]],
        subpixel_smoothing = smoothing(), num_chunks = 1)
    (sim.Nx, sim.Ny, sim.Nz) == (NXY, NXY, NZ) || error("grid $(sim.Nx)x$(sim.Ny)x$(sim.Nz), wanted $(NXY)x$(NXY)x$(NZ)")
    sim
end

fld(sim) = sim.chunk_data === nothing ? sim.fields : sim.chunk_data[1].fields
dfts(m) = vcat(m.monitor_data.tangential_E_monitors, m.monitor_data.tangential_H_monitors)   # Ex, Ey, Hx, Hy

function run_one(structure::Bool)
    sim = build(structure)
    Khronos.prepare_simulation!(sim)
    tsrc = Khronos.last_source_time(sim)
    t, peak, amp = 0.0, 0.0, Inf
    tw = time()
    while true
        t += 5.0
        Khronos.run(sim, until = t)
        amp = Float64(maximum(abs, fld(sim).fEx))
        peak = max(peak, amp)
        haskey(ENV, "KB_VERBOSE") && @printf("   t %6.1f  max|Ex| %.3e  (%.1e of peak)\n", t, amp, amp / peak)
        (t > tsrc && amp <= DECAY * peak) && break
        if t >= TMAX
            @printf("WARNING: %s run stopped at TMAX = %g with max|Ex| / peak = %.2e\n", structure ? "coating" : "empty", TMAX, amp / peak)
            break
        end
    end
    KernelAbstractions.synchronize(Khronos.backend_engine)
    wall = time() - tw
    @printf("%s run: %d steps, t_end %.1f (source ends %.2f), dt %.6g, h %.6g, DFT decimation %d, max|Ex|/peak %.1e, wall %.1f s\n",
            structure ? "coating" : "empty", sim.timestep, sim.timestep * sim.Δt, tsrc, sim.Δt, sim.Δz,
            sim.monitors[1].decimation, amp / peak, wall)
    sim, wall
end

# power in the Ex DFT field of one monitor, summed over the plane, per frequency
exP(a) = vec(sum(abs2, a, dims = (1, 2, 3)))

function main()
    (DEV == "cpu" || get(ENV, "KB_GRAPHS", "0") != "1") && (ENV["KHRONOS_CUDA_GRAPHS"] = "0")
    Khronos.choose_backend(DEV == "cpu" ? Khronos.CPUDevice() : Khronos.CUDADevice(), Float64)
    t0 = time()
    sim0, w0 = run_one(false)
    inc = Khronos.get_flux(sim0.monitors[1])
    inc_tran = Khronos.get_flux(sim0.monitors[2])
    f0 = [Array(m.monitor_data.fields) for m in dfts(sim0.monitors[1])]
    ex0_tran = Array(dfts(sim0.monitors[2])[1].monitor_data.fields)
    steps0 = sim0.timestep

    sim1, w1 = run_one(true)
    ex1_refl = Array(dfts(sim1.monitors[1])[1].monitor_data.fields)
    for (m, a) in zip(dfts(sim1.monitors[1]), f0)             # total minus incident, in place
        m.monitor_data.fields .-= typeof(m.monitor_data.fields)(a)
    end
    r = Khronos.get_flux(sim1.monitors[1])
    tr = Khronos.get_flux(sim1.monitors[2])
    R, T = -r ./ inc, tr ./ inc_tran                           # each monitor over its own empty-run flux
    ex1_tran = Array(dfts(sim1.monitors[2])[1].monitor_data.fields)
    RE = exP(ex1_refl .- f0[1]) ./ exP(f0[1])                  # Ex-only estimates
    TE = ns .* exP(ex1_tran) ./ exP(ex0_tran)
    wall = time() - t0

    ex = [exact(l) for l in lams]
    Rx, Tx = first.(ex), last.(ex)
    open(OUT, "w") do io
        println(io, "lambda,R,T,R_exact,T_exact")
        for i in eachindex(lams)
            @printf(io, "%.18e,%.18e,%.18e,%.18e,%.18e\n", lams[i], R[i], T[i], Rx[i], Tx[i])
        end
    end
    i0 = argmin(abs.(lams .- lam0))
    @printf("khronos %s %s res %d  cells %dx%dx%d = %d  steps %d + %d  R(550) %.5f %%  R/R_exact %.5f  max|R-R_exact| %.2e  max|T-T_exact| %.2e  max|R+T-1| %.2e  wall %.1f s (empty %.1f, coating %.1f)\n",
            DEV, SMOOTH, RES, NXY, NXY, NZ, NXY * NXY * NZ, steps0, sim1.timestep, 100 * R[i0], R[i0] / Rx[i0],
            maximum(abs.(R .- Rx)), maximum(abs.(T .- Tx)), maximum(abs.(R .+ T .- 1)), wall, w0, w1)
    @printf("checks: empty-run flux back/front max|ratio-1| %.2e (T over the front-monitor flux, as bragg_meep.py: max|R+T-1| %.2e);  Ex-only estimate: R(550) %.5f %%, max|R_E-R_exact| %.2e, max|T_E-T_exact| %.2e, max|R_E+T_E-1| %.2e, max|R_E-R| %.2e\n",
            maximum(abs.(inc_tran ./ inc .- 1)), maximum(abs.(R .+ tr ./ inc .- 1)), 100 * RE[i0], maximum(abs.(RE .- Rx)), maximum(abs.(TE .- Tx)),
            maximum(abs.(RE .+ TE .- 1)), maximum(abs.(RE .- R)))
end

main()
