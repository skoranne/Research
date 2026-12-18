# Runner for solver `metafd_fdtd3d`: MetaFD compact-4 χ2 FDTD (src/fdtd3d.jl) on a quasi-2D cell (nx × nz × 2) of the
# grid-aligned, suspended twin of a 1D (dimer) grating: the setup of scripts/81_ln_design.jl `twin_fdtd` / `shg_fdtd`.
#   julia --project=julia/MetaFD gui/jobs/run_fdtd3d.jl job.json result.json
# FDTD axis 1 = lab x (periodic, nx nodes per Λ), axis 2 = lab z (CPML), axis 3 = lab y = LN c-axis (periodic, 2 nodes).
# Material mask: LN (Zelmon, 3 Lorentz poles per axis, 3m χ2 d33/d31/d22) or vacuum -> superstrate and substrate are air.
# Steps: (1) empty-cell CW -> incident amplitude; (2) optional linear ring-down -> λ_res, Q; (3) nonlinear CW at λ:
# demodulated FF / SH lines above and below -> η/I per order (both sides), FF R / T; running DFT of E_y in the x-z plane
# at ω and 2ω -> amplitude maps and animation frames for the Wave page.
# params: nx (nodes / period, 40), lambda_um, Q (settle-time estimate if no ring-down), ringdown (bool), tau_mult,
#         frames (count), cpu (force CPU), rcwa_check (η of the same twin by RCWA at the run λ)
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
job, out = load_job()
ensure_threads!(min(Sys.CPU_THREADS, 16))
using MetaFD, KernelAbstractions
using CUDA
include(joinpath(@__DIR__, "..", "..", "src", "fdtd3d.jl"))
include(joinpath(@__DIR__, "lib", "structure_rcwa.jl"))
using .StructureRCWA
const SPm = SPDC
const CEPS_ = 299_792_458.0 * 8.8541878128e-12

function order_power(a, Λ, λh)
    nx = length(a); A = [sum(a[i] * cis(-2π * m * (i - 1) / nx) for i in 1:nx) / nx for m in -3:3]
    tot = 0.0; parts = Tuple{Int,Float64}[]
    for (q, m) in enumerate(-3:3)
        s = m * λh / Λ
        abs(s) < 1 || continue
        p = abs2(A[q]) * sqrt(1 - s^2); tot += p; push!(parts, (m, p))
    end
    tot, parts
end
unwrap_phase(p) = (q = copy(p); for i in 2:length(q); q[i] -= 2π * round((q[i] - q[i-1]) / (2π)); end; q)

run_job(job, out) do R
    s = job["structure"]
    p = s["pattern"]; ptype = string(get(p, "type", "none"))
    ptype in ("grating", "dimer_grating") || error("metafd_fdtd3d runner: 1D gratings (grating / dimer_grating) only, got $(ptype)")
    StructureRCWA.caxis_index(s) == 2 || error("metafd_fdtd3d runner: X-cut (crystal.c_axis = y) only")
    pol = string(get(s["source"], "pol", "y")); pol in ("y", "p") || error("metafd_fdtd3d runner: y-polarised FF only (d33 channel)")
    L1 = s["layers"][findfirst(L -> Bool(get(L, "patterned", false)), s["layers"])]
    StructureRCWA.is_ln(get(L1, "material", "")) || error("patterned layer must be LiNbO3")
    length(s["layers"]) > 1 && warn!(R, "only the patterned LN layer is simulated (other layers dropped)")
    string(s["superstrate"]) == "air" || warn!(R, "superstrate $(s["superstrate"]) replaced by air")
    if string(s["substrate"]) != "air"
        warn!(R, "suspended twin: substrate $(s["substrate"]) replaced by air (the FDTD mask holds LN and vacuum only); compare with an RCWA run of the same twin (metrics eta_rcwa_twin_cm2_W)")
    end
    get(s, "loss_Q", nothing) isa Number && warn!(R, "loss_Q not modelled (lossless Lorentz poles): the FDTD Q is radiative only")
    Λ = Float64(p["period_um"][1])
    nx = param(job, "nx", 40); h = Λ / nx
    t = Float64(L1["thickness_um"]); e = min(Float64(something(get(p, "etch_um", nothing), t)), t)
    te = round(Int, e / h); tr = round(Int, (t - e) / h)
    f = Float64(get(p, "fill", 0.7)); α = Float64(get(p, "alpha", 0.15))
    bars = if ptype == "dimer_grating"
        n1 = round(Int, f * Λ / 2 / h); n2 = round(Int, f * (1 - α) * Λ / 2 / h)
        c1 = round(Int, nx / 4); c2 = round(Int, 3nx / 4)
        [(c1 - n1 ÷ 2):(c1 - n1 ÷ 2 + n1 - 1), (c2 - n2 ÷ 2):(c2 - n2 ÷ 2 + n2 - 1)]
    else
        n1 = round(Int, f * Λ / h); c1 = round(Int, nx / 2)
        [(c1 - n1 ÷ 2):(c1 - n1 ÷ 2 + n1 - 1)]
    end
    wbar = [length(b) * h for b in bars]
    note!(R, @sprintf("grid-aligned twin: Λ = %.5f µm, h = Λ/%d = %.5f µm, bars %s nodes (%s µm), etched %d nodes (%.4f µm)%s",
                      Λ, nx, h, join(length.(bars), "+"), join([@sprintf("%.4f", w) for w in wbar], "+"), te, te * h,
                      tr > 0 ? @sprintf(", residual %d nodes (%.4f µm)", tr, tr * h) : ""))
    abs(te * h - e) > 1e-3 && warn!(R, @sprintf("etch depth rounded %.4f -> %.4f µm", e, te * h))
    # the RCWA model of exactly this twin (pixel-aligned blocks, air both sides)
    twin_S = SPm.Structure(Λ, 1.0, 1, SPm.eps_air, SPm.eps_air, vcat(
        [SPm.Layer(te * h, SPm.eps_air, false, [SPm.Block((first(b) - 0.5) * h, (last(b) + 0.5) * h, 0.0, 1.0, SPm.eps_ln_xcut, true) for b in bars])],
        tr > 0 ? [SPm.Layer(tr * h, SPm.eps_ln_xcut, true)] : SPm.Layer[]))

    use_gpu = CUDA.functional() && !param(job, "cpu", false)
    backend = use_gpu ? CUDABackend() : CPU()
    progress("metafd_fdtd3d: backend ", use_gpu ? "CUDA $(CUDA.name(CUDA.device()))" : "CPU ($(Threads.nthreads()) threads)")
    npml = 20; gap = round(Int, 0.8 / h)
    jsrc = npml + 4; jpt = jsrc + 8; jm = jpt + gap; nmem = te + tr; jpb = jm + nmem + gap; ny = jpb + 8 + npml
    u = MetaFD.Units()
    E0 = 1e-3
    function mk(withmem, nl)
        mask = zeros(nx, ny, 2)
        if withmem
            for b in bars, n in b, j in jm:jm+te-1
                mask[mod(n, nx)+1, j, :] .= 1
            end
            tr > 0 && (mask[:, jm+te:jm+te+tr-1, :] .= 1)
        end
        c = nl ? (MetaFD.chi2_norm(u, Float64(get(s["crystal"], "d31_pm_V", 4.4))), MetaFD.chi2_norm(u, Float64(get(s["crystal"], "d22_pm_V", 2.1))),
                  MetaFD.chi2_norm(u, Float64(get(s["crystal"], "d33_pm_V", 25.2)))) : (0.0, 0.0, 0.0)
        FDTD3D(backend, Float64, (nx, ny, 2), h; scheme = :compact4, periodic = (true, false, true), npml = (0, npml, 0),
               mats = (MetaFD.lithium_niobate(:o), MetaFD.lithium_niobate(:o), MetaFD.lithium_niobate(:e)), chi2 = c, mask = mask)
    end
    prof = todev3(backend, Float64, ones(nx, 2))
    Jamp = 2 * E0 / h
    line(st, j) = Array(st.E[3][:, j, 1])
    function run_cw(st, λ, T_end; nrec = 30, ramp_per = 25, maps = false, nframes = 0)
        fq = 1 / λ; ω = 2π * fq; Tr = ramp_per / fq
        ts = Float64[]; Lt = Vector{Vector{Float64}}(); Lb = Vector{Vector{Float64}}()
        tw = T_end - nrec / fq
        A1 = zeros(ComplexF64, nx, ny); A2 = zeros(ComplexF64, nx, ny); wsum = 0.0
        frames = Vector{Matrix{Float64}}(); tf = Float64[]
        fstep = nframes > 0 ? (1 / fq) / nframes : Inf; tnext = T_end - 1 / fq
        k = 0; nst = ceil(Int, T_end / st.dt); t0w = time()
        while st.t < T_end
            a = Jamp * 0.5 * (1 + tanh(2 * (st.t - 1.5Tr) / Tr)) * sin(ω * st.t)
            step!(st; src = (3, 2, jsrc, prof, a))
            if st.t > tw
                push!(ts, st.t); push!(Lt, line(st, jpt)); push!(Lb, line(st, jpb))
                if maps
                    E = Array(st.E[3][:, :, 1])
                    A1 .+= E .* cis(ω * st.t); A2 .+= E .* cis(2ω * st.t); wsum += 1
                    if st.t >= tnext && length(frames) < nframes
                        push!(frames, E); push!(tf, st.t); tnext += fstep
                    end
                end
            end
            if (k += 1) % 10000 == 0
                el = time() - t0w
                progress(@sprintf("  step %d / %d (t = %.1f), %.0f s elapsed, ETA %.0f s", k, nst, st.t, el, el * (nst - k) / k))
            end
        end
        ts, reduce(hcat, Lt), reduce(hcat, Lb), (2 / max(wsum, 1)) .* A1, (2 / max(wsum, 1)) .* A2, frames, tf
    end
    λ0 = Float64(s["source"]["lambda_um"])
    λrun = param(job, "lambda_um", λ0)
    Qest = param(job, "Q", 0.0)
    M_ = R["metrics"]
    t_all = time()
    # (1) incident amplitude
    st0 = mk(false, false)
    ts, Lt, Lb, _ = run_cw(st0, λrun, 140.0; nrec = 20)
    Einc = sum(abs.(demod(ts, Lb, [1 / λrun])[1])) / nx
    progress(@sprintf("(1) empty cell: incident FF amplitude %.6e V/nm (dt = %.5f, grid %d × %d × 2)", Einc, st0.dt, nx, ny))
    # (2) optional linear ring-down
    if param(job, "ringdown", false)
        st = mk(true, false)
        f0 = 1 / λrun; ω0 = 2π * f0; Tp = 6 / f0 * 4; tp0 = 3Tp
        Qg = Qest > 0 ? Qest : 500.0
        τamp = 2Qg / ω0; Tend = tp0 + 3Tp + 3.5τamp
        tsr = Float64[]; sig = Float64[]
        tk = @elapsed while st.t < Tend
            step!(st; src = (3, 2, jsrc, prof, Jamp * exp(-((st.t - tp0) / Tp)^2) * sin(ω0 * (st.t - tp0))))
            st.t > tp0 + 3Tp + 0.5τamp && (push!(tsr, st.t); push!(sig, sum(Array(@view st.E[3][:, jm - 4, 1])) / nx))
        end
        n = length(sig); F = SPm.FFTW.fft(sig); F[2:(n+1)÷2] .*= 2; F[(n+1)÷2+1:end] .= 0
        z = SPm.FFTW.ifft(F); keep = round(Int, 0.1n):round(Int, 0.9n)
        ph = unwrap_phase(angle.(z[keep])); la = log.(abs.(z[keep])); tt = ts_ = tsr[keep]
        A = hcat(ones(length(tt)), tt)
        ωf = abs((A \ ph)[2]); kf = -(A \ la)[2]
        λf = 2π / ωf; Qf = ωf / (2kf)
        progress(@sprintf("(2) linear ring-down (%.0f s): λ_res = %.5f µm, Q = %.4g", tk, λf, Qf))
        M_["lambda_res_um"] = λf; M_["Q"] = Qf
        param(job, "lambda_um", nothing) === nothing && (λrun = λf)
        Qest = Qf
    end
    if Qest <= 0
        Qest = 500.0
        warn!(R, "no Q estimate (ringdown off, Q param unset): settle time assumes Q = 500")
    end
    # (3) nonlinear CW
    st = mk(true, true)
    τ = 2Qest / (2π / λrun)
    # the window (last 30 periods) starts after the tanh ramp (centre 37.5, fully on at 87.5 periods) plus tau_mult τ
    Tend = 25 * 3.5 * λrun + param(job, "tau_mult", 7.0) * τ + 30λrun
    progress(@sprintf("(3) nonlinear CW at λ = %.5f µm, T_end = %.0f (%d steps)", λrun, Tend, round(Int, Tend / st.dt)))
    nfr = param(job, "frames", 12)
    tk = @elapsed ts, Lt, Lb, A1, A2, frames, tf = run_cw(st, λrun, Tend; nrec = 30, maps = true, nframes = nfr)
    a1t, a2t = demod(ts, Lt, [1 / λrun, 2 / λrun]); a1b, a2b = demod(ts, Lb, [1 / λrun, 2 / λrun])
    Pt, pt = order_power(a2t, Λ, λrun / 2); Pb, pb = order_power(a2b, Λ, λrun / 2)
    half = length(ts) ÷ 2
    Pb1, _ = order_power(demod(ts[1:half], Lb[:, 1:half], [1 / λrun, 2 / λrun])[2], Λ, λrun / 2)
    den = 0.5 * CEPS_ * Einc^4 * u.Eu^2
    η = (Pt + Pb) / den * 1e4
    # FF: reference incident line at the top probe = empty-cell field (same source); R from the order power of (total - incident)
    st0b = mk(false, false); tsa, Lta, _, _ = run_cw(st0b, λrun, 140.0; nrec = 20)
    ainc_t = demod(tsa, Lta, [1 / λrun])[1]
    Rff, _ = order_power(a1t .- ainc_t, Λ, λrun); Tff, _ = order_power(a1b, Λ, λrun)
    M_["eta_shg_cm2_W"] = η; M_["eta_shg_top_cm2_W"] = Pt / den * 1e4; M_["eta_shg_bottom_cm2_W"] = Pb / den * 1e4
    M_["R"] = Rff / Einc^2; M_["T"] = Tff / Einc^2; M_["A"] = 1 - M_["R"] - M_["T"]
    M_["lambda_run_um"] = λrun; M_["steady_state_ratio"] = Pb1 / Pb
    M_["jacobi_iters_per_step"] = st.iters / max(st.solves, 1); M_["fdtd_steps"] = round(Int, Tend / st.dt)
    progress(@sprintf("    η/I = %.4e cm²/W (top %.3e, bottom %.3e), FF R = %.4f T = %.4f, steady-state ratio %.4f, %.0f s",
                      η, M_["eta_shg_top_cm2_W"], M_["eta_shg_bottom_cm2_W"], M_["R"], M_["T"], Pb1 / Pb, tk))
    R["orders"] = Dict("top" => [Dict("m" => m, "frac" => p_ / (Pt + Pb)) for (m, p_) in pt],
                       "bottom" => [Dict("m" => m, "frac" => p_ / (Pt + Pb)) for (m, p_) in pb])
    # maps: x (nx) by z (ny) -> row-major over z (y index of the heatmap = z from the top)
    xr = [0.0, Λ]; zr = [-(jm - 1) * h, (ny - jm) * h]       # z = 0 at the membrane top, +z down (lab)
    function cmap(A)
        dr, mx, my = field_map(real.(A)); di, _, _ = field_map(imag.(A))
        Dict("nx" => mx, "ny" => my, "x" => xr, "y" => zr, "re" => dr, "im" => di, "xlabel" => "x (µm)", "ylabel" => "z (µm, down)")
    end
    fr = Dict{String,Any}()
    if !isempty(frames)
        ω = 2π / λrun
        fr["Ey"] = Dict("nx" => nx, "ny" => ny, "x" => xr, "y" => zr, "t" => tf, "data" => [field_map(F)[1] for F in frames],
                        "label" => "E_y (V/nm), raw time snapshots over one FF period")
        fr["Ey_2w"] = Dict("nx" => nx, "ny" => ny, "x" => xr, "y" => zr, "t" => tf,
                           "data" => [field_map(real.(A2 .* cis(-2ω * t_)))[1] for t_ in tf],
                           "label" => "E_y at 2ω (V/nm), steady-state SH field Re(A₂ e^{-2iωt})")
    end
    R["fields"] = Dict{String,Any}("Ey_ff" => cmap(A1), "Ey_sh" => cmap(A2), "frames" => fr,
        "mask" => Dict("nx" => nx, "ny" => ny, "x" => xr, "y" => zr, "data" => field_map(Float64.(Array(st.mask)[:, :, 1]))[1]),
        "layout" => Dict("z_membrane_top" => 0.0, "z_membrane_bottom" => nmem * h, "z_probe_top" => -(jm - jpt) * h, "z_probe_bottom" => (jpb - jm) * h))
    if param(job, "rcwa_check", true)
        o = SPm.RCWA.orders_1d(15)
        ηr = shg_eff(twin_S, o, λrun, StructureRCWA.chi2_lab(s); M = 15)[1]
        M_["eta_rcwa_twin_cm2_W"] = ηr
        progress(@sprintf("RCWA (M = 15) of the same twin at λ = %.5f: η/I = %.4e (FDTD / RCWA = %.3f)", λrun, ηr, η / ηr))
    end
    note!(R, @sprintf("3D compact-4 χ2 FDTD (%s), quasi-2D cell %d × %d × 2, h = %.5f µm, %d steps, settle %.1f τ with Q = %.4g",
                      use_gpu ? "GPU" : "CPU", nx, ny, h, M_["fdtd_steps"], param(job, "tau_mult", 7.0), Qest))
    note!(R, "η/I summed over the propagating SH orders on both sides (y-pol line probes); suspended twin, air both sides")
    M_["timing_fdtd_s"] = time() - t_all
end
