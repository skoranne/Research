# Runner for solver `nesl_vcode`: the 1D nonlinear Maxwell leapfrog of nesl/src/cfd.nesl (`nl_run`: compact4 cyclic
# derivative solves, Crank-Nicolson Lorentz ADE, pointwise Newton χ2), compiled by CMU NESL to VCODE and executed by
# vx-cpp (CPU and GPU backends), on an unpatterned film stack.
#   julia --project=julia/MetaFD gui/jobs/run_nesl.jl job.json result.json        (spark: needs ~/nesl-mtp)
# The NESL kernel is periodic, has no source and no PML, and one Lorentz pole per material, so the film problem is posed
# as a pulse problem in a periodic box: a right-going FF pulse (Gaussian envelope, `cycles` intensity FWHM) starts in the
# superstrate, crosses the stack, and the run stops before anything wraps around.  Every material is one pole + ε∞
# fitted EXACTLY at ω and 2ω along the polarisation axis (pole at 0.18 µm), χ2 = 2 d_eff (d33 for y-pol X-cut).
# A generated driver (in the job dir) reads the state from files and returns it after `chunk` steps; chunks are chained.
# The same inputs are stepped by MetaFD NLMaxwell1D (periodic, same materials, same dt): node-by-node max |ΔE| check.
# η/I from the final fields: SH envelopes (FFT band-pass around k_SH) in the reflected (superstrate) and transmitted
# (substrate) regions -> SH fluence F_SH = ½ ε0 c n n_g ∫|A|² dz / c; η = F_SH / ∫ I_FF(t)² dt with the incident envelope.
# params: h_um, cycles, gpu (also run the GPU runtime), amp, chunk, threads
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
job, out = load_job()
using MetaFD, FFTW
include(joinpath(@__DIR__, "lib", "structure_rcwa.jl"))
using .StructureRCWA

const NESL = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "nesl"))
const VXCPP = joinpath(homedir(), "nesl-mtp", "build", "aarch64", "vx-cpp")
const GUARD = normpath(joinpath(@__DIR__, "..", "..", "scripts", "guard.sh"))
const CEPS_ = 299_792_458.0 * 8.8541878128e-12
const EPS0_ = 8.8541878128e-12

function wvec(path, v)
    open(path, "w") do io
        print(io, "( ")
        for x in v
            x isa Integer ? print(io, x, " ") : @printf(io, "%.17g ", x)
        end
        println(io, ")")
    end
end
function parse_vecs(s)
    vs = Vector{Vector{Float64}}(); i = 1
    while (a = findnext('(', s, i)) !== nothing
        b = findnext(')', s, a); b === nothing && break
        push!(vs, [parse(Float64, t) for t in split(SubString(s, a + 1, b - 1))]); i = b + 1
    end
    vs
end

run_job(job, out) do R
    s = job["structure"]
    m = rcwa_model(s; M = 0)
    S = m.S
    any(L -> !isempty(L.blocks), S.layers) && error("nesl_vcode: unpatterned stacks only (1D kernel)")
    isfile(VXCPP) || error("vx-cpp not found at $(VXCPP) (spark ~/nesl-mtp build)")
    isfile(joinpath(NESL, "src", "cfd.nesl")) || error("nesl/src/cfd.nesl not found at $(NESL)")
    pol = string(get(s["source"], "pol", "y")); ax = pol in ("x", "s") ? 1 : 2
    χ = m.χ
    u = MetaFD.Units()
    λ = m.λ; ω1 = 2π / λ; ω2 = 2ω1; w0 = 2π / 0.18
    Lw(ω) = w0^2 / (w0^2 - ω^2)
    "1-pole Lorentz fit (MetaFD Material) of ε along ax at ω and 2ω"
    function fitmat(epsf, nl, name)
        e1 = real(epsf(λ)[ax]); e2 = real(epsf(λ / 2)[ax])
        de = (e2 - e1) / (Lw(ω2) - Lw(ω1)); ei = e1 - de * Lw(ω1)
        c2 = nl ? MetaFD.chi2_norm(u, χ[ax, ax, ax] / 2) : 0.0
        MetaFD.Material(name = name, eps_inf = ei, poles = [MetaFD.lorentz(de, w0)], chi2 = c2, chi3 = 0.0)
    end
    nfit(mt, ω) = sqrt(MetaFD.epsilon(mt, ω) |> real)
    ngrp(mt, ω) = (dω = 1e-5ω; nfit(mt, ω) + ω * (nfit(mt, ω + dω) - nfit(mt, ω - dω)) / (2dω))
    h = param(job, "h_um", 0.02); cyc = param(job, "cycles", 12.0); amp = param(job, "amp", 1e-3)
    chunk = param(job, "chunk", 2000); thr = param(job, "threads", 8)
    msup = fitmat(S.sup, false, "sup"); msub = fitmat(S.sub, false, "sub")
    mats = [msup]; matid = Int[]
    Lp = cyc * λ                                   # intensity FWHM (µm)
    Za = 7Lp; zc = 3Lp; Zs = 5Lp
    nts = [round(Int, L.d / h) for L in S.layers]
    for (L, n) in zip(S.layers, nts)
        abs(n * h - L.d) > 1e-9 && warn!(R, @sprintf("layer thickness %.4f µm rounded to %d cells = %.4f µm", L.d, n, n * h))
    end
    na = round(Int, Za / h); ns = round(Int, Zs / h)
    append!(matid, fill(1, na))
    for (j, L) in enumerate(S.layers)
        push!(mats, fitmat(L.bg, L.bg_nl, "layer$(j)")); append!(matid, fill(length(mats), nts[j]))
    end
    push!(mats, msub); append!(matid, fill(length(mats), ns))
    N = length(matid)
    # CFL: the fitted poles can leave ε∞ < 1 (LN: ε∞ ≈ 0.5), and the high-frequency speed is c / √ε∞
    einf_min = min(1.0, minimum(mt.eps_inf for mt in mats))
    einf_min > 0 || error("fitted ε∞ <= 0; cannot step")
    dt = 0.9 / MetaFD.stability_rho(MetaFD.STAGGERED[:compact4]) * h * sqrt(einf_min)
    Tend = 7Lp
    K = round(Int, Tend / dt)
    wE = Lp / sqrt(2log(2))                        # field envelope exp(-(z/wE)^2): intensity FWHM = Lp
    zn = [(i - 1) * h for i in 1:N]; zh = zn .+ h / 2
    E0 = [amp * exp(-((z - zc) / wE)^2) * cos(ω1 * (z - zc)) for z in zn]
    H0 = [-amp * exp(-((z + dt / 2 - zc) / wE)^2) * cos(ω1 * (z + dt / 2 - zc)) for z in zh]   # right-going: H = -E(z - t), t = -dt/2
    st = MetaFD.NLMaxwell1D(N, h, mats, matid; scheme = :compact4, periodic = true, dt = dt)
    MetaFD.set_state!(st, E0, H0)
    D0 = copy(st.D)
    progress(@sprintf("nesl_vcode: N = %d cells (h = %.3f µm), K = %d steps (dt = %.5f), pulse %.1f cycles, %d materials", N, h, K, dt, cyc, length(mats)))
    # ---- driver + data
    jd = dirname(abspath(out)); dd = joinpath(jd, "nesl_data"); mkpath(dd)
    drv = joinpath(jd, "film_nl.nesl")
    write(drv, """
load "$(joinpath(NESL, "src", "cfd.nesl"))";
let li = read_int_seq_from_file("$(dd)/i.txt");
    pf = read_float_seq_from_file("$(dd)/f.txt");
    e0 = read_float_seq_from_file("$(dd)/e.txt");
    h0 = read_float_seq_from_file("$(dd)/h.txt");
    d0 = read_float_seq_from_file("$(dd)/d.txt");
    f0 = read_float_seq_from_file("$(dd)/p.txt");
    j0 = read_float_seq_from_file("$(dd)/j.txt");
    mat = read_int_seq_from_file("$(dd)/m.txt");
    n = li[0]; k = li[1]; nm = li[2];
    tbl = mk_tbl(pf, nm);
    o = 1 + 7 * nm;
    h = pf[o]; al = pf[o + 1]; ca = pf[o + 2] / h; cb = pf[o + 3] / 3.0 / h; dt = pf[0];
    fac = cyc_factor(n, al);
    (r, tr) = time(nl_run((e0, h0, d0, f0, j0), mat, tbl, ca, cb, fac, dt, k));
    (e, hh, d, fp, jp) = r
in [tr] ++ e ++ hh ++ d ++ fp ++ jp;
""")
    pf = [dt]
    for mt in mats
        p = mt.poles[1]; append!(pf, [mt.eps_inf, mt.chi2, mt.chi3, p.a0, p.a1, p.b0, p.b1])
    end
    Ssch = MetaFD.STAGGERED[:compact4]; append!(pf, [h, Ssch.α, Ssch.a, Ssch.b])
    wvec(joinpath(dd, "f.txt"), pf); wvec(joinpath(dd, "m.txt"), matid .- 1)
    vcdir = joinpath(jd, "vc")
    progress("compiling the driver with CMU NESL (nesl/tools/neslc.sh) ...")
    tc = @elapsed (cout = read(ignorestatus(`sh $(joinpath(NESL, "tools", "neslc.sh")) $(drv) $(vcdir)`), String))
    vcs = isdir(vcdir) ? sort(filter(f -> endswith(f, ".vc"), readdir(vcdir))) : String[]
    isempty(vcs) && error("NESL compilation produced no VCODE:\n" * last(cout, 3000))
    vc = joinpath(vcdir, vcs[end])
    progress(@sprintf("compiled in %.1f s -> %s (%d programs)", tc, vc, length(vcs)))
    function run_rt(gpu::Bool)
        e, hh, d, fp, jp = E0, H0, D0, zeros(N), zeros(N)
        left = K; tker = 0.0; twall = 0.0
        while left > 0
            k = gpu ? left : min(chunk, left)
            wvec(joinpath(dd, "i.txt"), [N, k, length(mats)])
            wvec(joinpath(dd, "e.txt"), e); wvec(joinpath(dd, "h.txt"), hh); wvec(joinpath(dd, "d.txt"), d)
            wvec(joinpath(dd, "p.txt"), fp); wvec(joinpath(dd, "j.txt"), jp)
            c = gpu ? `flock /tmp/metafd_gpu.lock $(GUARD) 25 timeout 900 $(VXCPP) --backend=gpu $(vc)` :
                      `$(VXCPP) --backend=cpu --threads=$(thr) $(vc)`
            tmp = joinpath(jd, "rt_out.txt")
            tw = @elapsed p = run(pipeline(ignorestatus(c); stdout = tmp, stderr = joinpath(jd, "rt_err.txt")))
            p.exitcode == 0 || error("vx-cpp ($(gpu ? "gpu" : "cpu")) failed ($(p.exitcode)): " * first(read(joinpath(jd, "rt_err.txt"), String), 2000))
            v = parse_vecs(read(tmp, String))[end]
            length(v) == 5N + 1 || error("unexpected VCODE output length $(length(v)) (expected $(5N + 1))")
            tker += v[1]; twall += tw
            e = v[2:N+1]; hh = v[N+2:2N+1]; d = v[2N+2:3N+1]; fp = v[3N+2:4N+1]; jp = v[4N+2:5N+1]
            left -= k
            progress(@sprintf("  %s: %d / %d steps (chunk %.1f s, kernel %.1f s)", gpu ? "vx-cpp gpu" : "vx-cpp cpu", K - left, K, tw, v[1]))
        end
        e, hh, tker, twall
    end
    eC, hC, tkC, twC = run_rt(false)
    # ---- MetaFD reference on identical inputs
    tm = @elapsed for _ in 1:K; MetaFD.step!(st); end
    errC = maximum(abs.(eC .- st.E)) / maximum(abs.(st.E))
    progress(@sprintf("MetaFD NLMaxwell1D: %.1f s; NESL cpu vs MetaFD: max|ΔE| / max|E| = %.3e", tm, errC))
    M_ = R["metrics"]
    M_["nesl_cpu_rel_err"] = errC; M_["nesl_cpu_kernel_s"] = tkC; M_["nesl_cpu_wall_s"] = twC; M_["metafd_ref_s"] = tm
    M_["Mcell_steps_per_s_cpu"] = N * K / tkC / 1e6; M_["cells"] = N; M_["steps"] = K
    # ---- SH fluence -> η/I (from the NESL cpu fields)
    "complex envelope of field f on node range rg, band-passed around wavenumber kc (±35 %)"
    function envelope(f, rg, kc)
        x = zeros(length(rg)); x .= f[rg]
        n = length(x); F = fft(x); kk = 2π .* fftfreq(n, 1 / h)
        F .= ifelse.((kk .> 0.65kc) .& (kk .< 1.35kc), 2 .* F, 0)
        ifft(F)
    end
    na1 = na; ib = na + sum(nts)                     # last air node, last stack node
    rg_top = 1:na1 - round(Int, 1.0 / h)
    rg_bot = ib + round(Int, 1.0 / h):N
    mL = mats[end - 0]; mS = mats[1]
    nS_sh = nfit(mS, ω2); nB_sh = nfit(mL, ω2)
    function fluence(A, n, ng)
        0.5 * EPS0_ * n * ng * sum(abs2, A .* u.Eu) * h * 1e-6       # J / m²  (∫ I dt = ½ ε0 c n ∫|A|²dz / v_g)
    end
    Ainc = [amp * exp(-((z - zc) / wE)^2) for z in zn]
    nS_ff = nfit(mS, ω1)
    I2int = sum((0.5 * CEPS_ * nS_ff .* (Ainc .* u.Eu) .^ 2) .^ 2) * h * 1e-6 / (299_792_458.0 / ngrp(mS, ω1))   # ∫ I(t)² dt
    Ft = fluence(envelope(eC, rg_top, ω2 * nS_sh), nS_sh, ngrp(mS, ω2))
    Fb = fluence(envelope(eC, rg_bot, ω2 * nB_sh), nB_sh, ngrp(mL, ω2))
    ηt = Ft / I2int * 1e4; ηb = Fb / I2int * 1e4
    nin = nS_ff
    # η/I convention: P_SH/(P_FF I_FF) with I_FF in the incidence medium; ∫I² dt above is already in that medium
    M_["eta_shg_cm2_W"] = ηt + ηb; M_["eta_shg_top_cm2_W"] = ηt; M_["eta_shg_bottom_cm2_W"] = ηb
    # the MetaFD reference fields give the same η up to the NESL / MetaFD round-off
    Ftm = fluence(envelope(st.E, rg_top, ω2 * nS_sh), nS_sh, ngrp(mS, ω2)); Fbm = fluence(envelope(st.E, rg_bot, ω2 * nB_sh), nB_sh, ngrp(mL, ω2))
    M_["eta_metafd_same_inputs_cm2_W"] = (Ftm + Fbm) / I2int * 1e4
    progress(@sprintf("η/I (pulse, NESL cpu) = %.4e cm²/W (top %.3e, bottom %.3e); MetaFD same inputs %.4e", ηt + ηb, ηt, ηb, M_["eta_metafd_same_inputs_cm2_W"]))
    if param(job, "gpu", true)
        try
            eG, _, tkG, twG = run_rt(true)          # one chunk: the GPU lock is taken once
            errG = maximum(abs.(eG .- st.E)) / maximum(abs.(st.E))
            M_["nesl_gpu_rel_err"] = errG; M_["nesl_gpu_kernel_s"] = tkG; M_["nesl_gpu_wall_s"] = twG
            M_["Mcell_steps_per_s_gpu"] = N * K / tkG / 1e6
            progress(@sprintf("NESL gpu vs MetaFD: max|ΔE| / max|E| = %.3e", errG))
        catch e
            warn!(R, "GPU runtime run failed: " * first(sprint(showerror, e), 500))
        end
    end
    note!(R, @sprintf("periodic pulse box: %d cells, h = %.3f µm, %d steps in chunks of %d; one Lorentz pole per material fitted at ω and 2ω", N, h, K, chunk))
    note!(R, "η from a pulsed run (bandwidth ≈ $(round(0.44 / cyc * 100, digits = 1)) % of ω): equals the CW η for a non-resonant film up to the spectral average")
    note!(R, @sprintf("NESL kernel throughput: cpu %.2f Mcell-steps/s%s", M_["Mcell_steps_per_s_cpu"],
                      haskey(M_, "Mcell_steps_per_s_gpu") ? @sprintf(", gpu %.2f", M_["Mcell_steps_per_s_gpu"]) : ""))
end
