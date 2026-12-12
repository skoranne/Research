# Gold (Au) dispersive model + 2D TE_z dispersive FDTD validated on an Au nanorod.
#
#   julia --project=. scripts/30_gold.jl fit                 # CPU: Drude+2CP fit vs Rakic / J&C, Mie spectra
#   julia --project=. scripts/30_gold.jl conv H SCHEME       # GPU: r=25 nm rod, 4 interface laws x 3 hosts, grid H (nm)
#   julia --project=. scripts/30_gold.jl rakic H             # GPU: same rod with the 6-pole Rakic model (vs MEEP)
#   julia --project=. scripts/30_gold.jl perf                # GPU vs CPU throughput (Mcell-updates/s)
#   julia --project=. scripts/30_gold.jl pillar              # GPU: periodic Au nanopillar unit cell, t(w) at 800 nm
#   julia --project=. scripts/30_gold.jl report              # CPU: tables + plots from the CSVs
# Outputs in results/gold/.  Run every GPU stage under the shared lock + memory guard.
ENV["GKSwstype"] = "100"
using MetaFD, KernelAbstractions, Printf, DelimitedFiles, Statistics
include(joinpath(@__DIR__, "..", "src", "gold.jl"))
include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))
const OUT = joinpath(@__DIR__, "..", "results", "gold"); mkpath(OUT)
const MEEPDIR = joinpath(@__DIR__, "..", "meep")
stage = isempty(ARGS) ? "fit" : ARGS[1]
const USE_GPU = stage in ("conv", "rakic", "perf", "pillar") && get(ENV, "METAFD_CPU", "0") != "1"
if USE_GPU
    using CUDA
end
gpu() = USE_GPU ? Base.invokelatest(() -> CUDA.CUDABackend()) : KernelAbstractions.CPU()

const A_ROD = 0.025
const HOSTS = [1.0, 1.33, 1.46]
const MODES = [:staircase, :volume, :series, :kottke]
const LAMS = collect(0.40:0.0025:0.90)

"""
Au rod (radius r) in host(s) `nhs`, interface law per batch member (`modes`, same length as nhs).
Domain: flux box half-size r + box, gap `pad` to the CPML of thickness `pml` (all um).
"""
function rodcase(be, T, h, r, nhs, modes; metal = gold_drude_cp(), scheme = :compact4, box = 0.015, pad = 0.05,
                 pml = 0.1, Tdec = 25.0, λs = LAMS)
    nbx = round(Int, (r + box) / h); npml = round(Int, pml / h); half = nbx + round(Int, pad / h) + npml
    nx = 2half + 1; xc = half * h
    ins(x, y) = hypot(x - xc, y - xc) <= r
    nr(x, y) = abs(hypot(x - xc, y - xc) - r) < 0.75h
    WX = zeros(nx, nx, length(nhs)); WY = similar(WX); NX = zeros(size(WX)); NY = zeros(size(WX)); EI = similar(WX)
    sx = staircase_fill(ins, nx, nx, h; offx = 0.5); sy = staircase_fill(ins, nx, nx, h; offy = 0.5)
    vx, n1, _ = subpixel(ins, nx, nx, h; offx = 0.5, near = nr); vy, _, n2 = subpixel(ins, nx, nx, h; offy = 0.5, near = nr)
    for (k, (nh, m)) in enumerate(zip(nhs, modes))
        EI[:, :, k] .= nh^2
        if m === :staircase
            WX[:, :, k] .= sx; WY[:, :, k] .= sy
        else
            WX[:, :, k] .= vx; WY[:, :, k] .= vy
            m === :series && (NX[:, :, k] .= 0 .< vx .< 1; NY[:, :, k] .= 0 .< vy .< 1)
            m === :kottke && (NX[:, :, k] .= n1; NY[:, :, k] .= n2)
        end
    end
    st = FDTD2DTE(be, T, h, EI, copy(EI), WX, WY, metal, Float64.(nhs) .^ 2; nnx = NX, nny = NY, scheme = scheme,
                  npml = npml, x0 = xc, Lmax = (half + 1) * h)
    fb = FluxBox(st, half + 1 - nbx, half + 1 + nbx, half + 1 - nbx, half + 1 + nbx, 2π ./ λs;
                 stride = max(1, floor(Int, 0.01 / st.dt)))
    t = @elapsed (res = run_scatter!(st, fb; T_end = st.t0 + Tdec))
    nsteps = round(Int, st.t / st.dt)
    (st = st, σs = res[1], σa = res[2], σe = res[3], time = t, nsteps = nsteps,
     mcups = st.nx * st.ny * st.nb * nsteps / t / 1e6)
end

function write_case(file, r, labels, nhs, λs, res)
    open(file, "w") do io
        println(io, "label,nh,lambda,Qext,Qabs,Qsca")
        for k in eachindex(nhs), (n, λ) in enumerate(λs)
            @printf(io, "%s,%.3f,%.5f,%.8f,%.8f,%.8f\n", labels[k], nhs[k], λ, res.σe[n, k] / 2r, res.σa[n, k] / 2r,
                    res.σs[n, k] / 2r)
        end
    end
end

# ============================================================================ stages
if stage == "fit"
    using Plots
    lg = open(joinpath(OUT, "fit.txt"), "w"); say(a...) = (s = string(a...); println(s); println(lg, s); flush(lg))
    R = rakic_au()
    p, rms, mx = fit_drude_cp(R)
    m = dcp_material(p)
    say("== Au: eps_inf + Drude + 2 critical points, least squares on complex eps over 400-1600 nm ==")
    say("   reference: Rakic et al. 1998 Lorentz-Drude (MEEP materials.Au; 1 Drude + 5 Lorentz, eps_inf = 1)")
    say("   residual (eps_fit - eps_ref)/|eps_ref|, 241 points uniform in photon energy, log-parametrised LM")
    say(@sprintf("   rms relative error %.4f %%   max relative error %.4f %%", 100rms, 100mx))
    names = ["eps_inf", "wD", "gammaD", "A1", "phi1", "Omega1", "Gamma1", "A2", "phi2", "Omega2", "Gamma2"]
    say("   parameters (normalised: w = 2 pi/lambda[um]; multiply w by 0.19733 for eV):")
    for (nm, v) in zip(names, p)
        say(@sprintf("     %-7s = %.10g%s", nm, v, nm in ("wD", "gammaD", "Omega1", "Gamma1", "Omega2", "Gamma2") ?
                     @sprintf("   (%.5f eV)", v / EV2W) : ""))
    end
    say("   GOLD_DCP_PARAMS = [", join((@sprintf("%.12g", v) for v in p), ", "), "]")
    say(@sprintf("   passivity: min_w Im eps(w) over 1e-3..1e3 = %.4g (> 0)", min_im_eps(m)))
    say("   Pole2 form (P'' + b1 P' + b0 P = a0 E + a1 E'):")
    for (k, pl) in enumerate(m.poles)
        say(@sprintf("     pole %d: a0 = %.6g  a1 = %.6g  b0 = %.6g  b1 = %.6g", k, pl.a0, pl.a1, pl.b0, pl.b1))
    end
    say("\n   lambda(nm)   eps Rakic              eps fit                 rel.err   eps MEEP-JC fit")
    for λ in (0.40, 0.45, 0.50, 0.55, 0.60, 0.70, 0.80, 1.00, 1.30, 1.60)
        e_r = epsilon_lambda(R, λ); e_f = epsilon_lambda(m, λ); e_j = epsilon_lambda(meep_au_jc_visible(), λ)
        say(@sprintf("   %6.0f  %8.3f%+8.3fi   %8.3f%+8.3fi   %7.4f   %8.3f%+8.3fi", 1000λ, real(e_r), imag(e_r), real(e_f),
                     imag(e_f), abs(e_f - e_r) / abs(e_r), real(e_j), imag(e_j)))
    end
    say("\n   Johnson & Christy 1972 points vs models (relative |eps - eps_JC|/|eps_JC|):")
    for (λ, ej) in jc_lambda_eps()
        say(@sprintf("   %6.1f nm  JC %8.3f%+7.3fi   Rakic %.3f   fit %.3f   MEEP-JC %.3f", 1000λ, real(ej), imag(ej),
                     abs(epsilon_lambda(R, λ) - ej) / abs(ej), abs(epsilon_lambda(m, λ) - ej) / abs(ej),
                     abs(epsilon_lambda(meep_au_jc_visible(), λ) - ej) / abs(ej)))
    end
    close(lg)
    # plot
    λs = collect(range(0.35, 1.7; length = 400))
    E(mm) = [epsilon_lambda(mm, λ) for λ in λs]
    er, ef, ej = E(R), E(m), E(meep_au_jc_visible())
    jc = jc_lambda_eps()
    p1 = plot(1000λs, real.(er), lw = 2, label = "Rakic LD (reference)", xlabel = "λ (nm)", ylabel = "Re ε", legend = :bottomleft)
    plot!(p1, 1000λs, real.(ef), lw = 2, ls = :dash, label = "Drude + 2CP fit")
    plot!(p1, 1000λs, real.(ej), lw = 1, ls = :dot, label = "MEEP J&C fit (0.4-0.8 µm)")
    scatter!(p1, [1000a for (a, _) in jc], [real(b) for (_, b) in jc], label = "J&C 1972", ms = 3)
    vspan!(p1, [400, 1600], alpha = 0.06, label = "fit range")
    p2 = plot(1000λs, imag.(er), lw = 2, label = "Rakic", xlabel = "λ (nm)", ylabel = "Im ε", legend = :topleft)
    plot!(p2, 1000λs, imag.(ef), lw = 2, ls = :dash, label = "fit"); plot!(p2, 1000λs, imag.(ej), ls = :dot, label = "MEEP J&C fit")
    scatter!(p2, [1000a for (a, _) in jc], [imag(b) for (_, b) in jc], label = "J&C", ms = 3)
    p3 = plot(1000λs, abs.(ef .- er) ./ abs.(er) .* 100, lw = 2, xlabel = "λ (nm)", ylabel = "|Δε|/|ε| (%)",
              label = "fit vs Rakic", ylim = (0, 5))
    vspan!(p3, [400, 1600], alpha = 0.06, label = "fit range")
    savefig(plot(p1, p2, p3, layout = (1, 3), size = (1500, 420), margin = 5Plots.mm), joinpath(OUT, "au_fit.png"))
    # analytic Mie spectra with the fitted eps
    open(joinpath(OUT, "mie_fit.csv"), "w") do io
        println(io, "r,nh,lambda,Qext,Qabs,Qsca")
        for r in (0.02, 0.025, 0.05), nh in HOSTS, λ in LAMS
            Qe, Qs, Qa = mie_cylinder_te(epsilon_lambda(m, λ), nh, r, λ)
            @printf(io, "%.3f,%.3f,%.5f,%.8f,%.8f,%.8f\n", r, nh, λ, Qe, Qa, Qs)
        end
    end
    open(joinpath(OUT, "mie_rakic.csv"), "w") do io
        println(io, "r,nh,lambda,Qext,Qabs,Qsca")
        for r in (0.025,), nh in HOSTS, λ in LAMS
            Qe, Qs, Qa = mie_cylinder_te(epsilon_lambda(R, λ), nh, r, λ)
            @printf(io, "%.3f,%.3f,%.5f,%.8f,%.8f,%.8f\n", r, nh, λ, Qe, Qa, Qs)
        end
    end
    println("wrote fit.txt, au_fit.png, mie_fit.csv, mie_rakic.csv")

elseif stage == "conv"
    # conv H1,H2,.. SCHEME1,SCHEME2,.. [modes]
    be = gpu()
    for hnm in parse.(Float64, split(ARGS[2], ",")), scheme in Symbol.(split(ARGS[3], ","))
        h = hnm / 1000
        nhs = repeat(HOSTS, inner = length(MODES)); modes = repeat(MODES, outer = length(HOSTS))
        if length(ARGS) >= 4               # restrict modes (e.g. for the finest grid)
            ms = Symbol.(split(ARGS[4], ",")); keep = [m in ms for m in modes]; nhs = nhs[keep]; modes = modes[keep]
        end
        res = rodcase(be, Float32, h, A_ROD, nhs, modes; scheme = scheme)
        tag = @sprintf("conv_h%.2f_%s", 1000h, scheme)
        write_case(joinpath(OUT, tag * ".csv"), A_ROD, string.(modes), nhs, LAMS, res)
        open(joinpath(OUT, tag * ".log"), "w") do io
            s = @sprintf("%s: nx=ny=%d nb=%d dt=%.5g steps=%d  GPU %.1f s  %.1f Mcell-updates/s (incl. DFT monitors)",
                         tag, res.st.nx, res.st.nb, res.st.dt, res.nsteps, res.time, res.mcups)
            println(s); println(io, s)
        end
        res = nothing; GC.gc()
    end

elseif stage == "rakic"
    h = parse(Float64, ARGS[2]) / 1000
    be = gpu()
    res = rodcase(be, Float32, h, A_ROD, HOSTS, fill(:staircase, 3); metal = rakic_au(), scheme = :compact4)
    tag = @sprintf("rakic_h%.2f", 1000h)
    write_case(joinpath(OUT, tag * ".csv"), A_ROD, fill("rakic", 3), HOSTS, LAMS, res)
    @printf("%s: %d steps, %.1f s, %.1f Mcell-updates/s\n", tag, res.nsteps, res.time, res.mcups)

elseif stage == "perf"
    lg = open(joinpath(OUT, "perf.txt"), "w"); say(a...) = (s = string(a...); println(s); println(lg, s); flush(lg))
    say("== throughput: r = 25 nm rod, h = 2 nm (nx = ny = 171), 3 hosts batched, 3 Au poles, Float32 ==")
    say("   (cell update = one Hz + Ex + Ey update incl. CPML, ADEs at metal nodes; DFT monitors excluded)")
    gb = gpu()
    for (label, be) in (("GPU (CUDA, GB10)", gb), ("CPU (KA, 2 threads)", KernelAbstractions.CPU()))
        for scheme in (:yee2, :compact4)
            r = rodcase(be, Float32, 0.002, A_ROD, HOSTS, fill(:staircase, 3); scheme = scheme, Tdec = 0.0)
            st = r.st
            nst = label[1] == 'G' ? 4000 : 400
            for _ in 1:20; te_step!(st); end; te_sync(st)
            t = @elapsed (for _ in 1:nst; te_step!(st); end; te_sync(st))
            say(@sprintf("   %-20s %-9s %d steps  %.3f s  %.2f ms/step  %.1f Mcell-updates/s", label, scheme, nst, t,
                         1000t / nst, st.nx * st.ny * st.nb * nst / t / 1e6))
        end
    end
    close(lg)

elseif stage == "pillar"
    # Periodic (x) Au nanopillar unit cell in a uniform host, TE: E || x across the pillar width,
    # plane wave along +y; zeroth-order transmission t = <Ex_tot>_x / Ex_inc on a line behind the cell.
    be = gpu(); h = parse(Float64, get(ENV, "PILLAR_H", "2")) / 1000; P = 0.3; Hp = 0.05; nh = 1.46; λ0 = 0.8
    ws = [collect(0.02:0.02:0.28); P]           # last member: continuous film (validated vs Airy/TMM)
    nx = round(Int, P / h); npml = 50; ny = 2npml + round(Int, 0.6 / h); y0 = (npml + round(Int, 0.15 / h)) * h
    nb = length(ws)
    WX = zeros(nx, ny, nb); WY = similar(WX); EI = fill(nh^2, nx, ny, nb)
    for (k, w) in enumerate(ws)
        # half-open intervals: exactly w/h (x) and Hp/h (y) staircase nodes for both Ex and Ey
        ins(x, y) = P / 2 - w / 2 - 1e-9 <= x < P / 2 + w / 2 - 1e-9 && y0 - 1e-9 <= y < y0 + Hp - 1e-9
        WX[:, :, k] .= staircase_fill(ins, nx, ny, h; offx = 0.5); WY[:, :, k] .= staircase_fill(ins, nx, ny, h; offy = 0.5)
    end
    st = FDTD2DTE(be, Float32, h, EI, copy(EI), WX, WY, gold_drude_cp(), fill(nh^2, nb); scheme = :compact4, npml = npml,
                  periodic_x = true, incdir = 2, x0 = y0, Lmax = ny * h)
    jm = round(Int, (y0 + Hp + 0.2) / h) + 1          # Ex line (y = (jm-1) h)
    ω = 2π / λ0; ReE = zeros(nb); ImE = zeros(nb)
    nsteps = ceil(Int, (st.t0 + 30) / st.dt)
    t = @elapsed for n in 1:nsteps
        te_step!(st)
        if n % 4 == 0
            v = vec(mean(Array(view(st.Ex, :, jm, :)); dims = 1))
            ReE .+= v .* cos(ω * st.t); ImE .+= v .* sin(ω * st.t)
        end
    end
    ym = (jm - 1) * h
    G = pulse_spectrum(st, [ω])[1] * cis(ω * nh * (ym - y0)) / (4st.dt)
    tco = (ReE .+ im .* ImE) ./ G .+ 1
    open(joinpath(OUT, "pillar_800nm.csv"), "w") do io
        println(io, "w,H,abs_t,phase_t")
        for (w, tc) in zip(ws, tco); @printf(io, "%.3f,%.3f,%.6f,%.6f\n", w, Hp, abs(tc), angle(tc)); end
    end
    @printf("pillar library: %d widths, h = %g nm, %d steps, %.1f s\n", nb, 1000h, nsteps, t)
    n2 = sqrt(epsilon_lambda(gold_drude_cp(), λ0)); k0 = 2π / λ0; rr = (nh - n2) / (nh + n2); δ = k0 * n2 * Hp
    tf = (1 - rr^2) * cis(δ) / (1 - rr^2 * cis(2δ)) * cis(-k0 * nh * Hp)
    @printf("   film check (w = P): FDTD t = %.5f%+.5fi   Airy t = %.5f%+.5fi   |dt| = %.2e\n", real(tco[end]), imag(tco[end]),
            real(tf), imag(tf), abs(tco[end] - tf))
    for (w, tc) in zip(ws, tco); @printf("   w = %3.0f nm  |t| = %.4f  arg t = %+.4f rad\n", 1000w, abs(tc), angle(tc)); end

elseif stage == "report"
    using Plots
    lg = open(joinpath(OUT, "summary.txt"), "w"); say(a...) = (s = string(a...); println(s); println(lg, s); flush(lg))
    rd(f) = (d = readdlm(f, ',', Any; header = true)[1]; d)
    # analytic Mie (same fitted eps) for r = 25 nm
    mie = rd(joinpath(OUT, "mie_fit.csv"))
    mieq(nh, col; r = A_ROD, tab = mie) = Float64[tab[i, col] for i in 1:size(tab, 1) if isapprox(tab[i, 1], r) && isapprox(tab[i, 2], nh)]
    Mie = Dict(nh => (ext = mieq(nh, 4), abs = mieq(nh, 5), sca = mieq(nh, 6)) for nh in HOSTS)
    say("== Au nanorod r = 25 nm, TE (E perpendicular to axis), analytic Mie (B&H case II) with the fitted Drude+2CP eps ==")
    for nh in HOSTS
        pe = peak_of(LAMS, Mie[nh].ext); pa = peak_of(LAMS, Mie[nh].abs)
        say(@sprintf("   host n = %.2f: Mie Qext peak %.2f nm / %.4f   Qabs peak %.2f nm / %.4f   (Qext at 400 nm %.4f)", nh,
                     1000pe[1], pe[2], 1000pa[1], pa[2], Mie[nh].ext[1]))
    end
    files = filter(f -> startswith(f, "conv_h") && endswith(f, ".csv"), readdir(OUT))
    rows = []
    for f in files
        m = match(r"conv_h([0-9.]+)_(\w+)\.csv", f); hnm = parse(Float64, m[1]); sch = m[2]
        d = rd(joinpath(OUT, f))
        for lab in unique(d[:, 1]), nh in HOSTS
            idx = [i for i in 1:size(d, 1) if d[i, 1] == lab && isapprox(d[i, 2], nh)]
            isempty(idx) && continue
            qe = Float64.(d[idx, 4]); qa = Float64.(d[idx, 5]); qs = Float64.(d[idx, 6])
            M = Mie[nh]
            ee = maximum(abs.(qe .- M.ext)) / maximum(M.ext); ea = maximum(abs.(qa .- M.abs)) / maximum(M.abs)
            es = maximum(abs.(qs .- M.sca)) / maximum(M.sca)
            pe = peak_of(LAMS, qe); pa = peak_of(LAMS, qa)
            push!(rows, (h = hnm, sch = sch, mode = lab, nh = nh, ee = ee, ea = ea, es = es, pe = pe, pa = pa, qe = qe, qa = qa, qs = qs))
        end
    end
    sort!(rows, by = r -> (r.sch, r.mode, r.nh, -r.h))
    say("\n== FDTD (scattered-field TE_z, CPML, Float32) vs Mie: relative L_inf errors over 400-900 nm (normalised by the Mie max)")
    say("   and peak wavelength / value errors (n = 1.33, 1.46 only; vacuum has no LSP peak above 350 nm)")
    say("   scheme    law        host   h(nm)  err Qext  err Qabs  err Qsca   dλ_ext(nm)  dQext_pk   dλ_abs(nm)  dQabs_pk")
    for r in rows
        M = Mie[r.nh]; pe0 = peak_of(LAMS, M.ext); pa0 = peak_of(LAMS, M.abs)
        pk = r.nh > 1 ? @sprintf("   %+7.2f   %+8.4f   %+7.2f   %+8.4f", 1000(r.pe[1] - pe0[1]), r.pe[2] / pe0[2] - 1,
                                 1000(r.pa[1] - pa0[1]), r.pa[2] / pa0[2] - 1) : ""
        say(@sprintf("   %-9s %-10s %.2f  %5.2f   %7.4f   %7.4f   %7.4f", r.sch, r.mode, r.nh, r.h, r.ee, r.ea, r.es), pk)
    end
    # observed orders (staircase/series etc.) from the finest pair
    say("\n   observed convergence order of err Qext between successive grids (log2 ratio):")
    for sch in unique(r.sch for r in rows), mode in unique(r.mode for r in rows), nh in HOSTS
        rr = sort([r for r in rows if r.sch == sch && r.mode == mode && r.nh == nh], by = r -> -r.h)
        length(rr) < 2 && continue
        say(@sprintf("   %-9s %-10s n=%.2f  ", sch, mode, nh), join((@sprintf("%g->%g: %.2f", rr[i].h, rr[i+1].h,
            log2(rr[i].ee / rr[i+1].ee)) for i in 1:length(rr)-1), "   "))
    end
    for f in filter(f -> startswith(f, "conv_h") && endswith(f, ".log"), readdir(OUT))
        say("   ", strip(read(joinpath(OUT, f), String)))
    end
    # ---- plots: spectra at the finest grid, compact4
    hs = sort(unique(r.h for r in rows))
    if !isempty(rows)
        hf = hs[1]
        ps = []
        for nh in HOSTS
            p = plot(1000LAMS, Mie[nh].ext, lw = 3, c = :black, label = "Mie Qext", title = @sprintf("n_host = %.2f, h = %g nm", nh, hf),
                     xlabel = "λ (nm)", ylabel = "Q")
            plot!(p, 1000LAMS, Mie[nh].abs, lw = 3, c = :gray, label = "Mie Qabs")
            for mode in ("staircase", "kottke", "volume"), r in rows
                (r.h == hf && r.sch == "compact4" && r.mode == mode && r.nh == nh) || continue
                plot!(p, 1000LAMS, r.qe, lw = 1.5, ls = :dash, label = "FDTD $(mode) Qext")
                mode == "staircase" && plot!(p, 1000LAMS, r.qa, lw = 1.5, ls = :dot, label = "FDTD staircase Qabs")
            end
            ylims!(p, (0, 1.3maximum(Mie[nh].ext))); push!(ps, p)
        end
        savefig(plot(ps..., layout = (1, 3), size = (1650, 450), margin = 5Plots.mm), joinpath(OUT, "spectra_vs_mie.png"))
        # convergence plot
        p = plot(xscale = :log10, yscale = :log10, xlabel = "h (nm)", ylabel = "L∞ rel. error Qext", legend = :outerright,
                 title = "Au rod r = 25 nm, n = 1.33")
        for sch in ("yee2", "compact4"), mode in string.(MODES)
            rr = sort([r for r in rows if r.sch == sch && r.mode == mode && r.nh == 1.33], by = r -> r.h)
            isempty(rr) && continue
            col = Dict("staircase" => 1, "volume" => 2, "series" => 3, "kottke" => 4)[mode]
            plot!(p, [r.h for r in rr], [r.ee for r in rr], m = sch == "yee2" ? :circle : :utriangle, c = col,
                  ls = sch == "yee2" ? :dash : :solid, label = "$sch $mode")
        end
        plot!(p, [0.5, 4], 0.02 .* [0.5, 4] ./ 4, c = :black, ls = :dot, label = "O(h)")
        savefig(plot(p, size = (900, 500), margin = 5Plots.mm), joinpath(OUT, "convergence.png"))
    end
    # ---- MEEP comparison (MEEP Au = Rakic LD; compare to Mie with Rakic eps and to MetaFD with the Rakic model)
    mf = filter(f -> startswith(f, "meep_res") && endswith(f, ".csv"), readdir(OUT))
    if !isempty(mf)
        mr = rd(joinpath(OUT, "mie_rakic.csv"))
        say("\n== MEEP 1.36 (mp.materials.Au = Rakic LD, serial) vs Mie with the Rakic eps, r = 25 nm ==")
        say("   res  host   err Qext  err Qabs   peak λ_ext (MEEP / Mie)  Qext_pk (MEEP / Mie)")
        pm = plot(xlabel = "λ (nm)", ylabel = "Qext", title = "r = 25 nm: Mie(Rakic) vs MEEP vs MetaFD(Rakic)", legend = :topright)
        for f in sort(mf, by = f -> (parse(Int, match(r"res(\d+)", f)[1]), f))
            m = match(r"meep_res(\d+)_nh([0-9.]+)\.csv", f); res = parse(Int, m[1]); nh = parse(Float64, m[2])
            d = Float64.(rd(joinpath(OUT, f)))
            λm = d[:, 1]; ie = [argmin(abs.(LAMS .- l)) for l in λm]
            Me = mieq(nh, 4; tab = mr)[ie]; Ma = mieq(nh, 5; tab = mr)[ie]
            ee = maximum(abs.(d[:, 2] .- Me)) / maximum(Me); ea = maximum(abs.(d[:, 3] .- Ma)) / maximum(Ma)
            p1 = peak_of(λm, d[:, 2]); p0 = peak_of(λm, Me)
            say(@sprintf("   %4d  %.2f   %7.4f   %7.4f   %7.2f / %7.2f nm      %.4f / %.4f", res, nh, ee, ea, 1000p1[1], 1000p0[1], p1[2], p0[2]))
            res == 1000 && plot!(pm, 1000λm, d[:, 2], lw = 1.5, ls = :dash, label = @sprintf("MEEP res1000 n=%.2f", nh))
            res == 1000 && plot!(pm, 1000λm, Me, lw = 2.5, c = :black, alpha = 0.5, label = @sprintf("Mie(Rakic) n=%.2f", nh))
        end
        for f in filter(f -> startswith(f, "rakic_h") && endswith(f, ".csv"), readdir(OUT))
            d = rd(joinpath(OUT, f)); hnm = parse(Float64, match(r"rakic_h([0-9]+\.[0-9]+)", f)[1])
            say(@sprintf("   MetaFD compact4 staircase with the 6-pole Rakic model, h = %g nm:", hnm))
            for nh in HOSTS
                idx = [i for i in 1:size(d, 1) if isapprox(d[i, 2], nh)]
                qe = Float64.(d[idx, 4]); qa = Float64.(d[idx, 5]); Me = mieq(nh, 4; tab = mr); Ma = mieq(nh, 5; tab = mr)
                p1 = peak_of(LAMS, qe); p0 = peak_of(LAMS, Me)
                say(@sprintf("         %.2f   %7.4f   %7.4f   %7.2f / %7.2f nm      %.4f / %.4f", nh,
                             maximum(abs.(qe .- Me)) / maximum(Me), maximum(abs.(qa .- Ma)) / maximum(Ma), 1000p1[1], 1000p0[1], p1[2], p0[2]))
                plot!(pm, 1000LAMS, qe, lw = 1, label = @sprintf("MetaFD(Rakic) h=%g n=%.2f", hnm, nh))
                mfile = joinpath(OUT, @sprintf("meep_res%d_nh%s.csv", round(Int, 1000 / hnm), nh == 1 ? "1.0" : string(nh)))
                if isfile(mfile)
                    dm = Float64.(rd(mfile)); ie = [argmin(abs.(LAMS .- l)) for l in dm[:, 1]]
                    say(@sprintf("           direct MetaFD vs MEEP (same grid %g nm): max|dQext|/max = %.4f  max|dQabs|/max = %.4f",
                                 hnm, maximum(abs.(qe[ie] .- dm[:, 2])) / maximum(dm[:, 2]), maximum(abs.(qa[ie] .- dm[:, 3])) / maximum(dm[:, 3])))
                end
            end
        end
        savefig(plot(pm, size = (1000, 550), margin = 5Plots.mm), joinpath(OUT, "meep_vs_mie.png"))
        isfile(joinpath(OUT, "meep_runs.log")) && say("   MEEP timings:\n", read(joinpath(OUT, "meep_runs.log"), String))
    end
    isfile(joinpath(OUT, "perf.txt")) && say("\n", read(joinpath(OUT, "perf.txt"), String))
    isfile(joinpath(OUT, "pillar_800nm.csv")) && say("\n== Au nanopillar library (800 nm, TE, periodic 300 nm, H = 50 nm, n = 1.46)\n",
                                                    read(joinpath(OUT, "pillar_800nm.csv"), String))
    close(lg)
end
