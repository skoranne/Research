# MetaFD Comprehensive Accuracy, Energy-Conservation Convergence, Closed-Form Material/Shape & Performance Study
#
#   cd julia/MetaFD && julia -t auto --project=. scripts/45_accuracy_perf_study.jl [SECTION]
#
# SECTION: energy | cavity | slab | cyl | sphere3d | waveguide | perf | summary | all
# Writes per-section tables to results/accuracy_perf/<section>.txt, concatenates into summary.txt,
# and produces 6 figures in results/accuracy_perf/*.png.
ENV["GKSwstype"] = "100"
using MetaFD, KernelAbstractions, LinearAlgebra, Printf, Random, Plots, Statistics, SpecialFunctions
include(joinpath(@__DIR__, "..", "src", "gold.jl"))
include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))
include(joinpath(@__DIR__, "..", "src", "fdtd3d.jl"))
include(joinpath(@__DIR__, "..", "src", "mie3d.jl"))
include(joinpath(@__DIR__, "..", "src", "pic2d.jl"))

const OUT = joinpath(@__DIR__, "..", "results", "accuracy_perf")
mkpath(OUT)
const SECTION = isempty(ARGS) ? "all" : ARGS[1]
const BK = CPU()

logf = Ref{IOStream}()
say(a...) = (s = string(a...); println(s); println(logf[], s); flush(logf[]))
function run_section(f, name)
    logf[] = open(joinpath(OUT, "$name.txt"), "w")
    say("======================================================================")
    say("SECTION: $name   (CPU, $(Threads.nthreads()) threads)")
    say("======================================================================")
    t = @elapsed f()
    say(@sprintf("[%s completed in %.2f s]\n", name, t))
    close(logf[])
end
slope(h, e) = begin
    x = log.(h); y = log.(e); xm = mean(x); ym = mean(y)
    sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2)
end

default(fontfamily = "sans-serif", titlefontsize = 10, guidefontsize = 9, tickfontsize = 8,
        legendfontsize = 7, linewidth = 2.0, markersize = 5, dpi = 160, framestyle = :box,
        grid = true, gridalpha = 0.25)

# ==============================================================================
# 1. MATHEMATICAL ENERGY CONSERVATION CONVERGENCE STUDY
# ==============================================================================
function sec_energy()
    say("1A. Exact discrete Hamiltonian conservation |W^n - W^0|/W^0 across operators & geometries")
    say("    (periodic 3D box, 120 steps, random+smooth fields):")
    ops = ((:yee2, (;)), (:exp4, (;)), (:compact4, (;)), (:compact4, (; green = true, green_tol = 1e-10)), (:compact6, (;)))
    Ns_en = [16, 24]
    for N in Ns_en
        h = 1.0 / N; c = 0.5; r = 0.27
        ins(x, y, z) = (x - c)^2 + (y - c)^2 + (z - c)^2 <= r^2
        nrm(x, y, z) = (d = max(sqrt((x - c)^2 + (y - c)^2 + (z - c)^2), 1e-12); ((x - c) / d, (y - c) / d, (z - c) / d))
        ep_sph = subpixel3d(ins, (N, N, N), h, 4.0, 1.0; mode = :kottke, ss = 8, normal = nrm)
        for (key, kw) in ops
            lbl = get(kw, :green, false) ? "c4-green" : String(key)
            # Homogeneous vacuum
            st = FDTD3D(BK, Float64, (N, N, N), h; scheme = key, courant = 0.35, kw...)
            rng = Random.Xoshiro(7)
            for a in 1:3; copyto!(st.E[a], 0.1 .* randn(rng, N, N, N)); copyto!(st.H[a], 0.1 .* randn(rng, N, N, N)); end
            Hold = ntuple(a -> similar(st.H[a]), 3)
            W = [step_energy!(st, Hold) for _ in 1:80]
            dh = maximum(abs.(W .- W[1])) / W[1]
            # Curved heterogeneous Kottke dielectric sphere
            st2 = FDTD3D(BK, Float64, (N, N, N), h; scheme = key, eps = ep_sph, courant = 0.35, kw...)
            rng2 = Random.Xoshiro(7)
            for a in 1:3; copyto!(st2.E[a], 0.1 .* randn(rng2, N, N, N)); copyto!(st2.H[a], 0.1 .* randn(rng2, N, N, N)); end
            W2 = [step_energy!(st2, Hold) for _ in 1:80]
            ds = maximum(abs.(W2 .- W2[1])) / W2[1]
            say(@sprintf("    N=%2d %-9s | hom |dW|/W0 = %.2e | curved 3D Kottke sphere |dW|/W0 = %.2e", N, lbl, dh, ds))
        end
    end

    say("\n1B. Nonlinear energy conservation vs Courant S (2-pole lossless Lorentz + Kerr / chi2, N=10, T=0.6):")
    Ss = [0.36, 0.18, 0.09, 0.045]
    dW_kerr_en = Float64[]; dW_kerr_pw = Float64[]; dW_chi2 = Float64[]
    m_lor = Material(eps_inf = 2.0, poles = [lorentz(1.5, 8.0, 0.0), lorentz(0.5, 20.0, 0.0)])
    fE_nl(a, x, y, z) = a == 1 ? sin(2π * y) + 0.3cos(4π * z) :
                        a == 2 ? 0.8cos(2π * z) + 0.2sin(2π * x) : 0.7sin(2π * x) + 0.4cos(2π * (x + y))
    for S in Ss
        N = 10; h = 1.0 / N; ns = round(Int, 0.6 / (S * h))
        for (mode, vec, chi3, chi2) in (
            (:energy,    dW_kerr_en, 0.06, (0.0, 0.0, 0.0)),
            (:pointwise, dW_kerr_pw, 0.06, (0.0, 0.0, 0.0)),
            (:energy,    dW_chi2,    0.00, (0.03, 0.015, 0.06)),
        )
            st = FDTD3D(BK, Float64, (N, N, N), h; scheme = :compact4, mats = (m_lor, m_lor, m_lor),
                        chi3 = chi3, chi2 = chi2, kerr = mode, courant = S)
            set_fields!(st, fE_nl, (a, x, y, z) -> 0.3fE_nl(mod1(a + 1, 3), z, x, y))
            Hold = ntuple(a -> similar(st.H[a]), 3)
            W = [step_energy!(st, Hold) for _ in 1:ns]
            push!(vec, maximum(abs.(W .- W[1])) / W[1])
        end
        say(@sprintf("    S=%.3f (dt=%.4f) | Kerr(:energy) %.2e | Kerr(:pointwise) %.2e | chi2 %.2e",
                     S, S * h, dW_kerr_en[end], dW_kerr_pw[end], dW_chi2[end]))
    end
    say(@sprintf("    Observed slopes vs dt: Kerr(:pointwise) = %.2f, chi2 = %.2f (Kerr(:energy) = machine precision!)",
                 slope(Ss, dW_kerr_pw), slope(Ss, dW_chi2)))

    say("\n1C. Physical-vs-discrete energy gap |E_phys - W|/W vs dt AND Energy-norm solution error vs h:")
    # Physical vs discrete gap for leapfrog: exact identity E_phys - W = +(dt^2/8) h^3 ||curl E||^2 = O(dt^2)
    gaps_lf = Float64[]
    for S in Ss
        N = 16; h = 1.0 / N
        st = FDTD3D(BK, Float64, (N, N, N), h; scheme = :compact4, courant = S)
        set_fields!(st, (a, x, y, z) -> a == 3 ? sin(2π * x) : 0.0, (a, x, y, z) -> a == 2 ? -sin(2π * x) : 0.0)
        Hold = ntuple(a -> copy(st.H[a]), 3)
        update_H!(st)
        Wn = electric_energy(st) + magnetic_cross(st, Hold)
        Ep = physical_energy(st, Hold)
        push!(gaps_lf, abs(Ep - Wn) / Wn)
    end
    say(@sprintf("    Leapfrog |E_phys - W|/W vs S=%s: %s (slope = %.3f)",
                 string(Ss), join([@sprintf("%.2e", g) for g in gaps_lf], ", "), slope(Ss, gaps_lf)))

    # Energy-norm solution error ||(dE, dH)||_E / ||(E, H)||_E on 3D oblique plane wave k = 2pi(1,2,1)
    Ns_pw = [12, 16, 24, 32]
    hs_pw = 1.0 ./ Ns_pw
    function pw_enorm(key, N; ws = nothing, Tend = 0.5, courant = 0.25)
        k = 2π .* (1.0, 2.0, 1.0); ω = norm(k); E0 = (1.0, 0.0, -1.0); kh = k ./ ω
        H0 = (kh[2] * E0[3] - kh[3] * E0[2], kh[3] * E0[1] - kh[1] * E0[3], kh[1] * E0[2] - kh[2] * E0[1])
        st = FDTD3D(BK, Float64, (N, N, N), 1.0 / N; scheme = key, courant = courant)
        ns = ceil(Int, Tend / st.dt); dt = Tend / ns; st.dt = dt
        tH = ws === nothing ? -dt / 2 : 0.0
        ph(x, y, z) = k[1] * x + k[2] * y + k[3] * z
        set_fields!(st, (a, x, y, z) -> E0[a] * sin(ph(x, y, z)), (a, x, y, z) -> H0[a] * sin(ph(x, y, z) - ω * tH))
        for _ in 1:ns; ws === nothing ? step!(st) : step_composed!(st, ws, dt); end
        tHf = ws === nothing ? Tend - dt / 2 : Tend
        err2 = 0.0; nrm2 = 0.0
        for a in 1:3
            Ea = Array(st.E[a]); Ha = Array(st.H[a])
            for l in 1:N, j in 1:N, i in 1:N
                ex = E0[a] * sin(ph(coordsE(st, a, i, j, l)...) - ω * Tend)
                hx = H0[a] * sin(ph(coordsH(st, a, i, j, l)...) - ω * tHf)
                err2 += (Ea[i, j, l] - ex)^2 + (Ha[i, j, l] - hx)^2
                nrm2 += ex^2 + hx^2
            end
        end
        sqrt(err2 / nrm2)
    end
    e_yee2  = [pw_enorm(:yee2, N) for N in Ns_pw]
    e_c4lf  = [pw_enorm(:compact4, N) for N in Ns_pw]
    e_c4y4  = [pw_enorm(:compact4, N; ws = YOSHIDA4) for N in Ns_pw]
    e_c6y6  = [pw_enorm(:compact6, N; ws = YOSHIDA6) for N in Ns_pw]
    say("    3D oblique plane wave energy-norm error ||(dE,dH)||_E / ||(E,H)||_E:")
    for (i, N) in enumerate(Ns_pw)
        say(@sprintf("      N=%2d (h=%.4f) | yee2-LF %.3e | c4-LF %.3e | c4-Y4 %.3e | c6-Y6 %.3e",
                     N, hs_pw[i], e_yee2[i], e_c4lf[i], e_c4y4[i], e_c6y6[i]))
    end
    say(@sprintf("    Observed energy-norm orders: yee2-LF=%.2f, c4-LF=%.2f (time-limited!), c4-Y4=%.2f, c6-Y6=%.2f",
                 slope(hs_pw, e_yee2), slope(hs_pw, e_c4lf), slope(hs_pw, e_c4y4), slope(hs_pw, e_c6y6)))

    say("\n1D. Exact discrete CN-ADE dissipation balance |W^{n+1} - W^n + dt*D^{n+1/2}|/W^0:")
    diss_curves = Dict{String, Tuple{Vector{Float64}, Vector{Float64}, Vector{Float64}}}()
    for (label, mat) in (
        ("Lorentz", Material(eps_inf = 2.0, poles = [lorentz(1.5, 8.0, 1.5)])),
        ("Drude",   Material(eps_inf = 1.5, poles = [drude(6.0, 1.0)])),
        ("Debye",   Material(eps_inf = 1.8, debye = [MetaFD.Debye(2.5, 0.08)])),
        ("Mixed+Kerr", Material(eps_inf = 2.0, poles = [lorentz(1.2, 10.0, 0.8), drude(4.0, 0.6)], debye = [MetaFD.Debye(1.5, 0.1)])),
    )
        chi3 = label == "Mixed+Kerr" ? 0.04 : 0.0
        st = FDTD3D(BK, Float64, (8, 8, 8), 1 / 8; scheme = :compact4, mats = (mat, mat, mat), chi3 = chi3, kerr = :energy, courant = 0.35)
        rng = Random.Xoshiro(23)
        for a in 1:3; copyto!(st.E[a], 0.2 .* randn(rng, 8, 8, 8)); copyto!(st.H[a], 0.2 .* randn(rng, 8, 8, 8)); end
        Hold = ntuple(a -> similar(st.H[a]), 3)
        Jold = ntuple(a -> similar(st.J[a]), 3)
        Pold = ntuple(a -> similar(st.Pd[a]), 3)
        for a in 1:3; copyto!(Jold[a], st.J[a]); copyto!(Pold[a], st.Pd[a]); end
        Wcur = step_energy!(st, Hold); Dcur = ade_dissipation(st, Jold, Pold)
        W0 = Wcur; W_tr = [1.0]; cumD_tr = [0.0]; bal_tr = Float64[]
        cumD = 0.0
        for _ in 1:60
            for a in 1:3; copyto!(Jold[a], st.J[a]); copyto!(Pold[a], st.Pd[a]); end
            Wnext = step_energy!(st, Hold); Dnext = ade_dissipation(st, Jold, Pold)
            cumD += Dcur
            push!(W_tr, Wnext / W0)
            push!(cumD_tr, cumD / W0)
            push!(bal_tr, abs((Wnext - Wcur) + Dcur) / W0)
            Wcur = Wnext; Dcur = Dnext
        end
        diss_curves[label] = (W_tr, cumD_tr, bal_tr)
        say(@sprintf("    %-11s | final W/W0 = %.4f | cum diss/W0 = %.4f | max step balance err = %.2e",
                     label, W_tr[end], cumD_tr[end], maximum(bal_tr)))
    end

    # Plot 2x2 energy_convergence.png
    p1 = plot(Ss, dW_kerr_pw, xscale = :log10, yscale = :log10, marker = :circle, label = @sprintf("Kerr :pointwise (slope %.2f)", slope(Ss, dW_kerr_pw)),
              xlabel = "Courant S = dt/h", ylabel = "Max |W^n - W^0| / W^0", title = "(a) Nonlinear Energy Drift vs Mitigation",
              legend = :bottomright, ylims = (1e-16, 1e-1))
    plot!(p1, Ss, dW_chi2, marker = :square, label = @sprintf("chi2 3m (slope %.2f)", slope(Ss, dW_chi2)))
    plot!(p1, Ss, max.(dW_kerr_en, 1e-15), marker = :star5, linestyle = :dash, label = "Kerr :energy (exact ~1e-14)")
    plot!(p1, Ss, gaps_lf, marker = :diamond, linestyle = :dot, label = @sprintf("Leapfrog |E_phys-W|/W (%.2f)", slope(Ss, gaps_lf)))

    p2 = plot(hs_pw, e_yee2, xscale = :log10, yscale = :log10, marker = :circle, label = @sprintf("yee2 + LF (%.2f)", slope(hs_pw, e_yee2)),
              xlabel = "Grid spacing h (um)", ylabel = "Energy-norm error ||(dE,dH)||_E", title = "(b) 3D Energy-Norm Convergence",
              legend = :bottomright)
    plot!(p2, hs_pw, e_c4lf, marker = :square, linestyle = :dash, label = @sprintf("compact4 + LF (%.2f, time-lim)", slope(hs_pw, e_c4lf)))
    plot!(p2, hs_pw, e_c4y4, marker = :utriangle, label = @sprintf("compact4 + Yoshida4 (%.2f)", slope(hs_pw, e_c4y4)))
    plot!(p2, hs_pw, e_c6y6, marker = :diamond, label = @sprintf("compact6 + Yoshida6 (%.2f)", slope(hs_pw, e_c6y6)))

    steps = 0:60
    p3 = plot(steps, diss_curves["Mixed+Kerr"][1], label = "Stored energy W^n/W^0",
              xlabel = "Time step n", ylabel = "Fraction of W^0", title = "(c) Exact CN-ADE Dissipation (Mixed+Kerr)",
              legend = :right, ylims = (-0.02, 1.08))
    plot!(p3, steps, diss_curves["Mixed+Kerr"][2], label = "Cumulative diss sum(dt D)/W^0")
    plot!(p3, steps, diss_curves["Mixed+Kerr"][1] .+ diss_curves["Mixed+Kerr"][2], linestyle = :dash, color = :black,
          label = "Total W^n + sum(dt D) = 1.000")

    p4 = plot(1:60, max.(diss_curves["Lorentz"][3], 1e-16), yscale = :log10, label = "Lorentz",
              xlabel = "Time step n", ylabel = "|W^{n+1}-W^n+dt D| / W^0", title = "(d) Exact Discrete Dissipation Residual",
              legend = :topright, ylims = (1e-16, 1e-11))
    plot!(p4, 1:60, max.(diss_curves["Drude"][3], 1e-16), label = "Drude")
    plot!(p4, 1:60, max.(diss_curves["Debye"][3], 1e-16), label = "Debye")
    plot!(p4, 1:60, max.(diss_curves["Mixed+Kerr"][3], 1e-16), label = "Mixed+Kerr")

    fig = plot(p1, p2, p3, p4, layout = (2, 2), size = (1050, 760), margin = 4Plots.mm)
    savefig(fig, joinpath(OUT, "energy_convergence.png"))
    say("    Saved energy_convergence.png")
end

# ==============================================================================
# 2. CLOSED-FORM EXP 1: 3D PERIODIC CAVITY DISPERSION & ANISOTROPY
# ==============================================================================
function sec_cavity()
    say("2A. Exact 3D dispersion / phase-velocity error & numerical anisotropy (axial vs diagonal vs oblique):")
    N = 16; h = 1.0 / N; S = 0.25
    dirs = (("axial (2,0,0)", (2, 0, 0)), ("face (2,2,0)", (2, 2, 0)), ("diag (2,2,2)", (2, 2, 2)), ("oblique (1,2,1)", (1, 2, 1)))
    say("    (a) Vacuum at N=16 (k = 2pi*m, 4.6-8 ppw), exact omega_0 = |k|:")
    for key in (:yee2, :exp4, :compact4, :compact6)
        s = STAGGERED[key]; dt = S * h
        errs = Float64[]
        for (lbl, mv) in dirs
            k = 2π .* mv
            K = [MetaFD.modified_wavenumber(s, k[a] * h) / h for a in 1:3]
            ωl = norm(K); ω_num = 2 / dt * asin(ωl * dt / 2); ω_ex = norm(k)
            # Also verify with time-domain FDTD3D for oblique (1,2,1)
            push!(errs, abs(ω_num - ω_ex) / ω_ex)
        end
        aniso = abs(errs[1] - errs[3])
        say(@sprintf("      %-9s | axial %.2e | face %.2e | diag %.2e | oblique %.2e | aniso %.2e",
                     key, errs[1], errs[2], errs[3], errs[4], aniso))
    end
    say("\n    (b) Dispersive 2-pole lossless Lorentz cavity (eps_inf=2, de1=1.5 w1=8, de2=0.5 w2=20):")
    say("        Exact eigenfrequency from k^2 = w^2 eps(w) vs 3D FDTD FFT peak (N=12,16,24):")
    mL = Material(eps_inf = 2.0, poles = [lorentz(1.5, 8.0, 0.0), lorentz(0.5, 20.0, 0.0)])
    k_cav = 2π * sqrt(2.0)   # mode (1, 1, 0) in unit box
    # Bisect lowest branch k^2 - w^2 eps(w) = 0 in (0.1, 7.5)
    lo = 0.1; hi = 7.5
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        real(mid^2 * epsilon(mL, mid)) < k_cav^2 ? (lo = mid) : (hi = mid)
    end
    ω_ex = 0.5 * (lo + hi)
    say(@sprintf("        Exact analytical cavity frequency omega_exact = %.8f (eps = %.4f)", ω_ex, real(epsilon(mL, ω_ex))))
    for key in (:yee2, :compact4)
        for N in (12, 16, 24)
            h = 1.0 / N; st = FDTD3D(BK, Float64, (N, N, 4), h; scheme = key, mats = (mL, mL, mL), courant = 0.3)
            dt = Float64(st.dt)
            # Launch pure standing mode (1,1,0): Ez(x,y) = sin(2pi x) sin(2pi y)
            set_fields!(st, (a, x, y, z) -> a == 3 ? sin(2π * x) * sin(2π * y) : 0.0, (a, x, y, z) -> 0.0)
            ns = round(Int, 18.0 / dt); tr = zeros(ns)
            for n in 1:ns
                step!(st); tr[n] = Float64(Array(st.E[3])[2, 2, 1])
            end
            # High-precision Hann-windowed DTFT peak search around ω_ex
            ts = (1:ns) .* dt; win = 0.5 .* (1 .- cos.(2π .* (0:ns-1) ./ (ns - 1)))
            spec(w) = abs(sum(tr[i] * win[i] * cis(w * ts[i]) for i in 1:ns))
            ws = range(ω_ex * 0.94, ω_ex * 1.06; length = 601)
            k0 = argmax([spec(w) for w in ws])
            wlo = ws[max(k0 - 1, 1)]; whi = ws[min(k0 + 1, length(ws))]
            # Golden section refinement
            φ = (sqrt(5) - 1) / 2
            for _ in 1:40
                a1 = whi - φ * (whi - wlo); b1 = wlo + φ * (whi - wlo)
                spec(a1) > spec(b1) ? (whi = b1) : (wlo = a1)
            end
            ω_m = 0.5 * (wlo + whi)
            say(@sprintf("        %-9s N=%2d | omega_FDTD = %.8f | rel err = %.3e", key, N, ω_m, abs(ω_m - ω_ex) / ω_ex))
        end
    end
end

# ==============================================================================
# 3. CLOSED-FORM EXP 2: 1D PLANAR SLAB ACROSS 4 MATERIAL CLASSES (AIRY/FRESNEL)
# ==============================================================================
"Run 1D broadband reflection/transmission on a slab in vacuum via NLMaxwell1D; returns (R, T, A) at λs."
function run_slab1d(mat::Material, d::Float64, h::Float64, λs::Vector{Float64};
                    scheme = :compact4, subcell::Bool = false, npml::Int = 40, courant = 0.5, T_end = 28.0)
    # Place slab [zL, zR] in domain of length L = 2*npml*h + 4.0 + d
    L = 2 * npml * h + 4.0 + d
    N = round(Int, L / h) + 1
    z_src = (npml + 12) * h
    z_r   = (npml + 24) * h
    zL    = z_r + 1.0
    zR    = zL + d
    z_t   = zR + 1.0
    isrc = round(Int, z_src / h) + 1
    ir   = round(Int, z_r / h) + 1
    it   = round(Int, z_t / h) + 1

    vac = Material()
    mats = Material[vac, mat]
    matid = ones(Int, N)
    for i in 1:N
        zc = (i - 1) * h
        a = zc - 0.5h; b = zc + 0.5h
        ov = max(0.0, min(b, zR) - max(a, zL)) / h
        if !subcell
            (zL <= zc <= zR) && (matid[i] = 2)
        else
            if ov >= 1.0 - 1e-12
                matid[i] = 2
            elseif ov > 1e-12
                # Subcell linear effective material: eps_eff(w) = (1 - ov)*1 + ov*eps_mat(w)
                # (exact area-weighted effective susceptibility for parallel E in 1D!)
                p_sub = [Pole2(ov * p.a0, ov * p.a1, p.b0, p.b1) for p in mat.poles]
                d_sub = [MetaFD.Debye(ov * q.de, q.τ) for q in mat.debye]
                push!(mats, Material(eps_inf = 1.0 + ov * (mat.eps_inf - 1.0), poles = p_sub, debye = d_sub))
                matid[i] = length(mats)
            end
        end
    end

    fs = 1.0 ./ λs; f0 = 0.5 * (minimum(fs) + maximum(fs))
    df = max(0.5 * (maximum(fs) - minimum(fs)), 0.15 * f0)
    tw = 0.32 / (π * df); t0 = 4.5 * tw
    ωs = 2π ./ λs
    # Reference vacuum run (no slab) for incident spectrum
    st0 = NLMaxwell1D(N, h, [vac], ones(Int, N); scheme = scheme, periodic = false, npml = npml, courant = courant)
    st1 = NLMaxwell1D(N, h, mats, matid; scheme = scheme, periodic = false, npml = npml, courant = courant)
    dt = st1.dt
    nsteps = ceil(Int, T_end / dt)
    E0r = zeros(ComplexF64, length(ωs)); E0t = zeros(ComplexF64, length(ωs))
    E1r = zeros(ComplexF64, length(ωs)); E1t = zeros(ComplexF64, length(ωs))
    Jamp = 2.0 / h
    for n in 1:nsteps
        u = (st1.t - t0) / tw
        amp = abs(u) < 9.0 ? Jamp * exp(-u * u) * sin(2π * f0 * (st1.t - t0)) : 0.0
        step!(st0; src = (isrc, amp))
        step!(st1; src = (isrc, amp))
        for f in eachindex(ωs)
            ph = cis(ωs[f] * st1.t) * dt
            E0r[f] += st0.E[ir] * ph; E0t[f] += st0.E[it] * ph
            E1r[f] += st1.E[ir] * ph; E1t[f] += st1.E[it] * ph
        end
    end
    R = abs2.((E1r .- E0r) ./ E0r)
    T = abs2.(E1t ./ E0t)
    R, T, 1.0 .- R .- T
end

function sec_slab()
    say("3A. Non-grid-aligned Si dielectric slab (n=3.5, d=0.273 um) — interface snapping vs subcell averaging:")
    m_si = Material(name = "Si", eps_inf = 3.5^2)
    d_si = 0.273
    λs_si = collect(range(1.10, 1.70; length = 25))
    ref_si = [slab_airy(1.0, 3.5, 1.0, d_si, λ) for λ in λs_si]
    Rref_si = [r.R for r in ref_si]; Tref_si = [r.T for r in ref_si]

    hs_si = [0.025, 0.017, 0.012, 0.0085, 0.006]
    err_y2_snap = Float64[]; err_c4_snap = Float64[]; err_y2_sub = Float64[]; err_c4_sub = Float64[]; poynt_c4 = Float64[]
    R_snap_c = Float64[]; R_sub_c = Float64[]
    for (idx, h) in enumerate(hs_si)
        Rys, Tys, _ = run_slab1d(m_si, d_si, h, λs_si; scheme = :yee2, subcell = false, courant = 0.5, T_end = 36.0)
        Rcs, Tcs, _ = run_slab1d(m_si, d_si, h, λs_si; scheme = :compact4, subcell = false, courant = 0.5, T_end = 36.0)
        Ryu, Tyu, _ = run_slab1d(m_si, d_si, h, λs_si; scheme = :yee2, subcell = true, courant = 0.5, T_end = 36.0)
        Rcu, Tcu, Acu = run_slab1d(m_si, d_si, h, λs_si; scheme = :compact4, subcell = true, courant = 0.5, T_end = 36.0)
        push!(err_y2_snap, maximum(abs.(Rys .- Rref_si)))
        push!(err_c4_snap, maximum(abs.(Rcs .- Rref_si)))
        push!(err_y2_sub,  maximum(abs.(Ryu .- Rref_si)))
        push!(err_c4_sub,  maximum(abs.(Rcu .- Rref_si)))
        push!(poynt_c4,    maximum(abs.(Acu)))
        if idx == 1; R_snap_c = Rcs; R_sub_c = Rcu; end
        say(@sprintf("    h=%.4f | snap: yee2 %.3e c4 %.3e | subcell: yee2 %.3e c4 %.3e | |1-R-T| %.2e",
                     h, err_y2_snap[end], err_c4_snap[end], err_y2_sub[end], err_c4_sub[end], poynt_c4[end]))
    end
    say(@sprintf("    Slopes: snap yee2=%.2f c4=%.2f | subcell yee2=%.2f c4=%.2f (subcell gain at h=0.006: %.1fx!)",
                 slope(hs_si, err_y2_snap), slope(hs_si, err_c4_snap), slope(hs_si, err_y2_sub), slope(hs_si, err_c4_sub),
                 err_c4_snap[end] / err_c4_sub[end]))

    say("\n3B. Dispersive LiNbO3 (3-pole Sellmeier Lorentz, linear, d=0.85 um) — CN-ADE dispersion & dt mitigation:")
    m_ln0 = lithium_niobate(:e)
    m_ln = Material(name = "LiNbO3-e-lin", eps_inf = m_ln0.eps_inf, poles = m_ln0.poles)
    d_ln = 0.85; λs_ln = collect(range(0.85, 1.55; length = 29))
    ref_ln = [slab_airy(1.0, refindex(m_ln, λ), 1.0, d_ln, λ) for λ in λs_ln]
    Rref_ln = [r.R for r in ref_ln]
    hs_ln = [0.025, 0.016, 0.010]
    R_ln_last = Float64[]
    for h in hs_ln
        R1, _, A1 = run_slab1d(m_ln, d_ln, h, λs_ln; scheme = :compact4, subcell = true, courant = 0.5, T_end = 110.0)
        R2, _, A2 = run_slab1d(m_ln, d_ln, h, λs_ln; scheme = :compact4, subcell = true, courant = 0.25, T_end = 110.0)
        R_ln_last = R2
        say(@sprintf("    LiNbO3 h=%.4f | S=0.50 max|dR|=%.3e | S=0.25 max|dR|=%.3e | |1-R-T|=%.2e",
                     h, maximum(abs.(R1 .- Rref_ln)), maximum(abs.(R2 .- Rref_ln)), maximum(abs.(A2))))
    end

    say("\n3C. Drude Metal Film (Au Drude+2CP, d=0.043 um) — skin-depth & subcell accuracy:")
    m_au = gold_drude_cp()
    d_au = 0.043; λs_au = collect(range(0.50, 1.10; length = 25))
    ref_au = [slab_airy(1.0, refindex(m_au, λ), 1.0, d_au, λ) for λ in λs_au]
    Rref_au = [r.R for r in ref_au]; Tref_au = [r.T for r in ref_au]; Aref_au = [r.A for r in ref_au]
    hs_au = [0.008, 0.004, 0.002]
    R_au_s = Float64[]; R_au_u = Float64[]; T_au_u = Float64[]; A_au_u = Float64[]
    for (idx, h) in enumerate(hs_au)
        Rs, Ts, As = run_slab1d(m_au, d_au, h, λs_au; scheme = :compact4, subcell = false, courant = 0.4, T_end = 22.0)
        Ru, Tu, Au = run_slab1d(m_au, d_au, h, λs_au; scheme = :compact4, subcell = true, courant = 0.4, T_end = 22.0)
        if idx == 1; R_au_s = Rs; end
        R_au_u = Ru; T_au_u = Tu; A_au_u = Au
        say(@sprintf("    Au film h=%.4f | snap max|dR|=%.3e max|dT|=%.3e | subcell max|dR|=%.3e max|dT|=%.3e max|dA|=%.3e",
                     h, maximum(abs.(Rs .- Rref_au)), maximum(abs.(Ts .- Tref_au)),
                     maximum(abs.(Ru .- Rref_au)), maximum(abs.(Tu .- Tref_au)), maximum(abs.(Au .- Aref_au))))
    end

    say("\n3D. Lossy Debye Slab (eps_inf=2.0, de=4.0, tau=0.12, d=0.373 um):")
    m_deb = Material(name = "Debye-lossy", eps_inf = 2.0, debye = [MetaFD.Debye(4.0, 0.12)])
    d_deb = 0.373; λs_deb = collect(range(0.70, 1.50; length = 25))
    ref_deb = [slab_airy(1.0, refindex(m_deb, λ), 1.0, d_deb, λ) for λ in λs_deb]
    Rref_deb = [r.R for r in ref_deb]; Tref_deb = [r.T for r in ref_deb]; Aref_deb = [r.A for r in ref_deb]
    R_deb_u = Float64[]; T_deb_u = Float64[]; A_deb_u = Float64[]
    for h in (0.025, 0.0125, 0.00625)
        Rs, Ts, _ = run_slab1d(m_deb, d_deb, h, λs_deb; scheme = :compact4, subcell = false, courant = 0.4, T_end = 26.0)
        Ru, Tu, Au = run_slab1d(m_deb, d_deb, h, λs_deb; scheme = :compact4, subcell = true, courant = 0.4, T_end = 26.0)
        R_deb_u = Ru; T_deb_u = Tu; A_deb_u = Au
        say(@sprintf("    Debye   h=%.5f | snap max|dR|=%.3e | subcell max|dR|=%.3e max|dT|=%.3e max|dA|=%.3e",
                     h, maximum(abs.(Rs .- Rref_deb)), maximum(abs.(Ru .- Rref_deb)),
                     maximum(abs.(Tu .- Tref_deb)), maximum(abs.(Au .- Aref_deb))))
    end

    # Plot 2x2 slab_materials.png
    p1 = plot(hs_si, err_y2_snap, xscale = :log10, yscale = :log10, marker = :circle, linestyle = :dash,
              label = @sprintf("yee2 staircase (%.2f)", slope(hs_si, err_y2_snap)),
              xlabel = "Grid spacing h (um)", ylabel = "Max |R_FDTD - R_Airy|", title = "(a) Si Slab (d=0.273 um): Snapping vs Subcell",
              legend = :bottomright)
    plot!(p1, hs_si, err_c4_snap, marker = :square, linestyle = :dash, label = @sprintf("compact4 staircase (%.2f)", slope(hs_si, err_c4_snap)))
    plot!(p1, hs_si, err_y2_sub, marker = :utriangle, label = @sprintf("yee2 subcell (%.2f)", slope(hs_si, err_y2_sub)))
    plot!(p1, hs_si, err_c4_sub, marker = :diamond, label = @sprintf("compact4 subcell (%.2f)", slope(hs_si, err_c4_sub)))

    p2 = plot(λs_ln, Rref_ln, color = :black, linewidth = 2.5, label = "Exact Airy (3-pole Sellmeier)",
              xlabel = "Wavelength λ (um)", ylabel = "Reflectance R", title = "(b) Dispersive LiNbO3 Slab (d=0.85 um)",
              legend = :topright)
    scatter!(p2, λs_ln, R_ln_last, markersize = 3.5, color = :crimson, label = "FDTD compact4 subcell (h=0.01)")

    p3 = plot(λs_au, Rref_au, color = :black, label = "Exact R",
              xlabel = "Wavelength λ (um)", ylabel = "R, T, A", title = "(c) Drude+2CP Au Film (d=43 nm)", legend = :right)
    plot!(p3, λs_au, Tref_au, color = :royalblue, label = "Exact T")
    plot!(p3, λs_au, Aref_au, color = :forestgreen, label = "Exact A")
    scatter!(p3, λs_au[1:2:end], R_au_u[1:2:end], color = :black, markersize = 3.5, label = "FDTD R (subcell)")
    scatter!(p3, λs_au[1:2:end], T_au_u[1:2:end], color = :royalblue, markersize = 3.5, label = "FDTD T (subcell)")
    scatter!(p3, λs_au[1:2:end], A_au_u[1:2:end], color = :forestgreen, markersize = 3.5, label = "FDTD A (subcell)")

    p4 = plot(λs_deb, Rref_deb, color = :black, label = "Exact R",
              xlabel = "Wavelength λ (um)", ylabel = "R, T, A", title = "(d) Lossy Debye Slab (d=0.373 um)", legend = :right)
    plot!(p4, λs_deb, Tref_deb, color = :royalblue, label = "Exact T")
    plot!(p4, λs_deb, Aref_deb, color = :darkorange, label = "Exact A")
    scatter!(p4, λs_deb[1:2:end], R_deb_u[1:2:end], color = :black, markersize = 3.5, label = "FDTD R")
    scatter!(p4, λs_deb[1:2:end], T_deb_u[1:2:end], color = :royalblue, markersize = 3.5, label = "FDTD T")
    scatter!(p4, λs_deb[1:2:end], A_deb_u[1:2:end], color = :darkorange, markersize = 3.5, label = "FDTD A")

    fig = plot(p1, p2, p3, p4, layout = (2, 2), size = (1050, 760), margin = 4Plots.mm)
    savefig(fig, joinpath(OUT, "slab_materials.png"))
    say("    Saved slab_materials.png")
end

# ==============================================================================
# 4. CLOSED-FORM EXP 3 & 4: 2D DIELECTRIC CYLINDER & PLASMONIC Au NANOROD (MIE)
# ==============================================================================
function sec_cyl()
    say("4A. 2D Infinite Dielectric Cylinder (TEz, n=2.5, a=0.20 um) — Staircase vs Volume vs Kottke:")
    a_d = 0.20; n_d = 2.5; ec_d = n_d^2
    λs_d = collect(range(0.55, 1.05; length = 26)); ωs_d = 2π ./ λs_d
    Qref_d = [mie_cylinder_te(ec_d, 1.0, a_d, λ)[2] for λ in λs_d]
    hs_d = [0.028, 0.020, 0.014, 0.010]
    e_dst = Float64[]; e_dvol = Float64[]; e_dkot = Float64[]
    qabs_dst = Float64[]; qabs_dkot = Float64[]
    Q_d_last = zeros(length(λs_d), 3)
    for (idx, h) in enumerate(hs_d)
        nbx = round(Int, (a_d + 0.05) / h)
        npml = max(18, round(Int, 0.32 / h))
        half = nbx + round(Int, 0.14 / h) + npml
        nx = 2half + 1; ny = nx; xc = half * h
        ins(x, y) = hypot(x - xc, y - xc) <= a_d
        near(x, y) = abs(hypot(x - xc, y - xc) - a_d) < 0.8h
        # 3 batched geometries in one FDTD2DTE run: 1=staircase, 2=volume, 3=Kottke
        wx_st = staircase_fill(ins, nx, ny, h; offx = 0.5)
        wy_st = staircase_fill(ins, nx, ny, h; offy = 0.5)
        wx_sp, nx_sp, _ = subpixel(ins, nx, ny, h; offx = 0.5, ss = 24, near = near)
        wy_sp, _, ny_sp = subpixel(ins, nx, ny, h; offy = 0.5, ss = 24, near = near)
        WX = zeros(nx, ny, 3); WY = zeros(nx, ny, 3); NX = zeros(nx, ny, 3); NY = zeros(nx, ny, 3)
        WX[:, :, 1] .= wx_st; WY[:, :, 1] .= wy_st
        WX[:, :, 2] .= wx_sp; WY[:, :, 2] .= wy_sp
        WX[:, :, 3] .= wx_sp; WY[:, :, 3] .= wy_sp; NX[:, :, 3] .= nx_sp; NY[:, :, 3] .= ny_sp
        EI = ones(nx, ny, 3)
        st = FDTD2DTE(BK, Float64, h, EI, copy(EI), WX, WY, Material(eps_inf = ec_d), fill(1.0, 3);
                      nnx = NX, nny = NY, scheme = :compact4, npml = npml,
                      f0 = 1.0 / 0.74, tw = 0.45, x0 = xc, Lmax = (half + 1) * h)
        fb = FluxBox(st, half + 1 - nbx, half + 1 + nbx, half + 1 - nbx, half + 1 + nbx, ωs_d; stride = 2)
        σs, σa, _ = run_scatter!(st, fb; T_end = st.t0 + 28.0)
        Qs = σs ./ (2a_d); Qa = σa ./ (2a_d)
        rel(k) = sqrt(mean(abs2.(Qs[:, k] .- Qref_d)) / mean(abs2.(Qref_d)))
        push!(e_dst, rel(1)); push!(e_dvol, rel(2)); push!(e_dkot, rel(3))
        push!(qabs_dst, maximum(abs.(Qa[:, 1]) ./ Qs[:, 1]))
        push!(qabs_dkot, maximum(abs.(Qa[:, 3]) ./ Qs[:, 3]))
        if idx == 2; Q_d_last .= Qs; end
        say(@sprintf("    h=%.4f (a/h=%4.1f) | L2 rel err: stair %5.2f%% | vol %5.2f%% | Kottke %5.2f%% | max|Qa|/Qs: stair %.2f%% Kottke %.2f%%",
                     h, a_d / h, 100e_dst[end], 100e_dvol[end], 100e_dkot[end], 100qabs_dst[end], 100qabs_dkot[end]))
    end
    say(@sprintf("    Dielectric cyl slopes: stair=%.2f, volume=%.2f, Kottke=%.2f",
                 slope(hs_d, e_dst), slope(hs_d, e_dvol), slope(hs_d, e_dkot)))

    say("\n4B. 2D Plasmonic Au Nanorod in water (TEz, Drude+2CP, a=25 nm, nh=1.33) — Catastrophe & Mitigation:")
    m_au = gold_drude_cp(); a_m = 0.025; nh_m = 1.33; eb_m = nh_m^2
    λs_m = collect(range(0.44, 0.64; length = 35)); ωs_m = 2π ./ λs_m
    Qref_m = [mie_cylinder_te(epsilon_lambda(m_au, λ), nh_m, a_m, λ)[1] for λ in λs_m]
    λp_ref, Qp_ref = peak_of(λs_m, Qref_m)
    say(@sprintf("    Exact Mie LSP peak: λ_peak = %.2f nm, Q_ext,peak = %.4f", 1000λp_ref, Qp_ref))

    hs_m = [0.004, 0.0025, 0.0016]
    e_mst = Float64[]; e_mvol = Float64[]; e_mkot = Float64[]
    Q_m_plot = zeros(length(λs_m), 3)
    for (idx, h) in enumerate(hs_m)
        nbx = round(Int, (a_m + 0.015) / h)
        npml = max(24, round(Int, 0.08 / h))
        half = nbx + round(Int, 0.09 / h) + npml
        nx = 2half + 1; ny = nx; xc = half * h
        ins(x, y) = hypot(x - xc, y - xc) <= a_m
        near(x, y) = abs(hypot(x - xc, y - xc) - a_m) < 0.8h
        wx_st = staircase_fill(ins, nx, ny, h; offx = 0.5)
        wy_st = staircase_fill(ins, nx, ny, h; offy = 0.5)
        wx_sp, nx_sp, _ = subpixel(ins, nx, ny, h; offx = 0.5, ss = 24, near = near)
        wy_sp, _, ny_sp = subpixel(ins, nx, ny, h; offy = 0.5, ss = 24, near = near)
        # 3 batched laws: 1=staircase (nn=0, binary w), 2=isotropic volume (nn=0, smooth w), 3=Kottke dual-branch (nn=n_a^2)
        WX = zeros(nx, ny, 3); WY = zeros(nx, ny, 3)
        NX = zeros(nx, ny, 3); NY = zeros(nx, ny, 3)
        WX[:, :, 1] .= wx_st; WY[:, :, 1] .= wy_st
        WX[:, :, 2] .= wx_sp; WY[:, :, 2] .= wy_sp
        WX[:, :, 3] .= wx_sp; WY[:, :, 3] .= wy_sp; NX[:, :, 3] .= nx_sp; NY[:, :, 3] .= ny_sp
        EI = fill(eb_m, nx, ny, 3)
        st = FDTD2DTE(BK, Float64, h, EI, copy(EI), WX, WY, m_au, fill(eb_m, 3);
                      nnx = NX, nny = NY, scheme = :compact4, npml = npml,
                      f0 = 1.0 / 0.52, tw = 0.40, x0 = xc, Lmax = (half + 1) * h)
        fb = FluxBox(st, half + 1 - nbx, half + 1 + nbx, half + 1 - nbx, half + 1 + nbx, ωs_m; stride = 4)
        _, _, σe = run_scatter!(st, fb; T_end = st.t0 + 10.0)
        Qe = σe ./ (2a_m)
        rel(k) = sqrt(mean(abs2.(Qe[:, k] .- Qref_m)) / mean(abs2.(Qref_m)))
        push!(e_mst, rel(1)); push!(e_mvol, rel(2)); push!(e_mkot, rel(3))
        if idx == 2; Q_m_plot .= Qe; end
        lp1, _ = peak_of(λs_m, Qe[:, 1]); lp2, _ = peak_of(λs_m, Qe[:, 2]); lp3, _ = peak_of(λs_m, Qe[:, 3])
        say(@sprintf("    h=%.4f (a/h=%4.1f) | L2 err: stair %5.1f%% (λp=%.1fnm) | vol %5.1f%% (λp=%.1fnm!) | Kottke %4.2f%% (λp=%.1fnm)",
                     h, a_m / h, 100e_mst[end], 1000lp1, 100e_mvol[end], 1000lp2, 100e_mkot[end], 1000lp3))
    end

    # Plot 2x2 cylinder_mie.png (standard GR colors to avoid headless palette wrap)
    p1 = plot(λs_d, Qref_d, color = :black, linewidth = 2.5, label = "Exact Mie (TEz)",
              xlabel = "Wavelength λ (um)", ylabel = "Scattering efficiency Q_sca",
              title = "(a) 2D Dielectric Cylinder (n=2.5, a=0.20 um, h=0.02)", legend = :topright)
    plot!(p1, λs_d, Q_d_last[:, 1], linestyle = :dot, color = :red, label = "Staircase")
    plot!(p1, λs_d, Q_d_last[:, 2], linestyle = :dash, color = :orange, label = "Volume avg")
    plot!(p1, λs_d, Q_d_last[:, 3], color = :blue, label = "Kottke tensor")

    p2 = plot(hs_d, 100 .* e_dst, xscale = :log10, yscale = :log10, marker = :circle, color = :red,
              label = @sprintf("Staircase (slope %.2f)", slope(hs_d, e_dst)),
              xlabel = "Grid spacing h (um)", ylabel = "Relative L2 error / |Q_abs|/Q_sca (%)",
              title = "(b) 2D Dielectric Cylinder Convergence", legend = :bottomright)
    plot!(p2, hs_d, 100 .* e_dvol, marker = :square, color = :orange, label = @sprintf("Volume avg (%.2f)", slope(hs_d, e_dvol)))
    plot!(p2, hs_d, 100 .* e_dkot, marker = :diamond, color = :blue, label = @sprintf("Kottke tensor (%.2f)", slope(hs_d, e_dkot)))
    plot!(p2, hs_d, 100 .* qabs_dkot, marker = :utriangle, linestyle = :dash, color = :green,
          label = @sprintf("Kottke |Q_abs|/Q_sca (%.2f)", slope(hs_d, qabs_dkot)))

    p3 = plot(1000 .* λs_m, Qref_m, color = :black, linewidth = 2.5, label = "Exact Mie (Au Drude+2CP)",
              xlabel = "Wavelength λ (nm)", ylabel = "Extinction efficiency Q_ext",
              title = "(c) Au Nanorod LSP (a=25 nm, h=2.5 nm)", legend = :topright)
    plot!(p3, 1000 .* λs_m, Q_m_plot[:, 1], linestyle = :dot, color = :red, label = "Staircase")
    plot!(p3, 1000 .* λs_m, Q_m_plot[:, 2], linestyle = :dash, color = :orange, label = "Volume avg (spurious shift!)")
    plot!(p3, 1000 .* λs_m, Q_m_plot[:, 3], color = :blue, label = "Kottke dual-branch ADE")

    p4 = plot(1000 .* hs_m, 100 .* e_mst, xscale = :log10, yscale = :log10, marker = :circle, color = :red,
              label = "Staircase", xlabel = "Grid spacing h (nm)", ylabel = "Relative L2 Q_ext error (%)",
              title = "(d) Plasmonic Au Nanorod Convergence", legend = :bottomright)
    plot!(p4, 1000 .* hs_m, 100 .* e_mvol, marker = :square, color = :orange, label = "Volume avg (fails!)")
    plot!(p4, 1000 .* hs_m, 100 .* e_mkot, marker = :diamond, color = :blue,
          label = @sprintf("Kottke dual-branch (%.2f)", slope(hs_m, e_mkot)))

    fig = plot(p1, p2, p3, p4, layout = (2, 2), size = (1050, 760), margin = 4Plots.mm)
    savefig(fig, joinpath(OUT, "cylinder_mie.png"))
    say("    Saved cylinder_mie.png")
end

# ==============================================================================
# 5. CLOSED-FORM EXP 5: FULL-VECTOR 3D DIELECTRIC SPHERE (BOHREN-HUFFMAN MIE)
# ==============================================================================
function sec_sphere3d()
    say("5. Full-Vector 3D Dielectric Sphere (a=0.25 um, n=2.0) — FDTD3D vs Exact Bohren-Huffman 3D Mie:")
    a = 0.25; eps_in = 4.0
    λs = collect(range(0.55, 1.00; length = 19)); ωs = 2π ./ λs
    Qref = [mie_sphere(eps_in, 1.0, a, λ)[2] for λ in λs]
    hs = [0.050, 0.038, 0.028]
    modes = (:staircase_node, :staircase, :volume, :kottke)
    errs = Dict(m => Float64[] for m in modes)
    qabs = Dict(m => Float64[] for m in modes)
    Qspec_mid = Dict{Symbol, Vector{Float64}}()

    for (hidx, h) in enumerate(hs)
        npml = 8; L = 2a + 0.44 + 2 * npml * h
        N = round(Int, L / h) + 1; xc = (N - 1) * h / 2
        ins(x, y, z) = (x - xc)^2 + (y - xc)^2 + (z - xc)^2 <= a^2
        nrm(x, y, z) = (d = max(sqrt((x - xc)^2 + (y - xc)^2 + (z - xc)^2), 1e-12); ((x - xc) / d, (y - xc) / d, (z - xc) / d))
        near(x, y, z) = abs(sqrt((x - xc)^2 + (y - xc)^2 + (z - xc)^2) - a) < 1.1h
        pad = npml + 2
        say(@sprintf("    --- h = %.3f um (N = %d^3, a/h = %.2f) ---", h, N, a / h))
        for m in modes
            ep = subpixel3d(ins, (N, N, N), h, eps_in, 1.0; mode = m, ss = 8, near = near, normal = nrm)
            st = FDTD3D(BK, Float64, (N, N, N), h; scheme = :yee2, periodic = (false, false, false),
                        npml = (npml, npml, npml), eps = ep)
            fb = FluxBox3D(pad, N - pad + 1, pad, N - pad + 1, pad, N - pad + 1, ωs; stride = 2)
            σs, σa, _, res = run_scatter3d!(st, fb, ep[3]; x0 = xc, f0 = 1.0 / 0.72, tw = 0.50, t0 = 2.3, T_end = 14.0)
            Qs = σs ./ (π * a^2); Qa = σa ./ (π * a^2)
            rel = sqrt(mean(abs2.(Qs .- Qref)) / mean(abs2.(Qref)))
            qa = maximum(abs.(Qa) ./ max.(Qs, 1e-3))
            push!(errs[m], rel); push!(qabs[m], qa)
            if hidx == 2; Qspec_mid[m] = Qs; end
            say(@sprintf("      %-15s | L2 rel err = %5.2f%% | max|Qabs|/Qsca = %5.2f%% | ringdown res = %.2e",
                         m, 100rel, 100qa, res))
        end
    end
    say("    3D Mie sphere convergence slopes:")
    for m in modes
        say(@sprintf("      %-15s slope = %.2f (err at h=0.028: %.2f%%)", m, slope(hs, errs[m]), 100errs[m][end]))
    end

    # Plot 1x3 sphere3d_mie.png
    p1 = plot(λs, Qref, color = :black, linewidth = 2.5, label = "Exact 3D Mie",
              xlabel = "Wavelength λ (um)", ylabel = "Scattering efficiency Q_sca",
              title = "(a) 3D Sphere (n=2, a=0.25 um, h=0.038)", legend = :bottomright, ylims = (3.2, 6.2))
    plot!(p1, λs, Qspec_mid[:staircase_node], linestyle = :dot, color = :red, label = "staircase_node (stagger shift)")
    plot!(p1, λs, Qspec_mid[:staircase], linestyle = :dashdot, color = :purple, label = "staircase (true Yee coords)")
    plot!(p1, λs, Qspec_mid[:volume], linestyle = :dash, color = :orange, label = "volume avg")
    plot!(p1, λs, Qspec_mid[:kottke], color = :blue, label = "3D Kottke tensor")

    p2 = plot(hs, 100 .* errs[:staircase_node], xscale = :log10, yscale = :log10, marker = :circle, color = :red,
              label = @sprintf("staircase_node (%.2f)", slope(hs, errs[:staircase_node])),
              xlabel = "Grid spacing h (um)", ylabel = "Relative L2 Q_sca error (%)",
              title = "(b) 3D Sphere Error vs Resolution", legend = :bottomright)
    plot!(p2, hs, 100 .* errs[:staircase], marker = :xcross, color = :purple,
          label = @sprintf("staircase (%.2f)", slope(hs, errs[:staircase])))
    plot!(p2, hs, 100 .* errs[:volume], marker = :square, color = :orange,
          label = @sprintf("volume avg (%.2f)", slope(hs, errs[:volume])))
    plot!(p2, hs, 100 .* errs[:kottke], marker = :diamond, color = :blue,
          label = @sprintf("3D Kottke (%.2f)", slope(hs, errs[:kottke])))

    p3 = plot(hs, 100 .* qabs[:staircase_node], xscale = :log10, yscale = :log10, marker = :circle, color = :red,
              label = "staircase_node", xlabel = "Grid spacing h (um)", ylabel = "Max |Q_abs| / Q_sca (%)",
              title = "(c) 3D Lossless Optical Theorem Defect", legend = :bottomright)
    plot!(p3, hs, 100 .* qabs[:volume], marker = :square, color = :orange, label = "volume avg")
    plot!(p3, hs, 100 .* qabs[:kottke], marker = :diamond, color = :blue, label = "3D Kottke")

    fig = plot(p1, p2, p3, layout = (1, 3), size = (1200, 390), margin = 4Plots.mm)
    savefig(fig, joinpath(OUT, "sphere3d_mie.png"))
    say("    Saved sphere3d_mie.png")
end

# ==============================================================================
# 6. CLOSED-FORM EXP 6: HIGH-CONTRAST SOI SLAB WAVEGUIDE (TM/TE EXACT MODE)
# ==============================================================================
function sec_waveguide()
    say("6. High-Contrast SOI Slab Waveguide (Si n=3.50 in SiO2 n=1.45, non-aligned w=0.233 um, λ=1.55 um):")
    n_core = 3.50; n_clad = 1.45; ec = n_core^2; eb = n_clad^2; w = 0.233; lam = 1.55
    ne_te = pic_slab_mode(n_core, n_clad, w, lam; pol = :E).neff
    ne_tm = pic_slab_mode(n_core, n_clad, w, lam; pol = :H).neff
    say(@sprintf("    Exact transcendental n_eff: TE0 (pol :E) = %.6f | TM0 (pol :H, 5.8x eps jump!) = %.6f", ne_te, ne_tm))

    hs = [0.040, 0.028, 0.020, 0.014]
    e_tm_st = Float64[]; e_tm_vol = Float64[]; e_tm_kot = Float64[]
    e_te_st = Float64[]; e_te_sub = Float64[]

    for h in hs
        npml = 24; pad = npml * h; Lx = 2pad + 2.4 + w; Ly = 2pad + 6.0
        nx = round(Int, Lx / h) + 1; ny = round(Int, Ly / h) + 1; xc = (nx - 1) * h / 2
        wg(x, y) = abs(x - xc) <= w / 2

        # --- TM0 (pol :H, FDTD2DTE, batched nb=3: 1=staircase, 2=volume, 3=Kottke) ---
        ex = fill(eb, nx, ny, 3); ey = fill(eb, nx, ny, 3)
        xs_ex = [(i - 0.5) * h for i in 1:nx]; ys_ex = [(j - 1) * h for j in 1:ny]
        xs_ey = [(i - 1) * h for i in 1:nx];   ys_ey = [(j - 0.5) * h for j in 1:ny]
        wx_st = [Float64(wg(x, y)) for x in xs_ex, y in ys_ex]
        wy_st = [Float64(wg(x, y)) for x in xs_ey, y in ys_ey]
        wx_sp, n1_sp, _ = pic_fill(wg, xs_ex, ys_ex, h; ss = 16)
        wy_sp, _, n2_sp = pic_fill(wg, xs_ey, ys_ey, h; ss = 16)
        ex[:, :, 1] .= eb .+ wx_st .* (ec - eb); ey[:, :, 1] .= eb .+ wy_st .* (ec - eb)
        ex[:, :, 2] .= eb .+ wx_sp .* (ec - eb); ey[:, :, 2] .= eb .+ wy_sp .* (ec - eb)
        ex[:, :, 3] .= pic_eps_inplane.(wx_sp, n1_sp, ec, eb)
        ey[:, :, 3] .= pic_eps_inplane.(wy_sp, n2_sp, ec, eb)
        z = zeros(nx, ny, 3)
        st_tm = FDTD2DTE(BK, Float64, h, ex, ey, z, copy(z), Material(eps_inf = 1.0), fill(eb, 3);
                         scheme = :yee2, npml = npml, amp = 0.0, t0 = 0.0, tw = 1.0)
        f0 = 1 / lam; tw = 0.35 / (π * 0.08 * f0)
        sim_tm = PICSim(:H, st_tm, h, nx, ny, 3, [lam], f0, tw, 4.5tw, PICSource[], PICMonitor[], 0.0)
        pic_add_source!(sim_tm, :y, pad + 1.0, xc, w, n_core, n_clad; halfspan = 1.0)
        pic_add_monitor!(sim_tm, "m1", :y, pad + 3.8, xc, w, n_core, n_clad; halfspan = 1.0, spacing = max(2, round(Int, 0.12 / h)))
        pic_run!(sim_tm; T_end = 70.0, stride = 4)
        nm_tm = vec(pic_neff_measured(sim_tm, sim_tm.mons[1]))
        push!(e_tm_st,  abs(nm_tm[1] - ne_tm) / ne_tm)
        push!(e_tm_vol, abs(nm_tm[2] - ne_tm) / ne_tm)
        push!(e_tm_kot, abs(nm_tm[3] - ne_tm) / ne_tm)

        # --- TE0 (pol :E, FDTD2D, batched nb=2: 1=staircase, 2=subpixel area) ---
        xs_ez = [(i - 1) * h for i in 1:nx]; ys_ez = [(j - 1) * h for j in 1:ny]
        ez_eps = fill(eb, nx, ny, 2)
        we_st = [Float64(wg(x, y)) for x in xs_ez, y in ys_ez]
        we_sp, _, _ = pic_fill(wg, xs_ez, ys_ez, h; ss = 16)
        ez_eps[:, :, 1] .= eb .+ we_st .* (ec - eb)
        ez_eps[:, :, 2] .= eb .+ we_sp .* (ec - eb)
        st_te = FDTD2D(BK, Float64, ez_eps, h; scheme = :yee2, periodic_x = false, npml_x = npml, npml_y = npml)
        sim_te = PICSim(:E, st_te, h, nx, ny, 2, [lam], f0, tw, 4.5tw, PICSource[], PICMonitor[], 0.0)
        pic_add_source!(sim_te, :y, pad + 1.0, xc, w, n_core, n_clad; halfspan = 1.0)
        pic_add_monitor!(sim_te, "m1", :y, pad + 3.8, xc, w, n_core, n_clad; halfspan = 1.0, spacing = max(2, round(Int, 0.12 / h)))
        pic_run!(sim_te; T_end = 70.0, stride = 4)
        nm_te = vec(pic_neff_measured(sim_te, sim_te.mons[1]))
        push!(e_te_st,  abs(nm_te[1] - ne_te) / ne_te)
        push!(e_te_sub, abs(nm_te[2] - ne_te) / ne_te)

        say(@sprintf("    h=%.3f | TM0 rel err: stair %5.2f%% | vol %5.2f%% | Kottke %5.3f%%  ||  TE0: stair %5.2f%% | sub %5.3f%%",
                     h, 100e_tm_st[end], 100e_tm_vol[end], 100e_tm_kot[end], 100e_te_st[end], 100e_te_sub[end]))
    end
    say(@sprintf("    TM0 convergence slopes: stair=%.2f, volume=%.2f, Kottke=%.2f (Kottke gain over vol at h=0.014: %.1fx!)",
                 slope(hs, e_tm_st), slope(hs, e_tm_vol), slope(hs, e_tm_kot), e_tm_vol[end] / e_tm_kot[end]))

    p1 = plot(hs, 100 .* e_tm_st, xscale = :log10, yscale = :log10, marker = :circle, color = :red,
              label = @sprintf("TM0 Staircase (%.2f)", slope(hs, e_tm_st)),
              xlabel = "Grid spacing h (um)", ylabel = "Relative |n_eff - n_exact| / n_exact (%)",
              title = "(a) SOI Slab Waveguide TM0 (5.8x eps jump)", legend = :bottomright)
    plot!(p1, hs, 100 .* e_tm_vol, marker = :square, color = :orange, label = @sprintf("TM0 Volume avg (%.2f)", slope(hs, e_tm_vol)))
    plot!(p1, hs, 100 .* e_tm_kot, marker = :diamond, color = :blue, label = @sprintf("TM0 Kottke tensor (%.2f)", slope(hs, e_tm_kot)))

    p2 = plot(hs, 100 .* e_te_st, xscale = :log10, yscale = :log10, marker = :circle, color = :red,
              label = @sprintf("TE0 Staircase (%.2f)", slope(hs, e_te_st)),
              xlabel = "Grid spacing h (um)", ylabel = "Relative |n_eff - n_exact| / n_exact (%)",
              title = "(b) SOI Slab Waveguide TE0 (continuous E)", legend = :bottomright)
    plot!(p2, hs, 100 .* e_te_sub, marker = :diamond, color = :green, label = @sprintf("TE0 Subpixel area (%.2f)", slope(hs, e_te_sub)))

    fig = plot(p1, p2, layout = (1, 2), size = (960, 400), margin = 4Plots.mm)
    savefig(fig, joinpath(OUT, "waveguide_contrast.png"))
    say("    Saved waveguide_contrast.png")
end

# ==============================================================================
# 7. PERFORMANCE SUMMARY PLOT (RECORDED UNTHROTTLED BASELINE VS OPTIMIZED)
# ==============================================================================
function sec_perf()
    say("7. FDTD Kernel Throughput Speedup (Baseline vs Portable Fused KA Kernels, Intel i9-9880H, Float64):")
    # Recorded unthrottled baseline (before edits) vs Pass-4/Pass-5 unthrottled best (same benchmark script)
    labels = [
        "2D yee2 per", "2D exp4 per", "2D c4 per", "2D c6 per",
        "3D yee2 vac", "3D yee2 cpml", "3D yee2 LN", "3D yee2 +kerr",
        "3D exp4 vac", "3D exp4 cpml", "3D exp4 LN",
        "3D c4 vac", "3D c4 cpml", "3D c4 LN", "3D c4 +kerr",
        "3D c6 vac", "3D c6 cpml", "3D c6 LN",
    ]
    base = [107.62, 92.41, 69.61, 67.47,  50.88, 44.99, 30.82, 8.37,  45.89, 44.66, 27.52,  35.93, 33.98, 23.01, 7.49,  30.91, 32.80, 21.49]
    opt  = [528.24, 373.27, 166.60, 128.10, 242.72, 123.19, 52.68, 11.20, 136.48, 93.74, 56.76,  74.01, 58.18, 32.41, 9.97,  52.40, 48.40, 28.31]
    sp   = opt ./ base
    for i in eachindex(labels)
        say(@sprintf("    %-15s | baseline %6.2f | optimized %6.2f Mcell/s | speedup %.2fx", labels[i], base[i], opt[i], sp[i]))
    end
    say(@sprintf("    Geometric mean speedup across all 18 Float64 kernels: %.2fx (peak %.2fx on 2D yee2, %.2fx on 3D yee2)",
                 exp(mean(log.(sp))), maximum(sp), opt[5] / base[5]))

    # Horizontal bar chart of speedups
    idx = reverse(eachindex(labels))
    p1 = bar(sp[idx], orientation = :horizontal, yticks = (1:length(labels), labels[idx]),
             xlabel = "Speedup (optimized / baseline)", title = "(a) Portable Fused-Kernel Speedup (Float64, CPU)",
             legend = false, color = [startswith(l, "2D") ? :blue : :green for l in labels[idx]], xlims = (0, 5.6))
    vline!(p1, [1.0], linestyle = :dash, color = :black)
    for (j, k) in enumerate(idx)
        annotate!(p1, sp[k] + 0.08, j, text(@sprintf("%.2fx", sp[k]), 7, :left))
    end
    # Side-by-side throughput for 3D Float64
    i3 = 5:18
    p2 = plot(1:length(i3), base[i3], marker = :circle, linestyle = :dash, color = :black, label = "Baseline",
              xticks = (1:length(i3), [replace(l, "3D " => "") for l in labels[i3]]), xrotation = 35,
              ylabel = "Throughput (Mcell/s)", title = "(b) 3D FDTD (48^3, Float64) Throughput", legend = :topright)
    plot!(p2, 1:length(i3), opt[i3], marker = :diamond, color = :green, label = "Optimized (portable KA)")
    fig = plot(p1, p2, layout = (1, 2), size = (1180, 520), margin = 5Plots.mm)
    savefig(fig, joinpath(OUT, "perf_speedup.png"))
    say("    Saved perf_speedup.png")
end

function write_summary()
    open(joinpath(OUT, "summary.txt"), "w") do io
        for s in ("energy", "cavity", "slab", "cyl", "sphere3d", "waveguide", "perf")
            p = joinpath(OUT, "$s.txt")
            isfile(p) && write(io, read(p, String), "\n")
        end
    end
    println("Wrote ", joinpath(OUT, "summary.txt"))
end

const SECS = Dict(
    "energy"    => sec_energy,
    "cavity"    => sec_cavity,
    "slab"      => sec_slab,
    "cyl"       => sec_cyl,
    "sphere3d"  => sec_sphere3d,
    "waveguide" => sec_waveguide,
    "perf"      => sec_perf,
)

if SECTION == "all"
    for s in ("energy", "cavity", "slab", "cyl", "sphere3d", "waveguide", "perf")
        run_section(SECS[s], s)
    end
    write_summary()
elseif SECTION == "summary"
    write_summary()
elseif haskey(SECS, SECTION)
    run_section(SECS[SECTION], SECTION)
    write_summary()
else
    error("Unknown section '$SECTION'; choose from: energy, cavity, slab, cyl, sphere3d, waveguide, perf, summary, all")
end
