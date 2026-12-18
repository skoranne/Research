# Phonons and thermal transport for the X-cut LNOI nonlinear-optics designs (chapter ln_phonon.tex).
#   julia -t 8 --project=. scripts/82_ln_phonon.jl SECTION
# SECTION (results/ln_phonon/):
#   elastic   Christoffel (with piezoelectric stiffening) for LiNbO3 (Ogi 2002 / Kovacs 1990) and Si: phase / group velocities,
#             Debye-limit mode fractions (G4CMP LDOS/STDOS/FTDOS), Debye temperature, effective (piezo-free) Cij for
#             G4CMP, X-cut caustic (phonon-focusing) histograms, in-plane group-velocity curves.   -> elastic.txt
#   ir        Barker-Loudon IR oscillator model: check_material, LO frequencies vs Raman, eps(0) (LST) -> ir_model.txt
#   g4cmp     G4CMP LiNbO3 lattice config from elastic + phono3py (A isotope, B decay, decayTT) -> g4cmp_params.txt,
#             phonon/g4cmp/CrystalMaps/LiNbO3/config.txt
#   kappa     collect phono3py / phono3py-gpu results (si, ln_*, quartz, matbench) -> kappa.txt
#   thermal   thermo-optic detuning budget of the two LN designs at 300 K and cryogenic T -> thermal.txt
#   mc        G4CMP Monte-Carlo post-processing (results/ln_phonon/mc/*.csv) -> mc.txt
#   export    LaTeX/data/ln_ph_*.dat
#   summary   summary.txt
# Heavy parts run on the GB10 host: phonon/ph3/{ph3tools,harmonic,make_nac,g4params,collect}.py, run_ln.sh, bench_si.sh,
# bench_mb.sh (phono3py / phono3py-gpu, venv ~/venvs/phono3py) and phonon/g4cmp (lnoi_phonon G4CMP app, run_mc.sh).
# Pull results/ln_phonon back after `python collect.py results/ln_phonon` and then run kappa, g4cmp, thermal, mc, export, summary.
ENV["GKSwstype"] = "100"
using LinearAlgebra, Printf, Statistics, DelimitedFiles, Random
include(joinpath(@__DIR__, "..", "phonon", "LNPhonon.jl")); using .LNPhonon
const LP = LNPhonon
const OUT = joinpath(@__DIR__, "..", "results", "ln_phonon"); mkpath(OUT)
const TEX = joinpath(@__DIR__, "..", "..", "..", "LaTeX", "data")
const SECTION = isempty(ARGS) ? "elastic" : ARGS[1]

function logger(path; append = false)
    io = open(path, append ? "a" : "w")
    say(a...) = (s = string(a...); println(s); println(io, s); flush(io))
    io, say
end

const ε0 = 8.8541878128e-12
# LiNbO3 (IEEE axes, C14 > 0).  Ogi et al., JAP 92, 2451 (2002), resonant ultrasound (Table III): GPa, C/m^2; density 4636.
const LN_OGI = (C = (199.5, 55.27, 67.67, 8.7, 235.2, 59.48), e = (3.65, 2.39, 0.31, 1.72), ρ = 4636.0)
const LN_KOV = (C = (198.4, 54.72, 65.13, 7.88, 227.9, 59.65), e = (3.69, 2.42, 0.30, 1.77), ρ = 4628.0)   # Kovacs et al. 1990
# clamped permittivity (Kushibiki 1999, constant strain): eps11/eps0 = 44.9, eps33/eps0 = 26.7
const LN_EPSS = Diagonal([44.9, 44.9, 26.7]) * ε0
const LN_NAT = 30 / (5.1483e-10^2 * sqrt(3) / 2 * 13.8631e-10)     # atoms per m^3 (hexagonal cell: 6 formula units)
ln_elastic(p = LN_OGI; piezo = true) = LP.Elastic(LP.trigonal_C((p.C .* 1e9)...), p.ρ;
                                                   e = piezo ? LP.piezo_3m(p.e...) : nothing, εS = piezo ? Matrix(LN_EPSS) : nothing)
const SI_C = (165.6, 63.9, 79.5); const SI_ρ = 2329.0; const SI_NAT = 8 / 5.431e-10^3

# ====================================================================================================== elastic
function elastic()
    io, say = logger(joinpath(OUT, "elastic.txt"))
    say("# Acoustic phonons of LiNbO3 from the Christoffel equation (long-wavelength limit), with piezoelectric stiffening")
    say("# Γ_ik = C_ijkl n_j n_l + (e_pij n_p n_j)(e_qkl n_q n_l)/(n·εS·n).  IEEE axes (x = a, z = c).  Ogi 2002 RUS constants,")
    say("# Kushibiki 1999 clamped permittivity.  Lab frame of the X-cut device: crystal x -> lab z (film normal), y -> lab x, c -> lab y.")
    # --- Si validation against the G4CMP Si config (Tamura et al. PRB 44, 3001 (1991): LDOS 0.093, STDOS 0.531, FTDOS 0.376)
    si = LP.Elastic(LP.cubic_C((SI_C .* 1e9)...), SI_ρ)
    fs, sv, vms = LP.mode_fractions(si; N = 40000)
    θs = LP.debye_temperature(vms, SI_NAT)
    say(@sprintf("## Si check: Debye-limit mode fractions ST/FT/L = %.4f/%.4f/%.4f (G4CMP Si config 0.531/0.376/0.093); v_m = %.0f m/s, θ_D(elastic) = %.0f K (Si calorimetric 645 K)",
                 fs..., vms, θs))
    for (lab, p) in (("Ogi 2002", LN_OGI), ("Kovacs 1990", LN_KOV))
        for piezo in (false, true)
            m = ln_elastic(p; piezo)
            f, s, vm = LP.mode_fractions(m; N = 40000)
            θ = LP.debye_temperature(vm, LN_NAT)
            vx = LP.phase_velocities(m, [1.0, 0, 0]); vy = LP.phase_velocities(m, [0, 1.0, 0]); vz = LP.phase_velocities(m, [0, 0, 1.0])
            say(@sprintf("## LN %-11s piezo=%-5s: ST/FT/L fractions %.4f/%.4f/%.4f; v_m = %.0f m/s; θ_D(elastic) = %.0f K", lab, piezo, f..., vm, θ))
            say(@sprintf("     phase velocities (ST, FT, L) m/s along x: %.0f %.0f %.0f | y: %.0f %.0f %.0f | z (c): %.0f %.0f %.0f",
                         vx..., vy..., vz...))
        end
    end
    say("   (θ_D: Tarumi et al. 2011 acoustic Debye temperature 580.4 K; DFPT 574 K, Friedrich et al. 2015)")
    # --- effective piezo-free Cij for G4CMP
    m = ln_elastic(LN_OGI; piezo = true)
    p, rms = LP.fit_effective_C(m, collect(LN_OGI.C .* 1e9))
    say(@sprintf("## effective (piezo-free) trigonal Cij reproducing the piezo-stiffened phase velocities: C11 %.2f C12 %.2f C13 %.2f C14 %.2f C33 %.2f C44 %.2f GPa (C66 = %.2f); rms rel. velocity error %.2e",
                 (p ./ 1e9)..., (p[1] - p[2]) / 2e9, rms))
    open(joinpath(OUT, "elastic_eff.txt"), "w") do f
        println(f, join(round.(p ./ 1e9, digits = 3), " "), " ", LN_OGI.ρ, " ", rms)
    end
    meff = LP.Elastic(LP.trigonal_C(p...), LN_OGI.ρ)
    fe, _, vme = LP.mode_fractions(meff; N = 40000)
    say(@sprintf("   effective-Cij mode fractions ST/FT/L = %.4f/%.4f/%.4f, v_m = %.0f m/s", fe..., vme))
    # --- in-plane (film plane = crystal y-z) group velocities vs propagation angle from the c axis
    open(joinpath(OUT, "vg_inplane.csv"), "w") do f
        println(f, "angle_deg,vST,vFT,vL,gST_deg,gFT_deg,gL_deg")
        for a in 0:2:180
            n = [0.0, sind(a), cosd(a)]                     # angle from c (crystal z) toward crystal y
            row = Float64[a]; ang = Float64[]
            for mode in 1:3
                g = LP.group_velocity(m, n, mode)
                push!(row, norm(g)); push!(ang, atand(g[2], g[3]))
            end
            println(f, join(vcat(row, ang), ","))
        end
    end
    # --- caustics: point source on one face of an X-cut plate, flux on the opposite face (propagation along crystal x)
    R = [0 1.0 0; 0 0 1; 1 0 0]                          # crystal -> lab: x->z, y->x, z->y  (rows: lab x = crystal y, ...)
    for (tag, mm) in (("piezo", m), ("nopiezo", ln_elastic(LN_OGI; piezo = false)))
        H, tt = LP.caustic_hist(mm; N = 600_000, R = R, ax = 3, W = 1.0, nb = 121)
        for (k, nm) in enumerate(("ST", "FT", "L"))
            writedlm(joinpath(OUT, "caustic_$(tag)_$(nm).csv"), H[k], ',')
        end
        Htot = H[1] .+ H[2] .+ H[3]
        writedlm(joinpath(OUT, "caustic_$(tag)_all.csv"), Htot, ',')
        say(@sprintf("## caustic (%s): ballistic times through 1 mm X-cut LN (median, ns): ST %.1f FT %.1f L %.1f; peak/mean flux enhancement ST %.1f FT %.1f L %.1f",
                     tag, (median(t) * 1e-3 * 1e9 for t in tt)..., (maximum(h) / mean(h[h .> 0]) for h in H)...))
    end
    close(io)
end

# ====================================================================================================== ir
const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "vacuumqed.jl")); const VQ = VacuumQED
function ir()
    io, say = logger(joinpath(OUT, "ir_model.txt"))
    say("# LiNbO3 IR model: Barker & Loudon (PR 158, 433 (1967)) sum of damped Lorentz oscillators on top of the UV Sellmeier")
    say("# eps(ω) = eps_UV(ω) + Σ S_j ω_j² / (ω_j² - ω² - i γ_j ω).  LO = zeros of Re eps (lossless).  Replaces the TO/LO product")
    say("# of src/vacuumqed.jl, whose non-interlaced TO/LO lists gave negative oscillator strengths (check_material FLAG).")
    # Raman LO references (Sanna et al., PRB 91, 224302 (2015); Margueron et al., JAP 111, 104105 (2012))
    raman = Dict(:e => [274.0, 330.0, 422.0, 871.0], :o => [192.0, 237.0, 297.0, NaN, 369.0, 428.0, 456.0, 877.0])
    for ax in (:o, :e)
        osc = VQ.LN_OSC[ax]; lo = VQ.LN_LO(ax)
        ε0 = real(VQ.LN_eps(ax, 1e-9))
        εinf = real(VQ.LN_eps(ax, 1e-9; phonons = false))
        lst = εinf * prod(l^2 for l in lo) / prod(o[1]^2 for o in osc)
        say(@sprintf("## %s (%s): TO %s cm^-1", ax, ax == :e ? "A1, E || c" : "E, E ⊥ c", join([@sprintf("%.0f", o[1]) for o in osc], " ")))
        say(@sprintf("   LO (model) %s | Raman LO %s", join([@sprintf("%.1f", l) for l in lo], " "), join([isnan(x) ? "-" : @sprintf("%.0f", x) for x in raman[ax]], " ")))
        say(@sprintf("   interlaced TO_j < LO_j < TO_{j+1}: %s; eps(0) = %.2f, LST eps_UV(0) Π(LO²/TO²) = %.2f; eps_UV(0) = %.3f",
                     all(osc[j][1] < lo[j] && (j == length(osc) || lo[j] < osc[j+1][1]) for j in eachindex(osc)), ε0, lst, εinf))
        open(joinpath(OUT, "ir_eps_$(ax).csv"), "w") do f
            println(f, "nu_cm,re_eps,im_eps,re_eps_legacy")
            for ν in 50:2:1000
                ω = ν * VQ.cm2k(1.0)
                e = VQ.LN_eps(ax, ω); el = VQ.LN_eps(ax, ω; phonons = :legacy)
                @printf(f, "%d,%.5g,%.5g,%.5g\n", ν, real(e), imag(e), real(el))
            end
        end
    end
    say("   clamped static permittivity (Kushibiki 1999): 44.9 (⊥), 26.7 (∥); mK: 47 / 28 (Zorzetti et al. 2023)")
    mc = joinpath(@__DIR__, "..", "results", "vacuumqed", "materials_check.txt")
    isfile(mc) && for l in eachline(mc); occursin("LiNbO3", l) && say("   check_material: ", strip(l)[1:min(end, 150)]); end
    close(io)
end

# ====================================================================================================== kappa
"kappa.csv (written by phonon/ph3/collect.py on the GB10 host) -> rows as NamedTuples."
function read_kappa()
    f = joinpath(OUT, "kappa.csv"); isfile(f) || return NamedTuple[]
    D, H = readdlm(f, ','; header = true); H = Symbol.(vec(H))
    [NamedTuple{Tuple(H)}(Tuple(D[i, :])) for i in 1:size(D, 1)]
end
kget(K, mat, tag, T) = (r = filter(x -> x.mat == mat && x.tag == tag && isapprox(x.T, T), K); isempty(r) ? nothing : r[1])
const MB_REF = Dict("MgO" => (47.93, 29.98), "NaCl" => (7.214, 4.656), "LiF" => (14.15, 9.41), "KCl" => (6.145, 4.865), "GaAs" => (32.14, 23.96))
function kappa()
    K = read_kappa()
    io, say = logger(joinpath(OUT, "kappa.txt"))
    say("# Lattice thermal conductivity from MACE-MP-0 (medium) FC2/FC3, phono3py 4.13 + phono3py-gpu 1.1.0 on the GB10 (W/mK)")
    say("## Si (diamond, 8-atom conventional cell, fc3 2x2x2, fc2 4x4x4, mesh 19^3, 300 K)")
    for r in filter(x -> x.mat == "si", K)
        say(@sprintf("  %-12s %-8s iso=%d lbte=%d  κ = %.2f (P %.2f, C %.3f)  t = %.1f s", r.tag, r.tt, r.iso, r.lbte, r.kxx, r.kPxx, r.kCxx, r.t_s))
    end
    g = kget(K, "si", "gpu_rta", 300.0); c = kget(K, "si", "cpu_rta", 300.0)
    (g !== nothing && c !== nothing) && say(@sprintf("  RTA GPU/CPU parity: Δκ/κ = %.2e, speed-up %.1fx", abs(g.kxx - c.kxx) / c.kxx, c.t_s / g.t_s))
    g = kget(K, "si", "gpu_wte", 300.0); c = kget(K, "si", "cpu_wte", 300.0)
    (g !== nothing && c !== nothing) && say(@sprintf("  WTE GPU/CPU parity: Δκ/κ = %.2e, speed-up %.1fx", abs(g.kxx - c.kxx) / c.kxx, c.t_s / g.t_s))
    say("## Matbench-Discovery kSRME subset (WTE-RTA + isotopes, 300 K, 19^3; ase bulk cells, NOT the phononDB supercells)")
    say("   material  κ_DFT(PBE)  κ_MACE-MP-0(leaderboard, WTE)  this work")
    for (m, (dft, mp0)) in sort(collect(MB_REF))
        w = kget(K, "matbench_$m", "gpu_wte_iso", 300.0); g = kget(K, "matbench_$m", "gpu_rta_iso", 300.0); c = kget(K, "matbench_$m", "cpu_rta_iso", 300.0)
        if w === nothing
            c === nothing && continue
            kc = (c.kxx + c.kyy + c.kzz) / 3
            say(@sprintf("   %-6s %8.3f %8.3f   BTE-RTA (CPU, MLIP on CPU) %8.3f (%.1f s): vs leaderboard %+.1f%%", m, dft, mp0, kc, c.t_s, 100 * (kc / mp0 - 1)))
            continue
        end
        kw = (w.kxx + w.kyy + w.kzz) / 3
        if c === nothing || g === nothing
            say(@sprintf("   %-6s %8.3f %8.3f   WTE-GPU %8.3f (%.1f s)", m, dft, mp0, kw, w.t_s))
        else
            kc = (c.kxx + c.kyy + c.kzz) / 3; kg = (g.kxx + g.kyy + g.kzz) / 3
            say(@sprintf("   %-6s %8.3f %8.3f   WTE-GPU %8.3f (%.1f s) | RTA GPU %8.3f (%.1f s) CPU %8.3f (%.1f s): rel.diff %.1e, speed-up %.1fx",
                         m, dft, mp0, kw, w.t_s, kg, g.t_s, kc, c.t_s, abs(kg - kc) / kc, c.t_s / g.t_s))
        end
    end
    say("## LiNbO3 (R3c, 10-atom primitive, MACE-MP-0 medium; fc3 2x2x2 (80 atoms), fc2 3x3x3 (270 atoms)); κ_a = xx, κ_c = zz")
    for tag in ("wte12", "wte12_iso")
        rs = sort(filter(x -> x.mat == "ln_mp0" && x.tag == tag, K); by = x -> x.T)
        isempty(rs) && continue
        say("  $tag (WTE: κ = κ_P (Peierls, RTA) + κ_C (coherences))")
        open(joinpath(OUT, "ln_kappa_$(tag).csv"), "w") do f
            println(f, "T,ka,kc,kPa,kPc,kCa,kCc")
            for r in rs
                say(@sprintf("    T = %5.0f K  κ_a = %7.3f  κ_c = %7.3f  (coherence fraction a %.3f, c %.3f)", r.T, r.kxx, r.kzz, r.kCxx / r.kxx, r.kCzz / r.kzz))
                @printf(f, "%g,%g,%g,%g,%g,%g,%g\n", r.T, r.kxx, r.kzz, r.kPxx, r.kPzz, r.kCxx, r.kCzz)
            end
        end
    end
    for (tag, lab) in (("wte8", "mesh 8^3"), ("wte16", "mesh 16^3"), ("lbte12", "LBTE (direct) 12^3"), ("wte12_nac", "WTE 12^3 + NAC (approx. BECs)"), ("wte12_film", "WTE 12^3 + iso, boundary 0.3 um"), ("cpu_rta12_film", "BTE-RTA (CPU) 12^3 + iso, boundary 0.3 um"))
        for r in sort(filter(x -> x.mat == "ln_mp0" && x.tag == tag, K); by = x -> x.T)
            say(@sprintf("  %-34s T = %4.0f K  κ_a = %7.3f  κ_c = %7.3f  (t = %.0f s)", lab, r.T, r.kxx, r.kzz, r.t_s))
        end
    end
    for (m, lab) in (("ln_mpa0", "LiNbO3 MACE-MPA-0 medium"), ("quartz", "α-quartz MACE-MP-0 (12x12x10)"))
        for r in sort(filter(x -> x.mat == m, K); by = x -> x.T)
            say(@sprintf("  %-30s %s T = %4.0f K  κ_a = %7.3f  κ_c = %7.3f", lab, r.tag, r.T, r.kxx, r.kzz))
        end
    end
    g = kget(K, "ln_mp0", "gpu_rta12_iso", 300.0); c = kget(K, "ln_mp0", "cpu_rta12_iso", 300.0)
    (g !== nothing && c !== nothing) && say(@sprintf("  LN BTE-RTA+iso 12^3 (5 temperatures), 300 K: GPU κ_a %.4f κ_c %.4f (%.1f s) vs CPU (16 threads) κ_a %.4f κ_c %.4f (%.1f s): speed-up %.1fx",
                                                     g.kxx, g.kzz, g.t_s, c.kxx, c.kzz, c.t_s, c.t_s / g.t_s))
    say("  experiment 300 K: congruent LN κ_a ≈ 3.9-4.4, κ_c ≈ 4.6-5.2 (Yao et al. 2008); stoichiometric κ_ab = 4.0±0.8 (FDTR, Zhou et al. 2026);")
    say("  α-quartz κ_a = 6.2, κ_c = 10.4 (300 K); fused silica 1.38.")
    close(io)
end

# ====================================================================================================== g4cmp
"g4params.csv -> Dict(mat => Dict(quantity => value)) plus decay rows"
function read_g4()
    f = joinpath(OUT, "g4params.csv"); d = Dict{String, Dict{String, Any}}()
    isfile(f) || return d
    for l in Iterators.drop(eachline(f), 1)
        m, q, v = split(l, ','; limit = 3)
        dd = get!(d, m, Dict{String, Any}())
        if q == "decay_row"
            push!(get!(dd, "rows", Any[]), split(v, '|'))
        else
            dd[q] = parse(Float64, v)
        end
    end
    d
end
function g4cmp()
    io, say = logger(joinpath(OUT, "g4cmp_params.txt"))
    G = read_g4()
    say("# G4CMP phonon parameters from phono3py (MACE-MP-0 FC2/FC3).  G4CMP conventions (G4CMPPhononScattering / G4CMPAnharmonicDecay):")
    say("# isotope rate = scat · ν⁴, anharmonic LA decay rate = decay · ν⁵, ν = E/h in Hz.  phono3py 1/τ = 2Γ·2π·1e12 (Γ = imag self-energy, THz).")
    say("# Tamura 1985 (Si, 1 THz): scat 2.43e-42 s³, decay 7.41e-56 s⁴; G4CMP Si: decayTT 0.74; Tamura & Maris branching LA→TA+TA 0.796.")
    for m in ("si", "ln_mp0")
        haskey(G, m) || continue
        g = G[m]
        haskey(g, "A_s3") && say(@sprintf("## %-6s isotope: A = %.3g s³ (slope %.2f, ideal 4; per mode ST %.3g FT %.3g L %.3g; fit below %.2f THz)",
                                       m, g["A_s3"], g["A_slope"], g["A_ST"], g["A_FT"], g["A_L"], g["A_fmax_THz"]))
        haskey(g, "B_s4") && say(@sprintf("## %-6s LA decay (T = 0): B = %.3g s⁴ (log-log slope %.2f, ideal 5), decayTT = %.3f", m, g["B_s4"], g["B_slope"], g["decayTT"]))
        for r in get(g, "rows", Any[])
            say("     dir ", r[1], " n=", r[2], @sprintf(": ν = %.3f THz, rate = %.3g /s, B_loc = %.3g, TT %.3f LT %.3f opt %.3f", parse(Float64, r[3]), parse(Float64, r[4]),
                parse(Float64, r[4]) / (parse(Float64, r[3]) * 1e12)^5, parse(Float64, r[5]), parse(Float64, r[6]), parse(Float64, r[7])))
        end
    end
    if haskey(G, "si") && haskey(G["si"], "A_s3")
        say(@sprintf("   Si validation: A(phono3py, natural isotopes) / A(Tamura) = %.2f", G["si"]["A_s3"] / 2.43e-42))
        haskey(G["si"], "B_s4") && say(@sprintf("                  B(phono3py) / B(Tamura) = %.2f; decayTT %.2f vs 0.74 (G4CMP) / 0.796 (Tamura)", G["si"]["B_s4"] / 7.41e-56, G["si"]["decayTT"]))
        hf = joinpath(OUT, "harmonic_si.csv")
        if isfile(hf)
            vx = parse.(Float64, split(first(filter(l -> startswith(l, "v_x"), readlines(hf))), ',')[2:4])
            rT = vx[1] / 5840.0; rL = vx[3] / 8430.0
            say(@sprintf("   MACE-MP-0 Si is soft: v_T[100] = %.0f (exp 5840), v_L[100] = %.0f (exp 8430) m/s; Raman 373 vs 520 cm^-1.", vx[1], vx[3]))
            say(@sprintf("   Correcting by the Debye scalings A ∝ <v^-3> (T-dominated: x %.2f) and B ∝ v_L^-5 (x %.2f): A_corr/A_Tamura = %.2f, B_corr/B_Tamura = %.2f",
                         rT^3, rL^5, G["si"]["A_s3"] * rT^3 / 2.43e-42, get(G["si"], "B_s4", NaN) * rL^5 / 7.41e-56))
        end
    end
    # LN config
    eff = isfile(joinpath(OUT, "elastic_eff.txt")) ? parse.(Float64, split(readline(joinpath(OUT, "elastic_eff.txt")))) : nothing
    Cnp = collect(LN_OGI.C)                                    # piezo-free (Ogi); G4CMP has no piezo coupling
    Cuse = eff === nothing ? Cnp : eff[1:6]
    Ceff = LP.trigonal_C((Cuse .* 1e9)...)
    m = LP.Elastic(Ceff, LN_OGI.ρ)
    fr, _, vm = LP.mode_fractions(m; N = 40000)
    lame = LP.iso_average_lame(Ceff)
    # β, γ (third-order) are not known for LN: scale Si's G4CMP (β, γ) = (-42.9, -94.5) GPa by μ_LN/μ_Si (flagged)
    μSi = 68.0e9
    dyn = (-42.9 * lame.μ / μSi, -94.5 * lame.μ / μSi, lame.λ / 1e9, lame.μ / 1e9)
    gl = get(G, "ln_mp0", Dict{String, Any}())
    A = get(gl, "A_s3", NaN); B = get(gl, "B_s4", NaN); TT = get(gl, "decayTT", NaN)
    Aok = isfinite(A); Bok = isfinite(B) && B > 0; TTok = isfinite(TT)
    Ause = Aok ? A : 3.0e-42; Buse = Bok ? B : 3.0e-55; TTuse = TTok ? TT : 0.7
    θ = LP.debye_temperature(vm, LN_NAT)
    fD = haskey(gl, "acoustic_max_THz") ? gl["acoustic_max_THz"] : θ * 1.380649e-23 / 6.62607015e-34 / 1e12
    vL = mean(LP.phase_velocities(m, n)[3] for n in LP.sphere_points(2000)); vT = mean(LP.phase_velocities(m, n)[1] for n in LP.sphere_points(2000))
    C6 = Ceff ./ 1e9
    txt = LP.g4cmp_config(; name = "LiNbO3",
        header = ["LiNbO3 (congruent, R3c) G4CMP lattice -- written by scripts/82_ln_phonon.jl g4cmp",
                  "stiffness: $(eff === nothing ? "Ogi et al. 2002 (RUS), piezo-free" : "effective piezo-stiffened fit to Ogi 2002 + Kushibiki 1999 (G4CMP has no piezo term)")",
                  "scat/decay/decayTT: phono3py (MACE-MP-0 FC3) $(Aok ? "" : "[A placeholder] ")$(Bok ? "" : "[B placeholder] ")$(TTok ? "" : "[TT placeholder]")",
                  "LDOS/STDOS/FTDOS: Debye-limit <v^-3> fractions of these Cij; dyn beta,gamma scaled from Si by mu (no LN data; flagged)"],
        lattice_line = "rhombohedral 5.4944 Ang 55.87 deg",
        Cvoigt_GPa = Dict((1, 1) => C6[1, 1], (1, 2) => C6[1, 2], (1, 3) => C6[1, 3], (1, 4) => C6[1, 4], (3, 3) => C6[3, 3], (4, 4) => C6[4, 4], (6, 6) => C6[6, 6]),
        dyn_GPa = dyn, scat_s3 = Ause, decay_s4 = Buse, decayTT = TTuse, fr = fr, debye_THz = fD, vsound = vL, vtrans = vT)
    mkpath(joinpath(@__DIR__, "..", "phonon", "g4cmp", "CrystalMaps", "LiNbO3"))
    write(joinpath(@__DIR__, "..", "phonon", "g4cmp", "CrystalMaps", "LiNbO3", "config.txt"), txt)
    write(joinpath(OUT, "g4cmp_LiNbO3_config.txt"), txt)
    say("## LiNbO3 G4CMP config (phonon/g4cmp/CrystalMaps/LiNbO3/config.txt):")
    for l in split(txt, '\n'); isempty(l) || say("   ", l); end
    # acoustic-mismatch interface transmission (normal incidence, energy) for the MC
    ZLN = LN_OGI.ρ .* (vT, vL); ZOx = 2200.0 .* (3760.0, 5970.0); ZSi = SI_ρ .* (5840.0, 8430.0)
    tr(a, b) = 4a * b / (a + b)^2
    say(@sprintf("## AMM normal-incidence energy transmission: LN/SiO2 T %.3f L %.3f; SiO2/Si T %.3f L %.3f", tr(ZLN[1], ZOx[1]), tr(ZLN[2], ZOx[2]), tr(ZOx[1], ZSi[1]), tr(ZOx[2], ZSi[2])))
    close(io)
end

# ====================================================================================================== thermal
# Thermo-optic coefficients at 1550 nm, 300 K: dn_e/dT = 3.34e-5 /K, dn_o/dT ≈ 0 (Moretti et al., J. Phys. D 38, 3341 (2005));
# fused silica dn/dT = 0.95e-5 /K (Leviton & Frey 2006, ~1.5 um).  Low T: dn/dT ∝ C_V(T) (Debye, θ = 580 K); checked against the
# TFLN MZI of Han et al., COL 23, 051302 (2025): effective TOC 5.3e-8 /K at 10 K (Debye ratio gives 1.6e-8).
debye_cv(T, θ) = (x = θ / T; n = 400; s = 0.0; for i in 1:n; u = (i - 0.5) * x / n; s += u^4 * exp(u) / expm1(u)^2; end; 3 * (T / θ)^3 * s * x / n * 3)
const θLN = 580.0
dne_dT(T) = 3.34e-5 * debye_cv(T, θLN) / debye_cv(300.0, θLN)
dns_dT(T) = 0.95e-5 * (T >= 300 ? 1.0 : T <= 4 ? 0.0 : max(0.0, (T - 4) / 296)^1.5)    # crude: silica dn/dT ~ 0 below ~10 K
Δn_e(T0, T1) = (n = 200; h = (T1 - T0) / n; sum(dne_dT(T0 + (i - 0.5) * h) for i in 1:n) * h)
Δn_s(T0, T1) = (n = 200; h = (T1 - T0) / n; sum(dns_dT(T0 + (i - 0.5) * h) for i in 1:n) * h)
# heat capacities (J/kg/K): LN 648 at 300 K (Cp 95.8 J/mol/K, M = 147.85 g/mol), Debye-scaled below; SiO2 740 at 300 K
cp_LN(T) = 648.0 * debye_cv(T, θLN) / debye_cv(300.0, θLN)
# thermal conductivities (W/mK) used for the stack
"κ of fused silica vs T (Zeller & Pohl 1971 / Cahill & Pohl 1987, piecewise log interpolation)."
function κ_silica(T)
    Td = [0.1, 0.3, 1.0, 2.0, 4.0, 10.0, 20.0, 50.0, 100.0, 200.0, 300.0]
    κd = [2.5e-4, 2.2e-3, 0.025, 0.07, 0.11, 0.13, 0.15, 0.40, 0.75, 1.15, 1.38]
    T <= Td[1] && return κd[1]; T >= Td[end] && return κd[end]
    i = findlast(<=(T), Td); t = log(T / Td[i]) / log(Td[i+1] / Td[i]); exp(log(κd[i]) + t * log(κd[i+1] / κd[i]))
end
"κ of a 500-um Si substrate vs T (Glassbrenner & Slack 1964 bulk above 30 K; boundary-limited Casimir regime below)."
function κ_si(T)
    Td = [1.0, 2.0, 4.0, 10.0, 20.0, 30.0, 50.0, 100.0, 200.0, 300.0]
    κd = [5.0, 40.0, 300.0, 2000.0, 4000.0, 4000.0, 2800.0, 950.0, 270.0, 148.0]
    T <= Td[1] && return κd[1] * T^3; T >= Td[end] && return κd[end]
    i = findlast(<=(T), Td); t = log(T / Td[i]) / log(Td[i+1] / Td[i]); exp(log(κd[i]) + t * log(κd[i+1] / κd[i]))
end
"Boundary-limited (Casimir) κ of the LN film below 10 K: (1/3) C_V v_m ℓ with ℓ = t = 0.3 um, Debye C_V (θ = 580 K), v_m = 4444 m/s."
κ_casimir(T; ℓ = 0.3e-6) = LN_NAT * 1.380649e-23 * debye_cv(T, θLN) * 4444.0 * ℓ / 3
function κ_lnfilm(T, K)
    T < 10 && return (κ_casimir(T), κ_casimir(T))     # the 12^3 q-mesh has no states below ~0.4 THz: phono3py film κ unreliable < 10 K
    # phono3py thin-film result (boundary mfp 0.3 um, isotopes) scaled to experiment at 300 K; fallback: bulk exp. x 0.7
    rs = sort(filter(x -> x.mat == "ln_mp0" && x.tag == "wte12_film", K); by = x -> x.T)
    isempty(rs) && (rs = sort(filter(x -> x.mat == "ln_mp0" && x.tag == "cpu_rta12_film", K); by = x -> x.T))
    b = sort(filter(x -> x.mat == "ln_mp0" && x.tag == "wte12_iso", K); by = x -> x.T)
    if length(rs) >= 2 && !isempty(b)
        b300 = kget(K, "ln_mp0", "wte12_iso", 300.0)
        s = b300 === nothing ? 1.0 : 4.2 / b300.kxx                     # anchor bulk κ_a(300 K) to experiment
        Ts = [r.T for r in rs]; ka = [r.kxx for r in rs]; kc = [r.kzz for r in rs]
        f(v) = T <= Ts[1] ? v[1] * (T / Ts[1])^3 : T >= Ts[end] ? v[end] : (i = findlast(<=(T), Ts); t = log(T / Ts[i]) / log(Ts[i+1] / Ts[i]); exp(log(v[i]) + t * log(v[i+1] / v[i])))
        return (s * f(ka), s * f(kc))
    end
    T >= 300 ? (2.9, 3.6) : (2.9 * min(1.0, (T / 50)^2), 3.6 * min(1.0, (T / 50)^2))
end
function thermal()
    K = read_kappa()
    io, say = logger(joinpath(OUT, "thermal.txt"))
    say("# Thermo-optic detuning budget of the quasi-BIC LN metasurfaces (X-cut LNOI: LN 0.3 um / SiO2 BOX / Si 500 um, sink at T0)")
    rc = joinpath(OUT, "thermo_rcwa.txt"); dλ = Dict{String, NTuple{2, Float64}}()
    S = isfile(rc) ? readlines(rc) : String[]
    for (i, l) in enumerate(S)
        startswith(l, "## ") || continue
        m = match(r"dλr/dn_e = ([-\d.]+) nm.*dλr/dn_SiO2 = ([-\d.]+) nm", S[i+1])
        dλ[occursin("recommended", l) ? "rec" : "spdc"] = (parse(Float64, m[1]), parse(Float64, m[2]))
    end
    isempty(dλ) && (dλ["rec"] = (575.0, 150.0); dλ["spdc"] = (575.0, 150.0))
    say(@sprintf("  RCWA (82b): dλr/dn_e = %.0f nm, dλr/dn_SiO2 = %.0f nm (both designs; y-pol FF probes n_e); dλr/dn_o ≈ 0", dλ["rec"]...))
    say("  expansion: period/widths (lab x = crystal y) follow the Si substrate (α_Si 2.6e-6 /K); thickness (crystal x) free, α_a 1.54e-5 /K")
    say("  (tolerance.txt: dλr/dΛ = 1.38, dλr/dt = 0.85)")
    designs = (("recommended dimer α=0.15", "rec", 2260.0, 0.91659), ("SPDC-best dimer α=0.1", "spdc", 5650.0, 0.91246))
    dλdT(T, key) = dλ[key][1] * dne_dT(T) + dλ[key][2] * dns_dT(T) + 1.38 * 916.0 * 2.6e-6 * min(1.0, debye_cv(T, 645.0) / debye_cv(300.0, 645.0)) +
                   0.85 * 300.0 * 1.54e-5 * min(1.0, debye_cv(T, θLN) / debye_cv(300.0, θLN))
    say(@sprintf("  dλr/dT at 300 K: %.4f nm/K (n_e %.4f, SiO2 %.4f, expansion %.4f)", dλdT(300.0, "rec"), dλ["rec"][1] * dne_dT(300.0), dλ["rec"][2] * dns_dT(300.0),
                 dλdT(300.0, "rec") - dλ["rec"][1] * dne_dT(300.0) - dλ["rec"][2] * dns_dT(300.0)))
    shift(T0, T1, key) = (n = 100; h = (T1 - T0) / n; sum(dλdT(T0 + (i - 0.5) * h, key) for i in 1:n) * h)
    ws = (10e-6, 30e-6, 100e-6)
    tbox = 4.7e-6
    function Rth(T, w)                                  # beam-averaged ΔT per absorbed W at temperature T (κ at T)
        ka, kc = κ_lnfilm(T, K); fill = 0.65           # etched dimer: LN fill factor ~ f (2 - α)/2
        layers = [(0.3e-6, fill * sqrt(ka * kc), fill * ka), (tbox, κ_silica(T), κ_silica(T)), (500e-6, κ_si(T), κ_si(T))]
        rs = collect(range(0, 3w, length = 61)); dT = LP.layered_dT(layers, w, rs)
        wgt = exp.(-(rs ./ w) .^ 2) .* rs
        sum(dT .* wgt) / sum(wgt)
    end
    say("## thermal resistance (beam-averaged ΔT per absorbed watt, K/W); LN film κ from phono3py (film, iso) scaled to κ_a(300 K) = 4.2;")
    say("   SiO2 BOX 4.7 um (Zeller-Pohl / Cahill-Pohl), Si 500 um (Glassbrenner-Slack), isothermal sink below the Si; no Kapitza resistance")
    Ts0 = (300.0, 77.0, 4.0, 1.0)
    for T in Ts0
        ka, kc = κ_lnfilm(T, K)
        say(@sprintf("   T0 = %5.1f K: κ_LN film (a, c) = %.3g, %.3g; κ_SiO2 = %.3g; κ_Si = %.3g | R_th(w = 10/30/100 um) = %s", T, ka, kc, κ_silica(T), κ_si(T),
                     join([@sprintf("%.3g", Rth(T, w)) for w in ws], " / ")))
    end
    # absorbed fraction brackets
    # (i) intrinsic: LN material absorption at 1550 ~ 1e-4 /cm (Q_abs ~ 1e8-1e9 in TFLN rings) -> A ≈ 2 Q / Q_abs with Q_abs = 2π n / (λ α)
    say("## max CW pump (W, incident) before the thermal shift exceeds one resonance linewidth λ/Q (self-consistent, κ(T), dn/dT(T))")
    say("   absorbed fraction A: (i) intrinsic LN, Q_abs = 1e8 → A = 2Q/Q_abs; (ii) A = 1e-3 (surface/defect absorption); (iii) all non-radiative")
    say("   loss of the Q-capped model absorptive (Q_loss = 2e3: A = 4 Q_r Q_l/(Q_r + Q_l)^2 ≈ 1 near critical coupling → take A = 0.5)")
    open(joinpath(OUT, "thermal_limits.csv"), "w") do f
        println(f, "design,T0,w_um,A,Rth_KW,dTmax_K,Pmax_W")
        for (lab, key, Q, Λ) in designs
            lw = 1550.0 / Q
            say(@sprintf("  %s (Q = %.0f, linewidth %.3f nm)", lab, Q, lw))
            for T0 in Ts0
                # temperature rise ΔT* at which the integrated shift = one linewidth
                lo, hi = 0.0, 2000.0
                for _ in 1:60
                    mid = (lo + hi) / 2; shift(T0, T0 + mid, key) < lw ? (lo = mid) : (hi = mid)
                end
                dTm = lo
                parts = String[]
                for w in ws
                    Rm = Rth(T0 + dTm / 2, w)          # κ at the mean film temperature (Kirchhoff-type approximation)
                    for (A, an) in ((2Q / 1e8, "i"), (1e-3, "ii"), (0.5, "iii"))
                        P = dTm / (Rm * A)
                        @printf(f, "%s,%g,%g,%g,%g,%g,%g\n", key, T0, w * 1e6, A, Rm, dTm, P)
                        w == 30e-6 && push!(parts, @sprintf("%s: %.3g W", an, P))
                    end
                end
                say(@sprintf("    T0 = %5.1f K: ΔT_max = %8.3f K; R_th(30 um) = %.3g K/W; P_max (w = 30 um) %s", T0, dTm, Rth(T0 + dTm / 2, 30e-6), join(parts, ", ")))
            end
        end
    end
    # pulsed: adiabatic heating of the LN film in the beam during one pulse (no diffusion: pulse << τ_diff = t²/D)
    say("## pulsed pump: single-pulse adiabatic heating of the illuminated LN film (ρ c_p V), V = π w² t_LN, A = 1e-3, w = 30 um")
    for T0 in (300.0, 4.0)
        # energy that raises the film by ΔT (integral of c_p)
        E(ΔT) = (n = 200; h = ΔT / n; LN_OGI.ρ * π * (30e-6)^2 * 0.3e-6 * sum(cp_LN(T0 + (i - 0.5) * h) for i in 1:n) * h) / 1e-3
        for (lab, key, Q, Λ) in designs
            lw = 1550.0 / Q
            lo, hi = 0.0, 2000.0
            for _ in 1:60; mid = (lo + hi) / 2; shift(T0, T0 + mid, key) < lw ? (lo = mid) : (hi = mid); end
            say(@sprintf("   T0 = %5.1f K %-26s ΔT_max %.3g K → incident pulse energy limit %.3g J (c_p(T0) = %.3g J/kg/K); τ_diff(film→BOX) ≈ %.2g s",
                         T0, lab, lo, E(lo), cp_LN(T0), (0.3e-6)^2 / (κ_lnfilm(T0, K)[1] / (LN_OGI.ρ * cp_LN(T0)))))
        end
    end
    say("## pyroelectric caution: p ≈ -83 µC/m²K (proper, Lang 2005); a uniform ΔT = 1 K on an X-cut film gives in-plane P_s change along c;")
    say(@sprintf("   bound surface charge on the film ends σ = |p| ΔT = %.2g C/m² per K → field in LN ~ σ/(ε0 ε33) = %.2g V/m per K (if uncompensated);", 83e-6, 83e-6 / (8.854e-12 * 28)))
    say("   Δn_e = -½ n_e³ r33 E ≈ " * @sprintf("%.2g", 0.5 * 2.138^3 * 30.8e-12 * 83e-6 / (8.854e-12 * 28)) * " per K (r33 = 30.8 pm/V) — exceeds dn_e/dT unless screened; at cryo pyro discharges dominate >100 K (Thiele et al. 2024).")
    close(io)
end

# ====================================================================================================== mc
const MCDIR = joinpath(OUT, "mc")
const DET_POS = ["x=20", "x=50", "x=100", "x=200", "y(c)=50"]          # SNSPD centres (um from the hot spot): lab x = crystal y, lab y = c
const TWO_DELTA = 3.0                                                     # NbN 2Δ ≈ 3.5 k Tc (Tc ≈ 10 K) ≈ 3 meV
function mc()
    io, say = logger(joinpath(OUT, "mc.txt"))
    say("# G4CMP 8.x Monte Carlo (phonon/g4cmp/lnoi_phonon): X-cut LNOI LN 0.3 um / SiO2 BOX / Si 500 um / Cu sink, 1 mm lateral,")
    say("# NbN SNSPD pads 10x10 um on the LN surface (absorb p = 0.6 per hit), hot spot: Gaussian w = 3 um, one phonon per event,")
    say("# mode drawn from the LN DOS fractions; LN lattice from g4cmp_LiNbO3_config.txt; BOX = isotropic SiO2 lattice; 1 K (phonon physics T-independent).")
    say(@sprintf("# 'useful' phonon at a sensor: E > 2Δ(NbN) ≈ %.1f meV.  Interfaces: specular/diffuse fraction 'spec', LN|SiO2 and SiO2|Si reflect with R, else transmit.", TWO_DELTA))
    isdir(MCDIR) || (say("  (no MC output)"); close(io); return)
    tags = unique([replace(f, r"_s\d+\.csv$" => "") for f in readdir(MCDIR) if occursin(r"_s\d+\.csv$", f)])
    open(joinpath(OUT, "mc_summary.csv"), "w") do fs
        println(fs, "case,events,created_per_event,fdet,fsink,ftimeout,Edet_frac,Esink_frac,det,hits_per_1e3,median_t_ns,p10_t_ns,mean_E_meV,frac_above_2D")
        for tag in sort(tags)
            fh = filter(f -> startswith(f, tag * "_s") && endswith(f, ".csv"), readdir(MCDIR))
            H = reduce(vcat, [readdlm(joinpath(MCDIR, f), ','; skipstart = 1) for f in fh if filesize(joinpath(MCDIR, f)) > 60]; init = Matrix{Any}(undef, 0, 11))
            Ev = reduce(vcat, [readdlm(joinpath(MCDIR, f * ".events"), ','; skipstart = 1) for f in fh if isfile(joinpath(MCDIR, f * ".events"))]; init = Matrix{Any}(undef, 0, 11))
            nev = size(Ev, 1); nev == 0 && continue
            E0 = sum(Float64.(Ev[:, 8:11])); cre = mean(Float64.(Ev[:, 2]))
            fdet = sum(Ev[:, 4]) / sum(Ev[:, 2]); fsink = sum(Ev[:, 5]) / sum(Ev[:, 2]); fto = sum(Ev[:, 7]) / sum(Ev[:, 2])
            say(@sprintf("## %-12s %6d events: %.1f phonons/event after down-conversion; energy fractions: sensors %.4f, sink %.4f, timeout %.4f, other %.4f",
                         tag, nev, cre, sum(Ev[:, 8]) / E0, sum(Ev[:, 9]) / E0, sum(Ev[:, 11]) / E0, sum(Ev[:, 10]) / E0))
            for (k, dn) in enumerate(DET_POS)
                sel = [H[i, 4] == "SNSPD" && H[i, 5] == k - 1 for i in 1:size(H, 1)]
                t = Float64.(H[sel, 7]); E = Float64.(H[sel, 6])
                n = length(t)
                if n == 0
                    say(@sprintf("   %-8s no hits", dn)); continue
                end
                fa = count(>(TWO_DELTA), E) / n
                say(@sprintf("   %-8s hits/1000 ev %7.2f  t median %8.1f ns (10%% %7.1f, 90%% %8.1f)  <E> %.2f meV, E > 2Δ: %.3f; energy fraction on this pad %.2e", dn, 1000n / nev, median(t),
                             quantile(t, 0.1), quantile(t, 0.9), mean(E), fa, sum(E) / E0))
                @printf(fs, "%s,%d,%.3f,%.5f,%.5f,%.5f,%.5f,%.5f,%s,%.4f,%.2f,%.2f,%.3f,%.4f\n", tag, nev, cre, fdet, fsink, fto, sum(Ev[:, 8]) / E0, sum(Ev[:, 9]) / E0, dn,
                        1000n / nev, median(t), quantile(t, 0.1), mean(E), fa)
                # histograms for the paper (first 3 detectors of the base case)
                if tag in ("E15_box2", "T20_box2")
                    tb = exp10.(range(0, 4.3, length = 44)); ht = [count(x -> tb[j] <= x < tb[j+1], t) / nev for j in 1:length(tb)-1]
                    writedlm(joinpath(OUT, "mc_t_$(tag)_d$(k-1).csv"), hcat(sqrt.(tb[1:end-1] .* tb[2:end]), ht), ',')
                    eb = 0:0.5:20; he = [count(x -> eb[j] <= x < eb[j+1], E) / nev for j in 1:length(eb)-1]
                    writedlm(joinpath(OUT, "mc_E_$(tag)_d$(k-1).csv"), hcat(eb[1:end-1] .+ 0.25, he), ',')
                end
            end
            # down-conversion: created-phonon spectrum vs sink-absorbed spectrum (summed over seeds)
            sp = [readdlm(joinpath(MCDIR, f * ".spec"), ','; skipstart = 1) for f in fh if isfile(joinpath(MCDIR, f * ".spec"))]
            if !isempty(sp)
                S = sum(sp); S[:, 1] ./= length(sp); writedlm(joinpath(OUT, "mc_spec_$(tag).csv"), S ./ [1 nev nev nev], ',')
                Ec = sum(S[:, 1] .* S[:, 2]) / sum(S[:, 2]); Ed = sum(S[:, 3]) > 0 ? sum(S[:, 1] .* S[:, 3]) / sum(S[:, 3]) : NaN
                Es = sum(S[:, 4]) > 0 ? sum(S[:, 1] .* S[:, 4]) / sum(S[:, 4]) : NaN
                say(@sprintf("   spectra: mean E of created phonons %.2f meV, absorbed in sensors %.2f meV, in sink %.2f meV", Ec, Ed, Es))
            end
        end
    end
    close(io)
end

# ====================================================================================================== export
function wdat(name, hdr, M)
    open(joinpath(TEX, name), "w") do io
        println(io, hdr)
        for r in eachrow(M); println(io, join([@sprintf("%.6g", x) for x in r], " ")); end
    end
    println("wrote $name ($(size(M, 1)) rows)")
end
rcsv(f; skip = 1) = (p = joinpath(OUT, f); isfile(p) ? readdlm(p, ','; skipstart = skip) : nothing)
function export_tex()
    mkpath(TEX)
    for tag in ("wte12", "wte12_iso")
        D = rcsv("ln_kappa_$(tag).csv"); D === nothing || wdat("ln_ph_kappa_$(tag).dat", "T ka kc kPa kPc kCa kCc", Float64.(D))
    end
    K = read_kappa()
    rs = sort(filter(x -> x.mat == "ln_mp0" && x.tag == "cpu_rta12_film" && x.T >= 10, K); by = x -> x.T)
    isempty(rs) || wdat("ln_ph_kappa_film.dat", "T ka kc", [r.T for r in rs, _ in 1:1] |> M -> hcat(M, [r.kxx for r in rs], [r.kzz for r in rs]))
    Tc = exp10.(range(0, 1, length = 11)); wdat("ln_ph_kappa_casimir.dat", "T k", hcat(Tc, κ_casimir.(Tc)))
    for ax in ("o", "e")
        D = rcsv("ir_eps_$(ax).csv"); D === nothing && continue
        M = Float64.(D); M[:, 2:4] .= clamp.(M[:, 2:4], -60, 120)
        wdat("ln_ph_ir_$(ax).dat", "nu re im reold", M)
    end
    D = rcsv("vg_inplane.csv"); D === nothing || wdat("ln_ph_vg.dat", "ang vST vFT vL gST gFT gL", Float64.(D))
    for (m, t) in (("ln_mp0", ""),)
        f = joinpath(OUT, "band_$(m)$(t).csv")
        if isfile(f)
            B = readdlm(f, ','); B[:, 2:end] .*= 33.35641        # THz -> cm^-1
            wdat("ln_ph_band.dat", "x " * join(["b$i" for i in 1:size(B, 2)-1], " "), B)
        end
    end
    for tag in ("piezo", "nopiezo")
        f = joinpath(OUT, "caustic_$(tag)_all.csv"); isfile(f) || continue
        H = readdlm(f, ','); n = size(H, 1); k = 2; m = n ÷ k
        Hs = [sum(H[(i-1)*k+1:i*k, (j-1)*k+1:j*k]) for i in 1:m, j in 1:m]; Hs ./= mean(Hs[Hs .> 0])
        rows = [(-1 + (j - 0.5) * 2 / m, -1 + (i - 0.5) * 2 / m, log10(max(Hs[i, j], 1e-2))) for i in 1:m for j in 1:m]
        open(joinpath(TEX, "ln_ph_caustic_$(tag).dat"), "w") do io
            println(io, "x y logI")
            for i in 1:m
                for j in 1:m; r = rows[(i-1)*m+j]; @printf(io, "%.4f %.4f %.4f\n", r...); end
                println(io)
            end
        end
        println("wrote ln_ph_caustic_$(tag).dat")
    end
    D = rcsv("thermal_limits.csv")
    if D !== nothing
        sel = [D[i, 3] == 30 && D[i, 4] == 1e-3 for i in 1:size(D, 1)]
        for key in ("rec", "spdc")
            M = Float64.(D[sel .& (D[:, 1] .== key), 2:7]); wdat("ln_ph_thermal_$(key).dat", "T0 w A Rth dTmax Pmax", M)
        end
    end
    for tag in ("E15_box2", "T20_box2")
        ts = [rcsv("mc_t_$(tag)_d$(k).csv"; skip = 0) for k in 0:4]; Es = [rcsv("mc_E_$(tag)_d$(k).csv"; skip = 0) for k in 0:4]
        if all(!isnothing, ts)
            wdat("ln_ph_mc_t_$(tag).dat", "t d0 d1 d2 d3 d4", hcat(ts[1][:, 1], [t[:, 2] for t in ts]...))
            wdat("ln_ph_mc_E_$(tag).dat", "E d0 d1 d2 d3 d4", hcat(Es[1][:, 1], [e[:, 2] for e in Es]...))
        end
        S = rcsv("mc_spec_$(tag).csv"; skip = 0)
        S === nothing || wdat("ln_ph_mc_spec_$(tag).dat", "E created det sink", Float64.(S[1:min(end, 80), :]))
    end
end

# ====================================================================================================== summary
function summary()
    io, say = logger(joinpath(OUT, "summary.txt"))
    say("# LiNbO3 phonons and thermal transport (scripts/82_ln_phonon.jl; phonon/ph3 on the GB10; phonon/g4cmp)")
    for f in ("ir_model.txt", "elastic.txt", "kappa.txt", "g4cmp_params.txt", "thermal.txt", "mc.txt", "thermo_rcwa.txt")
        p = joinpath(OUT, f); isfile(p) || continue
        say("\n==================== ", f)
        for l in eachline(p); say(l); end
    end
    for d in ("ln_mp0", "si")
        p = joinpath(OUT, d, "log.txt"); isfile(p) || continue
        say("\n==================== ", d, "/log.txt (phono3py / MLIP log)")
        for l in eachline(p); say(l); end
    end
    close(io)
end

# ====================================================================================================== dispatch
const SECTIONS = Dict("elastic" => elastic, "ir" => ir, "kappa" => kappa, "g4cmp" => g4cmp, "thermal" => thermal, "mc" => mc, "export" => export_tex, "summary" => summary)
if SECTION == "all"
    for s in ("elastic", "ir", "kappa", "g4cmp", "thermal", "mc", "export", "summary"); @time SECTIONS[s](); end
else
    @time SECTIONS[SECTION]()
end
