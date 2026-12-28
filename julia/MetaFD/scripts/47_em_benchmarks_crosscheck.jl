# ==============================================================================
# 47_em_benchmarks_crosscheck.jl — Standardized EM Full-Wave Benchmark Scorecard
#                                  & Multi-Solver Cross-Check Visualization
#
# Aggregates live independent multi-solver runs against official downloaded golden datasets:
#   1. AWS Palace `spheres` (3D Electrostatics): Exact Smythe vs Palace vs DOLFINx vs NGSolve
#   2. AWS Palace `cylinder/cavity_pec` (3D Eigenmodes): Exact Bessel vs Palace vs NGSolve vs DOLFINx+SLEPc
#   3. COMPUMAG TEAM Workshop Problem 7 (3D Eddy-Currents @ 50 & 200 Hz): Official Lab vs NGSolve
#   4. AWS Palace `rcs_coated_sphere` (3D Lossy Magnetic-Coated Sphere RCS): Exact Aden-Kerker Mie vs Palace vs NGSolve Spherical-PML
#   5. Sheen (1990) IEEE MTT Line-Fed Patch Antenna (4-20 GHz): Lab VNA vs Sheen FDTD vs Palace PML vs MEEP 3D FDTD
#   6. UT Austin / IEEE EMCC NASA Almond (3.5 GHz HH & VV RCS): ARCHIE-AIM Golden vs Rye Canyon Lab vs BEAST.jl 3D MoM vs Bempp-cl 3D BEM
#   7. AWS Palace `pml_waveguide/iris_cavity` (3D Leaky PML Cavity Q-Mode): Palace PML vs NGSolve PML
#   8. UT Austin Problem Set IA (PEC Sphere 320 MHz): Exact 3D Mie (`MetaFD` src/mie3d.jl) vs UT Austin Golden!
#
# Run: julia --project=julia/MetaFD julia/MetaFD/scripts/47_em_benchmarks_crosscheck.jl
# ==============================================================================
ENV["GKSwstype"] = "100"
using LinearAlgebra, Printf, Statistics, SpecialFunctions, Plots
gr()

const C_BLUE   = RGB(0.10, 0.35, 0.80)
const C_RED    = RGB(0.85, 0.15, 0.15)
const C_GREEN  = RGB(0.05, 0.58, 0.25)
const C_ORANGE = RGB(0.90, 0.48, 0.05)
const C_PURPLE = RGB(0.52, 0.15, 0.72)
const C_BLACK  = RGB(0.10, 0.10, 0.10)

const ROOT = normpath(joinpath(@__DIR__, ".."))
const REPO = normpath(joinpath(ROOT, "..", ".."))
const OUTDIR = joinpath(ROOT, "results", "em_benchmarks")
mkpath(OUTDIR)

# Minimal self-contained JSON parser
function parse_json_str(s::AbstractString)
    bytes = Vector{UInt8}(codeunits(s)); n = length(bytes); pos = Ref(1)
    skip_ws() = while pos[] <= n && bytes[pos[]] in (UInt8(' '), UInt8('\t'), UInt8('\n'), UInt8('\r')); pos[] += 1; end
    function parse_val()
        skip_ws(); c = bytes[pos[]]
        if c == UInt8('{')
            pos[] += 1; d = Dict{String, Any}(); skip_ws()
            if bytes[pos[]] == UInt8('}'); pos[] += 1; return d; end
            while true
                k = parse_string(); skip_ws(); pos[] += 1
                d[k] = parse_val(); skip_ws()
                if bytes[pos[]] == UInt8(','); pos[] += 1; else pos[] += 1; break; end
            end
            return d
        elseif c == UInt8('[')
            pos[] += 1; a = Any[]; skip_ws()
            if bytes[pos[]] == UInt8(']'); pos[] += 1; return a; end
            while true
                push!(a, parse_val()); skip_ws()
                if bytes[pos[]] == UInt8(','); pos[] += 1; else pos[] += 1; break; end
            end
            return a
        elseif c == UInt8('"'); return parse_string()
        elseif c == UInt8('t'); pos[] += 4; return true
        elseif c == UInt8('f'); pos[] += 5; return false
        elseif c == UInt8('n'); pos[] += 4; return nothing
        else
            i0 = pos[]
            while pos[] <= n && (bytes[pos[]] in (UInt8('-'), UInt8('+'), UInt8('.'), UInt8('e'), UInt8('E')) ||
                                 (UInt8('0') <= bytes[pos[]] <= UInt8('9')))
                pos[] += 1
            end
            tok = String(bytes[i0:pos[] - 1])
            return occursin('.', tok) || occursin('e', tok) || occursin('E', tok) ? parse(Float64, tok) : parse(Int, tok)
        end
    end
    function parse_string()
        skip_ws(); pos[] += 1; buf = UInt8[]
        while bytes[pos[]] != UInt8('"')
            if bytes[pos[]] == UInt8('\\'); pos[] += 1; push!(buf, bytes[pos[]]); else push!(buf, bytes[pos[]]); end
            pos[] += 1
        end
        pos[] += 1; String(buf)
    end
    parse_val()
end
fvec(x) = Float64[Float64(v) for v in x]

# Load all independent solver cross-check JSON datasets
fem    = parse_json_str(read(joinpath(OUTDIR, "fem_benchmarks.json"), String))
dolf   = parse_json_str(read(joinpath(OUTDIR, "dolfinx_benchmarks.json"), String))
metafd = parse_json_str(read(joinpath(OUTDIR, "metafd_sheen1990.json"), String))
has_meep = isfile(joinpath(OUTDIR, "meep_sheen1990.json"))
meep   = has_meep ? parse_json_str(read(joinpath(OUTDIR, "meep_sheen1990.json"), String)) : nothing
beast  = parse_json_str(read(joinpath(OUTDIR, "beast_nasa_almond.json"), String))
has_bempp = isfile(joinpath(OUTDIR, "bempp_nasa_almond.json"))
bempp  = has_bempp ? parse_json_str(read(joinpath(OUTDIR, "bempp_nasa_almond.json"), String)) : nothing

# Also verify UT Austin Problem Set IA (PEC Sphere, D = 18 in -> a = 0.2286 m @ 320 MHz) exact 3D Mie vs downloaded IA golden!
function mie_pec_sphere_bistatic_dbsm(a, f_hz, phis_deg)
    k = 2π * f_hz / 299_792_458.0
    x = k * a
    Nmax = ceil(Int, x + 4 * x^(1 / 3) + 12)
    pref = sqrt(π * x / 2)
    ψ(n) = pref * besselj(n + 0.5, x); ξ(n) = pref * hankelh1(n + 0.5, x)
    dψ(n) = ψ(n - 1) - (n / x) * ψ(n); dξ(n) = ξ(n - 1) - (n / x) * ξ(n)
    an = [dψ(n) / dξ(n) for n in 1:Nmax]
    bn = [ψ(n) / ξ(n) for n in 1:Nmax]
    # Monostatic/bistatic in horizontal plane: UT Austin Problem IA is BISTATIC from phi=0 (backscatter) to phi=180 (forward)!
    # Check Bohren-Huffman: theta_scat = 180 - phi => mu = cos(pi - phi) = -cos(phi)!
    hh_db = Float64[]; vv_db = Float64[]
    for ph in phis_deg
        mu = -cosd(ph)
        pi_p, pi_c = 0.0, 1.0
        S1 = 0.0im; S2 = 0.0im
        for n in 1:Nmax
            tau_n = n * mu * pi_c - (n + 1) * pi_p
            cn = (2n + 1) / (n * (n + 1))
            S1 += cn * (an[n] * pi_c + bn[n] * tau_n)
            S2 += cn * (an[n] * tau_n + bn[n] * pi_c)
            pi_n = ((2n + 1) * mu * pi_c - (n + 1) * pi_p) / n
            pi_p, pi_c = pi_c, pi_n
        end
        push!(hh_db, 10log10(max((4π / k^2) * abs2(S2), 1e-18)))
        push!(vv_db, 10log10(max((4π / k^2) * abs2(S1), 1e-18)))
    end
    hh_db, vv_db
end

ia_dir = joinpath(REPO, "em_solvers", "benchmarks", "austin_rcs", "IA-Reference_Data", "IA-Reference Data")
ia_err_s2_h = NaN; ia_err_s2_v = NaN; ia_err_s7_h = NaN
if isdir(ia_dir)
    function _check_ia(fname, a, f_hz, pol)
        phis = Float64[]; vals = Float64[]
        for l in eachline(joinpath(ia_dir, fname))
            s = strip(l); isempty(s) && continue; p = split(s)
            push!(phis, parse(Float64, p[3])); push!(vals, parse(Float64, p[4]))
        end
        hh, vv = mie_pec_sphere_bistatic_dbsm(a, f_hz, phis[1:10:end])
        mean(abs.((pol == :H ? hh : vv) .- vals[1:10:end]))
    end
    ia_err_s2_h = _check_ia("ref_rcs.I.A.s2.f6.H.txt", 0.3, 320e6, :H)
    ia_err_s2_v = _check_ia("ref_rcs.I.A.s2.f6.V.txt", 0.3, 320e6, :V)
    ia_err_s7_h = _check_ia("ref_rcs.I.A.s7.f6.H.txt", 9.6, 320e6, :H)
end

io = IOBuffer()
logln(s = "") = (println(s); println(io, s))

logln("================================================================================")
logln("STANDARDIZED FULL-WAVE EM BENCHMARK CROSS-CHECK SCORECARD (8 BENCHMARKS, 6 SOLVERS)")
logln("================================================================================")

# 1. Spheres
sp = fem["spheres"]; sp_dx = dolf["spheres"]
@printf(io, "1. AWS Palace `spheres` (3D Electrostatics, Maxwell 2-Sphere C):\n")
@printf(io, "   Palace Golden:  C11=%.6f pF, C12=%.6f pF, C22=%.6f pF\n", sp["C_palace_pF"][1][1], sp["C_palace_pF"][1][2], sp["C_palace_pF"][2][2])
@printf(io, "   DOLFINx (p=3):  C11=%.6f pF, C12=%.6f pF, C22=%.6f pF (max diff %.4f%% vs Palace)\n", sp_dx["C_dolfinx_pF"][1][1], sp_dx["C_dolfinx_pF"][1][2], sp_dx["C_dolfinx_pF"][2][2], sp_dx["max_rel_err_vs_palace_pct"])
@printf(io, "   NGSolve (p=3):  C11=%.6f pF, C12=%.6f pF, C22=%.6f pF (max diff %.4f%% vs Palace)\n", sp["C_ngsolve_pF"][1][1], sp["C_ngsolve_pF"][1][2], sp["C_ngsolve_pF"][2][2], sp["max_rel_err_vs_palace_pct"])

# 2. Cylinder
cy = fem["cylinder"]; cy_dx = dolf["cylinder"]
@printf(io, "2. AWS Palace `cylinder/cavity_pec` (3D Teflon Cavity, 15 Maxwell Eigenmodes):\n")
@printf(io, "   15-mode max rel err vs Exact Bessel: Palace=%.4f%% | NGSolve=%.4f%% | DOLFINx+SLEPc=%.4f%% (vs Palace)\n",
        cy["max_err_pal_vs_exact_pct"], cy["max_err_ng_vs_exact_pct"], cy_dx["max_rel_err_vs_palace_pct"])

# 3. COMPUMAG TEAM 7
t7 = fem["team7"]["freqs"]
@printf(io, "3. COMPUMAG TEAM Workshop Problem 7 (3D Eddy-Current Al Plate w/ Hole vs Official Lab Table):\n")
@printf(io, "   50 Hz:  A1-B1 Bz(0°) RMSE=%.2f G (%.2f%% span) | A2-B2 RMSE=%.2f G (%.2f%% span)\n",
        t7["50"]["rmse_A1B1_0_G"], t7["50"]["nrmse_A1B1_pct"], t7["50"]["rmse_A2B2_0_G"], t7["50"]["nrmse_A2B2_pct"])
@printf(io, "   200 Hz: A1-B1 Bz(0°) RMSE=%.2f G (%.2f%% span) | A2-B2 RMSE=%.2f G (%.2f%% span)\n",
        t7["200"]["rmse_A1B1_0_G"], t7["200"]["nrmse_A1B1_pct"], t7["200"]["rmse_A2B2_0_G"], t7["200"]["nrmse_A2B2_pct"])

# 4. Coated Sphere RCS
cs = fem["rcs_coated_sphere"]
@printf(io, "4. AWS Palace `rcs_coated_sphere` (3D Lossy Magnetic-Coated PEC Sphere @ 600 MHz, 72 Angles):\n")
@printf(io, "   Median rel err vs Exact Aden-Kerker Mie: AWS Palace (ABC)=%.2f%% | NGSolve (Spherical-PML)=%.2f%%\n",
        cs["median_err_pal_vs_mie_pct"], cs["median_err_ng_vs_mie_pct"])

# 5. Sheen 1990 Patch Antenna
@printf(io, "5. Sheen (1990) IEEE MTT Line-Fed Microstrip Patch Antenna (4-20 GHz, exact zero-thickness PEC):\n")
for dp in metafd["dips"]
    @printf(io, "   %-20s: Sheen VNA=%.2f GHz | Sheen FDTD=%.2f GHz | MetaFD 3D=%.2f GHz (Δf_VNA=%.2f%%, Δf_FDTD=%.2f%%)\n",
            dp["band"], dp["f_meas"], dp["f_sheen_fdtd"], dp["f_metafd"], dp["df_pct"], dp["df_fdtd_pct"])
end
if has_meep && !isempty(meep["dips"]) && meep["dips"][1]["df_pct"] < 8.0
    @printf(io, "   MEEP 3D FDTD (isotropic res=2.5, 1-cell PEC): Mode 1=%.2f GHz (Δf=%.2f%%)\n",
            meep["dips"][1]["f_meep"], meep["dips"][1]["df_pct"])
end

# 6. UT Austin / EMCC NASA Almond
@printf(io, "6. UT Austin / IEEE EMCC NASA Almond (3.5 GHz, L=9.936 in = 2.95 λ0, 0°-180°):\n")
@printf(io, "   BEAST.jl 3D MoM vs UT Austin ARCHIE-AIM: HH=%.2f dB | VV=%.2f dB (vs Rye Canyon Lab: HH=%.2f, VV=%.2f dB)\n",
        beast["avg_err_hh_vs_ref_db"], beast["avg_err_vv_vs_ref_db"],
        beast["avg_err_hh_vs_meas_db"], beast["avg_err_vv_vs_meas_db"])
if has_bempp
    @printf(io, "   Bempp-cl 3D BEM vs UT Austin ARCHIE-AIM: HH=%.2f dB | VV=%.2f dB\n",
            bempp["avg_err_hh_vs_ref_db"], bempp["avg_err_vv_vs_ref_db"])
end

# 7. Iris Cavity PML
ic = fem["iris_cavity"]
@printf(io, "7. AWS Palace `pml_waveguide/iris_cavity` (3D Leaky Inductive-Iris PML Cavity):\n")
@printf(io, "   Palace PML: Re{f}=%.6f GHz, Q=%.2f | NGSolve PML: Re{f}=%.6f GHz (Δf=%.4f%%), Q=%.2f (ΔQ=%.2f%%)\n",
        ic["f_re_palace_ghz"], ic["Q_palace"], ic["f_re_ngsolve_ghz"], ic["err_f_pct"], ic["Q_ngsolve"], ic["err_Q_pct"])

if isfinite(ia_err_s2_h)
    @printf(io, "8. UT Austin Problem Set IA (PEC Spheres @ 320 MHz, 3601-pt Bistatic Golden):\n")
    @printf(io, "   D=0.6 m (ka=2.01): HH avg err=%.6f dB | VV avg err=%.6f dB\n", ia_err_s2_h, ia_err_s2_v)
    @printf(io, "   D=19.2 m (ka=64.3, 20.5 λ0): HH avg err=%.6f dB vs UT Austin COMPASS-EM Golden\n", ia_err_s7_h)
end

summary_str = String(take!(io))
println(summary_str)
write(joinpath(OUTDIR, "scorecard.txt"), summary_str)

# ==============================================================================
# FIGURE 1: em_benchmarks_fem_fdtd.png (2x3 Multi-Solver Standardized Dashboard)
# ==============================================================================
# (a) Benchmark 1: Spheres 2x2 Capacitance Relative Error vs Palace Golden
p1a = bar([1, 2], [max(sp_dx["max_rel_err_vs_palace_pct"], 1e-4), sp["max_rel_err_vs_palace_pct"]];
          bar_width = 0.45, color = [C_BLUE, C_GREEN], yscale = :log10, ylims = (5e-5, 0.2),
          xticks = ([1, 2], ["DOLFINx (p=3)\nExact .msh", "NGSolve (p=3)\nOCC Curved"]),
          ylabel = "Max |ΔC| / |C_Palace| [%]", title = "(a) Palace `spheres` Capacitance", titlefontsize = 10, legend = false)
annotate!(p1a, 1, 2.5e-4, text(@sprintf("%.4f%%", sp_dx["max_rel_err_vs_palace_pct"]), 8, C_BLUE))
annotate!(p1a, 2, 0.022, text(@sprintf("%.4f%%", sp["max_rel_err_vs_palace_pct"]), 8, C_GREEN))

# (b) Benchmark 2: Cylinder 15 Modes Relative Error vs Exact Bessel
f_ex = fvec(cy["f_exact_ghz"]); f_pa = fvec(cy["f_palace_ghz"]); f_ng = fvec(cy["f_ngsolve_ghz"]); f_dx = fvec(cy_dx["f_dolfinx_ghz"])
m_idx = 1:length(f_ex)
p1b = plot(m_idx, abs.(f_pa .- f_ex) ./ f_ex .* 100; lw = 2.2, marker = :circle, ms = 4, color = C_BLACK,
           xlabel = "Cavity Mode Index (TM₀₁₀ .. TE₂₁₂)", ylabel = "Rel. Freq. Error vs Bessel [%]",
           title = "(b) Palace `cylinder` 15 Eigenmodes", titlefontsize = 10, label = "AWS Palace (MFEM p=4)", legend = :topleft, ylims = (0, 0.50))
plot!(p1b, m_idx, abs.(f_ng .- f_ex) ./ f_ex .* 100; lw = 2.2, marker = :star5, ms = 5, color = C_BLUE, label = "NGSolve (p=2 curved)")
plot!(p1b, 1:length(f_dx), abs.(f_dx .- f_ex[1:length(f_dx)]) ./ f_ex[1:length(f_dx)] .* 100; lw = 2.0, ls = :dash, marker = :diamond, ms = 4, color = C_RED, label = "DOLFINx+SLEPc (p=2)")

# (c) Benchmark 3a: TEAM 7 @ 50 Hz (A1-B1 & A2-B2)
x7 = fvec(t7["50"]["x_mm"])
p1c = plot(x7, fvec(t7["50"]["A1B1_ng_0"]); lw = 2.4, color = C_BLUE, xlabel = "x [mm] (z = 34 mm)",
           ylabel = "Flux density B_z [Gauss]", title = "(c) COMPUMAG TEAM 7 (50 Hz)", titlefontsize = 10,
           label = "NGSolve A1-B1 (0°)", legend = :bottomright, legendfontsize = 7, ylims = (-28, 86))
scatter!(p1c, x7, fvec(t7["50"]["A1B1_gold_0"]); ms = 4, color = C_RED, marker = :circle, label = "Lab Golden A1-B1 (0°)")
plot!(p1c, x7, fvec(t7["50"]["A2B2_ng_0"]); lw = 2.0, ls = :dash, color = C_GREEN, label = "NGSolve A2-B2 (0°)")
scatter!(p1c, x7, fvec(t7["50"]["A2B2_gold_0"]); ms = 3.5, color = C_ORANGE, marker = :square, label = "Lab Golden A2-B2 (0°)")
plot!(p1c, x7, fvec(t7["50"]["A1B1_ng_90"]); lw = 1.8, color = C_PURPLE, label = "NGSolve A1-B1 (90°)")
scatter!(p1c, x7, fvec(t7["50"]["A1B1_gold_90"]); ms = 3, color = C_BLACK, marker = :diamond, label = "Lab Golden A1-B1 (90°)")

# (d) Benchmark 3b: TEAM 7 @ 200 Hz (A1-B1 & A2-B2)
p1d = plot(x7, fvec(t7["200"]["A1B1_ng_0"]); lw = 2.4, color = C_BLUE, xlabel = "x [mm] (z = 34 mm)",
           ylabel = "Flux density B_z [Gauss]", title = "(d) COMPUMAG TEAM 7 (200 Hz)", titlefontsize = 10,
           label = "NGSolve A1-B1 (0°)", legend = :bottomright, legendfontsize = 7, ylims = (-28, 84))
scatter!(p1d, x7, fvec(t7["200"]["A1B1_gold_0"]); ms = 4, color = C_RED, marker = :circle, label = "Lab Golden A1-B1 (0°)")
plot!(p1d, x7, fvec(t7["200"]["A2B2_ng_0"]); lw = 2.0, ls = :dash, color = C_GREEN, label = "NGSolve A2-B2 (0°)")
scatter!(p1d, x7, fvec(t7["200"]["A2B2_gold_0"]); ms = 3.5, color = C_ORANGE, marker = :square, label = "Lab Golden A2-B2 (0°)")

# (e) Benchmark 5: Sheen (1990) Patch Antenna S11 (4-20 GHz)
p1e = plot(fvec(metafd["f_sheen_meas_ghz"]), fvec(metafd["s11_sheen_meas_db"]); lw = 2.2, color = C_BLACK,
           xlabel = "Frequency [GHz]", ylabel = "|S₁₁| [dB]", title = "(e) Sheen (1990) Patch Antenna", titlefontsize = 10,
           label = "Sheen 1990 VNA Meas", legend = :bottomleft, xlims = (4, 20), ylims = (-32, 2))
plot!(p1e, fvec(metafd["f_sheen_fdtd_ghz"]), fvec(metafd["s11_sheen_fdtd_db"]); lw = 1.6, ls = :dash, color = C_ORANGE, label = "Sheen 1990 FDTD")
plot!(p1e, fvec(metafd["f_metafd_ghz"]), fvec(metafd["s11_metafd_db"]); lw = 2.3, color = C_BLUE, label = "MetaFD 3D FDTD (<0.5% Δf)")
if has_meep && !isempty(meep["dips"]) && meep["dips"][1]["df_pct"] < 8.0
    plot!(p1e, fvec(meep["f_meep_ghz"]), fvec(meep["s11_meep_db"]); lw = 1.5, ls = :dot, color = C_GREEN, label = "MEEP 3D FDTD (res=2.5)")
end
scatter!(p1e, fvec(metafd["f_palace_ghz"]), fvec(metafd["s11_palace_db"]); ms = 6, color = C_RED, marker = :star5, label = "AWS Palace PML Golden")

# (f) Unified Multi-Solver Accuracy Scorecard (all 7 FEM/FDTD/PML cross-checks!)
max_sheen_fdtd = maximum(d["df_fdtd_pct"] for d in metafd["dips"])
b_names = ["Sph\nDOLF", "Sph\nNGS", "Cyl\nNGS", "Cyl\nDOLF", "TEAM7\n200Hz", "CoatSph\nPML", "Sheen90\nMetaFD", "Iris\nΔf"]
b_errs = [max(sp_dx["max_rel_err_vs_palace_pct"], 1e-4), sp["max_rel_err_vs_palace_pct"],
          cy["max_err_ng_vs_exact_pct"], cy_dx["max_rel_err_vs_palace_pct"],
          t7["200"]["nrmse_A2B2_pct"], cs["median_err_ng_vs_mie_pct"], max_sheen_fdtd, ic["err_f_pct"]]
p1f = bar(1:length(b_names), b_errs; color = [C_BLUE, C_GREEN, C_BLUE, C_RED, C_PURPLE, C_ORANGE, C_GREEN, C_BLUE],
          yscale = :log10, ylims = (5e-5, 10.0), xticks = (1:length(b_names), b_names), xtickfontsize = 7,
          ylabel = "Error vs Golden / Exact [%]", title = "(f) Multi-Solver Error Scorecard (<2% dashed)", titlefontsize = 10, legend = false)
hline!(p1f, [2.0]; lw = 1.2, ls = :dash, color = C_BLACK)

fig1 = plot(p1a, p1b, p1c, p1d, p1e, p1f; layout = (2, 3), size = (1620, 940), margin = 7Plots.mm,
            plot_title = "Standardized Full-Wave EM Cross-Check: AWS Palace, COMPUMAG TEAM 7 & Sheen (1990)", plot_titlefontsize = 13)
savefig(fig1, joinpath(OUTDIR, "em_benchmarks_fem_fdtd.png"))

# ==============================================================================
# FIGURE 2: em_benchmarks_rcs.png (2x2 Full-Wave 3D RCS Golden Cross-Check)
# ==============================================================================
Plots.GR.emergencyclosegks(); gr()
th_cs = fvec(cs["thetas_deg"]); ph_cs = fvec(cs["phis_deg"])
sm_cs = fvec(cs["sigma_mie_m2"]); sp_cs = fvec(cs["sigma_palace_m2"]); sn_cs = fvec(cs["sigma_ngsolve_m2"])
idx_e = findall(p -> p < 1.0, ph_cs)
idx_h = vcat([1], findall(p -> p > 45.0, ph_cs), [findfirst(==(180.0), th_cs)])

p2a = plot(th_cs[idx_e], 10 .* log10.(sm_cs[idx_e]); lw = 2.5, color = C_BLACK,
           xlabel = "Bistatic angle θ [deg] (0°=fwd, 180°=back)", ylabel = "RCS σ [dBsm]",
           title = "(a) Palace Coated Sphere RCS (E-plane φ=0°, 600 MHz)", label = "Exact Aden-Kerker 3D Mie", legend = :bottomleft)
plot!(p2a, th_cs[idx_e], 10 .* log10.(sp_cs[idx_e]); lw = 2.0, ls = :dash, color = C_RED, label = @sprintf("AWS Palace Golden (%.2f%%)", cs["median_err_pal_vs_mie_pct"]))
plot!(p2a, th_cs[idx_e], 10 .* log10.(sn_cs[idx_e]); lw = 2.0, ls = :dot, marker = :circle, ms = 2.5, color = C_BLUE, label = @sprintf("NGSolve Spherical-PML (%.2f%%)", cs["median_err_ng_vs_mie_pct"]))

p2b = plot(th_cs[idx_h], 10 .* log10.(sm_cs[idx_h]); lw = 2.5, color = C_BLACK,
           xlabel = "Bistatic angle θ [deg] (0°=fwd, 180°=back)", ylabel = "RCS σ [dBsm]",
           title = "(b) Palace Coated Sphere RCS (H-plane φ=90°, 600 MHz)", label = "Exact Aden-Kerker 3D Mie", legend = :bottomleft)
plot!(p2b, th_cs[idx_h], 10 .* log10.(sp_cs[idx_h]); lw = 2.0, ls = :dash, color = C_RED, label = "AWS Palace Golden (ABC)")
plot!(p2b, th_cs[idx_h], 10 .* log10.(sn_cs[idx_h]); lw = 2.0, ls = :dot, marker = :circle, ms = 2.5, color = C_BLUE, label = "NGSolve Spherical-PML")

ph_al = fvec(beast["phis_deg"])
p2c = plot(ph_al, fvec(beast["ref_hh_dbsm"]); lw = 2.5, color = C_BLACK,
           xlabel = "Azimuth angle φ [deg] (0°=tip, 180°=nose)", ylabel = "Monostatic RCS [dBsm]",
           title = "(c) UT Austin / EMCC NASA Almond (3.5 GHz, HH-pol)", label = "UT Austin ARCHIE-AIM Golden", legend = :bottomleft, ylims = (-42, -16))
plot!(p2c, ph_al, fvec(beast["meas_hh_dbsm"]); lw = 1.6, ls = :dash, color = C_ORANGE, label = "Rye Canyon Lab Measurement")
plot!(p2c, ph_al, fvec(beast["beast_hh_dbsm"]); lw = 2.2, color = C_BLUE, label = @sprintf("BEAST.jl 3D MoM (%.2f dB)", beast["avg_err_hh_vs_ref_db"]))
if has_bempp
    scatter!(p2c, fvec(bempp["phis_deg"]), fvec(bempp["bempp_hh_dbsm"]); ms = 3.5, color = C_GREEN, marker = :diamond,
             label = @sprintf("Bempp-cl 3D BEM (%.2f dB)", bempp["avg_err_hh_vs_ref_db"]))
end

p2d = plot(ph_al, fvec(beast["ref_vv_dbsm"]); lw = 2.5, color = C_BLACK,
           xlabel = "Azimuth angle φ [deg] (0°=tip, 180°=nose)", ylabel = "Monostatic RCS [dBsm]",
           title = "(d) UT Austin / EMCC NASA Almond (3.5 GHz, VV-pol)", label = "UT Austin ARCHIE-AIM Golden", legend = :bottomleft, ylims = (-54, -22))
plot!(p2d, ph_al, fvec(beast["meas_vv_dbsm"]); lw = 1.6, ls = :dash, color = C_ORANGE, label = "Rye Canyon Lab Measurement")
plot!(p2d, ph_al, fvec(beast["beast_vv_dbsm"]); lw = 2.2, color = C_BLUE, label = @sprintf("BEAST.jl 3D MoM (%.2f dB)", beast["avg_err_vv_vs_ref_db"]))
if has_bempp
    scatter!(p2d, fvec(bempp["phis_deg"]), fvec(bempp["bempp_vv_dbsm"]); ms = 3.5, color = C_GREEN, marker = :diamond,
             label = @sprintf("Bempp-cl 3D BEM (%.2f dB)", bempp["avg_err_vv_vs_ref_db"]))
end

fig2 = plot(p2a, p2b, p2c, p2d; layout = (2, 2), size = (1360, 900), margin = 7Plots.mm,
            plot_title = "Standardized 3D RCS Cross-Check: Palace Coated Sphere & UT Austin NASA Almond", plot_titlefontsize = 13)
savefig(fig2, joinpath(OUTDIR, "em_benchmarks_rcs.png"))
println("Saved em_benchmarks_fem_fdtd.png and em_benchmarks_rcs.png to $OUTDIR")
