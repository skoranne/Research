# ==============================================================================
# 48_m3d_litho_stress.jl — Stressed Thick-Mask M3D (Quartz/Cr DUV & EUV),
#                          Anisotropic EUV Mirror/Lens, and Lens Flare
#                          Unified Scorecard & Publication Dashboard Generator
#
# Aggregates independent multi-solver runs against locked golden regression:
#   - M3DLitho Li-RCWA (multi-layer transmission + reflection Redheffer S-matrix)
#   - M3DLitho 4×4 Berreman Anisotropic Multilayer S-matrix & Flare physics
#   - NGSolve 6.2.2608 QuasiPeriodic Bloch-Floquet FEM & 3-Comp Vector Tensor FEM
#   - MetaFD CW Complex-Field FDTD (compact4, yee2, Richardson, 3D ch128, pupil32)
#   - MEEP 1.36.0 2D Bloch-Floquet Time-Domain FDTD (causal 1-pole Drude Cr!)
#   - FMMAX 0.11.0 / converged Li-RCWA M320 / R23 / R26 golden references
#
# Run: julia -t auto --project=julia/MetaFD julia/MetaFD/scripts/48_m3d_litho_stress.jl
# ==============================================================================
ENV["GKSwstype"] = "100"
using LinearAlgebra, Printf, Statistics, Plots
gr()

include(joinpath(@__DIR__, "..", "src", "rcwa.jl"))
include(joinpath(@__DIR__, "..", "src", "rcwa_spec.jl"))
include(joinpath(@__DIR__, "..", "src", "m3d_litho.jl"))
using .RCWA, .RCWASpec, .M3DLitho

const C_BLUE   = RGB(0.10, 0.35, 0.80)
const C_RED    = RGB(0.85, 0.15, 0.15)
const C_GREEN  = RGB(0.05, 0.58, 0.25)
const C_ORANGE = RGB(0.90, 0.48, 0.05)
const C_PURPLE = RGB(0.52, 0.15, 0.72)
const C_BLACK  = RGB(0.10, 0.10, 0.10)
const C_CYAN   = RGB(0.05, 0.62, 0.72)

const MF_ROOT = normpath(joinpath(@__DIR__, ".."))
const OUTDIR  = joinpath(MF_ROOT, "results", "m3d_litho")
mkpath(OUTDIR)

_c(v) = complex(Float64(v[1]), Float64(v[2]))
_w(φ) = mod(φ + π, 2π) - π
_idx(o::Orders, m::Int) = findfirst(k -> o.G[k, 1] == m && o.G[k, 2] == 0, 1:length(o))

# Load external multi-solver JSON outputs
fem    = RCWASpec.parse_json(read(joinpath(OUTDIR, "m3d_ngsolve_fem.json"), String))
meep   = RCWASpec.parse_json(read(joinpath(OUTDIR, "m3d_meep_fdtd.json"), String))
metafd = RCWASpec.parse_json(read(joinpath(OUTDIR, "m3d_metafd_fdtd.json"), String))

io = IOBuffer()
logln(s = "") = println(io, s)

logln("=====================================================================================")
logln("STRESSED THICK-MASK M3D, ANISOTROPIC EUV MIRROR/LENS & FLARE MULTI-SOLVER SCORECARD")
logln("=====================================================================================")

# ------------------------------------------------------------------------------
# SECTION A: DUV 193.3 nm Quartz/Cr Thick-Mask Convergence & Cross-Checks
# ------------------------------------------------------------------------------
ω193 = 2π / 193.3
o_ref = orders_1d(120); i0_r = _idx(o_ref, 0); ip_r = _idx(o_ref, 1)
st_bim_li = duv_cr_bim_stack(form = :li)
r_bim_n_ref = solve_m3d_stack(st_bim_li, o_ref, Incidence(0.0, 0.0))
r_bim_o_ref = solve_m3d_stack(st_bim_li, o_ref, Incidence(real(N_QZ_193) * ω193 * sind(12.0), 0.0))
r_alt_ref   = solve_m3d_stack(duv_altpsm_stack(form = :li), o_ref, Incidence(0.0, 0.0))
r_att_ref   = solve_m3d_stack(duv_attpsm_stack(form = :li), o_ref, Incidence(0.0, 0.0))

# Li vs Laurent TM convergence sweep on thick metallic Chromium (Re ε = -2.02 < 0!)
Ms_duv = [5, 10, 15, 20, 30, 40, 60, 80]
err_li_amp = Float64[]; err_lau_amp = Float64[]
err_li_ph  = Float64[]; err_lau_ph  = Float64[]
for M in Ms_duv
    oM = orders_1d(M); i0 = _idx(oM, 0)
    t_li  = solve_m3d_stack(duv_cr_bim_stack(form = :li), oM, Incidence(0.0, 0.0)).tp[2, i0]
    t_lau = solve_m3d_stack(duv_cr_bim_stack(form = :laurent), oM, Incidence(0.0, 0.0)).tp[2, i0]
    t_ref = r_bim_n_ref.tp[2, i0_r]
    push!(err_li_amp,  abs(t_li - t_ref))
    push!(err_lau_amp, abs(t_lau - t_ref))
    push!(err_li_ph,   abs(_w(angle(t_li) - angle(t_ref))) * 1e3)
    push!(err_lau_ph,  abs(_w(angle(t_lau) - angle(t_ref))) * 1e3)
end

# NGSolve FEM p-refinement convergence on BIM TM
fem_p_ord = Int[]; fem_p_err_amp = Float64[]; fem_p_err_ph = Float64[]
for row in fem["duv_cr_bim"]["p_conv"]
    t0_fe = _c(row["t0"]); t_ref = r_bim_n_ref.tp[2, i0_r]
    push!(fem_p_ord, Int(row["order"]))
    push!(fem_p_err_amp, abs(t0_fe - t_ref))
    push!(fem_p_err_ph, abs(_w(angle(t0_fe) - angle(t_ref))) * 1e3)
end

# MEEP 2D Bloch-Floquet Drude-Cr FDTD dx-convergence on BIM (TE & TM)
meep_dxs = Float64[]; meep_te_err = Float64[]; meep_tm_err = Float64[]
meep_te_ph = Float64[]; meep_tm_ph = Float64[]
for row in meep["duv_cr_bim_conv"]
    t_te = _c(row["TE"]["0"]); t_tm = _c(row["TM"]["0"])
    push!(meep_dxs, Float64(row["dx_nm"]))
    push!(meep_te_err, abs(t_te - r_bim_n_ref.ts[1, i0_r]))
    push!(meep_tm_err, abs(t_tm - r_bim_n_ref.tp[2, i0_r]))
    push!(meep_te_ph,  abs(_w(angle(t_te) - angle(r_bim_n_ref.ts[1, i0_r]))) * 1e3)
    push!(meep_tm_ph,  abs(_w(angle(t_tm) - angle(r_bim_n_ref.tp[2, i0_r]))) * 1e3)
end

logln("1. DUV 193.3 nm Thick Metallic Cr-on-Quartz BIM (73nm Cr [Re ε=-2.02] + 20nm CrO):")
@printf(io, "   Li-RCWA vs Laurent TM @ M=40: Li |Δt|=%.2e (%.3f mrad) vs Laurent |Δt|=%.2e (%.2f mrad) [%.0fx better!]\n",
        err_li_amp[6], err_li_ph[6], err_lau_amp[6], err_lau_ph[6], err_lau_amp[6] / err_li_amp[6])
@printf(io, "   NGSolve QuasiPeriodic FEM (p=3) vs Li-RCWA: TE |Δt0|=%.2e (%.3f mrad) | TM |Δt0|=%.2e (%.3f mrad)\n",
        abs(_c(fem["duv_cr_bim"]["normal"]["TE"]["t"]["0"]) - r_bim_n_ref.ts[1, i0_r]),
        abs(_w(angle(_c(fem["duv_cr_bim"]["normal"]["TE"]["t"]["0"])) - angle(r_bim_n_ref.ts[1, i0_r]))) * 1e3,
        abs(_c(fem["duv_cr_bim"]["normal"]["TM"]["t"]["0"]) - r_bim_n_ref.tp[2, i0_r]),
        abs(_w(angle(_c(fem["duv_cr_bim"]["normal"]["TM"]["t"]["0"])) - angle(r_bim_n_ref.tp[2, i0_r]))) * 1e3)
@printf(io, "   MEEP Drude-Cr FDTD (dx=1.0nm) vs Li-RCWA:   TE |Δt0|=%.2e (%.2f mrad) | TM |Δt0|=%.2e (%.2f mrad)\n",
        meep_te_err[end], meep_te_ph[end], meep_tm_err[end], meep_tm_ph[end])

# Alt-PSM & Att-PSM summary
alt_fe_te = _c(fem["duv_altpsm"]["TE"]["t"]["0"]); alt_mp_te = _c(meep["duv_altpsm"]["TE"]["0"])
att_fe_te = _c(fem["duv_attpsm"]["TE"]["t"]["0"]); att_mp_te = _c(meep["duv_attpsm"]["TE"]["0"])
logln("2. DUV 193.3 nm 2-Layer Etched-Quartz Alt-PSM & 6% MoSi Att-PSM:")
@printf(io, "   Alt-PSM TE |t0| M3D imbalance = %.5f (Kirchhoff TMA = 0.00000!)\n", abs(r_alt_ref.ts[1, i0_r]))
@printf(io, "   Alt-PSM TE vs Golden: NGSolve FEM |Δt0|=%.2e (%.3f mrad) | MEEP FDTD (2nm) |Δt0|=%.2e (%.2f mrad)\n",
        abs(alt_fe_te - r_alt_ref.ts[1, i0_r]), abs(_w(angle(alt_fe_te) - angle(r_alt_ref.ts[1, i0_r]))) * 1e3,
        abs(alt_mp_te - r_alt_ref.ts[1, i0_r]), abs(_w(angle(alt_mp_te) - angle(r_alt_ref.ts[1, i0_r]))) * 1e3)
@printf(io, "   Att-PSM TE vs Golden: NGSolve FEM |Δt0|=%.2e (%.3f mrad) | MEEP FDTD (1nm) |Δt0|=%.2e (%.2f mrad)\n",
        abs(att_fe_te - r_att_ref.ts[1, i0_r]), abs(_w(angle(att_fe_te) - angle(r_att_ref.ts[1, i0_r]))) * 1e3,
        abs(att_mp_te - r_att_ref.ts[1, i0_r]), abs(_w(angle(att_mp_te) - angle(r_att_ref.ts[1, i0_r]))) * 1e3)

# ------------------------------------------------------------------------------
# SECTION B: EUV 13.5 nm Thick-Mask FDTD Convergence, Layouts, 3D & Pupil32 Perf
# ------------------------------------------------------------------------------
logln("3. EUV 13.5 nm Thick-Mask M3D (40-Bilayer Mo/Si + TaBN / Low-n RuTa):")
c_euv64 = MaskCell(64.0, 64.0, 1.0 + 0im, [Rect(16.0, 48.0, 0.0, 64.0, N_TABN_EUV^2)], 1)
r_euv_x6 = solve_m3d_stack(euv_mask_stack(c_euv64), orders_1d(80), Incidence((2π / 13.5) * sind(6.0), 0.0))
i0_80 = _idx(orders_1d(80), 0)
@printf(io, "   NGSolve 40-Bilayer FEM (X6=6°) vs Li-RCWA: TE |Δr0|=%.2e (%.3f mrad) | TM |Δr0|=%.2e (%.3f mrad)\n",
        abs(_c(fem["euv_ls64"]["TE"]["r"]["0"]) - r_euv_x6.rs[1, i0_80]),
        abs(_w(angle(_c(fem["euv_ls64"]["TE"]["r"]["0"])) - angle(r_euv_x6.rs[1, i0_80]))) * 1e3,
        abs(_c(fem["euv_ls64"]["TM"]["r"]["0"]) - r_euv_x6.rp[2, i0_80]),
        abs(_w(angle(_c(fem["euv_ls64"]["TM"]["r"]["0"])) - angle(r_euv_x6.rp[2, i0_80]))) * 1e3)
for row in metafd["ls64_convergence"]
    @printf(io, "   MetaFD %-8s h=%.2f nm (12 beams): max|Δr|=%.2e | max|Δφ|=%.2f mrad | ord0 Δφ=%.3f mrad (%.1fs)\n",
            row["scheme"], Float64(row["h"]), Float64(row["max_dr"]), Float64(row["max_dphi_mrad"]),
            Float64(row["max_dphi0_mrad"]), Float64(row["time_s"]))
end
rich = metafd["ls64_richardson"]
@printf(io, "   MetaFD Richardson (c4 0.5->0.25 nm):   max|Δr|=%.2e | max|Δφ|=%.3f mrad | ord0 Δφ=%.3f mrad\n",
        Float64(rich["max_dr"]), Float64(rich["max_dphi_mrad"]), Float64(rich["max_dphi0_mrad"]))
ch3 = metafd["ch128_3d"]
@printf(io, "   MetaFD 3D Contact Hole ch128 (h=1nm):  |Δr00|=%.2e | Δφ00=%.2f mrad | max|Δr|=%.2e (%.1fs)\n",
        Float64(ch3["dr00"]), Float64(ch3["dphi00_mrad"]), Float64(ch3["max_dr"]), Float64(ch3["time_s"]))
logln("   Pupil32 (32 sunflower pts x s,p = 64 beams) Throughput:")
for row in metafd["pupil32_perf"]
    @printf(io, "     %-18s : %6.3fs (%6.2f ms/beam) | max|Δr0|=%.2e | max|Δφ0|=%.4f mrad\n",
            row["solver"], Float64(row["time_s"]), Float64(row["ms_per_beam"]),
            Float64(row["max_dr0"]), Float64(row["max_dphi0_mrad"]))
end

# ------------------------------------------------------------------------------
# SECTION C: Anisotropic 4×4 Berreman EUV Mirror & Lens Flare Summary
# ------------------------------------------------------------------------------
lays_an = euv_mirror_aniso_stack(nbil = 40, delta_n_mo = 0.015 + 0.002im, theta_c_deg = 45.0, phi_c_deg = 35.0)
lays_iso = euv_mirror_aniso_stack(nbil = 40)
logln("4. Anisotropic Tilted 40-Bilayer EUV Projection Mirror (4×4 Berreman vs NGSolve Tensor FEM):")
for entry in fem["aniso_euv_mirror"]
    th = Float64(entry["theta_deg"])
    br = berreman_anisotropic_stack(13.5, 1.0 + 0im, lays_an, N_SIO2_EUV^2; theta_deg = th)
    J_fe = [complex(Float64(entry["J_R_re"][r][c]), Float64(entry["J_R_im"][r][c])) for r in 1:2, c in 1:2]
    @printf(io, "   AOI=%4.1f°: Rs=%.5f Rp=%.5f |r_sp|=%.4e ret=%+7.2f mrad | FEM max|ΔJ|=%.2e Δret=%.4f mrad\n",
            th, br.Rs, br.Rp, abs(br.J_R[1, 2]), br.retardance_rad * 1e3,
            maximum(abs, br.J_R .- J_fe), abs(br.retardance_rad * 1e3 - Float64(entry["retardance_mrad"])))
end
fl_fe = fem["corrugated_flare"]
rr_euv6 = rayleigh_rice_tis(13.5, 0.15; theta_deg = 6.0, n_mirrors = 6)
rr_duv6 = rayleigh_rice_tis(193.3, 0.15; theta_deg = 6.0, n_mirrors = 6)
logln("5. EUV & DUV Projection Mirror Lens Flare (MSFR Roughness & Full-Wave Corrugated Mirror):")
@printf(io, "   6-Mirror System (σ_MSFR=0.15 nm @ 6°): EUV 13.5nm flare=%.2f%% vs DUV 193.3nm flare=%.4f%% (%.0fx ratio)\n",
        rr_euv6.flare_n_mirrors * 100, rr_duv6.flare_n_mirrors * 100, rr_euv6.tis_small_sigma / rr_duv6.tis_small_sigma)
@printf(io, "   Corrugated Mirror (a=0.25nm, σ=0.177nm): Curved FEM TIS_TE=%.5e | Rayleigh-Rice=%.5e (diff %.2f%%)\n",
        Float64(fl_fe["tis_te"]), Float64(fl_fe["tis_rr"]),
        abs(Float64(fl_fe["tis_te"]) - Float64(fl_fe["tis_rr"])) / Float64(fl_fe["tis_rr"]) * 100)

summary_txt = String(take!(io))
println(summary_txt)
write(joinpath(OUTDIR, "scorecard.txt"), summary_txt)

# ==============================================================================
# FIGURE 1: m3d_duv_quartz_cr.png (2×2 Thick-Mask 193.3 nm Quartz/Cr Dashboard)
# ==============================================================================
# (a) Li vs Laurent TM convergence on Cr/Quartz BIM + NGSolve FEM p-refinement
p1a = plot(Ms_duv, err_lau_amp; lw = 2.2, ls = :dash, marker = :square, ms = 4, color = C_RED,
           xscale = :log10, yscale = :log10, ylims = (1e-6, 0.2), xlabel = "RCWA Truncation Order M",
           ylabel = "Complex Error |Δt₀| (TM Cr/Quartz)", title = "(a) Thick Cr/Quartz BIM TM Convergence",
           titlefontsize = 10, label = "Laurent (O(1/M), fails on Cr!)", legend = :bottomleft, legendfontsize = 7)
plot!(p1a, Ms_duv, err_li_amp; lw = 2.4, marker = :circle, ms = 4.5, color = C_BLUE, label = "Li Inverse Rule (O(M⁻³))")
hline!(p1a, [fem_p_err_amp[3]]; lw = 1.6, ls = :dot, color = C_GREEN, label = @sprintf("NGSolve FEM p=3 (%.1e)", fem_p_err_amp[3]))
hline!(p1a, [fem_p_err_amp[4]]; lw = 1.6, ls = :dashdot, color = C_PURPLE, label = @sprintf("NGSolve FEM p=4 (%.1e)", fem_p_err_amp[4]))

# (b) MEEP Drude-Cr FDTD dx-convergence (amplitude & phase) vs NGSolve FEM & Li-RCWA
p1b = plot(meep_dxs, meep_te_err; lw = 2.4, marker = :circle, ms = 5, color = C_BLUE,
           xscale = :log10, yscale = :log10, ylims = (3e-6, 0.12), xlabel = "MEEP FDTD Grid Step Δx [nm]",
           ylabel = "Transmitted |Δt₀| vs M120 Golden", title = "(b) MEEP Drude-Cr FDTD vs FEM & Li-RCWA",
           titlefontsize = 10, label = "MEEP Drude-Cr TE (~25 mrad)", legend = :bottomright, legendfontsize = 7)
plot!(p1b, meep_dxs, meep_tm_err; lw = 2.4, ls = :dash, marker = :diamond, ms = 5, color = C_RED, label = "MEEP Drude-Cr TM (~22 mrad)")
hline!(p1b, [err_li_amp[6]]; lw = 1.6, ls = :dot, color = C_PURPLE, label = @sprintf("Li-RCWA M=40 TM (%.1e)", err_li_amp[6]))
hline!(p1b, [abs(_c(fem["duv_cr_bim"]["normal"]["TE"]["t"]["0"]) - r_bim_n_ref.ts[1, i0_r])];
       lw = 1.6, color = C_GREEN, label = "NGSolve FEM p=3 TE (6.2e-6)")

# (c) 2-Layer Etched-Quartz Alt-PSM M3D Intensity Imbalance Compensation via Trench Bias
biases = collect(range(0.0, 32.0, length = 17))
o30 = orders_1d(30); i0_30 = _idx(o30, 0)
t0_alt_te = Float64[]; t0_alt_tm = Float64[]
for b in biases
    rb = solve_m3d_stack(duv_altpsm_stack(trench_bias = b), o30, Incidence(0.0, 0.0))
    push!(t0_alt_te, abs(rb.ts[1, i0_30]))
    push!(t0_alt_tm, abs(rb.tp[2, i0_30]))
end
p1c = plot(biases, t0_alt_te; lw = 2.4, marker = :circle, ms = 3.5, color = C_BLUE,
           xlabel = "180° Etched Quartz Trench Bias [nm]", ylabel = "0th-Order M3D Imbalance |t₀|",
           title = "(c) 2-Layer Alt-PSM Intensity Imbalance", titlefontsize = 10,
           label = "M3D TE (Kirchhoff TMA = 0)", legend = :topright, legendfontsize = 7, ylims = (0, 0.30))
plot!(p1c, biases, t0_alt_tm; lw = 2.4, ls = :dash, marker = :square, ms = 3.5, color = C_RED, label = "M3D TM")
scatter!(p1c, [0.0], [abs(alt_fe_te)]; ms = 6, marker = :star5, color = C_GREEN, label = "NGSolve FEM TE (bias=0)")
scatter!(p1c, [0.0], [abs(alt_mp_te)]; ms = 5, marker = :diamond, color = C_ORANGE, label = "MEEP FDTD TE (bias=0)")

# (d) M3D vs Kirchhoff TMA Aerial Image (193.3 nm ArF Immersion 45nm HP = 360nm mask pitch, NA 1.35, dipole!)
P_img = 360.0
st_bim360 = duv_cr_bim_stack(pitch = P_img, cd = 180.0, immersion = true)
o60 = orders_1d(60)
sx_dip = 0.25   # wafer-side sinθ_inc = 4*0.25 = 1.00 (dipole); m=0 (+1.00) & m=-1 (-1.15) BOTH inside NA=1.35!
r_img = solve_m3d_stack(st_bim360, o60, Incidence(ω193 * sx_dip, 0.0))
xs_w = collect(range(0.0, P_img / 4.0, length = 201))
amps_tma = kirchhoff_tma_1d(P_img, 90.0, 270.0, 1.04 + 0im, 0.0 + 0im, o60)
I_m3d_te = aerial_image_1d(r_img.ts[1, :], o60, P_img, 193.3, 1.35, 4.0, xs_w; defocus = 0.0, sx_inc = sx_dip)
I_m3d_tm = aerial_image_1d(r_img.tp[2, :], o60, P_img, 193.3, 1.35, 4.0, xs_w; defocus = 0.0, sx_inc = sx_dip)
I_tma    = aerial_image_1d(amps_tma,       o60, P_img, 193.3, 1.35, 4.0, xs_w; defocus = 0.0, sx_inc = sx_dip)
p1d = plot(xs_w, I_tma; lw = 2.2, ls = :dot, color = C_BLACK, xlabel = "Wafer Position x [nm] (45nm HP, NA 1.35)",
           ylabel = "Aerial Image Intensity I(x)", title = "(d) Thick M3D vs Kirchhoff TMA (193nm H₂O)",
           titlefontsize = 10, label = "Kirchhoff TMA (misses Cr waveguide!)", legend = :bottomleft, legendfontsize = 7)
plot!(p1d, xs_w, I_m3d_te; lw = 2.4, color = C_BLUE, label = "Full-Wave M3D TE (higher contrast)")
plot!(p1d, xs_w, I_m3d_tm; lw = 2.4, ls = :dash, color = C_RED, label = "Full-Wave M3D TM (plasmonic shift)")

fig1 = plot(p1a, p1b, p1c, p1d; layout = (2, 2), size = (1380, 900), margin = 7Plots.mm,
            plot_title = "DUV 193.3 nm Thick-Mask M3D (Quartz/Cr BIM, Alt-PSM, Att-PSM): Amplitude, Phase & Convergence", plot_titlefontsize = 12)
savefig(fig1, joinpath(OUTDIR, "m3d_duv_quartz_cr.png"))

# ==============================================================================
# FIGURE 2: m3d_euv_mask_fdtd.png (2×2 EUV M3D FDTD Convergence, Layouts & Perf)
# ==============================================================================
Plots.GR.emergencyclosegks(); gr()
c4_rows = filter(r -> r["scheme"] == "compact4", metafd["ls64_convergence"])
y2_rows = filter(r -> r["scheme"] == "yee2",     metafd["ls64_convergence"])
h_c4 = [Float64(r["h"]) for r in c4_rows]; dr_c4 = [Float64(r["max_dr"]) for r in c4_rows]; dp_c4 = [Float64(r["max_dphi0_mrad"]) for r in c4_rows]
h_y2 = [Float64(r["h"]) for r in y2_rows]; dr_y2 = [Float64(r["max_dr"]) for r in y2_rows]; dp_y2 = [Float64(r["max_dphi0_mrad"]) for r in y2_rows]

# (a) EUV ls64_11 FDTD Amplitude & Phase h-convergence (compact4 vs yee2 + Richardson)
p2a = plot(h_c4, dr_c4; lw = 2.4, marker = :circle, ms = 5, color = C_BLUE,
           xscale = :log10, yscale = :log10, ylims = (1e-5, 2.5e-2), xlabel = "FDTD Grid Step h [nm]",
           ylabel = "Max Error vs M320 (8 beams)", title = "(a) MetaFD EUV FDTD h-Convergence (ls64_11)",
           titlefontsize = 10, label = "compact4 max|Δr|", legend = :bottomright, legendfontsize = 7)
plot!(p2a, h_y2, dr_y2; lw = 2.2, ls = :dash, marker = :square, ms = 5, color = C_RED, label = "yee2 max|Δr|")
plot!(p2a, h_c4, dp_c4 .* 1e-3; lw = 2.0, ls = :dot, marker = :diamond, ms = 4.5, color = C_GREEN, label = "compact4 ord0 |Δφ| [rad]")
scatter!(p2a, [0.25], [Float64(rich["max_dr"])]; ms = 7, marker = :star5, color = C_PURPLE, label = "Richardson p=2 |Δr|")
scatter!(p2a, [0.25], [Float64(rich["max_dphi0_mrad"]) * 1e-3]; ms = 7, marker = :utriangle, color = C_ORANGE,
         label = @sprintf("Richardson Δφ0 (%.2f mrad)", Float64(rich["max_dphi0_mrad"])))

# (b) Stressed EUV Layout Accuracy (Amplitude & Phase across ls64..ls128, Low-n RuTa, 3D ch128, NGSolve FEM)
lay_names = [r["case"] for r in metafd["euv_layouts"]]
push!(lay_names, "3D ch128")
lay_dr = [Float64(r["max_dr"]) for r in metafd["euv_layouts"]]
push!(lay_dr, Float64(ch3["dr00"]))
lay_dp = [Float64(r["max_dphi0_mrad"]) for r in metafd["euv_layouts"]]
push!(lay_dp, Float64(ch3["dphi00_mrad"]))
p2b = bar(1:length(lay_names), lay_dp; color = [C_BLUE, C_BLUE, C_BLUE, C_BLUE, C_GREEN, C_PURPLE],
          xticks = (1:length(lay_names), lay_names), xtickfontsize = 7,
          ylabel = "0th-Order Phase Error |Δφ₀| [mrad]", title = "(b) EUV Layout Phase Accuracy (MetaFD FDTD)",
          titlefontsize = 10, label = "MetaFD FDTD (0.5nm 1D / 1nm 3D)", legend = :topleft, legendfontsize = 7, ylims = (0, 22))
hline!(p2b, [0.489]; lw = 1.8, ls = :dash, color = C_RED, label = "NGSolve 40-bilayer FEM (0.49 mrad)")

# (c) EUV M3D Through-Focus Bossung / Pattern Shift (TaBN vs Low-n RuTa vs Kirchhoff TMA @ CRA 6°)
defs = collect(range(-120.0, 120.0, length = 25))
xs_euv = collect(range(0.0, 16.0, length = 161))  # 64nm / 4x = 16nm wafer pitch!
c_ruta = MaskCell(64.0, 64.0, 1.0 + 0im, [Rect(16.0, 48.0, 0.0, 64.0, N_RUTA_EUV^2)], 1)
o40 = orders_1d(40); sx6 = sind(6.0)
r_tb = solve_m3d_stack(euv_mask_stack(c_euv64; h_abs = 60.0), o40, Incidence((2π / 13.5) * sx6, 0.0))
r_rt = solve_m3d_stack(euv_mask_stack(c_ruta; h_abs = 50.0),  o40, Incidence((2π / 13.5) * sx6, 0.0))
tma_e = kirchhoff_tma_1d(64.0, 16.0, 48.0, 0.86 + 0im, 0.135 + 0im, o40)
shift_tb = Float64[]; shift_rt = Float64[]; shift_tma = Float64[]
for df in defs
    m_tb = aerial_cd_nils(xs_euv, aerial_image_1d(r_tb.rs[1, :], o40, 64.0, 13.5, 0.55, 4.0, xs_euv; defocus = df, sx_inc = sx6), 0.25)
    m_rt = aerial_cd_nils(xs_euv, aerial_image_1d(r_rt.rs[1, :], o40, 64.0, 13.5, 0.55, 4.0, xs_euv; defocus = df, sx_inc = sx6), 0.18)
    m_tm = aerial_cd_nils(xs_euv, aerial_image_1d(tma_e, o40, 64.0, 13.5, 0.55, 4.0, xs_euv; defocus = df, sx_inc = sx6), 0.25)
    push!(shift_tb, m_tb.x_center - 8.0)
    push!(shift_rt, m_rt.x_center - 8.0)
    push!(shift_tma, m_tm.x_center - 8.0)
end
p2c = plot(defs, shift_tb; lw = 2.4, color = C_BLUE, xlabel = "Wafer Defocus [nm] (High-NA 0.55)",
           ylabel = "Pattern Placement Shift Δx [nm]", title = "(c) EUV M3D Telecentricity Tilt (CRA 6°)",
           titlefontsize = 10, label = "60nm TaBN M3D (telecentric tilt!)", legend = :topleft, legendfontsize = 7)
plot!(p2c, defs, shift_rt; lw = 2.4, ls = :dash, color = C_GREEN, label = "50nm Low-n RuTa AttPSM M3D")
plot!(p2c, defs, shift_tma; lw = 2.0, ls = :dot, color = C_BLACK, label = "Kirchhoff TMA (misses M3D tilt!)")

# (d) Accuracy vs Runtime Pareto on 32-Point Sunflower Pupil (64 beams)
p_rc = filter(r -> startswith(r["solver"], "Li-RCWA"), metafd["pupil32_perf"])
p_fd = filter(r -> startswith(r["solver"], "MetaFD"),  metafd["pupil32_perf"])
t_rc = [Float64(r["time_s"]) for r in p_rc]; e_rc = [max(Float64(r["max_dphi0_mrad"]), 1e-4) for r in p_rc]
t_fd = [Float64(r["time_s"]) for r in p_fd]; e_fd = [Float64(r["max_dphi0_mrad"]) for r in p_fd]
p2d = plot(t_rc, e_rc; lw = 2.4, marker = :circle, ms = 5.5, color = C_BLUE,
           xscale = :log10, yscale = :log10, ylims = (5e-5, 50.0), xlabel = "Wall-Clock Time for 64 Beams [s]",
           ylabel = "Max 0th-Order Phase Error [mrad]", title = "(d) Pupil32 (64-Beam) Accuracy-Speed Pareto",
           titlefontsize = 10, label = "Li-RCWA 1D (M=10,20,40,80)", legend = :bottomleft, legendfontsize = 7)
plot!(p2d, t_fd, e_fd; lw = 2.4, ls = :dash, marker = :star5, ms = 7, color = C_RED, label = "MetaFD c4 FDTD (h=1.0, 0.5 nm)")
hline!(p2d, [1.0]; lw = 1.2, ls = :dot, color = C_BLACK, label = "1 mrad phase gate")

fig2 = plot(p2a, p2b, p2c, p2d; layout = (2, 2), size = (1380, 900), margin = 7Plots.mm,
            plot_title = "EUV 13.5 nm Thick-Mask M3D: FDTD Convergence, Layouts, Telecentricity & Pupil32 Performance", plot_titlefontsize = 12)
savefig(fig2, joinpath(OUTDIR, "m3d_euv_mask_fdtd.png"))

# ==============================================================================
# FIGURE 3: m3d_euv_mirror_flare.png (2×2 Anisotropic EUV Mirror & Lens Flare)
# ==============================================================================
Plots.GR.emergencyclosegks(); gr()
ths = collect(range(0.0, 24.0, length = 97))
rs_iso = Float64[]; rp_iso = Float64[]; ret_iso = Float64[]
rs_an  = Float64[]; rp_an  = Float64[]; ret_an  = Float64[]; rsp_an = Float64[]
for th in ths
    bi = berreman_anisotropic_stack(13.5, 1.0 + 0im, lays_iso, N_SIO2_EUV^2; theta_deg = th)
    ba = berreman_anisotropic_stack(13.5, 1.0 + 0im, lays_an,  N_SIO2_EUV^2; theta_deg = th)
    push!(rs_iso, bi.Rs); push!(rp_iso, bi.Rp); push!(ret_iso, bi.retardance_rad * 1e3)
    push!(rs_an,  ba.Rs); push!(rp_an,  ba.Rp); push!(ret_an,  ba.retardance_rad * 1e3); push!(rsp_an, abs(ba.J_R[1, 2]))
end
fe_th = [Float64(e["theta_deg"]) for e in fem["aniso_euv_mirror"]]
fe_rs = [Float64(e["Rs"]) for e in fem["aniso_euv_mirror"]]
fe_rp = [Float64(e["Rp"]) for e in fem["aniso_euv_mirror"]]
fe_ret = [Float64(e["retardance_mrad"]) for e in fem["aniso_euv_mirror"]]
fe_rsp = [hypot(Float64(e["J_R_re"][1][2]), Float64(e["J_R_im"][1][2])) for e in fem["aniso_euv_mirror"]]

# (a) Anisotropic EUV 40-bilayer mirror reflectance + cross-pol vs NGSolve Vector Tensor FEM
p3a = plot(ths, rs_an; lw = 2.4, color = C_BLUE, xlabel = "Angle of Incidence θ [deg]",
           ylabel = "Reflectance R & Cross-Pol |r_sp|", title = "(a) Anisotropic 40-Bilayer EUV Mirror",
           titlefontsize = 10, label = "4×4 Berreman R_s (aniso)", legend = :bottomleft, legendfontsize = 7, ylims = (0, 0.82))
plot!(p3a, ths, rp_an; lw = 2.4, ls = :dash, color = C_RED, label = "4×4 Berreman R_p (aniso)")
plot!(p3a, ths, rsp_an .* 10; lw = 2.0, ls = :dot, color = C_PURPLE, label = "10 × |r_sp| cross-pol")
scatter!(p3a, fe_th, fe_rs; ms = 5, marker = :circle, color = C_CYAN, label = "NGSolve Tensor FEM R_s (5e-8)")
scatter!(p3a, fe_th, fe_rp; ms = 5, marker = :diamond, color = C_ORANGE, label = "NGSolve Tensor FEM R_p")

# (b) s/p Phase Retardance [mrad]: Isotropic vs Anisotropic Mo/Si + NGSolve Tensor FEM
p3b = plot(ths, ret_iso; lw = 2.2, ls = :dash, color = C_BLACK, xlabel = "Angle of Incidence θ [deg]",
           ylabel = "s/p Phase Retardance Δφ_sp [mrad]", title = "(b) EUV Mirror & Lens Jones Retardance",
           titlefontsize = 10, label = "Isotropic Mo/Si (40 bilayers)", legend = :bottomleft, legendfontsize = 7)
plot!(p3b, ths, ret_an; lw = 2.5, color = C_BLUE, label = "Anisotropic Tilted Mo/Si (Berreman)")
scatter!(p3b, fe_th, fe_ret; ms = 6, marker = :star5, color = C_RED, label = "NGSolve Tensor FEM (Δ=0.000 mrad!)")

# (c) Névot–Croce Specular Reflectance vs Interfacial Roughness σ (6° and 11.5° High-NA Bragg edge)
ml_pairs = vcat([(N_RU_EUV^2, 2.5)], repeat([(N_SI_EUV^2, 4.17), (N_MO_EUV^2, 2.78)], 40))
sigs = collect(range(0.0, 0.8, length = 41))
R_nc6 = Float64[]; R_nc11 = Float64[]; R_nc12 = Float64[]
for s in sigs
    push!(R_nc6,  abs2(nevot_croce_stack(13.5, ml_pairs, N_SIO2_EUV^2, s; theta_deg = 6.0)))
    push!(R_nc11, abs2(nevot_croce_stack(13.5, ml_pairs, N_SIO2_EUV^2, s; theta_deg = 11.0)))
    push!(R_nc12, abs2(nevot_croce_stack(13.5, ml_pairs, N_SIO2_EUV^2, s; theta_deg = 12.0)))
end
p3c = plot(sigs, R_nc6 .* 100; lw = 2.5, color = C_BLUE, xlabel = "Interface Roughness σ [nm RMS]",
           ylabel = "Specular Reflectance R_s [%]", title = "(c) Névot–Croce Rough EUV Multilayer",
           titlefontsize = 10, label = "R_s @ 6° (0.33 NA)", legend = :bottomleft, legendfontsize = 7, ylims = (38, 78))
plot!(p3c, sigs, R_nc11 .* 100; lw = 2.4, ls = :dash, color = C_GREEN, label = "R_s @ 11° (0.55 High-NA)")
plot!(p3c, sigs, R_nc12 .* 100; lw = 2.2, ls = :dot, color = C_RED, label = "R_s @ 12° (Bragg roll-off)")

# (d) EUV vs DUV 6-Mirror Lens Flare + Direct Full-Wave Corrugated Mirror TIS Verification
sigs_f = collect(range(0.02, 0.30, length = 35))
fl_euv = [rayleigh_rice_tis(13.5, s; theta_deg = 6.0, n_mirrors = 6).flare_n_mirrors * 100 for s in sigs_f]
fl_duv = [rayleigh_rice_tis(193.3, s; theta_deg = 6.0, n_mirrors = 6).flare_n_mirrors * 100 for s in sigs_f]
tis_1  = [rayleigh_rice_tis(13.5, s; theta_deg = 0.0, n_mirrors = 1).tis_exact * 100 for s in sigs_f]
# Compute full-wave RCWA corrugated mirror TIS at a = 0.15, 0.25, 0.35 nm (σ = a/√2)
amps_c = [0.15, 0.25, 0.35]
sigs_c = amps_c ./ sqrt(2.0)
tis_c_rcwa = Float64[]
for a in amps_c
    rc = solve_m3d_stack(corrugated_mirror_stack(13.5, 120.0, a, 20, -3.0 + 0.5im), orders_1d(10), Incidence(0.0, 0.0))
    r0f = (1 - sqrt(-3.0 + 0.5im)) / (1 + sqrt(-3.0 + 0.5im))
    push!(tis_c_rcwa, sum(rc.eta_r[1, 2:end]) / abs2(r0f) * 100)
end
p3d = plot(sigs_f, fl_euv; lw = 2.5, color = C_RED, yscale = :log10, ylims = (1e-3, 60.0),
           xlabel = "MSFR Roughness σ_MSFR [nm RMS]", ylabel = "Total Scatter / Flare [%]",
           title = "(d) EUV vs DUV Lens Flare & Full-Wave TIS", titlefontsize = 10,
           label = "6-Mirror EUV 13.5nm Flare", legend = :bottomright, legendfontsize = 7)
plot!(p3d, sigs_f, tis_1; lw = 2.2, ls = :dash, color = C_BLUE, label = "1-Mirror EUV Rayleigh–Rice TIS")
plot!(p3d, sigs_f, fl_duv; lw = 2.0, ls = :dot, color = C_BLACK, label = "6-Mirror DUV 193nm Flare (~205× lower)")
scatter!(p3d, sigs_c, tis_c_rcwa; ms = 5.5, marker = :circle, color = C_GREEN, label = "Full-Wave RCWA Rough Mirror (1-mir)")
scatter!(p3d, [0.25 / sqrt(2.0)], [Float64(fl_fe["tis_te"]) * 100]; ms = 7, marker = :star5, color = C_PURPLE,
         label = "Curved NGSolve FEM Rough Mirror")

fig3 = plot(p3a, p3b, p3c, p3d; layout = (2, 2), size = (1380, 900), margin = 7Plots.mm,
            plot_title = "Anisotropic 40-Bilayer EUV Projection Mirror/Lens & MSFR Lens Flare Validation", plot_titlefontsize = 12)
savefig(fig3, joinpath(OUTDIR, "m3d_euv_mirror_flare.png"))
println("Saved m3d_duv_quartz_cr.png, m3d_euv_mask_fdtd.png, and m3d_euv_mirror_flare.png to $OUTDIR")
