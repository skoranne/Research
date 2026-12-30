#!/usr/bin/env julia
# Script 130: Unified 5-Solver EM Cross-Verification & Photonic PDE Solver Benchmark Report
#
# Aggregates LIVE full-wave results on the EXACT SAME GDSII TFLN geometry (`palomar_mzi_pde_4x4.gds`):
#   1. MetaFD Compact-4 (4th-order Compact FDTD, Julia, ours)
#   2. MetaFD Yee-2     (2nd-order Yee FDTD, Julia, baseline)
#   3. MIT MEEP 1.36.0 + MPB 1.12.0 (Independent 2D FDTD + Plane-Wave Eigenmode)
#   4. NGSolve 6.2.2608 p=3 FEM + PML (COMSOL / EMStudio-class High-Order Frequency-Domain FEM)
#   5. FEniCSx / DOLFINx 0.11.0 + PETSc MUMPS (Palace-class Galerkin FEM on shared Gmsh .msh)
#
# Propagates EACH solver's live extracted dispersive S-matrices (1546 nm & 1550 nm) through ALL 5
# canonical PDEs (Heat, Wave, Nonlinear Burgers, WDM Poisson & Laplace) + MRR Analog ODE and
# compares quantitatively against published literature (Advanced Photonics 7(1) 016007, Kirchhoff ASPIC).
#
# Run: julia --project=julia/MetaFD julia/MetaFD/scripts/130_mzi_pde_multisolver_report.jl

using LinearAlgebra, Printf, Statistics

const SRC130  = joinpath(@__DIR__, "..", "src")
const OUT_DIR = joinpath(@__DIR__, "..", "results", "pramatra")

for f in ("pgocs.jl", "ocs_cad.jl", "pic_pde_mzi.jl")
    include(joinpath(SRC130, f))
end
using .OCSCAD, .PICPDEMZI

j_fdtd = OCSCAD.json_parse(read(joinpath(OUT_DIR, "mzi_pde_gds_fdtd.json"), String))
j_meep = OCSCAD.json_parse(read(joinpath(OUT_DIR, "mzi_pde_meep.json"), String))
j_ngs  = OCSCAD.json_parse(read(joinpath(OUT_DIR, "mzi_pde_ngsolve.json"), String))
j_dlx  = OCSCAD.json_parse(read(joinpath(OUT_DIR, "mzi_pde_dolfinx_palace.json"), String))

const REP_TXT  = joinpath(OUT_DIR, "mzi_pde_multisolver.txt")
const REP_JSON = joinpath(OUT_DIR, "mzi_pde_multisolver.json")
const io = open(REP_TXT, "w")
say(a...) = (s = string(a...); println(s); println(io, s))

say("# PALOMAR MZI PHOTONIC PDE SOLVER — 5-SOLVER FULL-WAVE EM CROSS-VERIFICATION & PDE BENCHMARK")

# Helper to pick nominal coupler row by wavelength
find_lam(rows, lam) = only(filter(r -> get(r, "lam_nm", 0.0) == lam && (!haskey(r, "corner") || startswith(r["corner"], "Nominal")), rows))

dc_c4_1546 = find_lam(j_fdtd["dc_compact4"]["rows"], 1546.0)
dc_c4_1550 = find_lam(j_fdtd["dc_compact4"]["rows"], 1550.0)
dc_y2_1546 = find_lam(j_fdtd["dc_yee2"]["rows"],     1546.0)
dc_y2_1550 = find_lam(j_fdtd["dc_yee2"]["rows"],     1550.0)
dc_mp_1546 = find_lam(j_meep["coupler"]["rows"],     1546.0)
dc_mp_1550 = find_lam(j_meep["coupler"]["rows"],     1550.0)
dc_ng_1546 = find_lam(j_ngs["coupler"]["rows"],      1546.0)
dc_ng_1550 = find_lam(j_ngs["coupler"]["rows"],      1550.0)
dc_dx_1546 = find_lam(j_dlx["rows"],                 1546.0)
dc_dx_1550 = find_lam(j_dlx["rows"],                 1550.0)

k_ref_1550 = dc_ng_1550["kappa"] # High-order p=3 curved-mesh FEM (200k DOFs) gold reference!
k_ref_1546 = dc_ng_1546["kappa"]

say("\n== TABLE 1: 5-Solver Full-Wave EM Cross-Verification on Identical GDSII 50:50 TFLN Coupler ==")
say("  (w=0.60 um, gap=0.30 um, sep=2.60 um, Ls=12.0 um sin-Sbend, L50=2.202 um, n_core=2.138, n_clad=1.444)")
say("  Solver                                   | Paradigm        | k(1546nm) | k(1550nm) | |dk vs p3-FEM| | tot(1550) | Time(s)")
say("  " * "-"^116)
solvers_dc = [
    ("NGSolve 6.2.2608 (p=3 FEM, 200k DOFs)",    "Freq-FEM (Ref)",  dc_ng_1546, dc_ng_1550, j_ngs["coupler"]["time_s"]),
    ("DOLFINx 0.11.0 + MUMPS (Palace-Gmsh)",   "Freq-FEM (P2)",   dc_dx_1546, dc_dx_1550, j_dlx["time_s"]),
    ("MetaFD Compact-4 (ours, h=50 nm)",       "4th-Order FDTD",  dc_c4_1546, dc_c4_1550, j_fdtd["dc_compact4"]["time_s"]),
    ("MetaFD Yee-2 (baseline, h=50 nm)",       "2nd-Order FDTD",  dc_y2_1546, dc_y2_1550, j_fdtd["dc_yee2"]["time_s"]),
    ("MIT MEEP 1.36.0 (h=50 nm, res=20)",      "2nd-Order FDTD",  dc_mp_1546, dc_mp_1550, j_meep["coupler"]["time_s"]),
]
dc_cmp = Dict{String,Any}[]
for (nm, par, r46, r50, ts) in solvers_dc
    dk = abs(r50["kappa"] - k_ref_1550)
    say(@sprintf("  %-40s | %-15s |   %.5f |   %.5f |        %.5f |   %.5f | %6.1f",
        nm, par, r46["kappa"], r50["kappa"], dk, r50["tot"], ts))
    push!(dc_cmp, Dict("solver" => nm, "paradigm" => par, "kappa_1546" => r46["kappa"],
                       "kappa_1550" => r50["kappa"], "dk_vs_ngsolve_p3" => dk,
                       "tot_1550" => r50["tot"], "time_s" => ts))
end
say(@sprintf("  MPB 1.12.0 Eigenmode cross-check         | PWE (64 px/um)  | neff_iso=%.6f (analytic %.6f, err=%.2e), L_pi=%.4f um",
    j_meep["mpb"]["neff_single_mpb"], j_meep["mpb"]["neff_single_analytic"],
    j_meep["mpb"]["neff_single_err"], j_meep["mpb"]["L_pi_um"]))

say("\n== TABLE 2: 4-Solver Full-Wave Verification of 2x2 PALOMAR MZI Optical Multiplier (phi = 0..pi) ==")
say("  phi/pi | Exact cos^2 | MetaFD C4 (err)   | NGSolve p3 (err)  | MetaFD Yee2 (err) | MIT MEEP (err)")
say("  " * "-"^98)
r_c4 = j_fdtd["mzi_compact4"]["rows"]
r_y2 = j_fdtd["mzi_yee2"]["rows"]
r_ng = j_ngs["mzi"]["rows"]
r_mp = j_meep["mzi"]["rows"]
for i in eachindex(r_c4)
    say(@sprintf("   %4.2f  |   %.5f   | %.5f (%.5f) | %.5f (%.5f) | %.5f (%.5f) | %.5f (%.5f)",
        r_c4[i]["phi_pi"], r_c4[i]["exp_cross"],
        r_c4[i]["T_cross"], r_c4[i]["err_cross"],
        r_ng[i]["T_cross"], r_ng[i]["err_cross"],
        r_y2[i]["T_cross"], r_y2[i]["err_cross"],
        r_mp[i]["T_cross"], r_mp[i]["err_cross"]))
end
say(@sprintf("  MAX ERR|      ---    |    %.5f        |    %.5f        |    %.5f        |    %.5f",
    j_fdtd["mzi_compact4"]["max_err"], j_ngs["mzi"]["max_err"],
    j_fdtd["mzi_yee2"]["max_err"], j_meep["mzi"]["max_err"]))

say("\n== TABLE 3: Cross-Solver Photonic PDE Accuracy Matrix (Each EM Solver's Live S-Matrices -> All 5 PDEs!) ==")
say("  (Pure deterministic 16-bit DAC optical kernel: isolates exact EM-solver kappa(1546,1550) dispersion & split error!)")
say("  EM Solver Driving MZI PDE Chip           | Heat 1D | Wave 1D | Burgers | Pois(1546) | Lap(1550) | Mean Acc")
say("  " * "-"^104)
pde_cross = Dict{String,Any}[]
for (nm, _, r46, r50, _) in solvers_dc
    k1 = r46["kappa"]; k2 = r50["kappa"]
    h1 = solve_heat_1d_photonic(; kappa = k2, il_mzi_dB = 0.007, phase_err_std = 0.0, dac_bits = 16, adc_noise_std = 0.0)
    w1 = solve_wave_1d_photonic(; kappa = k2, il_mzi_dB = 0.007, phase_err_std = 0.0, dac_bits = 16, adc_noise_std = 0.0)
    b1 = solve_burgers_1d_photonic(; kappa = k2, il_mzi_dB = 0.007, phase_err_std = 0.0, dac_bits = 16, adc_noise_std = 0.0)
    pl = solve_poisson_laplace_wdm_photonic(; kappa_lam1 = k1, kappa_lam2 = k2, il_mzi_dB = 0.007, phase_err_std = 0.0, dac_bits = 16, adc_noise_std = 0.0)
    accs = [h1.metrics.acc_pct, w1.metrics.acc_pct, b1.metrics.acc_pct, pl.poisson.metrics.acc_pct, pl.laplace.metrics.acc_pct]
    say(@sprintf("  %-40s | %6.2f%% | %6.2f%% | %6.2f%% |    %6.2f%% |   %6.2f%% |  %6.2f%%",
        nm, accs[1], accs[2], accs[3], accs[4], accs[5], mean(accs)))
    push!(pde_cross, Dict("solver" => nm, "heat_pct" => accs[1], "wave_pct" => accs[2],
                          "burgers_pct" => accs[3], "poisson_pct" => accs[4],
                          "laplace_pct" => accs[5], "mean_pct" => mean(accs)))
end

say("\n== TABLE 4: Literature Benchmark Comparison (Our Live FDTD MZI PDE ASIC vs Published Photonic PDE Chips) ==")
m4 = j_fdtd["mesh4_full_chip_fdtd"]
mrr = j_fdtd["mrr_ode_fdtd"]
cal_pde = j_fdtd["pde_benchmarks"][1]
real_pde = j_fdtd["pde_benchmarks"][2]
say(@sprintf("  Our PALOMAR MZI-PDE (16b Cal. FDTD)  | Heat %.2f%% | Wave %.2f%% | Burgers %.2f%% | Pois %.2f%% | Lap %.2f%% | ToF %.1f ps",
    cal_pde["heat_acc_pct"], cal_pde["wave_acc_pct"], cal_pde["burgers_acc_pct"],
    cal_pde["poisson_acc_pct"], cal_pde["laplace_acc_pct"], j_fdtd["gdsii"]["optical_tof_ps"]))
say(@sprintf("  Our PALOMAR MZI-PDE (10b Real. FDTD) | Heat %.2f%% | Wave %.2f%% | Burgers %.2f%% | Pois %.2f%% | Lap %.2f%% | 4x4 RMS |S|^2=%.5f",
    real_pde["heat_acc_pct"], real_pde["wave_acc_pct"], real_pde["burgers_acc_pct"],
    real_pde["poisson_acc_pct"], real_pde["laplace_acc_pct"], m4["rms_P_err"]))
say("  Adv. Photonics 7(1) 016007 (2025)    | Heat ~97%  | Wave ~93.7%| Burgers ~97%  | Pois 95.9% | Lap 95.8% | 9x9 MRR + Microcomb")
say("  Kirchhoff-Node ASPIC (MIT/Nature)    | 86.4-90.0% vs COMSOL (hundreds of ns latency vs ms digital)")
say(@sprintf("  Our Add-Drop MRR Analog ODE (FDTD)   | Lorentzian T(w)=b/(a+jw) fit R^2=%.5f (Acc %.2f%%, Q=%.1f, tau=%.2f ps)",
    mrr["lorentzian_r2"], mrr["lorentzian_acc_pct"], mrr["Q_fdtd"], mrr["tau_ps"]))

write(REP_JSON, OCSCAD.json_string(Dict(
    "coupler_5solver" => dc_cmp,
    "mpb" => j_meep["mpb"],
    "mzi_4solver_max_err" => Dict(
        "metafd_compact4" => j_fdtd["mzi_compact4"]["max_err"],
        "ngsolve_p3_fem"  => j_ngs["mzi"]["max_err"],
        "metafd_yee2"     => j_fdtd["mzi_yee2"]["max_err"],
        "mit_meep_1_36"   => j_meep["mzi"]["max_err"],
    ),
    "pde_cross_solver" => pde_cross,
    "full_4port_mesh_fdtd" => m4,
    "mrr_ode_fdtd" => mrr,
    "gdsii" => j_fdtd["gdsii"],
)))
close(io)
say("\nWrote $REP_TXT and $REP_JSON")
