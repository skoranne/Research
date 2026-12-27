# Unit tests for foundry JSON PDK process descriptions (GF Fotonix 45SPCLO + FDX Fusion FD-SOI,
# GF FDX Fusion BEOL SiN, and 810 nm Si3N4 MPW) and PDK-driven 3D trapezoidal FDE, Payne-Lacey
# roughness loss, ChipSpec calibration, and 2D thermal air-trench solver.
using Test, MetaFD, Printf
include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))
include(joinpath(@__DIR__, "..", "src", "pic2d.jl"))
include(joinpath(@__DIR__, "..", "src", "chip2d.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_thermal.jl"))
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_pdk.jl"))
using .PICPDK

const PDK_DIR = joinpath(@__DIR__, "..", "pdk")

@testset "PICPDK — Foundry JSON Process Descriptions & FDTD/3D-FDE Physics Bridge" begin
    @testset "Load and validate all 3 foundry JSON PDK profiles" begin
        for fn in ("gf_fotonix_45spclo_fdsoi.json", "gf_fdx_fusion_beol_sin.json", "sin810_mpw_foundry.json")
            pdk = load_pdk(joinpath(PDK_DIR, fn))
            @test pdk.raw["schema_version"] == "1.0.0"
            @test haskey(pdk.raw["wafer_substrate"], "cmos_fdsoi_3d_die")
            @test haskey(pdk.raw["crossing_spec"], "primary_type")
            @test haskey(pdk.raw["edge_coupler"], "type")
        end
    end

    @testset "Sellmeier material dispersion accuracy & thermo-optic shift" begin
        pdk = load_pdk(joinpath(PDK_DIR, "gf_fotonix_45spclo_fdsoi.json"))
        # Crystalline Si at 1310 nm ~ 3.504; thermal SiO2 ~ 1.447; LPCVD Si3N4 ~ 2.003
        @test 3.500 < pdk_index(pdk, "Si", 1.310) < 3.508
        @test 1.445 < pdk_index(pdk, "SiO2_thermal", 1.310) < 1.449
        @test 1.998 < pdk_index(pdk, "Si3N4_LPCVD", 1.310) < 2.008
        # Normal dispersion: shorter wavelength -> higher index
        @test pdk_index(pdk, "Si3N4_LPCVD", 0.810) > pdk_index(pdk, "Si3N4_LPCVD", 1.310)
        # Positive dn/dT increases index with temperature
        @test pdk_index(pdk, "Si", 1.310; dT_K = 10.0) > pdk_index(pdk, "Si", 1.310; dT_K = 0.0)
    end

    @testset "Etched trapezoidal profile & 3D FDE corner monotonicity" begin
        pdk = load_pdk(joinpath(PDK_DIR, "gf_fotonix_45spclo_fdsoi.json"))
        pr = pdk_trapezoid_profile(pdk, "si_core"; corner = "nom")
        # Etch bias (-8 nm) makes w_mid < w_drawn; sidewall angle < 90 deg makes w_bot > w_mid > w_top
        @test pr.w_mid ≈ 0.392 atol = 1e-6
        @test pr.w_bot > pr.w_mid > pr.w_top
        @test pr.inside(0.0, 0.0)
        @test !pr.inside(0.0, pr.t)
        # Fast corner (wider, thicker, higher n) has strictly higher neff_3d than nom > slow!
        tab = pdk_corner_table(pdk, "si_core", 1.310; h = 0.035)
        ne_nom  = first(r.neff_3d for r in tab if r.corner == "nom")
        ne_fast = first(r.neff_3d for r in tab if r.corner == "fast")
        ne_slow = first(r.neff_3d for r in tab if r.corner == "slow")
        @test ne_fast > ne_nom > ne_slow > 1.45
        # Tighter confinement (fast corner) yields longer beat length L50_3d than slow corner
        L_fast = first(r.L50_3d_um for r in tab if r.corner == "fast")
        L_slow = first(r.L50_3d_um for r in tab if r.corner == "slow")
        @test L_fast > L_slow > 1.0
        # SiN Payne-Lacey scattering loss is much lower than high-contrast SOI
        f_si  = pdk_3d_fde(pdk, "si_core", 1.310; h = 0.035)
        f_sin = pdk_3d_fde(pdk, "sin1",    1.310; h = 0.035)
        @test 0.5 < f_si.loss_dB_cm < 8.0
        @test 0.02 < f_sin.loss_dB_cm < 0.5
        @test f_sin.loss_dB_cm < 0.2 * f_si.loss_dB_cm
    end

    @testset "PDK-driven ChipSpec 3D calibration & thermal trench verification" begin
        pdk_sin = load_pdk(joinpath(PDK_DIR, "sin810_mpw_foundry.json"))
        spec = pdk_chip_spec(pdk_sin, "sin1", 2, [([(1, 2)], 3.0)]; sep = 2.40, Ls = 12.0, h = 0.040)
        @test spec.width ≈ 0.474 atol = 1e-6 # 0.480 - 0.006 etch bias
        @test spec.gap ≈ 0.206 atol = 1e-6   # 0.200 + 0.006 etch bias
        # FD-SOI BEOL SiN thermal isolation: air trenches cut 10 um crosstalk by > 40 dB!
        pdk_fdx = load_pdk(joinpath(PDK_DIR, "gf_fdx_fusion_beol_sin.json"))
        th_no = pdk_thermal_solve(pdk_fdx, "sin1"; use_trench = false, x_probe = 10.0, h = 0.20)
        th_tr = pdk_thermal_solve(pdk_fdx, "sin1"; use_trench = true,  x_probe = 10.0, h = 0.20)
        @test th_tr.P_pi_mW < th_no.P_pi_mW
        @test th_tr.leak < 1e-3 * th_no.leak # > 30 dB isolation even at coarse 0.20 um test grid
    end
end
