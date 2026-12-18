# Batched periodic unit cells and slab TMM (src/unitcell.jl), on the KernelAbstractions CPU backend.
# References: results/unitcell/validation.txt (scripts/03_unitcell_validation.jl, GPU Float32): slab (w = P) vs TMM,
# max |t_FDTD - t_TMM| over H ∈ {0.2,0.4,0.6,0.8}, λ 0.50..0.70: compact4 res30 9.14e-2, res60 1.36e-2;
# yee2 res30 1.00, res60 0.212.
using KernelAbstractions
include(joinpath(@__DIR__, "lib_ka.jl"))

@testset "unitcell: TMM film analytic limits (Fresnel, half-wave, quarter-wave AR)" begin
    n1, n3, λ = 1.46, 1.0, 0.6
    t13 = 2n1 / (n1 + n3)
    @test tmm_film(n1, 2.4, n3, 0.0, λ) ≈ t13 rtol = 1e-14                      # zero thickness
    d = 0.37
    @test tmm_film(n1, n1, n3, d, λ) ≈ t13 * cis(2π / λ * n1 * d) rtol = 1e-14  # index-matched film = propagation
    @test tmm_film(n1, 2.4, n3, λ / (2 * 2.4), λ) ≈ -t13 rtol = 1e-13            # half-wave layer is absent (phase π)
    nq = sqrt(n1 * n3)                                                            # quarter-wave AR coating: T = 1
    @test (n3 / n1) * abs2(tmm_film(n1, nq, n3, λ / (4nq), λ)) ≈ 1 rtol = 1e-13
    # lossless energy bound T = (n3/n1)|t|^2 <= 1 for any thickness
    @test all((n3 / n1) * abs2(tmm_film(n1, 2.4, n3, dd, λ)) <= 1 + 1e-14 for dd in range(0, 1; length = 101))
    @test slab_trel(CellLayout(), 0.0, λ) ≈ 1 rtol = 1e-14
end

@testset "unitcell: pixel-averaged permittivity integrates the exact geometry" begin
    L = CellLayout(res = 30)
    h = 1 / L.res
    ws = [0.0, 0.07, 0.13, 0.3]; Hs = [0.0, 0.33, 0.6, 0.8]
    e = cell_eps(L, ws, Hs)
    @test size(e) == (round(Int, L.P * L.res), round(Int, (2L.t_pml + L.t_sub + L.Hmax + L.t_air) * L.res), 4)
    for k in 2:4                                    # excess over the bare substrate = w H (n_pil^2 - 1), exactly
        @test sum(e[:, :, k] .- e[:, :, 1]) * h^2 ≈ ws[k] * Hs[k] * (L.n_pil^2 - 1) rtol = 1e-12
    end
    # x mirror symmetry of the centred ridge (cells are centred at x = P/2)
    @test e[:, :, 3] ≈ e[end:-1:1, :, 3]
    # layered background: bottom substrate, top air, one mixed pixel at the interface
    col = e[1, :, 1]
    @test col[1] ≈ L.n_sub^2 && col[end] ≈ 1
    @test count(x -> 1 < x < L.n_sub^2 - 1e-12, col) <= 1
    @test sum(col .- 1) * h ≈ (L.n_sub^2 - 1) * (MetaFD.cell_y0(L) + h / 2) rtol = 1e-12
end

@testset "unitcell: batched FDTD slab vs TMM (CPU, Float64), order, batch independence" begin
    U = ka_cached("lib_ka2d.jl", :ka2d_all, tier_on(:full))["uc"]
    e30 = U["slab_compact4_30"]; ey30 = U["slab_yee2_30"]
    @test U["tail_30"] < 1e-3                       # the pulse has left the cell (Trun long enough)
    # summary (21 wavelengths, GPU Float32) 9.14e-2; here 11 of the same wavelengths, CPU Float64
    @test e30 ≈ 9.14e-2 rtol = 0.05
    @test ey30 > 5 * e30                            # Yee's bulk dispersion error dominates (summary: 1.00 vs 0.09)
    golden("unitcell", "slab_err_compact4_res30" => e30, "slab_err_yee2_res30" => ey30; rtol = 1e-6)
    if tier_on(:full)
        e60 = U["slab_compact4_60"]
        @test e60 ≈ 1.36e-2 rtol = 0.05
        @test 2.4 < log2(e30 / e60) < 3.1            # summary: observed order 2.75 (interfaces limit it to ~2 later)
    end
    # batch independence + reference member: a cell alone or inside a batch gives the same t
    @test maximum(abs.(U["batch"][2, :] .- U["solo"][1, :])) < 1e-13
    @test maximum(abs.(U["ref"] .- 1)) < 1e-13      # w = 0 is the reference itself
    # Float32 (as on the GPU) agrees with Float64 to single precision
    @test maximum(abs.(U["solo32"] .- U["solo"])) < 2e-4
end
