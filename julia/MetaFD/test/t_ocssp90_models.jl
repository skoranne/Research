# All-nitride redesign of the projective-plane switch (src/ocs_sp90.jl) and what it added to src/pic2d.jl and src/pic_trans.jl,
# the part without time stepping: TM modes of a layer stack, semi-vectorial cross-section modes of both polarisations, odd
# supermodes, bends without a step of curvature, idle elements at rest unheated. (FDTD and heat solver: t_ocssp90_fdtd.jl.)
# References: analytic slab dispersion, the symmetry of a square core, a strip ten kelvin warmer, closed forms of
# the bend shapes, the index of the same tip in results/skywater_tfln (branch studio); goldens from these grids.
addon("fdtd2d_te.jl"); addon("pic2d.jl"); addon("pic_trans.jl"); addon("pgocs.jl")
using .PGOCS
addon("ocs_sp90.jl")
using LinearAlgebra, TOML

@testset "ocssp90: TM stack modes, quasi-TM equivalent index, TM expansion" begin
    lam = 1.311
    for (n, t) in ((1.995, 0.5), (1.7636, 0.6))
        m = pic_stack_modes([(0.0, t, n)], PIC_N_SIO2, lam; nmodes = 2, dx = 0.005, window = (-4.0, 4.0), pol = :H)
        @test m.neff[1] ≈ pic_slab_mode(n, PIC_N_SIO2, t, lam; pol = :H).neff atol = 6e-4          # the dispersion relation
        @test m.neff[1] < pic_stack_modes([(0.0, t, n)], PIC_N_SIO2, lam; nmodes = 1, dx = 0.005, window = (-4.0, 4.0)).neff[1]   # TM below TE
        @test sum(abs2, m.E[:, 1]) * 0.005 ≈ 1 && abs(dot(m.E[:, 1], m.E[:, 2])) * 0.005 < 1e-10
    end
    @test_throws ArgumentError pic_stack_modes([(0.0, 0.5, 1.9)], PIC_N_SIO2, lam; window = (-2.0, 2.0), pol = :X)
    for w in (0.3, 0.6, 1.0)                                              # the definition of the equivalent index, quasi-TM
        ne = pic_equiv_index(w; t = 0.5, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam, pol = :H)
        ns = pic_slab_mode(PIC_N_SIN, PIC_N_SIO2, 0.5, lam; pol = :H).neff
        @test pic_slab_mode(ne, PIC_N_SIO2, 0.5, lam; pol = :H).neff ≈ pic_slab_mode(ns, PIC_N_SIO2, w, lam; pol = :E).neff atol = 1e-9
    end
    nh = 1.9; lead(nA, nB) = ([nA[1]; nA; 0.0], [0.0; nB; nB[end]])
    s = pic_stack_modes([(0.0, 0.5, nh), (0.95, 0.5, nh)], PIC_N_SIO2, lam; nmodes = 2, dx = 0.01, window = (-3.25, 4.2), pol = :H)
    Lc = lam / (2 * (s.neff[1] - s.neff[2]))
    r1 = pic_transition_eme(lead(fill(nh, 98), fill(nh, 98))...; tA = 0.5, tB = 0.5, gap = 0.45, lam = lam, dy = Lc / 98, nmodes = 4, pol = :H)
    r2 = pic_transition_eme(lead(fill(nh, 98), fill(nh, 98))...; tA = 0.5, tB = 0.5, gap = 0.45, lam = lam, dy = Lc / 196, nmodes = 4, pol = :H)
    @test 0.97 < r1.T <= 1 + 1e-9                                         # full transfer after the TM beat length,
    @test r2.T ≈ 0.5 atol = 0.03                                          # half after half of it
    te = pic_stack_modes([(0.0, 0.5, nh), (0.95, 0.5, nh)], PIC_N_SIO2, lam; nmodes = 2, dx = 0.01, window = (-3.25, 4.2))
    @test Lc < lam / (2 * (te.neff[1] - te.neff[2]))                      # TM reaches further into the oxide: it crosses sooner
    @test_throws ArgumentError pic_transition([[1.9, 1.8, 0.0]], [[0.0, 1.9, 1.9]]; tA = 0.5, tB = 0.5, pol = :H)   # one core material only in the TM solver
    golden("ocssp90", "tm_beat_length_um" => Lc; rtol = 1e-6)
end

@testset "ocssp90: semi-vectorial cross-section modes" begin
    kw = (n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = 1.311, h = 0.05, half = 3.0)
    sq = Dict(p => pic_tip_mode(0.5, 0.5; kw..., pol = p) for p in (:scalar, :te, :tm))
    @test sq[:te].neff ≈ sq[:tm].neff rtol = 1e-9                         # a square core does not tell the polarisations apart
    @test sq[:te].neff < sq[:scalar].neff - 0.02                          # and the scalar operator confines too well
    @test all(m -> m.nodeless && m.residual < 1e-8, values(sq))
    wide = Dict(p => pic_tip_mode(5.0, 0.5; kw..., pol = p).neff for p in (:te, :tm))
    @test wide[:te] ≈ pic_slab_mode(PIC_N_SIN, PIC_N_SIO2, 0.5, 1.311; pol = :E).neff atol = 6e-3       # a wide strip is the film: TE ...
    @test wide[:tm] ≈ pic_slab_mode(PIC_N_SIN, PIC_N_SIO2, 0.5, 1.311; pol = :H).neff atol = 6e-3       # ... and TM
    tall = pic_tip_mode(0.3, 0.6; kw..., pol = :te).neff; flat = pic_tip_mode(0.6, 0.3; kw..., pol = :tm).neff
    @test tall ≈ flat rtol = 1e-9                                         # the same strip turned by a quarter turn
    @test_throws ArgumentError pic_tip_mode(0.5, 0.5; kw..., pol = :x)
    # the tip of results/skywater_tfln (branch studio): 0.33 x 0.4 um at 1550 nm, index 1.46294 by an independent solver
    nsin = sqrt(1 + 3.0249 * 1.55^2 / (1.55^2 - 0.1353406^2) + 40314 * 1.55^2 / (1.55^2 - 1239.842^2))
    nox = sqrt(1 + 0.6961663 * 1.55^2 / (1.55^2 - 0.0684043^2) + 0.4079426 * 1.55^2 / (1.55^2 - 0.1162414^2) + 0.8974794 * 1.55^2 / (1.55^2 - 9.896161^2))
    tip = pic_tip_mode(0.33, 0.4; n_core = nsin, n_clad = nox, lam = 1.55, h = 0.05, half = 7.0, pol = :te)
    @test tip.neff ≈ 1.46294 atol = 1e-3
    @test -pic_dB(pic_gauss_overlap(tip, 3.0)) ≈ 0.4535 atol = 0.05       # its loss to a 3 um fibre mode
    @test pic_tip_mode(0.33, 0.4; n_core = nsin, n_clad = nox, lam = 1.55, h = 0.05, half = 7.0).neff > tip.neff + 0.02
    # odd supermode of two strips: antisymmetric, below the even one, and the splitting falls with the gap
    sp = Float64[]
    for g in (0.4, 0.6)
        st = [(-(0.6 + g) / 2, 0.6), ((0.6 + g) / 2, 0.6)]
        e = pic_tip_mode(st, 0.5; kw..., pol = :te); o = pic_tip_mode(st, 0.5; kw..., pol = :te, odd = true)
        N = length(o.xs); @test maximum(abs, o.E .+ o.E[N:-1:1, :]) < 1e-9 * maximum(abs, o.E)
        @test !o.nodeless && o.residual < 1e-8 && PIC_N_SIO2 < o.neff < e.neff
        push!(sp, e.neff - o.neff)
    end
    @test sp[2] < 0.6 * sp[1]
    golden("ocssp90", "sv_neff_square_h05" => sq[:te].neff, "sv_split_te_g04_h05" => sp[1]; rtol = 1e-6)
end

@testset "ocssp90: bends without a step of curvature" begin
    Ls = 24.0; dx = -0.95; f(y, shape) = pic_sbend(y, 0.0, Ls, 1.5, dx; shape = shape)
    for shape in (:cos, :sin)
        @test f(0.0, shape)[1] ≈ 1.5 && f(Ls, shape)[1] ≈ 1.5 + dx && f(Ls / 2, shape)[1] ≈ 1.5 + dx / 2
        @test f(0.0, shape)[2] ≈ 1 && f(Ls, shape)[2] ≈ 1                  # no slope at the ends
        @test issorted([f(y, shape)[1] for y in range(0, Ls; length = 50)]; rev = true)
        @test f(-3.0, shape) == f(0.0, shape) && f(Ls + 3, shape) == f(Ls, shape)
    end
    curv(y, shape; e = 1e-3) = (f(y + e, shape)[1] - 2f(y, shape)[1] + f(y - e, shape)[1]) / e^2
    @test abs(curv(1e-3, :sin)) < 2e-5 && abs(curv(Ls / 2, :sin)) < 1e-6   # :sin starts and ends straight
    @test curv(1e-3, :cos) ≈ dx * π^2 / (2Ls^2) rtol = 1e-3                # :cos starts at its largest curvature
    @test maximum(abs(curv(y, :sin)) for y in range(0.1, Ls - 0.1; length = 400)) ≈ abs(dx) * 2π / Ls^2 rtol = 1e-3
    @test f(5.0, :cos) == (1.5 + dx * (1 - cos(π * 5 / Ls)) / 2, hypot(1.0, dx * π / (2Ls) * sin(π * 5 / Ls)))   # the default is what it was
    @test_throws ArgumentError pic_sbend(1.0, 0.0, Ls, 0.0, 1.0; shape = :tanh)
    L = 40.0; a = 1.9
    for shape in (:cos, :sin)
        @test pic_bump(0.0, 0.0, L, a; shape = shape)[1] ≈ 0 atol = 1e-12
        @test pic_bump(L / 2, 0.0, L, a; shape = shape)[1] ≈ a && pic_bump(L / 4, 0.0, L, a; shape = shape)[1] ≈ pic_bump(3L / 4, 0.0, L, a; shape = shape)[1]
    end
    @test pic_bump_extra(L, 0.3; shape = :sin) ≈ 3 * 0.3^2 / L rtol = 1e-3   # small slopes: half the mean square slope times the length
    @test pic_bump_extra(L, 0.3) ≈ π^2 * 0.3^2 / (4L) rtol = 1e-3
    A = pic_bump_amp(L, 0.6, 0.265; shape = :sin)
    @test pic_bump_extra(L, 0.6 + A; shape = :sin) - pic_bump_extra(L, 0.6; shape = :sin) ≈ 0.265 atol = 1e-9
    @test A < pic_bump_amp(L, 0.6, 0.265)                                  # the same delay from a smaller bulge than the cosine needs
end

@testset "ocssp90: technology models" begin
    lam = 1.31
    @test sp90_slab_index(:te) == pic_slab_mode(PIC_N_SIN, PIC_N_SIO2, SP90.t, lam; pol = :E).neff
    @test sp90_slab_index(:tm) < sp90_slab_index(:te)
    @test_throws ArgumentError sp90_slab_index(:x)
    for p in (:te, :tm)
        ne = sp90_strip_index(p); @test PIC_N_SIO2 < ne < sp90_slab_index(p)
        @test sp90_strip_index(p; w = 5.0) ≈ sp90_slab_index(p) atol = 5e-3
        d = sp90_dneff_dT(p)
        hot = sp90_strip_index(p; n_core = PIC_N_SIN + 10 * SP90.dndT_sin, n_clad = PIC_N_SIO2 + 10 * SP90.dndT_sio2)
        @test (hot - ne) / 10 ≈ d.dneff_dT rtol = 1e-3                                   # the strip, ten kelvin warmer
        @test SP90.dndT_sio2 < d.dneff_dT < SP90.dndT_sin && d.share_core > d.share_clad > 0
        @test sp90_dneff_dT(p; dndT_clad = 0.0).dneff_dT ≈ d.share_core * SP90.dndT_sin
    end
    @test sp90_strip_index(:te) > sp90_strip_index(:tm)
    @test sp90_strip_index(:te) ≈ pic_slab_mode(sp90_slab_index(:te), PIC_N_SIO2, SP90.w, lam; pol = :H).neff      # the lateral slab in the other polarisation
    L = [sp90_coupling_length(p, l) for p in (:te, :tm), l in (1.271, 1.331)]
    @test all(L[:, 2] .< L[:, 1])                                          # longer wavelength, stronger coupling
    @test all(0.97 .< L[2, :] ./ L[1, :] .< 1.01)                          # the reason for the 0.6 x 0.5 um core: both polarisations couple alike
    r04 = sp90_coupling_length(:tm, 1.301; w = 1.0, t = 0.4) / sp90_coupling_length(:te, 1.301; w = 1.0, t = 0.4)
    @test r04 < 0.75                                                       # which a 1.0 x 0.4 um core does not do
    @test sp90_coupling_length("te", 1.301) == sp90_coupling_length(:te, 1.301)
    @test sp90_coupling_length(:te, 1.301; gap = 0.7) > 2 * sp90_coupling_length(:te, 1.301)
    ell = sp90_decay_length(:te, 1.301)
    gam = 2π / 1.301 * sqrt(sp90_strip_index(:te; lam = 1.301)^2 - PIC_N_SIO2^2)
    @test ell ≈ 1 / gam rtol = 0.08                                        # the coupling falls as the field of one guide does
    @test sp90_path_phase(0.05, 0.25, y -> 0.0, 10.0) ≈ 0.5
    @test sp90_path_phase(0.05, 0.25, y -> 0.5, 10.0) ≈ 0.5 * exp(-2)
    @test sp90_path_phase(0.05, 0.25, y -> y, 40.0; n = 20000) ≈ 0.05 * 0.25 rtol = 1e-4
    golden("ocssp90", "lpi_te_1301" => sp90_coupling_length(:te, 1.301), "lpi_tm_1301" => sp90_coupling_length(:tm, 1.301), "dneff_dT_te" => sp90_dneff_dT(:te).dneff_dT; rtol = 1e-6)
    # one coupler for two polarisations: the search over both is the search for one when the two are the same
    c0 = [0.30, 0.33, 0.36, 0.39]; c1 = [0.044, 0.0465, 0.049, 0.0515]; ne = fill(1.67, 4)
    one = pic_winc_design(c0, c1, ne, PIC_OBAND); two = sp90_winc_design([(c0, c1), (c0, c1)], [ne, ne], PIC_OBAND)
    @test two[2:4] == one[2:4] && two[1] ≈ one[1]
    mix = sp90_winc_design([(c0, c1), (1.06 .* c0, 1.06 .* c1)], [ne, ne], PIC_OBAND)
    @test mix[1] >= one[1] && mix[1] < 0.03                                # a compromise is no better than either alone, and still flat
    @test mix[1] ≈ max(maximum(abs.(pic_winc_model(c0, c1, ne, PIC_OBAND, mix[2:4]...) .- 0.5)), maximum(abs.(pic_winc_model(1.06 .* c0, 1.06 .* c1, ne, PIC_OBAND, mix[2:4]...) .- 0.5)))
end

@testset "ocssp90: idle elements unheated, heater power" begin
    E = ElementModel(0.48; il_dc_dB = 0.01, floor_dB = -35.0); U = sp90_idle_unpowered(E)
    @test U.t == (E.t[2], E.t[1]) && U.leak == (E.leak[2], E.leak[1])
    @test U.leak[1] ≈ 10^(-0.002) * (1 - 2 * 0.48)^2                       # an idle element leaks (1 - 2 kappa)^2, not the floor
    @test tree_gain(U, 3, -1, 5) ≈ U.leak[1]^2 * U.t[1]                    # idle tree: every element in its unheated state
    F = Fabric(3; g = 2)
    for (a, b) in ((1, 2), (3, 17), (26, 1), (11, 11))
        _, ri, ro, ti, to = route(F, a, b)
        @test sp90_driven(F, a, b) == sum(count_ones, (ri, ro, ti, to))
        @test element_il(F, U, a, b) ≈ -10log10(U.t[2]^sp90_driven(F, a, b) * U.t[1]^(path_metrics(F, a, b)[1] - sp90_driven(F, a, b)))
    end
    @test 0 <= minimum(sp90_driven(F, a, b) for a in 1:F.N, b in 1:F.N) && maximum(sp90_driven(F, a, b) for a in 1:F.N, b in 1:F.N) <= maximum(path_metrics(F, a, b)[1] for a in 1:F.N, b in 1:F.N)
    perm = collect(F.N:-1:1); p = sp90_power(F, perm, 100.0)
    @test p.driven == sum(sp90_driven(F, a, perm[a]) for a in 1:F.N) && p.total_W ≈ p.driven * 0.1
    @test p.mean_per_path ≈ p.driven / F.N && p.max_per_path == maximum(sp90_driven(F, a, perm[a]) for a in 1:F.N)
    half = copy(perm); half[1:2:end] .= 0; half = [half[a] == 0 ? 0 : half[a] for a in 1:F.N]
    @test sp90_power(F, half, 100.0).driven < p.driven && sp90_power(F, zeros(Int, F.N), 100.0).total_W == 0
    @test crosstalk(F, perm, U).worst_dB != crosstalk(F, perm, E).worst_dB  # which state rests matters when the coupler is off 1/2 ...
    E0 = ElementModel(0.5; il_dc_dB = 0.01, floor_dB = -35.0)
    @test crosstalk(F, perm, sp90_idle_unpowered(E0)).worst_dB ≈ crosstalk(F, perm, E0).worst_dB     # ... and not when it is exact
    golden("ocssp90", "xt_idle_unpowered_dB" => crosstalk(F, perm, U).worst_dB, "driven_reverse_perm" => Float64(p.driven); rtol = 1e-9)
end

@testset "ocssp90: results/ocs_sp90 agrees with the code" begin
    dir = joinpath(TEST_ROOT, "..", "results", "ocs_sp90")
    if isfile(joinpath(dir, "keys_modes.toml"))                             # absent in a mutation run (results are not copied)
        K = TOML.parsefile(joinpath(dir, "keys_modes.toml"))
        @test K["neff_te"] ≈ [sp90_strip_index(:te; lam = l) for l in PIC_OBAND] && K["dneff_dT_tm"] ≈ sp90_dneff_dT(:tm).dneff_dT
        @test K["studio_tip_neff"] ≈ 1.46294 atol = 1e-3
        @test abs(K["neff_sv_te"] - K["neff_sv_tm"]) < 0.03
    end
    if isfile(joinpath(dir, "keys_budget.toml"))
        B = TOML.parsefile(joinpath(dir, "keys_budget.toml"))
        @test all(k -> abs(k - 0.5) < 0.05, vcat(B["kappa_te"], B["kappa_tm"])) && B["il_max"] <= max(B["il_te"][3], B["il_tm"][3]) + 1e-9
        @test B["il_max"] ≈ sum(B["terms"]) atol = 0.02
        @test B["power_rows"][2][2] < B["power_rows"][1][2]
    end
end
