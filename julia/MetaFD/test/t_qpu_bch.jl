# Unit tests for QPUBCH (exact GF(2^m) BCH algebra, CSS dual-containing theorem, EA-QBCH ebits,
# sparse GB-BCH w_c=6 codes, HGP-BCH, concatenated Steane x BCH, extended Palomar scale-out tiers,
# and non-cryogenic 300 K PIC thermal/loss analysis) + PRAMATRA ASIC GDSII artifact checks.
using Test
for _f in ("qpuqec.jl", "qpu_bch.jl")
    if @isdefined(addon); addon(_f); else; include(joinpath(@__DIR__, "..", "src", _f)); end
end
using .QPUQEC, .QPUBCH

@testset "QPUBCH: GF(2^m) primitive BCH, EA-QBCH, GB-BCH, HGP, scale-out & non-cryo PIC" begin
    # 1. GF(2)[x] polynomial arithmetic identities
    a = BigInt(0b1011); b = BigInt(0b1101)
    p = gf2_poly_mul(a, b)
    @test gf2_poly_div(p, a) == b
    @test gf2_poly_mod(p, a) == 0
    @test gf2_poly_gcd(p, a) == a
    @test gf2_poly_recip(BigInt(0b1011), 3) == BigInt(0b1101)

    # 2. Exact narrow-sense primitive binary BCH dual-containing theorem
    b7 = bch_generator(3, 3)
    @test b7.n == 7 && b7.k_cl == 4 && b7.dual_containing && b7.k_quantum == 1
    b15_3 = bch_generator(4, 3)
    @test b15_3.n == 15 && b15_3.k_cl == 11 && b15_3.dual_containing && b15_3.k_quantum == 7
    b15_5 = bch_generator(4, 5)
    @test b15_5.n == 15 && b15_5.k_cl == 7 && !b15_5.dual_containing
    b31_5 = bch_generator(5, 5)
    @test b31_5.n == 31 && b31_5.k_cl == 21 && b31_5.dual_containing && b31_5.k_quantum == 11
    b63_7 = bch_generator(6, 7)
    @test b63_7.n == 63 && b63_7.k_cl == 45 && b63_7.dual_containing && b63_7.k_quantum == 27
    b63_9 = bch_generator(6, 9)
    @test !b63_9.dual_containing
    b127_11 = bch_generator(7, 11)
    @test b127_11.n == 127 && b127_11.k_cl == 92 && b127_11.dual_containing && b127_11.k_quantum == 57

    # 3. CSS orthogonality & logical qubit count verification
    for (m, d, kexp) in ((3, 3, 1), (4, 3, 7), (5, 5, 11), (5, 7, 1))
        q = qbch_css(m, d)
        @test q.k == kexp
        @test all(iszero, (Int.(q.code.HX) * transpose(Int.(q.code.HZ))) .% 2)
        @test q.w_sparse <= q.w_raw
    end
    @test_throws ArgumentError qbch_css(4, 5)

    # 4. Entanglement-Assisted Quantum BCH (EA-QBCH) recovers non-dual-containing BCH codes via ebits
    ea15 = ea_qbch_params(4, 5)
    @test !ea15.dual_containing && ea15.c_ebits == 4 && ea15.k_ea == 3 && ea15.w_check == 4
    @test ea15.w_check_total_range[2] >= ea15.w_check && ea15.lanes_per_logical > (15 + 2 * 8) / 3
    ea63 = ea_qbch_params(6, 9)
    @test !ea63.dual_containing && ea63.c_ebits == 6 && ea63.k_ea == 21

    # 5. Quasi-Cyclic Sparse-BCH Generalized Bicycle (w_c = 6!) & Hypergraph Product (true X&Z upper-bound d!)
    gb30 = gb_bch_code(15, 4; search = 30, seed = 11)
    @test gb30.n == 30 && gb30.k >= 8 && gb30.w_check == 6 && gb30.d_est <= 8
    @test all(iszero, (Int.(gb30.code.HX) * transpose(Int.(gb30.code.HZ))) .% 2)
    @test maximum(sum(gb30.code.HX; dims = 2)) == 6
    gb62 = gb_bch_code(31, 5; search = 30, seed = 13)
    @test gb62.n == 62 && gb62.k >= 10 && gb62.w_check == 6
    @test all(iszero, (Int.(gb62.code.HX) * transpose(Int.(gb62.code.HZ))) .% 2)

    H7 = [1 0 1 1 1 0 0; 0 1 0 1 1 1 0; 0 0 1 0 1 1 1]
    hg = hgp_code(H7, H7; d_est = 3)
    @test length(hg) == 58 && k_logical(hg) == 16
    @test all(iszero, (Int.(hg.HX) * transpose(Int.(hg.HZ))) .% 2)

    # 6. Concatenated Steane x Outer BCH (both idealized noiseless-outer lower bound & realistic noisy-outer!)
    @test concat_bch_failure(0.01, 15, 1) < 0.012
    @test concat_bch_failure(0.001, 31, 2) < 1e-5
    @test concat_bch_failure(0.001, 63, 3) < 1e-6
    cn = concat_bch_noisy_outer(0.01, 15, 4, 4, 1; p_seam = 2.08e-4)
    @test cn.total_chips == 15 + 2 * 4 && cn.p_fail_realistic > concat_bch_failure(0.01, 15, 1)

    # 7. Extended Palomar PG(2,q) scale-out & Non-Cryogenic 300 K PIC analysis
    sc = palomar_scaleout_tiers()
    # With local gate error floor m=1e-4, distilled_sign(0.0028, 1e-4) ~ 2.08e-4 (cannot beat 2*m*(1-m)!)
    @test 1.8e-4 < sc.p_dist_seam < 3.0e-4
    @test length(sc.tiers) == 6
    @test sc.tiers[1].chiplets == 1 && sc.tiers[1].logical_d3_6 == 1
    @test sc.tiers[end].chiplets == 512 && sc.tiers[end].lanes == 8192 && sc.tiers[end].logical_d12 == 384
    @test sc.tiers[4].pic_heater_W > sc.tiers[4].pic_heater_undercut_W

    nc = non_cryo_pic_analysis()
    @test length(nc.architectures) == 6
    @test nc.thermo_optic.stability_ratio > 7.0
    @test nc.thermo_optic.dphi_SiN_150cm_10mK_rad > 1.5
    @test nc.thermo_optic.wall_power_64chips_4K_W >= 500 * nc.thermo_optic.wall_power_64chips_300K_W
    # Realistic demonstrated Split-T has e2e loss > 20%; aspirational chip-to-detector rows sit below FBQC/guarded thresholds
    split_demo = first(a for a in nc.architectures if occursin("Demo 0.24dB", a.name))
    split_ocs = first(a for a in nc.architectures if occursin("OCS+Spiral", a.name) && !a.cryo_waveguide)
    split_opt = first(a for a in nc.architectures if occursin("Direct 0.05dB", a.name))
    @test split_demo.e2e_loss > 0.20 && !split_demo.ft_capable
    @test split_ocs.link_loss < nc.fbqc_thresholds.shor22_boosted && split_ocs.e2e_loss > split_ocs.link_loss
    @test split_opt.link_loss < nc.fbqc_thresholds.guarded_leaf
    @test length(pramatra_roadmap()) == 5

    # 8. Verify generated binary GDSII ASIC files exist and start with valid GDSII header bytes (0x00 0x06 0x00 0x02)
    asic_dir = joinpath(@__DIR__, "..", "..", "..", "pramatra_asic", "out")
    for fn in ("pramatra_4x4_sin810.gds", "pramatra_4x4_1310.gds")
        fp = joinpath(asic_dir, fn)
        @test isfile(fp)
        @test filesize(fp) > 100_000
        hdr = read(fp, 4)
        @test hdr == UInt8[0x00, 0x06, 0x00, 0x02]
    end
end
