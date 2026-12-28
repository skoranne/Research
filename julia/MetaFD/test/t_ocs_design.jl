# Automated CI Unit Tests for Merged & Fixed OCSDesign Module (Research-studio OCS Capstone)
using Test, Printf, Statistics
if !@isdefined(addon)
    include(joinpath(@__DIR__, "..", "src", "ocs_design.jl"))
else
    addon("ocs_design.jl")
end
using .OCSDesign

@testset "OCSDesign — BF16, SECDED(22,16), Binary GDSII Write/Readback & Adiabatic MZI Mask" begin
    @testset "1. BF16 bit conversion & SECDED(22,16) optical ECC" begin
        b1 = bf16_bits(1.0)
        @test join(b1) == "0011111110000000"            # 0x3F80
        @test bf16_from_bits(b1) == Float32(1.0)
        @test bf16_from_bits(bf16_bits(-0.5)) == Float32(-0.5)

        for w in UInt16[0x0000, 0x3F80, 0xBF00, 0x4049, 0xABCD, 0xFFFF]
            cw = secded22_encode(w)
            r0 = secded22_decode(cw)
            @test r0.word == w && r0.syndrome == 0 && r0.status == :clean
            # Every single-bit flip across all 22 optical lanes MUST be corrected!
            for bit in 0:21
                r1 = secded22_decode(cw ⊻ (UInt32(1) << bit))
                @test r1.word == w && r1.status == :corrected_1bit
            end
            # Double-bit flip MUST be detected!
            r2 = secded22_decode(cw ⊻ UInt32(0b101))
            @test r2.status == :detected_2bit
        end
    end

    @testset "2. Pure-Julia binary GDSII write & independent readback extractor" begin
        mktempdir() do dir
            gp = joinpath(dir, "test_ocs.gds")
            rect(ly, dt, x0, y0, x1, y1) = (ly, dt, [(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)])
            polys = [rect(1, 0, 0.0, 0.0, 2.0, 1.0), rect(1, 0, 3.0, 0.0, 5.0, 1.0),
                     rect(2, 0, 0.0, 2.0, 2.0, 3.0), rect(30, 0, 0.0, 10.0, 50.0, 10.6)]
            labels = [(100, "OCS_TEST", 1.5, 2.5)]
            write_gdsii(gp, "test_lib", polys; labels = labels)
            @test isfile(gp) && filesize(gp) > 100
            ext = read_gdsii_layer_counts(gp)
            @test ext.cell == "TOP"
            @test ext.counts[(1, 0)] == 2
            @test ext.counts[(2, 0)] == 1
            @test ext.counts[(30, 0)] == 1
            @test length(ext.labels) == 1 && ext.labels[1][1] == "OCS_TEST"

            tp = joinpath(dir, "trace.csv")
            nrows = emit_trace_csv(tp; addr = 1, ocs_il_dB = -0.005)
            @test nrows == 12 && occursin("SECDED(22,16) clean", read(tp, String))
        end
    end

    @testset "3. Fixed adiabatic MZI mask (no closed-loop coupler overlap)" begin
        h = 0.05; nx = 1400; ny = 140
        eps = zeros(Float64, nx, ny)
        _, info = ocs_mask!(eps, h; wg_w = 0.6, arm_len = 8.0, gap = 2.6, dc_gap = 0.30, L50 = 2.202, Ls = 12.0)
        # At the midpoint of DC #1 (x0 + Ls + L50/2), ONLY the two inner coupled guides (at dy = ±0.45 um)
        # should be high-index; the outer bus positions (dy = ±1.30 um) MUST be cladding (no closed-loop bug!)
        Lmzi = 2 * (2 * 12.0 + 2.202) + 8.0
        x_dc1 = (nx * h - Lmzi) / 2 + 12.0 + 2.202 / 2
        i_dc1 = round(Int, x_dc1 / h)
        cy_j = ny ÷ 2
        j_outer = round(Int, (ny * h / 2 + 1.30) / h)
        j_inner = round(Int, (ny * h / 2 + 0.45) / h)
        @test eps[i_dc1, j_inner] > 4.0                 # core inside DC #1
        @test eps[i_dc1, j_outer] < 2.2                 # cladding outside DC #1 (fixes closed-loop bug!)
        @test eps[i_dc1, cy_j]    < 2.2                 # cladding gap between the two coupled guides!

        # Temperature shift modifies core only, leaving cladding untouched
        eps_hot = apply_temperature(eps, 2.138, 3.34e-5, 50.0)
        @test eps_hot[i_dc1, j_inner] > eps[i_dc1, j_inner]
        @test eps_hot[i_dc1, j_outer] == eps[i_dc1, j_outer]
    end
end
