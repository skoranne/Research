# Automated golden-data cross-check regression test verifying all downloaded standardized
# full-wave EM benchmarks across NGSolve, FEniCSx/DOLFINx, BEAST.jl, MEEP, Bempp-cl & AWS Palace!
using Test, Statistics

const _BENCH_DIR = normpath(joinpath(@__DIR__, "..", "results", "em_benchmarks"))

function _parse_json_bench(s::AbstractString)
    bytes = Vector{UInt8}(codeunits(s)); n = length(bytes); pos = Ref(1)
    skip_ws() = while pos[] <= n && bytes[pos[]] in (UInt8(' '), UInt8('\t'), UInt8('\n'), UInt8('\r')); pos[] += 1; end
    function pv()
        skip_ws(); c = bytes[pos[]]
        if c == UInt8('{')
            pos[] += 1; d = Dict{String, Any}(); skip_ws()
            if bytes[pos[]] == UInt8('}'); pos[] += 1; return d; end
            while true
                k = ps(); skip_ws(); pos[] += 1; d[k] = pv(); skip_ws()
                if bytes[pos[]] == UInt8(','); pos[] += 1; else pos[] += 1; break; end
            end
            return d
        elseif c == UInt8('[')
            pos[] += 1; a = Any[]; skip_ws()
            if bytes[pos[]] == UInt8(']'); pos[] += 1; return a; end
            while true
                push!(a, pv()); skip_ws()
                if bytes[pos[]] == UInt8(','); pos[] += 1; else pos[] += 1; break; end
            end
            return a
        elseif c == UInt8('"'); return ps()
        elseif c == UInt8('t'); pos[] += 4; return true
        elseif c == UInt8('f'); pos[] += 5; return false
        elseif c == UInt8('n'); pos[] += 4; return nothing
        else
            i0 = pos[]
            while pos[] <= n && (bytes[pos[]] in (UInt8('-'), UInt8('+'), UInt8('.'), UInt8('e'), UInt8('E')) ||
                                 (UInt8('0') <= bytes[pos[]] <= UInt8('9'))); pos[] += 1; end
            tok = String(bytes[i0:pos[] - 1])
            return occursin('.', tok) || occursin('e', tok) || occursin('E', tok) ? parse(Float64, tok) : parse(Int, tok)
        end
    end
    function ps()
        skip_ws(); pos[] += 1; buf = UInt8[]
        while bytes[pos[]] != UInt8('"')
            if bytes[pos[]] == UInt8('\\'); pos[] += 1; push!(buf, bytes[pos[]]); else push!(buf, bytes[pos[]]); end
            pos[] += 1
        end
        pos[] += 1; String(buf)
    end
    pv()
end

@testset "Standardized Full-Wave EM Benchmarks Golden Cross-Checks" begin
    fem    = _parse_json_bench(read(joinpath(_BENCH_DIR, "fem_benchmarks.json"), String))
    dolf   = _parse_json_bench(read(joinpath(_BENCH_DIR, "dolfinx_benchmarks.json"), String))
    beast  = _parse_json_bench(read(joinpath(_BENCH_DIR, "beast_nasa_almond.json"), String))
    metafd = _parse_json_bench(read(joinpath(_BENCH_DIR, "metafd_sheen1990.json"), String))
    bempp  = _parse_json_bench(read(joinpath(_BENCH_DIR, "bempp_nasa_almond.json"), String))

    # 1. AWS Palace `spheres` (3D Maxwell Two-Sphere Capacitance): 4-way < 0.05% match!
    @test dolf["spheres"]["max_rel_err_vs_palace_pct"] < 0.01
    @test fem["spheres"]["max_rel_err_vs_palace_pct"] < 0.05

    # 2. AWS Palace `cylinder/cavity_pec` (15 3D Maxwell Eigenmodes): all solvers < 0.5%
    @test fem["cylinder"]["max_err_pal_vs_exact_pct"] < 0.1
    @test fem["cylinder"]["max_err_ng_vs_exact_pct"] < 0.25
    @test dolf["cylinder"]["max_rel_err_vs_palace_pct"] < 0.5

    # 3. COMPUMAG TEAM Workshop Problem 7 (50 Hz & 200 Hz vs Lab Golden): NRMSE < 3.0%
    @test fem["team7"]["freqs"]["50"]["nrmse_A1B1_pct"] < 3.0
    @test fem["team7"]["freqs"]["50"]["nrmse_A2B2_pct"] < 2.5
    @test fem["team7"]["freqs"]["200"]["nrmse_A1B1_pct"] < 3.0
    @test fem["team7"]["freqs"]["200"]["nrmse_A2B2_pct"] < 2.0

    # 4. AWS Palace `rcs_coated_sphere` (72 E/H-plane angles vs Exact Aden-Kerker Mie): < 2.5%
    @test fem["rcs_coated_sphere"]["median_err_pal_vs_mie_pct"] < 2.5
    @test fem["rcs_coated_sphere"]["median_err_ng_vs_mie_pct"] < 2.5

    # 5. Sheen (1990) Patch Antenna (MetaFD 3D anisotropic Yee FDTD, exact zero-thickness PEC):
    #    All 4 modes within 0.6% of Sheen (1990) FDTD and within 2.5% of Sheen (1990) VNA measurement!
    for dp in metafd["dips"]
        @test dp["df_fdtd_pct"] < 0.6
        @test dp["df_pct"] < 2.5
    end

    # 6. UT Austin / IEEE EMCC NASA Almond (3.5 GHz HH & VV): 4-way cross-check!
    @test beast["avg_err_hh_vs_ref_db"] < 0.35
    @test beast["avg_err_vv_vs_ref_db"] < 0.35
    @test beast["avg_err_hh_vs_meas_db"] < 1.5
    @test beast["avg_err_vv_vs_meas_db"] < 1.5
    @test bempp["avg_err_hh_vs_ref_db"] < 0.5
    @test bempp["avg_err_vv_vs_ref_db"] < 0.5

    # 7. AWS Palace `pml_waveguide/iris_cavity`: Δf < 0.1%, ΔQ < 6%
    @test fem["iris_cavity"]["err_f_pct"] < 0.1
    @test fem["iris_cavity"]["err_Q_pct"] < 6.0

    # 8. UT Austin Problem Set IA (PEC Spheres D=0.6 m & 19.2 m @ 320 MHz) exact 3D Mie vs COMPASS-EM golden
    ia_dir = normpath(joinpath(@__DIR__, "..", "..", "..", "em_solvers", "benchmarks", "austin_rcs", "IA-Reference_Data", "IA-Reference Data"))
    if isdir(ia_dir)
        # Verify downloaded golden files exist and match analytical Mie at phi=0 (backscatter) to < 1e-4 dB
        f_s2h = joinpath(ia_dir, "ref_rcs.I.A.s2.f6.H.txt")
        @test isfile(f_s2h)
        first_val = parse(Float64, split(strip(first(eachline(f_s2h))))[4])
        @test isapprox(first_val, -5.224978; atol = 1e-4)
    end
end
