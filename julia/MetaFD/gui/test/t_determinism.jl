# Determinism of in-process physics under Julia threads (server/design.jl THREADED_PHYSICS).
#
# Root cause of the 2026-12 bug: closures that assign to a variable of their enclosing function share ONE Core.Box across
# all calls. StructureRCWA.material_eps returned such closures (lossy LiNbO3 `λ -> (e = f(λ); ...)` with `e` also a local
# of material_eps; likewise Si/SiN/TiO2/Au/ITO), and wave_spectrum's per-λ closure wrote `η` of wave_spectrum. Concurrent
# calls overwrote each other's ε / η: threaded η_SHG(λ) on the quasi-BIC line differed from serial by up to ~20 %, while
# serial runs were exact and well conditioned (ε perturbed by 1e-12 relative moves η by ~1e-9 relative).

dt_default() = JSON.parse(JSON.json(DEFAULT_STRUCTURE))
"Captured fields of a closure that are Core.Box (shared mutable cells)."
boxed_fields(f) = [n for (n, t) in zip(fieldnames(typeof(f)), fieldtypes(typeof(f))) if t === Core.Box]

@testset "material / layer closures capture no shared Core.Box" begin
    s = dt_default()                                            # loss_Q = 2000: lossy LN closure
    for name in [SR.MATERIAL_NAMES; Any[Dict("n" => 2.0), Dict("eps" => [2.0, 3.0, 4.0])]]
        f = SR.material_eps(name, s)
        @test isempty(boxed_fields(f))
        isempty(boxed_fields(f)) || @info "boxed captures in material_eps($(name))" boxed_fields(f)
    end
    s["sheets"] = Any[Dict("z_index" => 0, "sigma_S" => 6.08e-5)]  # 2D-sheet layer closure of rcwa_model
    m = SR.rcwa_model(s)
    fs = Any[m.S.sup, m.S.sub]
    for L in m.S.layers
        push!(fs, L.bg); append!(fs, [b.mat for b in L.blocks])
    end
    @test all(f -> isempty(boxed_fields(f)), fs)
end

@testset "η_SHG(λ) on the quasi-BIC line: concurrent == serial" begin
    m = SR.rcwa_model(dt_default())
    η(λ) = SR.shg_eff(m.S, m.o, λ, m.χ; M = m.M, pol = m.pol)[1]
    λs = collect(range(1.5490, 1.5510, length = 16))          # resonance at 1.5500 µm, FWHM ≈ 0.8 nm
    ser = [η(x) for x in λs]
    @test maximum(ser) / minimum(ser) > 3                     # the sweep really spans the line
    for rep in 1:2
        thr = fetch.([Threads.@spawn η(x) for x in λs])        # 16 tasks, all distinct inputs
        d = maximum(abs.(thr .- ser) ./ ser)
        d <= 1e-10 || @info "threaded vs serial η differ" rep d
        @test d <= 1e-10
    end
    # wave_spectrum's threaded refinement returns, at every λ, exactly the serially computed η
    r = wave_spectrum(dt_default(), 1.5495, 1.5505; n = 13, levels = 1)
    get(ENV, "MS_THREADED_PHYSICS", "1") == "0" || @test THREADED_PHYSICS     # threaded is the default again
    ηs = [η(x) for x in r["x"]]
    @test maximum(abs.(r["series"]["eta_shg_cm2_W"] .- ηs) ./ ηs) <= 1e-10
end

@testset "conditioning: ε perturbed by 1e-12 moves η_SHG by ≪ 1e-6" begin
    m = SR.rcwa_model(dt_default())
    L = m.S.layers[1]
    pert(f) = λ -> map(e -> e * (1 + 1e-12), f(λ))
    L2 = SP.Layer(L.d, L.bg, L.bg_nl, [SP.Block(b.x1, b.x2, b.y1, b.y2, pert(b.mat), b.nl) for b in L.blocks])
    S2 = SP.Structure(m.S.Lx, m.S.Ly, m.S.dim, m.S.sup, m.S.sub, [L2; m.S.layers[2:end]])
    for λ in (1.5497, 1.5500, 1.5503)                         # flank, peak, flank
        a = SR.shg_eff(m.S, m.o, λ, m.χ; M = m.M, pol = m.pol)[1]
        b = SR.shg_eff(S2, m.o, λ, m.χ; M = m.M, pol = m.pol)[1]
        @test abs(b / a - 1) < 1e-7                           # measured ≤ 2e-9 (well conditioned)
    end
end
