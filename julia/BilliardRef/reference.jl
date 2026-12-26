# Independent reference for julia/MetaFD/src/billiard.jl from DynamicalBilliards.jl (own project, so MetaFD does not depend on it).
#   julia --project=julia/BilliardRef julia/BilliardRef/reference.jl        writes julia/MetaFD/test/fixtures/billiard_dynamicalbilliards.toml, about 20 s
# Hexagon of side 1 with a disc: Lyapunov exponent, mean collision time, and the first collision points of a few orbits.
using DynamicalBilliards, TOML, Random, Statistics
D = Dict{String, Any}("version" => string(pkgversion(DynamicalBilliards)), "orbits" => Any[]); rs = [0.4, 0.76]; D["r"] = rs; D["len"] = Float64[]; D["len_err"] = Float64[]; D["path"] = Float64[]
for r in rs
    bd = billiard_hexagonal_sinai(r, 1.0)
    L = zeros(8); P = zeros(8); Random.seed!(1); ps = [randominside(bd) for _ in 1:8]
    Threads.@threads for i in 1:8; b = deepcopy(bd); L[i] = lyapunovspectrum(copy(ps[i]), b, 20000.0)[1]; P[i] = meancollisiontime(copy(ps[i]), b, 20000.0); end
    push!(D["len"], mean(L)); push!(D["len_err"], std(L) / sqrt(8)); push!(D["path"], mean(P))
    for (x, y, φ) in ((0.0, -0.82, 0.7), (0.3, 0.78, 3.9), (-0.8, 0.1, 5.0))
        ct, poss, vels = evolve(Particle(x, y, φ), bd, 16)
        push!(D["orbits"], Dict("r" => r, "start" => [x, y, φ], "t" => ct, "x" => first.(poss), "y" => last.(poss)))
    end
end
D["vertices"] = [collect(w.sp) for w in billiard_hexagonal_sinai(0.4, 1.0) if w isa Wall]
open(o -> TOML.print(o, D; sorted = true), joinpath(@__DIR__, "..", "MetaFD", "test", "fixtures", "billiard_dynamicalbilliards.toml"), "w")
println(D["len"], D["len_err"], D["path"], D["vertices"])
