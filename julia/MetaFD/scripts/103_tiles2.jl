# PRAMATRA tiles: are they converged, what does fabrication do to them, and tiles that can be tuned (src/tiletune.jl).
#
#   julia -t 8 --project=. scripts/103_tiles2.jl converge gpu     coupler against length on five grids                 -> results/pramatra/couplers.json
#   julia -t 8 --project=. scripts/103_tiles2.jl corners gpu      coupler with wrong width, index, wavelength          -> results/pramatra/corners.json
#   julia -t 8 --project=. scripts/103_tiles2.jl tile gpu         link tile on three grids, lengths fitted on each     -> results/pramatra/tile_link.json
#   julia -t 8 --project=. scripts/103_tiles2.jl tuned gpu        first and tunable link tile, guides 10 nm off        -> results/pramatra/tile_tuned.json
#   julia -t 8 --project=. scripts/103_tiles2.jl fields gpu       |Hz| maps of the link tile (each input) and the GHZ tile with read tiles  -> results/pramatra/field_*.bin
#   julia -t 8 --project=. scripts/103_tiles2.jl ghzread gpu      GHZ tile and its three read tiles in one field run   -> results/pramatra/tile_ghzread.json
# GPU host: flock /tmp/metafd_gpu.lock ./scripts/guard.sh 25 julia -t 8 --project=. scripts/103_tiles2.jl SECTION gpu
using MetaFD, Printf, LinearAlgebra, Random
import KernelAbstractions as KA
const RES = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(RES)
for f in ("fdtd2d_te", "pic2d", "chip2d", "pgocs", "ocs_cad", "qpu22", "oneway", "tiletune"); include(joinpath(@__DIR__, "..", "src", f * ".jl")); end
using .QPU22, .OneWay, .TileTune
const GPU = "gpu" in ARGS; GPU && @eval using CUDA
backend() = GPU ? Base.invokelatest(() -> CUDA.CUDABackend()) : KA.CPU()
const COL = Vector{Tuple{Vector{Tuple{Int,Int}},Float64}}
margin(h) = round(1.504 / h) * h
pair(Lc; h, w = 0.4, gap = 0.16, ncore = pic_soi_core()) = ChipSpec(; n = 2, columns = COL([([(1, 2)], Lc)]), h, width = w, gap, ncore, npml = round(Int, 0.768 / h), margin = margin(h))
save(name, x) = write(joinpath(RES, name), OCSCAD.json_string(x), "\n")
"One coupler: complex cross and bar amplitude at the wavelengths."
function coupler_run(Lc; lams = [1.29, 1.31, 1.33], kw...)
    s = pair(Lc; kw...); t = @elapsed r = chip_run(s, [(1, Vector{Float64}[])]; backend = backend(), lams)
    k = abs2.(r.S[2, 1, :]) ./ (abs2.(r.S[1, 1, :]) .+ abs2.(r.S[2, 1, :])); println("Lc $Lc ", kw, " grid ", r.n, " ", round(t), " s: crosses ", round.(k; digits = 5)); flush(stdout)
    OCSCAD.obj("Lc" => Lc, "h" => s.h, "width" => s.width, "gap" => s.gap, "ncore" => s.ncore, "lams" => lams, "cross" => k, "total" => abs2.(r.S[1, 1, :]) .+ abs2.(r.S[2, 1, :]), "quad" => angle.(r.S[2, 1, :] ./ r.S[1, 1, :]) ./ (π / 2), "reflected" => r.R[1, :], "seconds" => round(t; digits = 1))
end
function converge_()
    R = Any[]; for h in (0.032, 0.02, 0.016, 0.0125, 0.01), Lc in (2.0, 8.0, 14.0); push!(R, coupler_run(Lc; h)); save("couplers.json", OCSCAD.obj("runs" => R)); end
end
function corners_()
    n = pic_soi_core(); R = Any[]
    for (dw, dn) in ((0.0, 0.0), (0.01, 0.0), (-0.01, 0.0), (0.02, 0.0), (-0.02, 0.0), (0.0, 0.02), (0.0, -0.02)), Lc in (2.0, 8.0, 14.0); push!(R, coupler_run(Lc; h = 0.02, w = 0.4 + dw, gap = 0.16 - dw, ncore = n + dn)); save("corners.json", OCSCAD.obj("runs" => R)); end
end
runs_json(r, runs) = [OCSCAD.obj("guide" => g, "phases" => ph, "re" => [real.(r.S[:, k, f]) for f in axes(r.S, 3)], "im" => [imag.(r.S[:, k, f]) for f in axes(r.S, 3)]) for (k, (g, ph)) in enumerate(runs)]
function tile(name, s, runs; lams = [1.31], kw...)
    t = @elapsed r = chip_run(s, runs; backend = backend(), lams, settle = 1.15, kw...); println(name, " grid ", r.n, " steps ", r.steps, " ", round(t), " s, power out ", round.([sum(abs2, r.S[:, k, 1]) for k in axes(r.S, 2)]; digits = 4)); flush(stdout)
    r.S, OCSCAD.obj("tile" => name, "h" => s.h, "width" => s.width, "lams" => lams, "grid" => [r.n...], "steps" => r.steps, "seconds" => round(t; digits = 1), "lengths" => [L for (_, L) in s.columns], "reflected" => maximum(r.R), "runs" => runs_json(r, runs))
end
"Coupler angle against length on grid h, from `converge`: theta = kappa Lc + theta0 (least squares over the three lengths)."
function fit(h; f = 2); R = [r for r in OCSCAD.json_parse(read(joinpath(RES, "couplers.json"), String))["runs"] if r["h"] == h]; x = Float64[r["Lc"] for r in R]; y = [asin(sqrt(r["cross"][f])) for r in R]; [x ones(length(x))] \ y; end
chip(n, cols; h = 0.032, w = 0.4) = ChipSpec(; n, columns = COL(cols), h, width = w, gap = 0.56 - w, npml = round(Int, 0.768 / h), margin = margin(h))
function tile_()
    R = Any[]
    for h in (length(ARGS) > 2 ? (parse(Float64, ARGS[3]),) : (0.032, 0.02, 0.016)); a, b = fit(h); L(t) = (t - b) / a; s = chip(4, [([(1, 2), (3, 4)], L(π / 4)), ([(2, 3)], L(π / 2)), ([(1, 2), (3, 4)], L(π / 4))]; h)
        _, o = tile("link", s, [(g, [[0.0, 0, 0, π / 2], [t, 0, 0, t]]) for t in (h == 0.016 ? (0.0, 1.0) : (0.0, 2.0)) for g in 1:4]; lams = [1.308, 1.31, 1.312]); push!(R, o); save(length(ARGS) > 2 ? "tile_link_$(ARGS[3]).json" : "tile_link.json", OCSCAD.obj("tiles" => R)); end
end
function tuned_()
    R = Any[]; h = 0.032; a, b = fit(h); L50, L100 = (π / 4 - b) / a, (π / 2 - b) / a
    for w in (0.4, 0.41, 0.39)
        S, o = tile("test structure", chip(4, [([(2, 3)], L50)]; w), [(g, Vector{Float64}[]) for g in 1:2]); push!(R, o); m = Measured(atan(abs(S[3, 2, 1]), abs(S[2, 2, 1])), angle(S[2, 2, 1] / S[1, 1, 1])); println("  width $w: angle ", m.theta * 4 / π, " of a 50:50 coupler, phase ", m.psi)
        _, o = tile("first design", chip(4, [([(1, 2), (3, 4)], L50), ([(2, 3)], L100), ([(1, 2), (3, 4)], L50)]; w), [(g, [[0.0, 0, 0, π / 2], [t, 0, 0, t]]) for t in (0.0, 2.0) for g in 1:4]); push!(R, o); save("tile_tuned.json", OCSCAD.obj("tiles" => R))
        t = tune(m); _, o = tile("tunable design", chip(4, [(c, L50) for c in tuned_columns()]; w), [(g, [t.phases[k, :] for k in 1:6]) for g in 1:4]); push!(R, o); save("tile_tuned.json", OCSCAD.obj("tiles" => R))
    end
end
function ghzread_()
    a, b = fit(0.032); L = (π / 4 - b) / a; C = [(p, L) for (p, _) in ghz_columns()]; push!(C, ([(2, 3), (6, 7), (10, 11)], L)); z = zeros(12); X, Y = -π / 2, 0.0; R = Any[]
    rd(x) = (v = zeros(12); v[[3, 7, 11]] .= x; v)
    for (nm, x) in (("XXX", (X, X, X)), ("YYY", (Y, Y, Y)), ("YXX", (Y, X, X)), ("XYX", (X, Y, X)), ("XXY", (X, X, Y))); _, o = tile(nm, chip(12, C), [(g, [z, z, rd(x)]) for g in OneWay.GIN]); push!(R, o); save("tile_ghzread.json", OCSCAD.obj("tiles" => R)); end
end
"Field map as bytes (Int32 sizes, then UInt8 |Hz| relative to its largest value; same format as results/qpu22/field_cnot.bin)."
function save_field(name, F); open(joinpath(RES, name), "w") do io; write(io, Int32.(collect(size(F)))); write(io, round.(UInt8, clamp.(255 .* F, 0, 255))); end; println(name, " ", size(F)); end
function fields_()
    a, b = fit(0.032); L(t) = (t - b) / a; s = chip(4, [([(1, 2), (3, 4)], L(π / 4)), ([(2, 3)], L(π / 2)), ([(1, 2), (3, 4)], L(π / 4))])
    for g in 1:4; r = chip_run(s, [(g, [[0.0, 0, 0, π / 2], [1.0, 0, 0, 1.0]])]; backend = backend(), lams = [1.31], settle = 1.15, field = 1); save_field("field_link_$g.bin", r.field); end
    c = chip(12, vcat([(p, L(π / 4)) for (p, _) in ghz_columns()], [([(2, 3), (6, 7), (10, 11)], L(π / 4))])); z = zeros(12)
    r = chip_run(c, [(OneWay.GIN[1], [z, z, z])]; backend = backend(), lams = [1.31], settle = 1.15, field = 1); save_field("field_ghz.bin", r.field)
end
SEC = get(ARGS, 1, ""); SEC == "converge" ? converge_() : SEC == "corners" ? corners_() : SEC == "tile" ? tile_() : SEC == "tuned" ? tuned_() : SEC == "ghzread" ? ghzread_() : SEC == "fields" ? fields_() : nothing
