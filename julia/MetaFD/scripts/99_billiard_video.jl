# Data for the film in video/billiards: frames of the wave field in the cavity of the paper, computed with the solver of the paper (src/billiard_wave.jl) exactly as
# `97_billiard_wave.jl field` does it: cavity with the disc 0.76 a, copper walls, 16 matched ports, continuous light of 940 nm in feed 1 that is switched on over half a side length.
#   julia -t 4 --project=. scripts/99_billiard_video.jl [frames [every]]      about 1 min; writes video/billiards/data/field_movie.bin (25 MB, not tracked)
# Format: Int32 n, ny, nx; then n frames of ny x nx UInt8, the first row is the top of the picture. Frame 1 is the mask (255 inside the cavity). In the others 128 is zero field and
# 127 steps are 0.4 times the largest field of the run (larger values are cut). A frame is taken every `every` periods of the light, at the same phase, so the wave fronts stand still and
# only the spreading is seen. Every third grid point is kept. The time of frame k (k = 2, ...) is (k - 1) * every periods = (k - 1) * every / 59.7 side lengths of travel.
using MetaFD, Printf, Random, Statistics, KernelAbstractions
for f in ("billiard.jl", "billiard_wave.jl"); include(joinpath(@__DIR__, "..", "src", f)); end
const LAM0 = 0.94; const NEFF = 1.872; const SIDE = 30.0; const LAM = LAM0 / NEFF / SIDE; const OM = 2π / LAM; const WALL = bw_metal(NEFF, bl_metal_n(:Cu, LAM0), OM); const PW = 1 / SIDE
const PORTS = [[BWPort(k + 0.22, PW) for k in 0:5]; [BWPort(k + 0.78, PW) for k in 0:5]; [BWPort(k + 0.40, PW) for k in (0, 1, 3, 4)]]
function frames(n, every; keep = 3)
    C = BWCavity(bl_regular(6, 0.76), LAM / 11; wall = WALL, ports = PORTS); S = BWState(C); G = C.G; a = zeros(16); per = round(Int, LAM / C.dt); ix = 1:keep:G.nx; iy = G.ny:-keep:1
    F = Array{Float32}(undef, length(iy), length(ix), n); in = reshape(G.inside, G.nx, G.ny)
    for k in 1:n, _ in 1:every*per; t = S.t; a[1] = min(1, t / 0.5) * cos(OM * t); bw_step!(S, C, a); S.t ≈ k * every * per * C.dt && (F[:, :, k] = permutedims(reshape((S.u .- S.um) ./ C.dt, G.nx, G.ny)[ix, iy])); end
    (F = F, mask = permutedims(in[ix, iy]), period = per * C.dt)
end
n = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 150; every = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 3; t0 = time(); q = frames(n, every); lim = 0.4maximum(abs, q.F)
out = joinpath(@__DIR__, "..", "..", "..", "video", "billiards", "data", "field_movie.bin")
open(out, "w") do o
    write(o, Int32[n + 1, size(q.F, 1), size(q.F, 2)]); write(o, permutedims(UInt8.(255 .* q.mask)))
    for k in 1:n; write(o, permutedims(UInt8.(clamp.(round.(Int, 128 .+ 127 .* q.F[:, :, k] ./ lim), 0, 255)) .* UInt8.(q.mask) .+ UInt8(128) .* UInt8.(.!q.mask))); end                 # row by row
end
@printf("%d frames of %d x %d, one every %d periods (%.4f side lengths), last at %.2f side lengths; %.1f MB; %.0f s\n", n, size(q.F, 1), size(q.F, 2), every, every * q.period, n * every * q.period, filesize(out) / 1e6, time() - t0)
