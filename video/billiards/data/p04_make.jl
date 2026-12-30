# Data for part 4 of the video (talk/s04.py), made with the ray code of the paper (julia/MetaFD/src/billiard.jl), disc 0.76 a.
#   julia --project=julia/MetaFD video/billiards/data/p04_make.jl          (from the repo root; a second)
# Writes, next to this file:
#   p04_cycle.dat  i j     wall map rounded to b = 4 bits for u and for p (the rule of bl_orbit_length: map the centre of a cell, take the cell of
#                          the image): the cells of one orbit until a cell returns; the last line is the cell that returns. An illustration: the
#                          paper measures b = 6 to 18.
#   p04_pi.dat     x y     pairs of wall positions u taken every 8th wall collision, as in the section `poster` of scripts/96_billiard.jl
#                          (start u0 = rand(Xoshiro(1)), p0 = 0.3). The point of the estimate of pi is (2x - 1, 2y - 1); "8 leading bits
#                          dropped" is frac(256 x), frac(256 y).
#   p04_flip.dat   n diff  key flip as in the section `keyflip` of scripts/97_billiard_wave.jl: key 2 of that section and the same key with
#                          the lowest bit of p flipped; number of different bits among the 8 output bits (bits 9 to 16) of wall position n.
#   p04_hist.dat   c u p   100 cells: number of wall positions u (cell c of [0, 1)) and of sines p (cell c of (-1, 1)) in the cell, divided by the
#                          mean number per cell; 10^6 wall collisions of one orbit, every 8th of 8 x 10^6 (the paper's chi-square test uses
#                          every 8th collision of 10^7 and 100 cells).
using Random, SpecialFunctions, Printf, Statistics
include(joinpath(@__DIR__, "..", "..", "..", "julia", "MetaFD", "src", "billiard.jl"))
const T76 = bl_regular(6, 0.76); const D = @__DIR__

# --- rounded orbit, b = 4
b = 4; M = 1 << b
f((i, j)) = ((u, p) = bl_wall_map(T76, (i + 0.5) / M, 2(j + 0.5) / M - 1); (min(floor(Int, u * M), M - 1), clamp(floor(Int, (p + 1) / 2 * M), 0, M - 1)))
orbit(c) = (s = [c]; c = f(c); while !(c in s); push!(s, c); c = f(c); end; push!(s, c))
L = [length(orbit((i, j))) - 1 for i in 0:M-1, j in 0:M-1]
@printf("b = %d: mean number of steps before a cell returns, over all %d starts: %.2f x 2^b; longest %d\n", b, M^2, mean(L) / M, maximum(L))
s = orbit((8, 5)); k = findfirst(==(s[end]), s)
@printf("start (8, 5): %d steps, of which %d before the cycle and %d in it\n", length(s) - 1, k - 1, length(s) - k)
open(o -> (println(o, "i j"); foreach(c -> println(o, c[1], " ", c[2]), s)), joinpath(D, "p04_cycle.dat"), "w")

# --- pairs for the estimate of pi
n = 3000; u = bl_sequence(T76, rand(Xoshiro(1)), 0.3, 2n; every = 8); frac(x) = x - floor(x)
open(o -> (println(o, "x y"); for i in 1:n; @printf(o, "%.9f %.9f\n", u[2i-1], u[2i]); end), joinpath(D, "p04_pi.dat"), "w")
for (nm, g) in (("positions as they are", identity), ("8 leading bits dropped", x -> frac(256x)))
    v = g.(u); h = count(i -> (2v[2i-1] - 1)^2 + (2v[2i] - 1)^2 <= 1, 1:n); @printf("pi from these %d points, %s: %.3f (the paper's run has 10^7 points)\n", n, nm, 4h / n)
end

# --- key flip
st(k) = (Float64(k >> 52) / 2.0^52, 2 * (Float64(k & (UInt128(1) << 52 - 1)) + 0.5) / 2.0^52 - 1); m = 64
bits(k) = bl_bits(bl_sequence(T76, st(k)..., m), 8; drop = 8); key = rand(Xoshiro(2), UInt128) & (UInt128(1) << 104 - 1)
d = reshape(bits(key) .⊻ bits(key ⊻ UInt128(1)), 8, m); c = vec(sum(d; dims = 1))
@printf("key flip: the outputs are equal for the first %d positions; then %.2f of the bits differ\n", findfirst(>(0), c) - 1, mean(c[findfirst(>(0), c)+8:end]) / 8)
open(o -> (println(o, "n diff"); foreach(i -> println(o, i, " ", c[i]), 1:m)), joinpath(D, "p04_flip.dat"), "w")

# --- histograms of u and p
let N = 10^6, S = bl_start(T76, Xoshiro(1)), hu = zeros(Int, 100), hp = zeros(Int, 100)
    for _ in 1:N; for _ in 1:8; S = bl_wall(T76, S); end; u, p = bl_birkhoff(T76, S); hu[min(floor(Int, 100u), 99)+1] += 1; hp[clamp(floor(Int, 50(p + 1)), 0, 99)+1] += 1; end
    chi(h) = sum(abs2, h .- N / 100) / (N / 100)
    @printf("histograms of %d positions: chi-square on 100 cells %.1f for u and %.1f for p (99 degrees of freedom)\n", N, chi(hu), chi(hp))
    open(o -> (println(o, "c u p"); for i in 1:100; @printf(o, "%d %.5f %.5f\n", i, 100hu[i] / N, 100hp[i] / N); end), joinpath(D, "p04_hist.dat"), "w")
end
