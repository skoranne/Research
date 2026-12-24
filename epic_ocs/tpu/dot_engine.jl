# Receiver: the integrator pd_int simulated in eic/ (run_int.sh, int_table.jl): noise, saturation v = tanh(q / Q0), clipped at the 320 000 electrons that were simulated, zero offsets of the cells, energy per reading. The two
# phases are two passes over the K slots with one reading each, because one diode pair cannot keep two sums apart.
# Summing optical multiplier: 8 x 8 cells, 64 products collected on a pair of photodiodes before one reading. Accuracy on attention, noise, tolerances, energy.
#   julia -t 8 dot_engine.jl      -> out/fdtd/dot_engine.txt     (coupler from out/fdtd/corner.txt; random but structured attention data, no trained model)
using Printf, Random, LinearAlgebra, Statistics; const O = joinpath(@__DIR__, "..", "out", "fdtd"); io = open(joinpath(O, "dot_engine.txt"), "w"); pr(x) = (println(x); println(io, x); flush(io))
rows = [split(l, '\t') for l in readlines(joinpath(O, "corner.txt"))]; coup(k) = (m = first(x for x in rows if x[2] == "2x2" && parse.(Float64, x[3:8]) == k); (sqrt(parse(Float64, m[9])), sqrt(parse(Float64, m[10])) * cis(-deg2rad(parse(Float64, m[11])))))
const NOM = [0, 0, 0, 1.31, 0, 0]; const QE = 1.602e-19; const HV = 1.5164e-19; const ETA = 0.9; const T = 20e-9; const N = 8; const RX = parse.(Float64, split(read(joinpath(O, "integrator.txt"), String)))      # worst corner: noise (e), energy (pJ), Q0 (e), offset (e rms)
Base.@kwdef struct E_; bits::Int = 6; adc::Int = 7; P::Float64 = 1e-6; V::Float64 = 3.3; len::Float64 = 1.0; S = coup(NOM); drift::Float64 = 0.0; chop::Bool = true; iq::Bool = true; rx::Float64 = RX[1]; q0::Float64 = RX[3]; off::Float64 = RX[4]; seed::Int = 1; noise::Bool = true; end
quant(x, b) = (m = 2^(b - 1) - 1; round(x * m) / m)
"A (n x K) times B (K x m) on the engine: rows of A and columns of B share one exponent (block floating point); every cell has its own optical phase and gain, known from calibration."
function optmul(A, B, e::E_)
    rng = MersenneTwister(e.seed); n, K = size(A); m = size(B, 2); ra = [2.0^ceil(log2(maximum(abs, A[i, :]) + 1e-30)) for i in 1:n]; cb = [2.0^ceil(log2(maximum(abs, B[:, j]) + 1e-30)) for j in 1:m]; a = quant.(A ./ ra, e.bits); b = quant.(B ./ cb', e.bits)
    s = e.chop ? shuffle(rng, repeat([-1.0, 1.0], K ÷ 2)) : ones(K); u, d = e.S; md = sin(min(π / 2, π * e.V * e.len / 20)); q1 = conj(u) * d; ph = 2π .* rand(rng, N, N); gn = 0.8 .+ 0.2 .* rand(rng, N, N); drift = e.drift .* randn(rng, N, N); off = e.off .* randn(rng, N, N); dp = e.P * T * ETA / HV; C = zeros(n, m)      # dp: electrons for full amplitude in one slot, one input
    imb = abs2(u) - abs2(d); tot = abs2(u) + abs2(d); sa2 = sum(abs2, a; dims = 2) .* md^2; sb2 = sum(abs2, b; dims = 1) .* md^2; ca2 = (a .^ 2 * s) .* md^2; cb2 = (b' .^ 2 * s) .* md^2; ab = a * b
    f = maximum(abs, ab) + 1e-12                                                         # range of the reading, one gain setting per matrix
    for i in 1:n, j in 1:m
        c, r = mod1(i, N), mod1(j, N); g = gn[c, r]; sig = 0.0; w = 0.0
        for q in 0:(e.iq ? 1 : 0)
            k(x) = 2md^2 * (real(conj(u) * d * cis(ph[c, r] + q * π / 2 + x)) - real(conj(d) * u * cis(ph[c, r] + q * π / 2 + x)))
            el = g * dp / 2 * (k(drift[c, r]) * ab[i, j] + imb * (ca2[i] - cb2[j])); ne = g * dp / 2 * tot * (sa2[i] + sb2[j])
            e.noise && (el += randn(rng) * sqrt(ne + e.rx^2))
qm = min(3.2e5, f * g * dp / 2 * abs(2md^2 * 2abs(q1)) + 3e.off); fs = tanh(qm / e.q0); l = 2^(e.adc - 1) - 1; o = off[c, r]; v = clamp(round(tanh((el + o) / e.q0) / fs * l), -l, l) / l * fs; el = e.q0 * atanh(v) - o; k0 = g * dp / 2 * k(0.0); sig += el * k0; w += k0^2; end
        C[i, j] = sig / w * ra[i] * cb[j]; end; C
end
bf(x) = Float64(reinterpret(Float32, (reinterpret(UInt32, Float32(x)) + 0x00008000) & 0xffff0000))
digital(A, B, bits) = (ra = [2.0^ceil(log2(maximum(abs, A[i, :]))) for i in axes(A, 1)]; cb = [2.0^ceil(log2(maximum(abs, B[:, j]))) for j in axes(B, 2)]; (quant.(A ./ ra, bits) .* ra) * (quant.(B ./ cb', bits) .* cb'))
function data(seed; n = 64, d = 64); r = MersenneTwister(100seed); M = qr(randn(r, d, d)).Q * Diagonal(range(1.6, 0.3, d)); Ks = randn(r, n, d) * M; tgt = rand(r, 1:n, n); Q = 0.75 .* Ks[tgt, :] .+ 0.6 .* randn(r, n, d) * M; (Q, Ks, randn(r, n, d) * M, tgt); end
soft(X) = (Y = exp.(X .- maximum(X, dims = 2)); Y ./ sum(Y, dims = 2))
function att(mul, seed); Q, K, V, tgt = data(seed); L = mul(Q, Matrix(K')) ./ 8; S = soft(L); (S, mul(S, V), mean(argmax(S[i, :]) == tgt[i] for i in 1:size(S, 1)), L); end
function score(mul); r = map(1:6) do s; S0, Y0, t0, L0 = att((a, b) -> a * b, s); S, Y, t, L = att(mul, s); (sum(abs2, L - L0) / sum(abs2, L0), sum(abs2, Y - Y0) / sum(abs2, Y0), t0, t, mean(argmax(S[i, :]) == argmax(S0[i, :]) for i in 1:64)); end; (sqrt(mean(getindex.(r, 1))), sqrt(mean(getindex.(r, 2))), mean(getindex.(r, 3)), mean(getindex.(r, 4)), mean(getindex.(r, 5))); end
show_(n, s) = pr(@sprintf("%-58s scores %6.2f %%   output %6.2f %%   right key %.3f (exact %.3f)   same choice %.3f", n, 100s[1], 100s[2], s[4], s[3], s[5])); opt(; k...) = score((a, b) -> optmul(a, b, E_(; k...)))
pr("rms error of the attention scores and of the attention output against Float64; 64 tokens, 64 dimensions, 6 data sets"); show_("BF16 inputs, exact sums", score((a, b) -> bf.(a) * bf.(b))); for b in (8, 6, 5, 4); show_("electronic, $b bit block floating point, exact sums", score((A, B) -> digital(A, B, b))); end
J = [("optical, 6 bit in, 7 bit reading, 3.3 V, 1 uW", (;)), ("5 bit in, 6 bit reading", (bits = 5, adc = 6)), ("8 bit in, 8 bit reading", (bits = 8, adc = 8)), ("light 0.25 uW", (P = 0.25e-6,)), ("light 4 uW", (P = 4e-6,)), ("noise off", (noise = false,)), ("broadband receiver, 10300 electrons", (rx = 10300.0,)), ("control: no sign changes", (chop = false,)), ("control: one quadrature only", (iq = false,)), ("phase drift 0.1 rad since calibration", (drift = 0.1,)), ("phase drift 0.3 rad", (drift = 0.3,)),
    ("no saturation, no offsets", (q0 = 1e9, off = 0.0)), ("saturation at half the charge", (q0 = RX[3] / 2,)), ("coupler width +30 nm", (S = coup([0.03, 0, 0, 1.31, 0, 0]),)), ("coupler width -30 nm", (S = coup([-0.03, 0, 0, 1.31, 0, 0]),)), ("coupler +98 K", (S = coup([0, 0, 98, 1.31, 0, 0]),)), ("coupler at 1.271 um", (S = coup([0, 0, 0, 1.271, 0, 0]),))]
R = Vector{Any}(undef, length(J)); Threads.@threads for i in eachindex(J); R[i] = opt(; J[i][2]...); end; for (j, r) in zip(J, R); show_(j[1], r); end
# ---------------------------------------------------------------- energy per product, optical against electronic at the SAME error of the sums
"P: light of one input at the coupler before its modulator; two inputs, two quadratures, 3 dB path loss, laser 10 % efficient. Electrode len x 2.55 mm, 1.2 pF/cm, 0.15 pF wire, half the levels change, two passes. Reading: integrator (simulated) and converter (assumed)."
energy(; n, K, P, V, len, bits = 6, adc = 7) = (laser = 4P * T * 2 / 0.1, drive = 2 * 2 / n * (0.306e-12len + 0.15e-12) * V^2 * 2 / 3, dac = 2 * 2 / n * 2^bits * 20e-15, adc = 2 * (2^adc * 20e-15 + RX[2] * 1e-12) / K, digital = (2 * 0.2 + 2 * 0.03) * 11.6e-12 / K)
elec(b) = (0.2 * (b / 8)^2 + 0.1 * 20 / 32) * 11.6
err(C, X) = sqrt(sum(abs2, C - X) / sum(abs2, X)); D = Dict(K => [(d = data(s; n = 64, d = K); (d[1], Matrix(d[2]'))) for s in 1:2] for K in (64, 256, 1024))
pr(""); pr("lowest energy per product (pJ) at the error of an electronic unit with the same sum; electronic: Horowitz 2014 scaled to 130 nm, multiplier and 20 bit adder")
pr("sum   cells     same error as  error   electronic | optical: laser  drive  converters  reading  arithmetic  total |  drive V  electrode mm  light uW")
cfg = [(K, len, V, P) for K in (64, 256, 1024) for len in (1.0, 4.0) for V in (1.0, 1.8, 3.3, 5.0) for P in 1e-6 .* (0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2)]; Z = zeros(length(cfg))
Threads.@threads for i in eachindex(cfg); K, len, V, P = cfg[i]; Z[i] = mean(err(optmul(a, b, E_(; P, V, len)), a * b) for (a, b) in D[K]); end
for K in (64, 256, 1024), bt in (5, 4), n in (8, 32, 64)
    tg = mean(err(digital(a, b, bt), a * b) for (a, b) in D[K]); ok = [i for i in eachindex(cfg) if cfg[i][1] == K && Z[i] <= tg]; isempty(ok) && (pr(@sprintf("%4d  %2d x %2d   %d bit        %5.1f %%   %5.2f     | not reached", K, n, n, bt, 100tg, elec(bt))); continue)
    e(i) = energy(; n, K, P = cfg[i][4], V = cfg[i][3], len = cfg[i][2]); i = ok[argmin([sum(values(e(i))) for i in ok])]; x = 1e12 .* values(e(i))
    pr(@sprintf("%4d  %2d x %2d   %d bit        %5.1f %%   %5.2f     | %14.3f  %.3f  %.3f       %.3f    %.3f      %5.2f  |  %.1f      %4.1f        %.2f", K, n, n, bt, 100tg, elec(bt), x..., sum(x), cfg[i][3], 2.55cfg[i][2], 1e6cfg[i][4])); end
pr("not counted: exponent alignment, clock, memory, bias and laser control, in the optical case also the dark slots for reset and reading (6 % of the time at K = 64)"); close(io)
