# Energy of one exact 8 x 8 bit optical product: digit width, light, modulator drive, converters.   julia --project=../../julia/MetaFD optical_energy.jl   -> out/fdtd/energy.txt
# Light: shot noise and 2 pA/sqrt(Hz) receiver, two half clocks of 9 ns, error below half a unit at 6 sigma, coupler from the FDTD table.
# Drive: sp90v electrode 1.2 pF/cm x 2.55 mm (assumed kit), 10 V. Converters: 20 fJ per level resolved, an ASSUMED figure of merit; nothing of them is designed.
using Printf; const O = joinpath(@__DIR__, "..", "out", "fdtd"); io = open(joinpath(O, "energy.txt"), "w"); pr(x) = (println(x); println(io, x))
r = [split(l, '\t') for l in readlines(joinpath(O, "corner.txt"))]; m = first(x for x in r if x[2] == "2x2" && parse.(Float64, x[3:8]) == [0, 0, 0, 1.31, 0, 0])
u, d_ = sqrt(parse(Float64, m[9])), sqrt(parse(Float64, m[10])) * cis(-deg2rad(parse(Float64, m[11]))); S = [u d_; d_ u]
const Q = 1.602e-19; const ETA = 0.9; const TI = 9e-9; const ADC = 20e-15; const CM = 1.2e-12 * 0.255; const V = 10.0
function light(d)                                                   # energy per digit product, residual in units
    top = 2^d - 1; enc(a) = sin(round(asin(a / top) / (π / 2) * 1023) / 1023 * π / 2); f(a, b, s) = (v = S * [enc(a), s * im * enc(b)]; abs2(v[1]) - abs2(v[2])); p(a, b) = f(a, b, 1) - f(a, b, -1)
    g = p(top, top) / top^2; res = maximum(abs(p(a, b) / g - a * b) for a in 0:top for b in 0:top); sg = (0.5 - res) / 6
    nz(P) = hypot(sqrt(2Q * P * ETA / TI), 2e-12 / sqrt(TI)) / abs(p(top, top) * P / 2 * ETA) * top^2; P = 1e-10; while nz(P) > sg; P *= 1.01; end; 2P * TI, res, P
end
pr("digit  cells  light(pJ)  uW/cell  residual | drive now(pJ)  drive shared 4 / 64 (pJ) | converters(pJ) | total now  shared 4  shared 64"); full = CM * V^2
for d in (4, 2, 1)
    n = 8 ÷ d; e, res, P = light(d); L = n^2 * e; adc = n^2 * ((2^d - 1)^2 + 1) * ADC
    now = n * full / 6 + n * full; sh(k) = n * full / 6 / k          # now: a moves by a third on average and up half the time; b swings through zero every clock. shared: b holds still, its sign flips in one modulator for all, a serves k cells
    pr(@sprintf("%d bit   %3d   %8.4f  %8.4f   %.3f   | %7.1f        %6.2f / %5.3f          | %6.2f         | %6.1f   %6.2f   %6.2f", d, n^2, 1e12L, 1e6P, res, 1e12now, 1e12sh(4), 1e12sh(64), 1e12adc, 1e12 * (L + adc + now), 1e12 * (L + adc + sh(4)), 1e12 * (L + adc + sh(64)))); end
pr(@sprintf("one full swing of a modulator: C V^2 = %.1f pJ (%.3f pF, 10 V, without wire); electronic 8 x 8 multiplier at 130 nm: about 2.3 pJ (scaled estimate)", 1e12full, 1e12CM))
K = 64; pr(@sprintf("not exact: %d products summed on one photodiode, read with 6 bits: %.3f pJ of converter per product, plus drive %.2f pJ (4 bit inputs, 1 modulator, 64 shared)", K, 1e12 * 64 * ADC / K, 1e12full / 6 / 64)); close(io)
