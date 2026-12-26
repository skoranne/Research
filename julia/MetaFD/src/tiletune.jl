# TileTune: link tile that can be tuned after it was made. Add-on: include qpu22.jl and oneway.jl first;  using .TileTune
#
# A coupler whose guides are 10 nm too wide splits wrongly, and nothing can be done about it. Here every 50:50 coupler is replaced by coupler - phase - coupler, which reaches 50:50 for any two equal couplers between about 15 % and 85 %,
# and the full crossing by three couplers with two phases, which crosses completely over a wide range (Miller 2015, Suzuki et al. 2015: perfect optics from imperfect parts). What the tile needs to know about the couplers comes from one
# test structure on the same chip (`Measured`), not from the design.
module TileTune
using LinearAlgebra, Random
import ..OneWay: coupler, embed, link_matrix, link_outcomes
export trim_solve, tile_parts, Measured, tuned_columns, tuned_matrix, plain_matrix, tune, link_fidelity, best_known_phases
"""Parts of one link tile and what they cost, for the loss budget. The tuning phases are set once after calibration (and again when the chip drifts), so they are thermo-optic heaters: no extra loss (a few mdB of waveguide) and
about `mw` milliwatts each, but slow (kHz). Only the phases that change during a program (read settings) need fast electro-optic shifters, whose loss (about 100 mdB in barium titanate, arXiv 2404.17570) is then paid once per read,
not in every tile. Coupler loss 0.5 mdB each (same source)."""
function tile_parts(; tunable = true, coupler_mdB = 0.5, heater_mW = 20.0)
    cols = tunable ? length(tuned_columns()) : 3; h = tunable ? 13 : 2                                             # heaters: the phases that tune() sets (13) or the two trims; each guide passes one coupler per column
    (columns = cols, heaters = h, loss = 1 - 10^(-cols * coupler_mdB / 1e4), power_W = h * heater_mW / 1000)
end
"""trim_solve(A, B, t) -> (F, trim, fidelity): the link tile from two field runs that differ only in the trim phase (A at 0, B at t). The matrix is linear in exp(i trim), so every trim is known; the best one is found by a scan
and then a golden-section search to 1e-9 rad, as a calibration on the chip would set it. F includes the known input phases of best_known_phases."""
function trim_solve(A, B, t)
    F(x) = A .+ (B .- A) .* ((cis(x) - 1) / (cis(t) - 1)); f(x) = best_known_phases(F(x)).fidelity; xs = range(-π, π; length = 361); x0 = xs[argmax(f.(xs))]
    a, b = x0 - 2π / 360, x0 + 2π / 360; r = (sqrt(5) - 1) / 2; c, d = b - r * (b - a), a + r * (b - a); fc, fd = f(c), f(d)
    while b - a > 1e-9; if fc > fd; b, d, fd = d, c, fc; c = b - r * (b - a); fc = f(c); else; a, c, fc = c, d, fd; d = a + r * (b - a); fd = f(d); end; end
    x = (a + b) / 2; q = best_known_phases(F(x)); (F = F(x) * Diagonal([1, cis(q.phases[1]), 1, cis(q.phases[2])]), trim = x, fidelity = q.fidelity)
end
"theta: angle of one coupler (sin^2 = power that crosses); psi: phase of the coupled guides against the straight ones beside them (rad)."
struct Measured; theta::Float64; psi::Float64; end
"Columns of the tuned tile for guides A0 A1 B0 B1; behind each but the last a phase section on all four guides."
tuned_columns() = (ab = [(1, 2), (3, 4)]; mid = [(2, 3)]; [ab, ab, mid, mid, mid, ab, ab])
function column(pairs, m::Measured); M = embed(4, pairs, sin(m.theta)^2); on = [any(p -> r in p, pairs) for r in 1:4]; Diagonal([on[r] ? cis(m.psi) : 1.0 + 0im for r in 1:4]) * M; end
"Rail matrix for phases p[section, guide]."
function tuned_matrix(p, m::Measured); C = tuned_columns(); M = column(C[1], m); for k in 2:length(C); M = column(C[k], m) * Diagonal(cis.(p[k-1, :])) * M; end; M; end
"The first tile (three couplers, fixed lengths) when each coupler angle is off by the factor f and the trimming phase is off by dpsi."
plain_matrix(f; dpsi = 0.0) = embed(4, [(1, 2), (3, 4)], sin(f * π / 4)^2) * Diagonal([1, cis(dpsi), cis(dpsi), 1]) * embed(4, [(2, 3)], sin(f * π / 2)^2) * Diagonal(ComplexF64[1, 1, 1, im]) * embed(4, [(1, 2), (3, 4)], sin(f * π / 4)^2)
"Fidelity of a link that the clicks announce: mean over the click patterns that mean success, weighted by their probability; phases that the controller knows are removed."
function link_fidelity(F)
    l = link_outcomes(F); n = d = 0.0
    for x in l; x.link || continue; T = [(-1)^(a * b) * cis(x.pa * a + x.pb * b) for a in 0:1, b in 0:1]; n += abs2(sum(conj(T) .* x.E)) / 4; d += sum(abs2, x.E); end; n / d
end
"Phases of the couplers' rails that make a rail matrix as close as possible to the ideal link tile: input phases on A1, B1 and output phases do not change the clicks or are known. Returns the fidelity with them removed."
function best_known_phases(F)
    I0 = link_matrix(); best = 0.0; arg_ = (0.0, 0.0); f(x) = link_fidelity(F * Diagonal([1, cis(x[1]), 1, cis(x[2])])); for a in range(-π, π; length = 25), b in range(-π, π; length = 25); v = f((a, b)); v > best && ((best, arg_) = (v, (a, b))); end
    s = 0.15; x = collect(Float64, arg_); while s > 1e-6; ok = false; for k in 1:2, u in (-s, s); y = copy(x); y[k] += u; v = f(y); v > best && ((best, x, ok) = (v, y, true)); end; ok || (s /= 2); end; (fidelity = best, phases = x)
end
"""tune(m) -> (phases[section, guide], fidelity) for the measured coupler (phases that the arriving photons carry on A1 and B1 count as known, see best_known_phases): each block is set by itself, as on a real chip. A pair of couplers with the phase d between them crosses sin^2(2 theta) cos^2(d/2); three couplers cross completely when the
phases d, d between them satisfy cos d = (1/tan^2(theta) - 1)/2 ... found by search, because the couplers need not be alike in use."""
function tune(m::Measured)
    ab = [(1, 2), (3, 4)]; c2(d) = (M = coupler(sin(m.theta)^2) * Diagonal([1, cis(d)]) * coupler(sin(m.theta)^2)); k2(d) = abs2(c2(d)[2, 1])
    lo, hi = 0.0, Float64(π); for _ in 1:60; x = (lo + hi) / 2; k2(x) > 0.5 ? (lo = x) : (hi = x); end; d = (lo + hi) / 2
    c3(u, v) = (C = coupler(sin(m.theta)^2); C * Diagonal([1, cis(v)]) * C * Diagonal([1, cis(u)]) * C); best = (0.0, 0.0, 0.0)
    for u in range(-π, π; length = 121), v in range(-π, π; length = 121); k = abs2(c3(u, v)[2, 1]); k > best[1] && (best = (k, u, v)); end
    s = 0.03; while s > 1e-9; ok = false; for (a, b) in ((s, 0), (-s, 0), (0, s), (0, -s)); k = abs2(c3(best[2] + a, best[3] + b)[2, 1]); k > best[1] && (best = (k, best[2] + a, best[3] + b); ok = true); end; ok || (s /= 2); end
    p = zeros(6, 4); p[1, 2] = p[1, 4] = d; p[3, 3] = best[2]; p[4, 3] = best[3]; p[6, 2] = p[6, 4] = d                                    # splitters and crossing; the phases between the blocks are still open
    f(x) = (q = copy(p); q[2, 2] += x[1]; q[2, 4] += x[2]; q[5, 2] += x[3]; q[5, 3] += x[4]; q[5, 4] += x[5]; q)
    val(x) = link_fidelity(tuned_matrix(f(x), m) * Diagonal([1, cis(x[6]), 1, cis(x[7])])); rng = Xoshiro(1); top = (0.0, zeros(7))
    for _ in 1:40
        x = 2π .* rand(rng, 7); v = val(x); s = 0.8; while s > 1e-7; ok = false; for k in 1:7, u in (-s, s); y = copy(x); y[k] += u; w = val(y); w > v && ((v, x, ok) = (w, y, true)); end; ok || (s /= 2); end; v > top[1] && (top = (v, x)); v > 1 - 1e-12 && break
    end
    (phases = rem2pi.(f(top[2]), RoundNearest), fidelity = top[1])
end
end
