# Photonic integrated circuit around the billiard cavity: parts, receiver, entropy budget and temperature corners (add-on, not part of the module; stage 3 of
# LaTeX/billiards_pic.tex). Include src/fdtd2d_te.jl, src/pic2d.jl, src/pic_trans.jl, src/billiard.jl and src/billiard_wave.jl first.
#
# Field. The cavity uses E normal to the chip (highest reflectance at the metal walls), so every guide carries the quasi-TM mode of the film. In the chip plane that
# is the polarisation :E of pic2d.jl with the TM index of the film as core index (effective-index method). Loss out of the plane is not in the model: losses are lower
# bounds. Lengths in um, temperatures in C, powers in W, currents in A.
#
#   bp_neff                    core index of the film against wavelength and temperature
#   bp_modes, bp_mmi_map       multimode interference by mode propagation: transfer amplitudes of a box with any inputs and outputs (design)
#   bp_mmi                     the same box with tapers in FDTD (check)
#   bp_hybrid                  figures of a 90-degree hybrid from its amplitudes: loss, phase errors, common-mode rejection
#   bp_bend, bp_crossing, bp_port   90-degree bend, crossing, opening in the metal wall, all FDTD
#   bp_receiver                currents and noise of a balanced pair
#   bp_symbols, bp_guess_noise probabilities of the keyed symbols of a noisy field; chance to guess when part of the noise is known
#   bp_transfer, bp_device     transfer matrix of a cavity and of copies with displaced walls
#   bp_gain_layer              confinement of a bonded III-V layer; bp_code_symbol, bp_adc: symbols from converter codes
#   bp_health                  limits of the two health tests of SP 800-90B
using LinearAlgebra, SpecialFunctions, Random

"The chosen parts, lengths in um. t: film, wg: guide, R: bend radius, wa: guide width at the boxes, Lt: length of the tapers; boxes (W, L) with their inputs `i` and outputs `o` as numbers of places."
const BP = (lam = 0.94, t = 0.50, wg = 0.38, R = 20.0, wa = 1.45, Lt = 10.0, n_ox = 1.452, dn_sin = 2.45e-5, dn_ox = 0.95e-5, port = 1.0, taper = 6.0, wall = 0.3, pd = (L = 200.0, W = 6.0), cross = (wc = 1.3, Lb = 5.35, Lt = 3.0),
    split6 = (W = 10.5, L = 38.4, N = 6), split10 = (W = 17.5, L = 62.2, N = 10), split2 = (W = 3.5, L = 13.3, N = 2), coupler = (W = 6.0, L = 50.3, d = 1.05), hybrid = (W = 8.0, L = 132.0))
"Inputs and outputs (um from the middle) of the part `k`."
bp_ends(k::Symbol) = k == :hybrid ? (bp_places(4, BP.hybrid.W)[[1, 3]], bp_places(4, BP.hybrid.W)) : k == :coupler ? ([-BP.coupler.d, BP.coupler.d], [-BP.coupler.d, BP.coupler.d]) : ([0.0], bp_places(BP[k].N, BP[k].W))
bp_sin(l) = sqrt(1 + 3.0249 / (1 - (0.1353406 / l)^2) + 40314 / (1 - (1239.842 / l)^2))      # Luke et al. 2015
bp_ox(T = 25.0) = BP.n_ox + BP.dn_ox * (T - 25)
"Index of the film for E normal to the chip at wavelength `lam` and temperature `T`: the core index of all top-view models."
bp_neff(lam = BP.lam, T = 25.0; t = BP.t) = pic_slab_mode(bp_sin(lam) + BP.dn_sin * (T - 25), bp_ox(T), t, lam; pol = :H).neff

# ------------------------------------------------------------------ multimode interference
"Guided modes of a box of width `W`: (index, profile normalised to 1) on the grid `u`."
function bp_modes(W, n1, n2, lam, u)
    o = Tuple{Float64, Vector{Float64}}[]; m = 0; du = u[2] - u[1]
    while true
        q = pic_slab_mode(n1, n2, W, lam; pol = :E, m); isnan(q.neff) && return o
        p = q.profile.(u); push!(o, (q.neff, p ./ sqrt(sum(abs2, p) * du))); m += 1
    end
end
"""
Amplitudes S[output, input, length] of a box of width `W` and lengths `Ls`: the mode of an access guide of width `wa` at `ins` is expanded in the modes of the box,
which are propagated and projected on the access guides at `outs`. No reflection, no radiation modes.
"""
function bp_mmi_map(W, Ls, ins, outs; wa = BP.wa, n1 = bp_neff(), n2 = bp_ox(), lam = BP.lam, du = 0.02)
    u = collect(-(W / 2 + 2):du:(W / 2 + 2)); M = bp_modes(W, n1, n2, lam, u); g = pic_slab_mode(n1, n2, wa, lam; pol = :E)
    f(c) = (p = g.profile.(u .- c); p ./ sqrt(sum(abs2, p) * du)); A = [sum(m[2] .* f(c)) * du for m in M, c in ins]; B = [sum(m[2] .* f(c)) * du for c in outs, m in M]
    S = zeros(ComplexF64, length(outs), length(ins), length(Ls)); for (k, L) in enumerate(Ls); S[:, :, k] = B * (cis.(2π / lam * L .* first.(M)) .* A); end; S
end
"Positions of `N` guides over a box of width `W`."
bp_places(N, W) = [(i - (N + 1) / 2) * W / N for i in 1:N]
"Loss (dB) and spread between the strongest and the weakest output (dB) of a splitter with amplitudes `s`."
bp_split(s) = (p = abs2.(s); (-10log10(sum(p)), 10log10(maximum(p) / minimum(p))))
"""
Figures of a 2 x 4 box as 90-degree hybrid. `S`: 4 x 2 amplitudes. The pairs (1, 4) and (2, 3) are subtracted. For fields a (signal), b (reference) output j reads
|S_j1 a + S_j2 b|^2, so a pair gives 2 Re(c a b*) with c = S_11 S_12* - S_41 S_42*. Returns the loss of each input, the two complex pair gains `g`, the angle error of the
quadratures (degrees from 90), the ratio of the gains, and for each pair the share of reference power that does not cancel (`cm`, difference over sum).
"""
function bp_hybrid(S)
    g = [S[i, 1] * conj(S[i, 2]) - S[j, 1] * conj(S[j, 2]) for (i, j) in ((1, 4), (2, 3))]; P = abs2.(S[:, 2])
    (loss_dB = [-10log10(sum(abs2, S[:, k])) for k in 1:2], g = g, angle = rad2deg(abs(angle(g[2] / g[1]))) - 90, ratio = abs(g[2] / g[1]), cm = [(P[1] - P[4]) / (P[1] + P[4]), (P[2] - P[3]) / (P[2] + P[3])],
     efficiency = (abs2(g[1]) + abs2(g[2])) / 2 / (sum(P) / 4))
end

# ------------------------------------------------------------------ FDTD of the parts
function bp_star!(v, u, A, B, D)
    Threads.@threads for j in 3:size(u, 2)-2; @inbounds @simd ivdep for i in 3:size(u, 1)-2
        v[i, j] = D[i, j] * u[i, j] - B[i, j] * v[i, j] + A[i, j] * (16 * (u[i-1, j] + u[i+1, j] + u[i, j-1] + u[i, j+1]) - (u[i-2, j] + u[i+2, j] + u[i, j-2] + u[i, j+2]) - 60 * u[i, j]); end; end
end
"""
Field normal to the chip in a map of permittivity: eps u'' = laplacian u, exactly the polarisation :E of pic2d.jl, with an explicit five-point star of fourth order. It needs no
line solves and is more than ten times faster on a CPU than the compact scheme there. `inside` gives the core (index `n1` in `n2`), `metal` a perfect mirror. A damped rim of
width `rim` absorbs what leaves. `srcs`, `mons`: guides as (axis, position, centre, width); a source launches the mode in both directions, a monitor separates them.
Returns the amplitudes (forward, backward) of every monitor at `lam` and the field left at the end relative to the peak.
"""
function bp_fdtd(inside, Lx, Ly, h; srcs, mons, n1, n2, lam, Tend, metal = nothing, rim = 1.5, hs = 1.0)
    nx = round(Int, Lx / h) + 1; ny = round(Int, Ly / h) + 1; X(i) = (i - 1) * h; e = fill(Float64(n2^2), nx, ny); dt = 0.6h; sub = ((1:8) .- 4.5) ./ 8 .* h
    Threads.@threads for j in 1:ny; for i in 1:nx; x, y = X(i), X(j); c = inside(x, y); f = all(inside(x + a, y + b) == c for a in (-h / 2, h / 2), b in (-h / 2, h / 2)) ? Float64(c) : count(inside(x + a, y + b) for a in sub, b in sub) / 64; e[i, j] += f * (n1^2 - n2^2); end; end
    k0 = 2π / lam; d(v, L) = max(rim - v, rim - (L - v), 0.0) / rim; s = [(σ = 6.0 * 3 / rim * (d(X(i), Lx)^2 + d(X(j), Ly)^2); σ * dt / 2 / sqrt(e[i, j])) for i in 1:nx, j in 1:ny]
    A = @. dt^2 / (12h^2 * e * (1 + s)); B = @. (1 - s) / (1 + s); D = @. 2 / (1 + s); metal === nothing || for j in 1:ny, i in 1:nx; metal(X(i), X(j)) && (A[i, j] = B[i, j] = D[i, j] = 0.0); end
    u = zeros(nx, ny); v = zeros(nx, ny); tw = 6.0; t0 = 4.2tw; line(ax, at, c, w) = (k = round(Int, at / h) + 1; g = pic_slab_mode(n1, n2, w, lam; pol = :E); m = max(3, round(Int, (c - hs) / h) + 1):min((ax == :y ? nx : ny) - 2, round(Int, (c + hs) / h) + 1); p = g.profile.(X.(m) .- c); (ax, k, m, p ./ sum(abs2, p), g.neff))
    So = [line(q...) for q in srcs]; Mo = [line(q...) for q in mons]; C = zeros(ComplexF64, 3, length(Mo)); peak = 0.0; q = 4
    for n in 1:ceil(Int, Tend / dt)
        bp_star!(v, u, A, B, D)
        t = n * dt; if t < 2t0; a = exp(-((t - t0) / tw)^2) * sin(k0 * (t - t0)) * dt; for (ax, k, m, p, _) in So; ax == :y ? (v[m, k] .+= a .* p) : (v[k, m] .+= a .* p); end; end
        u, v = v, u
        if n % 3 == 0; w = cis(k0 * t); for (l, (ax, k, m, p, _)) in enumerate(Mo), z in 1:3; o = k + (z - 2) * q; C[z, l] += w * (ax == :y ? sum(p[i] * u[m[i], o] for i in eachindex(m)) : sum(p[i] * u[o, m[i]] for i in eachindex(m))); end; end
        n % 100 == 0 && (peak = max(peak, maximum(abs, u)))
    end
    map(eachindex(Mo)) do l; c1, c2, c3 = C[:, l]; th = Mo[l][5] * k0 * q * h; f = (c3 - c2 * cis(-th)) / (2im * sin(th)); (f, c2 - f); end, maximum(abs, u) / peak
end
# geometry of the parts, shared with the three-dimensional model: core(x, y), size, source and monitors
function bp_mmi_geom(W, L, ins, outs; wa = BP.wa, wg = BP.wg, Lt = BP.Lt)
    Lx = W + 6.0; y1 = 4.0 + Lt; y2 = y1 + L; Ly = y2 + Lt + 4.0; xc = Lx / 2; tp(d) = d <= 0 ? wa : d >= Lt ? wg : wa + (wg - wa) * d / Lt
    f(x, y) = (u = x - xc; y < y1 ? any(c -> abs(u - c) <= tp(y1 - y) / 2, ins) : y <= y2 ? abs(u) <= W / 2 : any(c -> abs(u - c) <= tp(y - y2) / 2, outs)); (f, Lx, Ly, c -> (:y, 1.9, xc + c, wg), (c, y) -> (:y, y, xc + c, wg))
end
function bp_bend_geom(R; wg = BP.wg)
    x0 = 3.2; y0 = 4.0; L = R + 7.5; cx = x0 + R; f(x, y) = y <= y0 ? abs(x - x0) <= wg / 2 : x >= cx ? abs(y - y0 - R) <= wg / 2 : abs(hypot(x - cx, y - y0) - R) <= wg / 2 && y >= y0 && x <= cx
    (f, L, L, (:y, 1.9, x0, wg), [(:y, 2.8, x0, wg), (:x, L - 2.2, y0 + R, wg)])
end
function bp_crossing_geom(wc, Lt, Lb; wg = BP.wg)
    c = Lb / 2 + Lt + 3.6; L = 2c; w(d) = d <= Lb / 2 ? wc / 2 : d >= Lb / 2 + Lt ? wg / 2 : (wc + (wg - wc) * (1 - cospi((d - Lb / 2) / Lt)) / 2) / 2
    ((x, y) -> abs(x - c) <= w(abs(y - c)) || abs(y - c) <= w(abs(x - c)), L, L, (:y, 1.9, c, wg), [(:y, 2.8, c, wg), (:y, L - 2.2, c, wg), (:x, L - 2.2, c, wg)])
end
function bp_port_geom(w; wg = BP.wg, Lt = BP.taper, tm = BP.wall)
    Lx = 9.0; yw = 4.0 + Lt; Ly = yw + tm + 6; xc = Lx / 2; tp(d) = d >= Lt ? wg : w + (wg - w) * d / Lt
    ((x, y) -> y < yw ? abs(x - xc) <= tp(yw - y) / 2 : true, Lx, Ly, (:y, 1.9, xc, wg), (:y, 2.8, xc, wg), (x, y) -> yw <= y < yw + tm && abs(x - xc) > w / 2)
end
"""
The box with linear tapers from `wg` to `wa` at all guides. Returns the amplitudes S[output, input], one run per input, relative to the input guide, the reflected
power, and the field left at the end. Phases contain the guides up to the monitors, equal for all outputs.
"""
function bp_mmi(W, L, ins, outs; wa = BP.wa, wg = BP.wg, Lt = BP.Lt, n1 = bp_neff(), n2 = bp_ox(), lam = BP.lam, h = 0.03)
    f, Lx, Ly, src, mon = bp_mmi_geom(W, L, ins, outs; wa, wg, Lt); hs = min(0.8, length(outs) > 1 ? (outs[2] - outs[1]) / 2 : 1.0)
    S = zeros(ComplexF64, length(outs), length(ins)); R = zeros(length(ins)); z = 0.0
    for (k, c) in enumerate(ins)
        q, e = bp_fdtd(f, Lx, Ly, h; srcs = [src(c)], mons = [[mon(c, 2.8)]; [mon(o, Ly - 2.2) for o in outs]], n1, n2, lam, hs, Tend = 60 + 1.35n1^2 / n2 * Ly)
        S[:, k] = [q[1+j][1] / q[1][1] for j in eachindex(outs)]; R[k] = abs2(q[1][2] / q[1][1]); z = max(z, e)
    end
    (S = S, R = R, residual = z)
end
"Quarter circle of radius `R`: transmitted power."
function bp_bend(R; wg = BP.wg, n1 = bp_neff(), n2 = bp_ox(), lam = BP.lam, h = 0.03)
    f, L, _, src, mon = bp_bend_geom(R; wg)
    q, _ = bp_fdtd(f, L, L, h; srcs = [src], mons = mon, n1, n2, lam, hs = 1.6, Tend = 60 + 1.4n1^2 / n2 * (π / 2 * R + 8)); abs2(q[2][1] / q[1][1])
end
"""
Crossing: in both guides a box of width `wc` and length `Lb`, with cosine tapers of length `Lt` to `wg`. In a box of two self-image lengths the light is narrow in the middle, where
the other guide opens. Returns the (through, one side arm, reflected) powers.
"""
function bp_crossing(wc, Lt; Lb = wc, wg = BP.wg, n1 = bp_neff(), n2 = bp_ox(), lam = BP.lam, h = 0.03)
    f, L, _, src, mon = bp_crossing_geom(wc, Lt, Lb; wg)
    q, _ = bp_fdtd(f, L, L, h; srcs = [src], mons = mon, n1, n2, lam, hs = 1.4, Tend = 70 + 1.5n1 * L)
    (through = abs2(q[2][1] / q[1][1]), side = abs2(q[3][1] / q[1][1]), back = abs2(q[1][2] / q[1][1]))
end
"""
A guide that widens from `wg` to `w` and ends at an opening of width `w` in a metal wall of thickness `tm`, with the film of the cavity behind it. The metal is a perfect mirror
here. Returns the share reflected into the guide and the overlap of the guide mode with the half-cosine mode of the opening, which the cavity solver assumes.
"""
function bp_port(; w = 1.0, wg = BP.wg, Lt = 6.0, tm = 0.3, n1 = bp_neff(), n2 = bp_ox(), lam = BP.lam, h = 0.02)
    f, Lx, Ly, src, mon, metal = bp_port_geom(w; wg, Lt, tm)
    q, _ = bp_fdtd(f, Lx, Ly, h; metal, srcs = [src], mons = [mon], n1, n2, lam, hs = 1.4, Tend = 70 + 3n1 * Ly)
    g = pic_slab_mode(n1, n2, w, lam; pol = :E); u = -3:0.005:3; p = g.profile.(u); c = [abs(x) < w / 2 ? cospi(x / w) : 0.0 for x in u]; (back = abs2(q[1][2] / q[1][1]), overlap = sum(p .* c)^2 / sum(abs2, p) / sum(abs2, c))
end

# ------------------------------------------------------------------ receiver
const BP_Q = 1.602176634e-19; const BP_KB = 1.380649e-23
"""
A balanced pair at `T`: reference power `P` on each diode, responsivity `R` (A/W), dark current `Id`, feedback resistor `Rf`, input capacitance `C`, transconductance `gm`,
noise bandwidth `B`, relative intensity noise `rin` (1/Hz) and `cm`, the share of the reference that does not cancel. Mean square currents: `shot` (reference light: the
quantum part), `dark`, `thermal` (resistor and input transistor), `excess` (intensity noise left after subtraction). `clear`: shot over all the rest.
"""
function bp_receiver(; P, R, T = 25.0, Id = 1e-9, Rf = 5e3, C = 150e-15, gm = 10e-3, B = 5e8, rin = 1e-14, cm = 0.01)
    K = T + 273.15; shot = 2BP_Q * 2R * P * B; dark = 2BP_Q * 2Id * B; thermal = 4BP_KB * K * B / Rf + 4BP_KB * K / gm * (2π * C)^2 * B^3 / 3; excess = rin * (2R * P * cm)^2 * B
    (shot = shot, dark = dark, thermal = thermal, excess = excess, clear = shot / (dark + thermal + excess), current = R * P)
end

"Copper index at `lam` when the collision rate of the free electrons is scaled by `x` (resistance rises 0.39 % per K: an upper bound for the change of the loss)."
function bp_copper(lam, x = 1.0); wp, L = BL_METALS[:Cu]; E = 1.239841984 / lam; sqrt(1 + sum(f * wp^2 / (w0^2 - E^2 - im * E * g * (k == 1 ? x : 1.0)) for (k, (f, g, w0)) in enumerate(L))); end
"Absorption of silicon (1/cm) near 0.94 um: Green 2008 at 25 C, a change of temperature taken as a shift of the band gap by 0.27 meV/K (estimate)."
bp_si(lam, T = 25.0) = 183 - 2.65 * (1e3lam - 1e3 * lam^2 / 1.239841984 * 0.27e-3 * (T - 25) - 940)
"""
Gain of a III-V membrane (thickness `d`, index `n3`) at distance `gap` above the film for the mode of the cavity: effective index and confinement of `N` wells of `tw`. For light with E normal to the
layers the power gain is g_well x G with G = n_w n_eff int_w (H/eps)^2 / int H^2/eps. Only the well in the middle of the membrane sees the field taken here.
"""
function bp_gain_layer(d, gap; n3 = 3.45, N = 3, tw = 0.008, lam = BP.lam, dx = 0.002)
    c = BP.t / 2 + gap + d / 2; m = pic_stack_modes([(0.0, BP.t, bp_sin(lam)), (c, d, n3)], bp_ox(), lam; nmodes = 1, dx, window = (-1.6, 1.6), pol = :H); u = m.E[:, 1]; i = argmin(abs.(m.xs .- c))
    (neff = m.neff[1], conf = n3 * m.neff[1] * u[i]^2 / n3^2 * N * tw)
end

# ------------------------------------------------------------------ cavity as a part
"Transfer matrix reading x feed of the table `t` at the carrier `om` (units of the side): one pulse per feed, Fourier sum over the time `Tmax`. `loss`: further power loss per side, the same for all rays."
bp_transfer(t::BLTable, om, ppw; o...) = bp_transfer_set(t, om, ppw, [(0.0, 0.0)]; o...)[1]
"The same for several small changes of the conditions from one run: `vary` lists (relative change of the frequency, extra loss per side)."
function bp_transfer_set(t::BLTable, om, ppw, vary; wall, feeds, reads, Tmax = 22.0, shift = (0.37, 0.41), loss = 0.0, rough = nothing)
    C = BWCavity(t, 2π / om / ppw; wall, ports = [feeds; reads], shift, rough); n = floor(Int, Tmax / C.dt); nf = length(feeds); o = zeros(nf + length(reads)); a = zero(o)
    Hs = [zeros(ComplexF64, length(reads), nf) for _ in vary]
    for f in 1:nf
        S = BWState(C); X = zeros(ComplexF64, length(vary)); for i in 0:n-1; τ = i * C.dt; x = exp(-((τ - 0.1) / 0.02)^2) * cos(om * (τ - 0.1)); a[f] = x; bw_step!(S, C, a, o)
            for (k, (d, g)) in enumerate(vary); w = cis(-om * (1 + d) * τ); X[k] += w * x; @views Hs[k][:, f] .+= w * exp(-(loss + g) * τ / 2) .* o[nf+1:end]; end; end
        for k in eachindex(vary); Hs[k][:, f] ./= X[k]; end; a[f] = 0.0
    end; Hs
end
"A copy of the regular table whose vertices are displaced at random (each coordinate with standard deviation `s`, in sides) and whose disc radius changes likewise."
bp_device(n, r, s; rng) = (t = bl_regular(n, r); BLTable([(t.vx[k] + s * randn(rng), t.vy[k] + s * randn(rng)) for k in 1:n], r + s * randn(rng)))

"Wavenumbers and standard deviations of the amplitudes A in the sum of A cos(q s + phase) that makes a rough profile on a closed wall of length `P`."
bp_rough_waves(P, rms, lc, qmax) = (q = 2π / P .* (1:floor(Int, qmax * P / 2π)); (q, rms .* sqrt.(8lc ./ (1 .+ (q .* lc) .^ 2) ./ P)))
"""
Random roughness of the walls of table `t`: standard deviation `rms`, exponential correlation over `lc` (sides), as a function for `BWCavity`. Only waves up to `qmax` are made: rougher detail than
twice the wavenumber of the light scatters nothing that travels, so its share of the variance is left out. Polygon and disc are independent; each profile closes on itself.
"""
function bp_rough(t::BLTable, rms, lc, qmax; rng)
    mk(P) = ((q, a) = bp_rough_waves(P, rms, lc, qmax); m = length(q); (q, a .* randn(rng, m), 2π .* rand(rng, m))); a, b = mk(t.per), mk(2π * t.r)
    (w, s) -> (c = w == 0 ? b : a; x = 0.0; @inbounds for i in eachindex(c[1]); x += c[2][i] * cos(c[1][i] * s + c[3][i]); end; x)
end
"""
Normal derivative of the field on the walls at the carrier `om`, for unit light in each of the `ports` (columns), with the places of the edges: `wall` (0: the disc), arc length `s`, length `wt`.
By reciprocity a small displacement d(s) of the walls into the metal changes the transfer from port f to port p by i om / 2 sum(wt d g_p g_f), g for unit rate of the incoming amplitude: one run per port replaces one run per chip.
"""
function bp_sense(t::BLTable, om, ppw; wall, ports, Tmax = 22.0, shift = (0.37, 0.41), loss = 0.0)
    C = BWCavity(t, 2π / om / ppw; wall, ports, shift); E = C.G.edges; n = floor(Int, Tmax / C.dt); N = length(ports); g = zeros(ComplexF64, length(E), N)
    for f in 1:N
        S = BWState(C); X = 0.0im; a = zeros(N); q0 = copy(S.q); z = view(g, :, f)
        for i in 0:n-1; τ = i * C.dt; a[f] = exp(-((τ - 0.1) / 0.02)^2) * cos(om * (τ - 0.1)); bw_step!(S, C, a); w = cis(-om * τ); X += w * a[f] * exp(-loss * τ / 4); w *= exp(-loss * τ / 2) / 2; @inbounds for k in eachindex(z); z[k] += w * (S.q[k] + q0[k]); q0[k] = S.q[k]; end; end; z ./= X
    end
    k = findall(==(0), C.port); e = E[k]; s = [q.wall == 0 ? t.r * mod2pi(atan(q.y, q.x)) : t.s[q.wall] + (q.x - t.vx[q.wall]) * t.tx[q.wall] + (q.y - t.vy[q.wall]) * t.ty[q.wall] for q in e]
    (g = g[k, :] ./ [q.c for q in e], wall = [q.wall for q in e], s = s, wt = C.wt[k], x = [q.x for q in e], y = [q.y for q in e])
end
"Change of the transfer matrix (last `n` ports as readings, the first as feeds) for the displacements `d` of the edges of `Q = bp_sense(...)`."
bp_shift_matrix(Q, d, om, n) = (F = size(Q.g, 2) - n; transpose(Q.g[:, F+1:end]) * (Q.wt .* d .* Q.g[:, 1:F]) .* (im * om / 2))
"Changes of the matrix by each independent wave of the roughness of `bp_rough`, with their standard deviations, as columns for `bp_channel_bits`; from `Q = bp_sense(...)`, `n` readings."
function bp_rough_columns(Q, t::BLTable, om, n, rms, lc, qmax)
    F = size(Q.g, 2) - n; G = reduce(hcat, [Q.wt .* Q.g[:, F+p] .* Q.g[:, f] for f in 1:F for p in 1:n]) .* (im * om / 2); o = Matrix{ComplexF64}[]
    for (sel, P) in ((Q.wall .> 0, t.per), (Q.wall .== 0, 2π * t.r)); q, a = bp_rough_waves(P, rms, lc, qmax); s = Q.s[sel]; g = transpose(G[sel, :]); push!(o, g * (cos.(s .* q') .* a' ./ sqrt(2)), g * (sin.(s .* q') .* a' ./ sqrt(2))); end; reduce(hcat, o)
end
"""
Bits that a rereading reveals about chips whose matrices differ from the design `H0` by a sum of the columns of `J`, each times an independent normal number; `err` is the relative power of the
error. Linear Gaussian channel. Phases of rows and columns and the total power are taken out; the error is equal in the 2 n m - n - m directions that remain.
"""
function bp_channel_bits(J, H0, err)
    n, m = size(H0); r(x) = [real(vec(x)); imag(vec(x))]; o(k, l) = [(k == 0 || i == k) && (l == 0 || j == l) ? 1.0 : 0.0 for i in 1:n, j in 1:m]
    B = svd(hcat([r(im .* o(k, 0) .* H0) for k in 1:n]..., [r(im .* o(0, l) .* H0) for l in 1:m]..., r(H0))).U[:, 1:n+m]; A = [real(J); imag(J)]; A = A .- B * (B' * A); v = err * norm(H0)^2 / (2n * m - n - m)
    sum(x -> log2(1 + x^2 / v) / 2, svdvals(A))
end
"`b` with the phase of every row and column turned to fit `a`: guides outside the cavity change their phases with temperature, so only what survives this belongs to the device."
function bp_align(a, b; n = 60)
    b = copy(b); for _ in 1:n; for r in axes(b, 1); b[r, :] .*= cis(-angle(sum(@views conj.(a[r, :]) .* b[r, :]))); end; for c in axes(b, 2); b[:, c] .*= cis(-angle(sum(@views conj.(a[:, c]) .* b[:, c]))); end; end; b
end
"""
What the matrices `Hs` of chips made alike keep secret from somebody who knows the design `H0`: `var`, mean square of the unknown part over that of the matrix, and `dims`, the number of independent
complex values it fills, (tr C)^2 / tr C^2 with C the covariance, from the overlaps of different chips (corrected for the common mean and the scatter of the power; at most the true number of dimensions).
"""
function bp_secret(Hs, H0)
    X = [(b = bp_align(H0, H); b .* (norm(H0) / norm(b))) for H in Hs]; m = sum(X) / length(X); M = length(X); D = [vec(x .- m) .* sqrt(M / (M - 1)) for x in X]; p = mean(sum(abs2, d) for d in D)
    a = 1 / (M - 1); q = (sum(abs2(dot(D[i], D[j])) for i in 1:M for j in 1:M if i != j) / (M * (M - 1)) - (a * p)^2) / (1 - a^3); (var = p / norm(H0)^2, dims = (p^2 - a * q) / q)      # E p^2 = (tr C)^2 + a tr C^2
end
"Bits of key that two readings can share in secret, at most, when the unknown part fills `dims` complex values with relative power `var` and a rereading differs by the relative power `err` (Gaussian model)."
bp_key_bits(dims, var, err) = dims * log2(1 + var / err)

# ------------------------------------------------------------------ symbols of a noisy field
"""
Probabilities of the `R` x `P` keyed symbols when the field is `e` plus circular Gaussian noise of variance `v` (mean of |noise|^2) and the receiver applies the real 2 x 2 matrix `A` to
(I, Q). Ring limits `rings` are absolute. The angle is integrated by `m` points in every sector, the radius in closed form.
"""
function bp_symbols(e::Complex, v, rings, P; A = [1.0 0; 0 1.0], m = 12)
    B = inv(A); o = zeros(length(rings) + 1, P); ed(k) = (q = B * [cos(2π * k / P), sin(2π * k / P)]; atan(q[2], q[1])); s = sqrt(v)
    G(r, c) = (x = (r - c) / s; (-s / 2sqrt(π) * exp(-x^2) + c / 2 * erf(x)) / sqrt(π) / s)                   # integral of r exp(-(r - c)^2 / v) / (pi v) dr
    for k in 0:P-1
        a, b = ed(k), ed(k + 1); b < a && (b += 2π); w = (b - a) / m
        for j in 1:m
            t = a + (j - 0.5) * w; q = A * [cos(t), sin(t)]; c = abs(e) * cos(t - angle(e)); f = exp(-(abs2(e) - c^2) / v) * w; lo = G(0.0, c)
            for i in eachindex(rings); hi = G(rings[i] / hypot(q...), c); o[i, k+1] += f * (hi - lo); lo = hi; end; o[end, k+1] += f * (c / 2s / sqrt(π) - lo)
        end
    end
    vec(permutedims(o))
end
"""
Mean chance to guess a symbol for an attacker who knows the classical part of the noise: quantum noise of variance `vq`, known noise of variance `vc`, known field `e0`.
Ring limits: equal shares for a total variance `v0` (the calibration). `n` quasi-random draws of the known part.
"""
function bp_guess_noise(vq, vc; e0 = 0.0im, v0 = vq + vc, R = 2, P = 8, A = [1.0 0; 0 1.0], n = 400)
    g = bl_apsk_rings(R) .* sqrt(v0); vc == 0 && return maximum(bp_symbols(complex(e0), vq, g, P; A)); φ = (sqrt(5) - 1) / 2
    sum(maximum(bp_symbols(e0 + sqrt(-vc * log(1 - (i - 0.5) / n)) * cis(2π * φ * i), vq, g, P; A)) for i in 1:n) / n
end

"Symbol (ring x 8 + sector) of the converter codes `i`, `q` (level = code + 1/2) for the ring limit `r2` on (2i+1)^2 + (2q+1)^2: integer model of rtl/billiard_channel.v."
function bp_code_symbol(i::Int, q::Int, r2::Int)
    a = 2i + 1; b = 2q + 1; s = b > 0 ? (a > 0 ? (b < a ? 0 : 1) : (-a < b ? 2 : 3)) : (a < 0 ? (-b < -a ? 4 : 5) : (a < -b ? 6 : 7)); 8 * (a^2 + b^2 >= r2) + s
end
"Probabilities of the 16 symbols behind converters of `bits` bits for Gaussian noise of `sg` steps in each quadrature; the ring limit is the best integer."
function bp_adc(bits, sg)
    n = 1 << (bits - 1); F(x) = (1 + erf(x / sg / sqrt(2))) / 2; p = [(i == n - 1 ? 1.0 : F(i + 1)) - (i == -n ? 0.0 : F(i)) for i in -n:n-1]; r2 = round(Int, 8 * sg^2 * log(2)); P = zeros(16)
    for i in -n:n-1, q in -n:n-1; P[bp_code_symbol(i, q, r2)+1] += p[i+n+1] * p[q+n+1]; end; P
end

# ------------------------------------------------------------------ health tests
"Limits of the repetition count test and of the adaptive proportion test (window `W`) of SP 800-90B, section 4.4, for min-entropy `H` per symbol and false alarms 2^-a."
function bp_health(H; W = 512, a = 20)
    p = 2.0^-H; q = 1 - 2.0^-a; l = W * log1p(-p); c = exp(l); k = 0; while c < q; k += 1; l += log((W - k + 1) / k) + log(p) - log1p(-p); c += exp(l); end
    (repeat = 1 + ceil(Int, a / H), proportion = 1 + k)
end

# ------------------------------------------------------------------ multi-material, dual-polarization, temperature, LER & foundry platforms
"Sellmeier refractive index of silicon (Li / Salzberg) at wavelength `lam` (um) and temperature `T` (C)."
bp_si_n(lam, T = 25.0) = sqrt(11.6858 + 0.939816 / lam^2 + 0.00810461 * 1.1071^2 / (lam^2 - 1.1071^2)) + 1.80e-4 * (T - 25.0)
"Refractive index of dielectric `mat` (:SiN, :Si, :SiO2, :Al2O3, :Air) at wavelength `lam` (um) and temperature `T` (C)."
function bp_mat_n(mat::Symbol, lam, T = 25.0)
    mat == :SiN   && return bp_sin(lam) + BP.dn_sin * (T - 25.0)
    mat == :Si    && return bp_si_n(lam, T)
    mat == :SiO2  && return (lam < 1.1 ? 1.452 : 1.444) + BP.dn_ox * (T - 25.0)
    mat == :Al2O3 && return 1.75 + 1.3e-5 * (T - 25.0)
    mat == :Air   && return 1.0
    throw(ArgumentError("unknown dielectric material: $mat"))
end
"Effective index of mode `m` of a slab of thickness `t` (um) of `mat` in `clad`, polarization `:TM` (E normal to chip) or `:TE` (E in plane), at wavelength `lam` and temperature `T`."
function bp_slab_neff(lam = BP.lam, T = 25.0; t = BP.t, pol::Symbol = :TM, mat::Symbol = :SiN, clad::Symbol = :SiO2, m::Int = 0)
    pol in (:TM, :TE) || throw(ArgumentError("pol must be :TM or :TE"))
    pic_slab_mode(bp_mat_n(mat, lam, T), bp_mat_n(clad, lam, T), t, lam; pol = pol == :TM ? :H : :E, m).neff
end
"Effective-index approximation of a strip waveguide (`w` x `t` um) of `mat` in `clad` for `:TM` or `:TE`."
function bp_guide_neff(w, t, lam, T = 25.0; pol::Symbol = :TM, mat::Symbol = :SiN, clad::Symbol = :SiO2)
    ns = bp_slab_neff(lam, T; t, pol, mat, clad); isnan(ns) && return NaN
    pic_slab_mode(ns, bp_mat_n(clad, lam, T), w, lam; pol = pol == :TM ? :E : :H).neff
end
"Deterministic band-limited exponential-correlation LER profile d(y) on [0, L] (um): rms (um), correlation length lc (um)."
function bp_ler_profile(L, rms, lc; rng = Xoshiro(1), nmodes = 64)
    q = (2π / L) .* collect(1:nmodes)
    a = rms .* sqrt.(8.0 * lc ./ (1.0 .+ (q .* lc) .^ 2) ./ L) .* randn(rng, nmodes)
    ph = 2π .* rand(rng, nmodes)
    y -> (s = 0.0; @inbounds for i in eachindex(q); s += a[i] * cos(q[i] * y + ph[i]); end; s)
end
"""
Marcuse / Payne-Lacey 2D sidewall LER radiation loss (dB/cm) for a planar waveguide of width `w`, core/cladding indices `n1`, `n2`,
wavelength `lam` (um), rms roughness `rms` (um), and exponential correlation length `lc` (um), summed over two uncorrelated sidewalls.
"""
function bp_payne_lacey(w, n1, n2, lam, rms, lc; pol::Symbol = :TM)
    k0 = 2π / lam; ne = pic_slab_mode(n1, n2, w, lam; pol = pol == :TM ? :E : :H).neff
    isnan(ne) && return NaN
    d = w / 2; u = d * k0 * sqrt(n1^2 - ne^2); wv = d * k0 * sqrt(ne^2 - n2^2); β = k0 * ne
    e2_wall = (u^2 / (u^2 + wv^2)) / (d * (1 + 1 / wv))
    m = 400; dk = 2 * k0 * n2 / m
    S = sum(1:m) do j
        kr = -k0 * n2 + (j - 0.5) * dk; W = 2lc * rms^2 / (1 + ((β - kr) * lc)^2)
        W / sqrt(max(1e-12, (k0 * n2)^2 - kr^2))
    end * dk
    α_um = 2 * (k0^2 * (n1^2 - n2^2))^2 / (4π * β) * e2_wall * S
    4.342944819e4 * α_um
end
"Channel capacity (secret bits) with anisotropic noise: isotropic relative error `err_iso` plus 1D correlated error `err_corr` along real projected vector `u_corr`."
function bp_channel_bits_aniso(J, H0, err_iso, u_corr, err_corr)
    n, m = size(H0); dof = 2n * m - (n + m)
    rv(x) = [real(vec(x)); imag(vec(x))]
    mk(k, l) = [(k == 0 || i == k) && (l == 0 || j == l) ? 1.0 : 0.0 for i in 1:n, j in 1:m]
    B = svd(hcat([rv(im .* mk(k, 0) .* H0) for k in 1:n]..., [rv(im .* mk(0, l) .* H0) for l in 1:m]..., rv(H0))).U[:, 1:n+m]
    Q = svd(Matrix{Float64}(I, 2n * m, 2n * m) - B * B').U[:, 1:dof]
    A = Q' * [real(J); imag(J)]; C = A * A'; u = Q' * u_corr; u = norm(u) > 0 ? u / norm(u) : u
    Sn = (err_iso * norm(H0)^2 / dof) * I(dof) + (err_corr * norm(H0)^2) * (u * u')
    L = cholesky(Symmetric(Sn)).L; M = L \ (C / L')
    0.5 * sum(x -> log2(1 + max(0.0, x)), eigvals(Symmetric(M)))
end
"Foundry-oriented cavity platforms: baseline 940 nm (Si PD, 5nm Al2O3/Cu), recommended 1550 nm (Ge-on-Si PD, CMOS-native Al), and 1310 nm O-band (epic_ocs compatible)."
const BP_PLATFORMS = (
    sin940_al2o3 = (lam = 0.94, t = 0.50, wg = 0.38, a = 60.0, port = 0.45, metal = :Cu, barrier = (:Al2O3, 0.005), pd = :Si,  mat = :SiN),
    sin1550_al   = (lam = 1.55, t = 0.80, wg = 0.65, a = 60.0, port = 0.50, metal = :Al, barrier = nothing,        pd = :Ge,  mat = :SiN),
    sin1310_al   = (lam = 1.31, t = 0.70, wg = 0.55, a = 60.0, port = 0.50, metal = :Al, barrier = nothing,        pd = :Ge,  mat = :SiN),
)
