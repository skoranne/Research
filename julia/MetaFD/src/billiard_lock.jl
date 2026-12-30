# Wavelength lock and key reading of the billiard chip (add-on, not part of the module). Include the files named in billiard_pic.jl first, then this one.
#
# The key is the transfer matrix of the cavity. It must be read at the wavelength and the wall positions of the enrolment, while the chip runs from -40 to 125 C. Three steps:
#   oven    a heater sheet holds the cavity at 130 C while the key is read, so index, copper loss and copper size stay close to what they were
#   coarse  the laser holds the flank of a ring in the same film, which its own heater keeps at the same temperature
#   fine    the laser is stepped through a small range and stays where the reading fits the public helper data best. This needs no further public number
#
#   bk_shift, bk_group         frequency of a resonance of fixed order against temperature; group index
#   bk_copper_growth           growth of a copper wall held at its ends
#   bk_couple, bk_ring         coupling of two parallel or curved guides; ring with two buses
#   bk_flank                   light on the two diodes against detuning: zero, noise and offset of the error signal
#   bk_oven, bk_sense_index    heater sheet over the cavity: power, evenness, speed; change of the matrix by an uneven index
#   BKCode, bk_enrol, bk_read  helper data on a plain grid, reproduction of the key, misfit that guides the fine step, min-entropy left
#   bk_loop_step               integer model of the digital lock loop (billiard_pic/rtl/bk_lock.v)
using LinearAlgebra, SpecialFunctions, SparseArrays, Statistics

const BK = (R = 20.0, gap = 0.40, tap_gap = 0.80, tap_L = 20.0, oven = 80.0, T0 = 130.0, alpha = 2.6e-6, laser = 0.07, die = 25.0)       # ring radius and gap (um), tap; side of the heater sheet and temperature it holds; expansion of the chip per K; free laser nm/K (assumed)
"Shift in GHz from 25 C to `T` of a resonance of fixed order whose mode has the index `nf(lam, T)`; the length grows by `alpha` per K."
function bk_shift(nf, T; lam = BP.lam, alpha = BK.alpha)
    n0 = nf(lam, 25.0); l = lam; for _ in 1:60; l = lam * nf(l, T) * (1 + alpha * (T - 25)) / n0; end; 299792.458 * (1 / l - 1 / lam)
end
"Group index of the mode `nf(lam, T)`."
bk_group(nf; lam = BP.lam, T = 25.0, d = 0.01) = nf(lam, T) - lam * (nf(lam + d, T) - nf(lam - d, T)) / 2d
"""
Growth (nm) of a copper wall of thickness `t` (um) from 25 C to `T` if the chip holds it in the two directions along the wall and nothing resists across it: an upper limit.
Expansion 16.5e-6 and 2.6e-6 per K, Poisson's ratio 0.34.
"""
bk_copper_growth(t, T; nu = 0.34, a = 16.5e-6, a0 = BK.alpha) = 1e3t * (1 + nu) / (1 - nu) * (a - a0) * (T - 25)

# ------------------------------------------------------------------ ring
"""
Amplitude coupling angle of two equal guides (width `w`, indices `n1`, `n2`) with the gap `g`: along a straight piece `L`, plus, if `R` is finite, the approach of a circle of
radius `R` to a straight guide. The scalar equation of the plane is solved for the two supermodes. The coupled share of the power is sin^2 of the angle.
"""
function bk_couple(g; w = BP.wg, n1 = bp_neff(), n2 = bp_ox(), lam = BP.lam, L = 0.0, R = Inf)
    k0 = 2π / lam; n(s, odd) = begin             # supermode: outer decay, core, cosh or sinh in the gap
        f(ne) = (q = k0 * sqrt(ne^2 - n2^2); h = k0 * sqrt(n1^2 - ne^2); r = q * (odd ? coth(q * s / 2) : tanh(q * s / 2)); h * w - atan(q / h) - atan(r / h))
        a, b = n2 + 1e-9, n1 - 1e-9; for _ in 1:80; m = (a + b) / 2; f(m) > 0 ? (a = m) : (b = m); end; (a + b) / 2; end
    C(s) = k0 * (n(s, false) - n(s, true)) / 2
    θ = C(g) * L; if isfinite(R); ds = 0.05; x = 0.0; while true; s = g + R - sqrt(R^2 - x^2); c = C(s); θ += (x == 0 ? 1 : 2) * c * ds; (c < 1e-6 * C(g) || x > 0.9R) && break; x += ds; end; end
    θ
end
"Ring of circumference `Lr` (um), group index `ng`, loss `dB` per turn, coupled share `k2` at each of two buses: spacing and width of its lines (GHz), light on resonance at the drop and the through port."
function bk_ring(Lr, ng, dB, k2)
    a = 10^(-dB / 20); t2 = 1 - k2; fsr = 299792.458 / (ng * Lr); x = t2 * a; fw = 2fsr / π * asin((1 - x) / (2sqrt(x)))
    (fsr = fsr, fwhm = fw, drop = k2^2 * a / (1 - x)^2, through = t2 * (1 - a)^2 / (1 - x)^2, a = a, k2 = k2)
end
"Drop and through power of the ring `r` at `f` GHz from resonance."
function bk_ports(r, f); φ = 2π * f / r.fsr; x = (1 - r.k2) * r.a; d = (1 - x)^2 + 4x * sin(φ / 2)^2; t = sqrt(1 - r.k2); (drop = r.k2^2 * r.a / d, through = t^2 * ((1 - r.a)^2 + 4r.a * sin(φ / 2)^2) / d); end
"""
Lock on the flank of the ring: e = (D - T) / (D + T) from the two diodes, `P` W in the bus, responsivity `Rs` A/W, noise current of an amplifier of transimpedance `Rf` in the band
`B` Hz. Returns the detuning of the zero, the slope per GHz, the noise in GHz, and the error in GHz if one diode reads 1 % too much. A change of the laser power cancels.
"""
function bk_flank(r; P = 5e-6, Rs = 0.66, Rf = 1e5, B = 1e5, T = 25.0)
    e(f, g = 1.0) = (q = bk_ports(r, f); (g * q.drop - q.through) / (g * q.drop + q.through)); z(g) = (a = 0.0; b = r.fsr / 4; for _ in 1:80; m = (a + b) / 2; e(m, g) > 0 ? (a = m) : (b = m); end; (a + b) / 2)
    f0 = z(1.0); s = (e(f0 + 0.01) - e(f0 - 0.01)) / 0.02; q = bk_ports(r, f0); I = Rs * P .* (q.drop, q.through); vn(i) = (2 * BP_Q * i + 4 * BP_KB * (T + 273.15) / Rf) * B
    sn = sqrt(4 * (I[2]^2 * vn(I[1]) + I[1]^2 * vn(I[2])) / (I[1] + I[2])^4); (f0 = f0, slope = s, noise = sn / abs(s), offset = abs(z(1.01) - f0), current = I)
end

# ------------------------------------------------------------------ oven
"""
Heat of a round heater sheet above the cavity, axisymmetric: silicon of thickness `t_si` on a heat sink, oxide `t_box`, film level, oxide `t_clad`, heater of radius `a`. `q(r)`: heat per area, any
unit. Finite volumes, spacing `h` in the oxide and growing below and outside. Returns for a mean rise of 1 K over the cavity (r < `rc`, film level): the power in W, the rise of the heater itself, the profile `s` at the radii
`r`, its spread over the cavity, the time constant (us, 63 % of the rise with constant power) and the time until the mean stays within 0.5 % of its final value.
"""
function bk_oven(; a = 45.0, rc = 31.0, t_box = 2.0, t_film = 0.5, t_clad = 1.0, t_si = 300.0, q = r -> 1.0, k_ox = 1.38, k_si = 148.0, c_ox = 1.64e6, c_si = 1.63e6, h = 0.25, Rmax = 900.0, dt = 2e-6, t_end = 2e-3)
    grow(x, e, d, g, m) = (while x[end] < e; d = min(d * g, m); push!(x, x[end] + d); end; x); re = grow(collect(0.0:1.0:a + 20), Rmax, 1.0, 1.12, 40.0); nz = round(Int, (t_box + t_film + t_clad) / h)
    zo = collect(0:nz) .* h; zs = grow([0.0], t_si, h, 1.25, 20.0); ze = [-reverse(zs)[1:end-1]; zo]; nr = length(re) - 1; m = length(ze) - 1; kz = [ze[j+1] <= 1e-9 ? k_si : k_ox for j in 1:m]; cz = [ze[j+1] <= 1e-9 ? c_si : c_ox for j in 1:m]
    u = 1e-6; dz = diff(ze) .* u; dr = diff(re) .* u; A = π .* (re[2:end] .^ 2 .- re[1:end-1] .^ 2) .* u^2; r = (re[2:end] .+ re[1:end-1]) ./ 2; id(i, j) = (i - 1) * m + j; I_ = Int[]; J_ = Int[]; V_ = Float64[]
    add(p, w, g) = (append!(I_, (p, w, p, w)); append!(J_, (p, w, w, p)); append!(V_, (g, g, -g, -g)))
    for i in 1:nr, j in 1:m; j < m && add(id(i, j), id(i, j + 1), A[i] / (dz[j] / 2kz[j] + dz[j+1] / 2kz[j+1])); i < nr && add(id(i, j), id(i + 1, j), 2π * re[i+1] * u * dz[j] * kz[j] / ((dr[i] + dr[i+1]) / 2)); end
    for i in 1:nr; push!(I_, id(i, 1)); push!(J_, id(i, 1)); push!(V_, A[i] * 2kz[1] / dz[1]); end; K = sparse(I_, J_, V_, nr * m, nr * m)
    b = zeros(nr * m); for i in 1:nr; r[i] < a && (b[id(i, m)] = A[i] * q(r[i])); end; b ./= sum(b); T = cholesky(Symmetric(K)) \ b; jf = argmin(abs.((ze[1:m] .+ ze[2:end]) ./ 2 .- (t_box + t_film / 2))); s = [T[id(i, jf)] for i in 1:nr]; in = findall(<(rc), r); w = A[in] ./ sum(A[in]); μ = sum(w .* s[in])
    C = [cz[j] * A[i] * dz[j] for i in 1:nr for j in 1:m]; F = cholesky(Symmetric(K + Diagonal(C ./ dt))); x = zeros(nr * m); tr = Float64[]; for _ in 1:round(Int, t_end / dt); x = F \ (C ./ dt .* x .+ b); push!(tr, sum(w[k] * x[id(i, jf)] for (k, i) in enumerate(in)) / μ); end
    k63 = something(findfirst(>(1 - exp(-1)), tr), NaN); ks = something(findlast(<(0.995), tr), 0) + 1
    (power = 1 / μ, heater = sum(w[k] * T[id(i, m)] for (k, i) in enumerate(in)) / μ, r = r, s = s ./ μ, spread = (maximum(s[in]) - minimum(s[in])) / μ, rms = sqrt(sum(w .* (s[in] ./ μ .- 1) .^ 2)), tau_us = 1e6dt * k63, settle_us = 1e6dt * ks, trace = tr)
end

"""
Change of the transfer matrix for small relative changes `e(x, y)` of the index inside the cavity, one matrix per function in `es`, to first order: the partner of `bp_sense` for the area.
By reciprocity it is i om^3 times the integral of e u_p u_f, with u_q the field for unit rate at port q. One run per port.
"""
function bk_sense_index(t::BLTable, om, ppw, es; wall, feeds, reads, Tmax = 22.0, shift = (0.37, 0.41), loss = 0.0, rough = nothing, every = 4)
    C = BWCavity(t, 2π / om / ppw; wall, ports = [feeds; reads], shift, rough); G = C.G; n = floor(Int, Tmax / C.dt); N = length(feeds) + length(reads); I_ = findall(vec(G.inside)); xy = [bw_xy(G, i) for i in I_]; U = zeros(ComplexF64, length(I_), N)
    for f in 1:N
        S = BWState(C); X = 0.0im; a = zeros(N); z = view(U, :, f)
        for i in 0:n-1; τ = i * C.dt; a[f] = exp(-((τ - 0.1) / 0.02)^2) * cos(om * (τ - 0.1)); X += cis(-om * τ) * a[f] * exp(-loss * τ / 4)
            i % every == 0 && (w = every * cis(-om * τ) * exp(-loss * τ / 2); u = S.u; Threads.@threads :static for k in eachindex(I_); @inbounds z[k] += w * u[I_[k]]; end); bw_step!(S, C, a); end; z ./= X
    end
    nf = length(feeds); [transpose(U[:, nf+1:end]) * ([e(x, y) for (x, y) in xy] .* U[:, 1:nf]) .* (im * om^3 * G.h^2) for e in es]
end

# ------------------------------------------------------------------ helper data
bk_vec(H) = [real(vec(H)); imag(vec(H))]
"""
Grid for the helper data around the design `H0` (readings x feeds). The columns of `J` are independent changes of the matrix by one standard deviation of each process number, `err` is the power of the
error of a rereading relative to the matrix, taken as equal in all directions. Phases of rows and columns and the total power are left out. `U`: principal directions of the chips, `s`: their standard
deviations, `q`: step of the grid, so wide that the whole key fails with the probability `fail`. Directions with less than `least` bits are not used.
"""
struct BKCode; H0::Matrix{ComplexF64}; U::Matrix{Float64}; s::Vector{Float64}; q::Float64; limit::Float64; bits::Float64; end
function BKCode(H0, J, err; fail = 1e-6, least = 0.1)
    n, m = size(H0); o(k, l) = [(k == 0 || i == k) && (l == 0 || j == l) ? 1.0 : 0.0 for i in 1:n, j in 1:m]; B = svd(hcat([bk_vec(im .* o(k, 0) .* H0) for k in 1:n]..., [bk_vec(im .* o(0, l) .* H0) for l in 1:m]..., bk_vec(H0))).U[:, 1:n+m]
    A = [real(J); imag(J)]; F = svd(A .- B * (B' * A)); v = err * norm(H0)^2 / (2n * m - n - m); q = 2sqrt(2v) * erfcinv(fail / (2n * m - n - m)); b = bk_grid_bits.(q, F.S); k = findall(>(least), b)
    BKCode(H0, F.U[:, k], F.S[k], q, sum(x -> log2(1 + x^2 / v) / 2, F.S), sum(b[k]))
end
"""
Min-entropy of the grid number of a normal value (standard deviation `s`, step `q`) for somebody who knows the offset inside the step: the best guess is the cell nearest to the mean, right with the
probability erf(q / (2 sqrt(2) s)), averaged over the offset.
"""
bk_grid_bits(q, s) = -log2(erf(q / (2sqrt(2) * s)))
bk_coord(C::BKCode, H) = (b = bp_align(C.H0, H); C.U' * bk_vec(b .* (norm(C.H0) / norm(b)) .- C.H0) ./ C.q)
"Change of the matrix of a chip against the design, as `bk_coord` sees it before the projection: phases of rows and columns fitted, power made equal."
bk_change(H0, H) = (b = bp_align(H0, H); bk_vec(b .* (norm(H0) / norm(b)) .- H0))
"""
Min-entropy of the grid of `C` when a part of its model is checked against simulated chips. `Jm`: the columns of the model that are checked, `Jr`: those that are kept (both as in `BKCode`, one
standard deviation each); the columns of `D` are the changes `bk_change` of simulated chips that vary only in what `Jm` describes. Along each direction of the grid the variance of the checked part
is the smaller one of model and chips, so nothing is counted that the model does not have: what the chips show beyond the model follows from the same few numbers and is no new secret.
Returns the bits and `ratio`, the root mean square of the standard deviations of chips over model in the directions where the checked part is the larger one.
"""
function bk_bits_checked(C::BKCode, Jm, Jr, D)
    v(J) = size(J, 2) == 0 ? zeros(size(C.U, 2)) : vec(sum(abs2, C.U' * [real(J); imag(J)]; dims = 2)); m = v(Jm); r = v(Jr); d = vec(mean(abs2, C.U' * D; dims = 2))
    (bits = sum(bk_grid_bits.(C.q, sqrt.(r .+ min.(m, d)))), ratio = sqrt(mean(d[k] / m[k] for k in eachindex(m) if m[k] > r[k])))
end
"Enrolment: secret whole numbers `n` (to be hashed) and public offsets `w` within half a step."
bk_enrol(C::BKCode, H) = (x = bk_coord(C, H); n = round.(Int, x); (n = n, w = x .- n))
"Reading with the public offsets: the numbers and the misfit, mean square distance to the grid in units of the step (1/12 for a wrong chip or wavelength)."
bk_read(C::BKCode, w, H) = (x = bk_coord(C, H) .- w; n = round.(Int, x); (n = n, misfit = mean(abs2, x .- n)))

# ------------------------------------------------------------------ digital loop
"State of the lock loop: integrator (Q8 of the tuning code), counter of good samples, locked."
mutable struct BKLoop; acc::Int; good::Int; locked::Bool; end
BKLoop(code) = BKLoop(code << 8, 0, false)
"""
One step of the lock loop, integers only, the model of billiard_pic/rtl/bk_lock.v. `d`, `t`: codes of the drop and the through diode (12 bits, not negative). Error e = d - t + `trim`
scaled by the sum: e and the threshold are compared as e * 256 against window * sum. Integral control with the gain 2^-`shift`; the sum below `pmin` means no light: hold.
`n`: good samples needed. Returns the tuning code (16 bits).
"""
function bk_loop_step(s::BKLoop, d::Int, t::Int; trim::Int = 0, shift::Int = 4, window::Int = 26, pmin::Int = 64, n::Int = 64)
    sum_ = d + t; e = d - t + trim; if sum_ < pmin; s.good = 0; s.locked = false; return s.acc >> 8; end
    s.acc = clamp(s.acc + ((e << 8) >> shift), 0, (1 << 24) - 1); in = abs(e) * 256 <= window * sum_
    s.good = in ? min(s.good + 1, n) : 0; s.locked = s.good == n; s.acc >> 8
end
