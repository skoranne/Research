# Optical matrix unit for ternary weights (add-on, not part of the MetaFD module; plain functions `ot_*`, struct OTUnit).
# The row sum y_i = sum_j w_ij x_j of the ternary LLM engine (~/GITHUB/bsc_julia/examples/llm/ternary), w in {-1, 0, 1}, x a signed integer of `bits` bits.
#
# One cell = one row. Light whose power is |x_j| enters a balanced Mach-Zehnder switch (two 3 dB couplers, one electro-optic arm pair, bias at
# quadrature) driven to one of THREE levels; two photodiodes at its outputs subtract; an integrator collects K time slots; one reading per window.
#   w = +1: more light on the plus diode, -1: on the minus diode, 0: half on each, which the subtraction makes zero.
# No local oscillator and no optical phase between inputs: only the bias of the cell matters. A drive smaller than full swing gives the signal
# s = sin(pi V0 len / VpiL) instead of 1. The sign of x: `:fold` = in the weight (w sign(x) drives the cell, one session per cell); `:pair` = two
# wavelengths per session, one for x > 0 and one for x < 0, whose diode pairs are wired with opposite polarity. Then the cell carries the weight alone and
# B sessions (2B wavelengths) share its drive. `chop`: every second window is read with inverted weights and subtracted, which removes offsets.
#
# Units: charges in electrons, x in units of full scale, energies pJ, lengths of electrodes cm, volts, ns.
using Random, Printf, Statistics, LinearAlgebra

const OT_HV = 6.62607015e-34 * 299_792_458 / 1.55e-6     # J per photon at 1.55 um
const OT_PNZ = 0.68992                                   # share of nonzero weights: absmean quantisation of Gaussian weights, P(|W| > 0.5 mean|W|)

Base.@kwdef struct OTUnit
    bits::Int = 5            # activation, sign included
    K::Int = 64              # slots per window
    B::Int = 4               # sessions that share one weight modulator (:pair)
    scheme::Symbol = :pair
    n0::Float64 = 1.0e4      # electrons per slot on the two diodes together at |x| = 1
    V0::Float64 = 0.9        # weight drive: -V0, 0, +V0
    len::Float64 = 0.5       # electrode of the weight cell
    vpil::Float64 = 2.237    # V cm push-pull, thin-film lithium niobate, g = 5 um (branch studio, results/skywater_tfln/eo.txt, re-solve)
    Cl::Float64 = 1.274      # pF/cm of that electrode (same branch, rf.txt)
    Cw::Float64 = 0.15       # pF of wire and pad (assumed)
    R::Float64 = 50.0        # ohm, driver
    T::Float64 = 1.0         # ns per slot
    adc::Int = 7             # bits of the reading, sign included
    rx::Float64 = 750.0      # electrons rms per reading  | integrator of ~/GITHUB/Research/epic_ocs/eic (SKY130, transistor-level simulation,
    rx_pJ::Float64 = 1.554   # pJ per reading             | epic_ocs/out/fdtd/integrator.txt)
    q0::Float64 = 497306.0   # electrons, saturation tanh(q / q0)
    off::Float64 = 22370.0   # electrons rms, offset of an integrator
    bias::Float64 = 0.02     # rad rms, error of the bias of a cell
    gain::Float64 = 0.01     # rms, error of the calibrated gain of a row
    imb::Float64 = 0.02      # rms, power mismatch of the two wavelengths of a session at a cell (:pair)
    kappa::Tuple{Float64,Float64} = (0.5, 0.5)   # power coupling of the two couplers
    xt::Float64 = 10^-2.5    # power crosstalk of the demultiplexer from each of two neighbours (-25 dB)
    chop::Bool = true
    noise::Bool = true
end

ot_phase(u::OTUnit) = π * u.V0 * u.len / u.vpil
ot_tau(u::OTUnit) = u.R * (u.Cl * u.len + u.Cw) * 1e-3                                   # ns
"Share of a slot in which the weight of the slot before still acts: the time constant over the slot."
ot_isi(u::OTUnit) = min(1.0, ot_tau(u) / u.T)

"""ot_cell(w, d; phi0, kappa) -> difference of the two outputs over their sum, for weight w (any real, -1 ... 1), bias error d (rad), drive phase phi0 and
couplers kappa = (k1, k2). With 3 dB couplers it is sin(phi0 w + d)."""
function ot_cell(w, d = 0.0; phi0, kappa = (0.5, 0.5))
    k1, k2 = kappa; th = π / 2 - phi0 * w - d
    cross = k1 * (1 - k2) + k2 * (1 - k1) + 2sqrt(k1 * (1 - k1) * k2 * (1 - k2)) * cos(th)
    2cross - 1
end

ot_quant(x::Integer, bits) = bits >= 8 ? Int(x) : (s = 1 << (8 - bits); m = (1 << (bits - 1)) - 1; clamp(fld(2x + s, 2s), -m, m) * s)
"Digital row sum with activations of `bits` bits (int8 in, exact sums): the electronic unit that the optical one competes with."
ot_digital(T, x, bits) = T * ot_quant.(x, bits)

"The fixed errors of a unit of `rows` cells, drawn once: bias, gain, wavelength mismatch, integrator offset."
struct OTDie; d::Vector{Float64}; g::Vector{Float64}; m::Vector{Float64}; o::Vector{Float64}; end
ot_die(u::OTUnit, rows; rng) = OTDie(u.bias .* randn(rng, rows), u.gain .* randn(rng, rows), u.imb .* randn(rng, rows), u.off .* randn(rng, rows))

"Windows of a row of N columns: at most K slots each and an EVEN number of them, because offsets cancel in pairs (`chop`)."
ot_windows(N, K; chop = true) = (n = chop ? 2cld(N, 2K) : cld(N, K); [((i-1)*N÷n+1):(i*N÷n) for i in 1:n])

"A ternary matrix loaded into the unit: its windows as floating-point blocks (weights, and the weight of the slot before)."
struct OTTile; w::Vector{UnitRange{Int}}; W::Vector{Matrix{Float64}}; Wp::Vector{Matrix{Float64}}; end
function OTTile(T::AbstractMatrix, u::OTUnit)
    w = ot_windows(size(T, 2), u.K; chop = u.chop); W = [Float64.(T[:, c]) for c in w]; OTTile(w, W, [hcat(zeros(size(T, 1)), m[:, 1:end-1]) for m in W])
end

"""ot_matvec(T, x, u; rng, die) -> row sums (Float64, in units of the int8 activations x) as the optical unit reads them.
T: rows x columns in {-1, 0, 1}, or an OTTile; x: integers in -127 ... 127, quantised to u.bits first."""
ot_matvec(T::AbstractMatrix, x, u::OTUnit; rng, die = ot_die(u, size(T, 1); rng)) = ot_matvec(OTTile(T, u), x, u; rng, die)
function ot_matvec(M::OTTile, x::AbstractVector{<:Integer}, u::OTUnit; rng, die = ot_die(u, size(M.W[1], 1); rng))
    rows = size(M.W[1], 1); full = 128.0; q = ot_quant.(x, u.bits) ./ full; y = zeros(rows)
    p0 = ot_phase(u); s = ot_cell(1.0; phi0 = p0); r = ot_isi(u)
    st(w) = [ot_cell(w, d; phi0 = p0, kappa = u.kappa) for d in die.d]
    z = st(0); g = (st(1) .- st(-1)) ./ 2; h = (st(1) .+ st(-1)) ./ 2 .- z                                  # t(w) = z + g w + h w^2 at the three levels
    l = 2^(u.adc - 1) - 1
    for (k, c) in enumerate(M.w)
        sg = u.chop && iseven(k) ? -1.0 : 1.0; W = M.W[k]; Wp = M.Wp[k]; xc = q[c]; a = abs.(xc)
        lin = W * xc
        # h W^2 a: the curvature of the sine under a bias error; W^2 = |W|, taken at its mean over the columns (it cancels between windows like z)
        el = if u.scheme == :fold
            pw = zero(xc); pw[2:end] .= a[2:end] .* sign.(xc[1:end-1])                                      # the slot before had its own sign folded in
            (z .+ h .* OT_PNZ) .* sum(a) .+ sg .* g .* ((1 - r) .* lin .+ r .* (Wp * pw))
        elseif u.scheme == :pair
            nb = shuffle(rng, xc) .* rand(rng, (-1, 1), length(xc)) .+ shuffle(rng, xc) .* rand(rng, (-1, 1), length(xc))    # the neighbours: other sessions
            (z .+ h .* OT_PNZ) .* (sum(xc) .+ die.m ./ 2 .* sum(a)) .+ sg .* g .* (W * ((1 - r) .* xc .+ u.xt .* nb) .+ (1 - r) .* die.m ./ 2 .* (W * a) .+ r .* (Wp * xc))
        else
            throw(ArgumentError("scheme must be :fold or :pair"))
        end
        el .*= u.n0
        u.noise && (el .+= randn(rng, rows) .* sqrt(u.n0 * sum(a) + u.rx^2))
        # gain of the reading from the energy of x (known to the engine), in steps of two; 4 standard deviations of the sum fit, offset and bias on top
        fs = 2.0^ceil(log2(4u.n0 * s * sqrt(OT_PNZ * sum(abs2, xc)) + 2u.off + 2u.n0 * u.bias * (u.scheme == :fold ? sum(a) : abs(sum(xc))) + 1.0))
        v = u.q0 .* tanh.((el .+ die.o) ./ u.q0); v = clamp.(round.(v ./ fs .* l), -l, l) ./ l .* fs
        y .+= sg .* v
    end
    y .* (1 .+ die.g) .* (full / (u.n0 * s * (1 - r)))
end

# ---------------------------------------------------------------- error budget
"Activations of a Gaussian vector quantised by its largest value, `peak` standard deviations: mean |x| and rms of x over full scale."
ot_stats(peak = 3.2) = (abs = sqrt(2 / π) / peak, rms = 1 / peak)

"""ot_error(u, st; N) -> NamedTuple of relative rms errors of a row sum (error over the standard deviation of the exact sum), by cause, and their total.
Offsets repeat in every window: without u.chop they add up over the N columns of a row, with it they cancel in pairs of windows."""
function ot_error(u::OTUnit, st = ot_stats(); N = 896)
    Kw = length(ot_windows(N, u.K; chop = u.chop)[1]); s = sin(ot_phase(u)); S = u.n0 * s * sqrt(Kw * OT_PNZ) * st.rms; r = ot_isi(u); l = 2^(u.adc - 1) - 1
    fs = 4S + 2u.off + 2u.n0 * u.bias * (u.scheme == :fold ? Kw * st.abs : sqrt(Kw) * st.rms) + 1; fs = 2.0^ceil(log2(fs))
    quant = u.bits >= 8 ? 0.0 : 2.0^(1 - u.bits) / sqrt(12) / st.rms
    e = (quant = quant, shot = u.noise ? sqrt(u.n0 * Kw * st.abs) / S : 0.0, receiver = u.noise ? u.rx / S : 0.0, reading = fs / l / sqrt(12) / S,
         bias = u.scheme == :fold ? u.bias * u.n0 * sqrt(Kw * (st.rms^2 - st.abs^2)) / S : u.bias * u.n0 * sqrt(Kw) * st.rms / S,
         offset = u.chop ? 0.0 : u.off * sqrt(N / Kw) / S, gain = u.gain, mismatch = u.scheme == :pair ? u.imb / 2 : 0.0,
         settling = r / (1 - r), crosstalk = u.scheme == :pair ? sqrt(2) * u.xt : 0.0)
    (; e..., total = sqrt(sum(abs2, values(e))))
end
"Relative rms error by Monte Carlo: Gaussian activations, absmean ternary weights, N columns, against the exact sum with the int8 activations."
function ot_error_mc(u::OTUnit; N = 896, rows = 256, tokens = 8, peak = 3.2, seed = 1)
    rng = Xoshiro(seed); G = randn(rng, rows, N); m = mean(abs, G); T = Int8.(clamp.(round.(G ./ m), -1, 1)); die = ot_die(u, rows; rng); M = OTTile(T, u); a = 0.0; b = 0.0
    for _ in 1:tokens
        x = clamp.(round.(Int, randn(rng, N) .* 128 ./ peak), -127, 127); y0 = T * x; y = ot_matvec(M, x, u; rng, die); a += sum(abs2, y .- y0); b += sum(abs2, y0)
    end
    sqrt(a / b)
end

const OT_TARGETS = (0.06, 0.07, 0.08, 0.1, 0.12, 0.15, 0.2)     # errors for which units are designed and run through the language model

# ---------------------------------------------------------------- energy per product
"Loss from the laser to the photodiodes (dB) without the 1 : F division, which is counted in the light each cell needs. All assumed except the cell (FDTD)."
const OT_LOSS = (laser_to_chip = 0.5, activation_modulator = 0.5, multiplexer = 1.0, wiring = 0.5, cell = 0.2, demultiplexer = 1.0)
const OT_SPLIT = 0.1                                      # dB lost beyond the division, per stage of the 1 : F splitter tree
Base.@kwdef struct OTCost
    loss_dB::Float64 = sum(values(OT_LOSS)); wpe::Float64 = 0.1; qe::Float64 = 0.9     # wall-plug efficiency of the laser, quantum efficiency of the diode
    fom::Float64 = 0.02      # pJ per level of a converter (assumed, 20 fJ)
    duty::Float64 = 0.327    # share of the time in which a slot of the engine carries a product (the laser stays on): 64 of 100 ns, 12,229 of 19,681
                             # clocks, 494 of 601 million lane slots (bsc_julia examples/llm/ternary/REPORT.md, P = 64, K = 12)
    F::Int = 256             # rows that share an activation modulator
    drv::Float64 = 1.3       # driver and pre-driver over the load
    ser_pJ::Float64 = 0.1312 # latch of one 2-bit weight, SKY130, one clock (bsc_julia lane_power.jl); per weight, shared by the sessions
    acc_pJ::Float64 = 1.0    # digital: polarity, accumulation of one reading (assumed)
    Vx::Float64 = 3.3        # swing of the activation modulator
end
"ot_energy(u, c) -> pJ per product of one session, by part, and the total. Not counted: bias and temperature control, clock, memory."
function ot_energy(u::OTUnit, c::OTCost = OTCost(); N = 896)
    Kw = N / length(ot_windows(N, u.K; chop = u.chop))
    nl = u.scheme == :pair ? 2 : 1; B = u.scheme == :pair ? u.B : 1
    laser = nl * u.n0 * OT_HV * 1e12 / c.qe * 10^((c.loss_dB + OT_SPLIT * log2(c.F)) / 10) / c.wpe / c.duty                                  # full power whatever x is
    weight = c.drv * (u.Cl * u.len + u.Cw) * OT_PNZ * u.V0^2 / B                                            # C dV^2 / 2 per change, E[dV^2] = 2 P(w != 0) V0^2
    lx = u.vpil / c.Vx; act = nl * (c.drv * (u.Cl * lx + u.Cw) * c.Vx^2 / 6 + 2.0^(u.bits - 1) * c.fom) / c.F
    e = (laser = laser, weight = weight, latch = c.ser_pJ / B, activation = act, reading = (2.0^u.adc * c.fom + u.rx_pJ) / Kw, digital = c.acc_pJ / Kw)
    (; e..., total = sum(values(e)))
end

"""ot_best(target; scheme, B, st, cost, base) -> (unit, energy, error): the cheapest unit whose error is at most `target`; searched over drive voltage, electrode
length, light, bits of the activation and of the reading, window. `nothing` if none reaches it."""
function ot_best(target; scheme = :pair, B = 4, st = ot_stats(), cost = OTCost(), base = OTUnit(), N = 896, Ks = (64,), V0s = (0.6, 0.9, 1.2, 1.65), lens = (0.2, 0.3, 0.5, 0.7, 1.0))
    best = nothing; be = Inf
    for K in Ks, V0 in V0s, len in lens, bits in 3:8, adc in 5:10
        V0 * len <= base.vpil / 2 || continue
        mk(n0) = OTUnit(; (f => getfield(base, f) for f in fieldnames(OTUnit))..., scheme, B, K, V0, len, bits, adc, n0)
        for n0 in 10 .^ (2.5:0.1:5.0)
            n0 * K * st.abs <= 0.5 * base.q0 || continue
            u = mk(n0); ot_error(u, st; N).total <= target || continue
            E = ot_energy(u, cost; N).total; E < be && (be = E; best = u); break
        end
    end
    best === nothing ? nothing : (unit = best, energy = ot_energy(best, cost; N), error = ot_error(best, st; N))
end
