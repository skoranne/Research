# Several cavities on one billiard chip, read one after another by one laser and one set of receivers (add-on; include billiard_lock.jl and the files it names first).
#
# All cavities stay lit and their readings meet in couplers. While a cavity is read, only the phases of its six feeds change; the light of the others is a constant.
#
#   bk_patterns                 seven settings of six phase shifters: total heater power constant, constant light drops out, all six columns of the matrix follow
#   bk_fit, bk_place            phases of rows and columns fitted from any starting point (guides on a chip have random phases); coordinates on the grid
#   bk_cal                      error of a phase shifter from three readings: off, half a turn, a full turn
#   bk_warming                  silicon around the oven against radius and time, phase of the guides that is still to come
#   bk_quad_bits                key bits of several cavities if the errors of the shape are the same in all of them
#   bk_burst, BKFlaws           a reading of one cavity among the others with the known flaws of the chip (floating point; the bits are in billiard_pic/rtl/bk_engine.v)
#   bk_leaks, bk_crosstalk      light that changes guides at the crossings of the layout, with phases that drift
#   bk_roms                     tables of the control chip as integers
using LinearAlgebra, SparseArrays, Statistics, Random

"""
Settings of the six phase shifters, in units of a seventh of a turn, one row per setting: setting p = 1 to 6 gives shifter j the phase 2 pi p j / 7, setting 0 gives all of them half a turn. Since 7 is
prime, each of the settings 1 to 6 is a permutation of the same six phases, and half a turn is their mean: the heaters draw the same total power in all seven. `W`: weights such that sum_p y_p W[p, j]
is column j of the matrix, whatever constant is added to all y.
"""
function bk_patterns()
    s = [p == 0 ? 3.5 : mod(p * j, 7) / 1 for p in 0:6, j in 1:6]; w = cispi(2 / 7); (steps = s, X = cispi.(2 .* s ./ 7), W = [p == 0 ? -1.4 + 0im : w^(-p * j) + 0.4 for p in 0:6, j in 1:6] ./ 7)
end

"""
Phases of rows and columns that bring `H` close to the design `H0`. First the leading singular vector of the element-wise ratio H / H0, which does not depend on where the phases start once it has converged (`n1` rounds; with 8 rounds a few chips still end in either of two solutions); then `n2` sweeps that
maximise the overlap, each step taken 1.5 times. `bp_align` alone, from random phases, ends in a wrong maximum in about one case in ten. Returns the turned matrix.
"""
function bk_fit(H0, H; n1 = 24, n2 = 16)
    u(z) = z ./ abs.(z); M = H ./ H0; v = ones(ComplexF64, size(H, 2)); for _ in 1:n1; a = conj.(M * v); a ./= maximum(abs, a); v = conj.(transpose(M) * a); v ./= maximum(abs, v); end
    M = conj.(H0) .* H; b = angle.(v); a = zeros(size(H, 1)); w(x) = rem2pi(x, RoundNearest)
    for k in 1:n2; a .-= (k == 1 ? 1.0 : 1.5) .* w.(angle.(M * cis.(b)) .+ a); b .-= 1.5 .* w.(angle.(transpose(M) * cis.(a)) .+ b); end; cis.(a) .* H .* transpose(cis.(b))
end
"Coordinates of a matrix on the grid of the code `C`, in steps, with the fit that stands random phases."
bk_place(C::BKCode, H; o...) = C.U' * bk_vec(bk_fit(C.H0, H; o...)) .* (norm(C.H0) / norm(H) / C.q)

"Relative error of one phase shifter from the readings (vectors) at zero, half a turn and a full turn, everything else constant."
bk_cal(y0, y1, y2) = imag(dot(y0 .- y1, y2 .- y0)) / (π * sum(abs2, y0 .- y1))

"""
Rise at film level around the oven that holds the mean over the cavity 1 K above its surroundings, against radius `r` and time: the axisymmetric model of `bk_oven`, wider. `rise(t)`: profile after t seconds
(steps of `dt`), `final`: after long times. `phase(t)`: phase (rad) that a guide which runs radially in and out still has to gain, for 1 K, with the index change `dndT`.
"""
function bk_warming(; a = 45.0, rc = 31.0, t_box = 2.0, t_film = 0.5, t_clad = 1.0, t_si = 300.0, k_ox = 1.38, k_si = 148.0, c_ox = 1.64e6, c_si = 1.63e6, h = 0.5, Rmax = 3000.0, dt = 1e-5, t_end = 3e-3, dndT = 2.44e-5, lam = BP.lam)
    grow(x, e, d, g, m) = (while x[end] < e; d = min(d * g, m); push!(x, x[end] + d); end; x); re = grow(collect(0.0:1.0:a + 20), Rmax, 1.0, 1.12, 60.0); nz = round(Int, (t_box + t_film + t_clad) / h)
    zs = grow([0.0], t_si, h, 1.25, 20.0); ze = [-reverse(zs)[1:end-1]; collect(0:nz) .* h]; nr = length(re) - 1; m = length(ze) - 1; kz = [ze[j+1] <= 1e-9 ? k_si : k_ox for j in 1:m]; cz = [ze[j+1] <= 1e-9 ? c_si : c_ox for j in 1:m]
    u = 1e-6; dz = diff(ze) .* u; dr = diff(re) .* u; A = π .* (re[2:end] .^ 2 .- re[1:end-1] .^ 2) .* u^2; r = (re[2:end] .+ re[1:end-1]) ./ 2; id(i, j) = (i - 1) * m + j; I_ = Int[]; J_ = Int[]; V_ = Float64[]
    add(p, w, g) = (append!(I_, (p, w, p, w)); append!(J_, (p, w, w, p)); append!(V_, (g, g, -g, -g)))
    for i in 1:nr, j in 1:m; j < m && add(id(i, j), id(i, j + 1), A[i] / (dz[j] / 2kz[j] + dz[j+1] / 2kz[j+1])); i < nr && add(id(i, j), id(i + 1, j), 2π * re[i+1] * u * dz[j] * kz[j] / ((dr[i] + dr[i+1]) / 2)); end
    for i in 1:nr; push!(I_, id(i, 1)); push!(J_, id(i, 1)); push!(V_, A[i] * 2kz[1] / dz[1]); end; K = sparse(I_, J_, V_, nr * m, nr * m)
    b = zeros(nr * m); for i in 1:nr; r[i] < a && (b[id(i, m)] = A[i]); end; b ./= sum(b); jf = argmin(abs.((ze[1:m] .+ ze[2:end]) ./ 2 .- (t_box + t_film / 2))); at(x) = [x[id(i, jf)] for i in 1:nr]; s = at(cholesky(Symmetric(K)) \ b)
    in = findall(<(rc), r); μ = sum(A[in] .* s[in]) / sum(A[in]); C = [cz[j] * A[i] * dz[j] for i in 1:nr for j in 1:m]; F = cholesky(Symmetric(K + Diagonal(C ./ dt))); x = zeros(nr * m); T = Vector{Float64}[]
    for _ in 1:round(Int, t_end / dt); x = F \ (C ./ dt .* x .+ b); push!(T, at(x) ./ μ); end; s ./= μ; out = findall(>(a), r); L = diff(re); φ(y) = 2π / lam * dndT * 2 * sum(y[out] .* L[out])
    (r = r, final = s, rise = t -> T[clamp(round(Int, t / dt), 1, length(T))], phase = t -> φ(s) - φ(T[clamp(round(Int, t / dt), 1, length(T))]), power = 1 / μ)
end

"Grid bits of `n` cavities: with independent errors, and if the shape (columns `Js`) is the same in all and only the roughness (columns `Jr`) differs, so that the shape counts once."
bk_quad_bits(H0, Js, Jr, err, n; chips = nothing) = (a = BKCode(H0, [Js Jr], err); b = BKCode(H0, Jr, err); x = chips === nothing ? a.bits : bk_bits_checked(a, Js, Jr, chips).bits; (independent = n * x, common = x + (n - 1) * b.bits, one = x, rough = b.bits))

"""
Flaws of a chip that a reading meets. `heater`: relative errors of the six phase shifters; `row`: relative gains of the ten receivers; `out`, `in`: phases of the guides behind and before the cavity;
`rest`: field of the other cavities on the receivers; `noise`: rms of one sum of frames per quadrature, relative to the rms of an element of the matrix; `wander`: rms phase between two settings (rad).
"""
Base.@kwdef struct BKFlaws; heater = zeros(6); row = zeros(10); out = zeros(10); in = zeros(6); rest = zeros(ComplexF64, 10); noise = 0.0; wander = 0.0; end
"The matrix `H` as the chip finds it from seven settings. `cal`: the shifters are first measured and corrected with a full turn, as the control chip does."
function bk_burst(H, f::BKFlaws; rng = Random.default_rng(), cal = true)
    P = bk_patterns(); H = cis.(f.out) .* H .* transpose(cis.(f.in)); s = f.noise * norm(H) / sqrt(length(H)); unit = ones(6)
    look(turns) = (y = (1 .+ f.row) .* (H * cispi.(2 .* turns .* unit .* (1 .+ f.heater)) .+ f.rest); y = y .* cis(f.wander * randn(rng)); y .+ s .* complex.(randn(rng, length(y)), randn(rng, length(y))))
    if cal; for j in 1:6; t(x) = [k == j ? x : 0.0 for k in 1:6]; unit[j] -= bk_cal(look(t(0.0)), look(t(0.5)), look(t(1.0))); end; end
    reduce(hcat, [look(P.steps[p, :] ./ 7) for p in 1:7]) * P.W
end

"""
Light that changes guides at the crossings while cavity `c` is read. `cross`: pairs of guide names from the layout (c1.F2 feed, c1.R4b reading, m12.3 and m.3 behind the first and second coupler), `rows` and
`feeds`: names in the order of the matrix. Returns (from a feed?, from, to, power) with the power relative to one crossing; a coupler passed before the leak halves the light, one that is avoided doubles it.
Leaks into guides of cavities that do not carry light of `c`'s feeds, and from readings back into feeds (that light leaves the cavity), are left out.
"""
function bk_leaks(cross, rows, feeds, c)
    function what(n)
        m = match(r"^c(\d)\.(\w+)$", n); m === nothing || return m[2] in feeds ? (true, [parse(Int, m[1])], findfirst(==(m[2]), feeds), 0) : (false, [parse(Int, m[1])], findfirst(==(m[2]), rows), 0)
        m = match(r"^m(\d)(\d)\.(\d+)$", n); m === nothing || return (false, parse.(Int, [m[1], m[2]]), parse(Int, m[3]), 1); m = match(r"^m\.(\d+)$", n); m === nothing ? error("unknown guide $n at a crossing") : (false, 1:4, parse(Int, m[1]), 2)
    end
    L = NamedTuple{(:feed, :from, :to, :power), Tuple{Bool, Int, Int, Float64}}[]
    for x in cross, (n, m) in ((x[1], x[2]), (x[2], x[1])); a = what(n); b = what(m); c in a[2] && !b[1] && push!(L, (feed = a[1], from = a[3], to = b[3], power = 2.0^(b[4] - a[4]))); end
    L
end
"""
`H` with the light of the leaks `L`, each with a random phase: guides of different length drift against each other by several waves between the temperatures. `side`: power into the other guide at a crossing,
`share`: mean power of an element of the matrix, by which light straight from a feed is stronger than a reading.
"""
function bk_crosstalk(H, L, side, share; rng = Random.default_rng())
    K = copy(H); r = sqrt(sum(abs2, H) / length(H) / share)
    for l in L; z = sqrt(side * l.power) * cispi(2rand(rng)); l.feed ? (K[l.to, l.from] += r * z) : (K[l.to, :] .+= z .* H[l.from, :]); end
    K
end

"""
Tables of the control chip as integers: `h0` conjugate design matrix, `ratio` 1 / H0 (both 16 bits, scaled to the largest component, readings run fastest), `u` directions of the code (12 bits), `w` weights of
the settings (12 bits, 1.0 = 1024 before the common factor 1/7), `cq` constant of the step: the coordinate in 1/256 steps is cq * dot / (2^cs * norm) for a matrix and a `u` in integer units.
"""
function bk_roms(C::BKCode)
    q(x, b) = round.(Int, x .* (2^(b - 1) - 1) ./ maximum(abs, x)); c(z, b) = (y = q([real(vec(z)); imag(vec(z))], b); n = length(z); [(y[i], y[n+i]) for i in 1:n]); um = maximum(abs, C.U); g = 256 * norm(C.H0) / C.q * um / 2047; cs = 14 - ceil(Int, log2(g))
    (h0 = c(conj.(C.H0), 16), ratio = c(1 ./ C.H0, 16), u = round.(Int, C.U .* 2047 ./ um), w = [(round(Int, 7168real(z)), round(Int, 7168imag(z))) for z in bk_patterns().W], cq = round(Int, g * 2.0^cs), cs = cs)
end
"""
What a host learns from the misfit if it may try helper data of its choice (the chip before the lock-down). `X[:, j]` are the coordinates of one cavity, in steps, at laser position `j`; the chip answers
a set of offsets with the position of the smallest misfit and that misfit in 2^-16, as SCAN_MON does, with an error `noise` of each coordinate. The host starts from random offsets, changes one offset at a
time by an eighth of a step up and down, and takes the difference of the two misfits as the slope. Returns the offsets found for each position that came out best at some start, and the number of
requests. Offsets are in 1/256 of a step, as in the helper data.
"""
function bk_oracle(X; noise = 0.01, rng = Random.default_rng(), limit = 20000, d = 0.125)
    K, P = size(X); m1(v) = v .- round.(v); q8(w) = round.(Int, 256 .* w) ./ 256; n = 0; est = Dict{Int, Vector{Float64}}()
    chip(w) = (n += 1; m = [mean(abs2, m1(X[:, j] .+ noise .* randn(rng, K) .- w)) for j in 1:P]; j = argmin(m); (j, min(65535, round(Int, 65536m[j]))))
    slope(w, j) = (r = zeros(K); for k in 1:K; a = copy(w); a[k] += d; b = copy(w); b[k] -= d; (ja, p) = chip(a); (jb, q) = chip(b); (j == 0 || (ja == j && jb == j)) || return nothing; r[k] = (q - p) / 65536 * K / 4d; end; r)
    while length(est) < P && n < limit; w = q8(rand(rng, K) .- 0.5); j = chip(w)[1]; haskey(est, j) && continue; r = slope(w, j); r === nothing || (est[j] = w .+ r); end
    for j in collect(keys(est)); w = q8(est[j]); for _ in 1:2; w = q8(w .+ slope(w, 0)); end; est[j] = w; end
    (offsets = est, requests = n, error = isempty(est) ? NaN : sqrt(mean(mean(abs2, m1(w .- X[:, j])) for (j, w) in est)))
end
"Largest misfit that the control chip accepts whatever the register SCAN.MAX says, in 2^-16 of a grid step squared: 0.05. A fitting chip stays below 0.02, another chip gives 0.06 or more, a reading without light the largest value."
const BK_MISFIT_MAX = 3277
"Writes the tables of `bk_roms` as rom/*.hex and the constants as bk_params.vh into the folder `dir` of the Verilog."
function bk_write_roms(dir, C::BKCode)
    R = bk_roms(C); h(v, d) = string(mod(v, 16^d); base = 16, pad = d); mkpath(joinpath(dir, "rom")); put(n, L) = write(joinpath(dir, "rom", n), join(L, "\n") * "\n"); K = size(R.u, 2)
    put("h0.hex", [h(a, 4) * h(b, 4) for (a, b) in R.h0]); put("ratio.hex", [h(a, 4) * h(b, 4) for (a, b) in R.ratio]); put("u.hex", [h(R.u[m, l], 3) * h(R.u[m+60, l], 3) for l in 1:K for m in 1:60])
    write(joinpath(dir, "bk_params.vh"), "// Written by julia/MetaFD/scripts/98_billiard_pic.jl roms; do not edit. Numbers per cavity, scale of the coordinates, 65536 / numbers, fixed limit of the misfit.\n`define BK_K $K\n`define BK_CQ $(R.cq)\n`define BK_CS $(R.cs)\n`define BK_RK $(round(Int, 65536 / K))\n`define BK_MISFIT_MAX $BK_MISFIT_MAX\n"); R
end
