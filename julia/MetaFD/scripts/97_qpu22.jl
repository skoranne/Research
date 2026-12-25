# 2 x 2 photonic processor: four dual-rail qubits on one chip, quantum gates from FDTD of the whole chip (src/{qpu22,chip2d,chi2pairs}.jl).
#
#   julia -t auto --project=. scripts/97_qpu22.jl SECTION [gpu]
#     couplers gpu       power that crosses against coupler length, and the phase section
#     chip PROGRAM gpu   the whole chip for one program: gates | cnot | cluster | grover   -> results/qpu22/chip_PROGRAM.json (complex amplitudes between all guides)
#     pairs              pair generation in a chi2 guide, 1D nonlinear FDTD
#     photons            gates, states, algorithm, error sources from the chip files  -> photons.txt
#     figure             figures from the files
# GPU host: flock /tmp/metafd_gpu.lock ./scripts/guard.sh 25 julia -t 8 --project=. scripts/97_qpu22.jl chip cnot gpu
ENV["GKSwstype"] = "100"
using MetaFD, Printf, LinearAlgebra, Random
import KernelAbstractions as KA
const RES = joinpath(@__DIR__, "..", "results", "qpu22"); mkpath(RES)
for f in ("fdtd2d_te", "pic2d", "chip2d", "chi2pairs", "pgocs", "ocs_cad", "qpu22"); include(joinpath(@__DIR__, "..", "src", f * ".jl")); end
using .QPU22
const GPU = "gpu" in ARGS; GPU && @eval using CUDA
backend() = GPU ? Base.invokelatest(() -> CUDA.CUDABackend()) : KA.CPU()
report(body, name) = open(joinpath(RES, name * ".txt"), "w") do io; body((a...) -> (println(a...); println(io, a...); flush(io); flush(stdout))); end

# Straight lengths (um) for 1/2 and 2/3 of the power crossing at 1.31 um, from the line asin(sqrt(k)) = 0.07091 Lc + 0.2137 fitted to `couplers`.
const LBS, LLINK = 8.06, 10.46
const SPEC = ChipSpec(; n = 10, columns = [(collect(minmax.(first.(QPU22.RAILS), last.(QPU22.RAILS))), LBS), (collect(minmax.(first.(QPU22.RAILS), last.(QPU22.RAILS))), LBS), (collect(QPU22.LINKS), LLINK),
    (collect(minmax.(first.(QPU22.RAILS), last.(QPU22.RAILS))), LBS), (collect(minmax.(first.(QPU22.RAILS), last.(QPU22.RAILS))), LBS)])
guides(ph) = [(v = zeros(10); for q in 1:4; v[QPU22.RAILS[q][2]] = ph[s, q]; end; v) for s in 1:4]

"Settings (theta, phi, phi', theta') x (A, B, D, C) of the programs, in rad."
function programs()
    keep = [π 0 0 π]'; P = Dict{String,Matrix{Float64}}(); st(v) = collect(compile_state(v)); ms(v) = collect(compile_measurement(v)); X = [1, 1] / sqrt(2)
    P["gates"] = hcat((collect(compile_gate(GATES[g])) for g in ("H", "X", "T", "Y"))...)                               # one gate per qubit A B D C
    P["cnot"] = hcat([π, π, 0, π], [π / 2, 0, 0, π / 2], keep, keep)                                                    # control A, target B; D in |1>, C in |0>
    P["cluster"] = hcat((vcat(st(X), [0, π]) for _ in 1:4)...)
    E, V = graph_box(); p, r, q, s = 1, first(x for x in 2:4 if (1, x) in E || (x, 1) in E), 0, 0; nb(i) = [a == i ? b : a for (a, b) in E if i in (a, b)]
    q = last(nb(1)); r = first(nb(1)); s = only(setdiff(nb(q), 1))                                                       # square p - q - s - r: the oracle on p, q; the answer on r, s
    for a in 0:1, b in 0:1
        u = [X for _ in 1:4]; u[p] = [1, (-1)^a] / sqrt(2); u[q] = [1, (-1)^b] / sqrt(2); P["grover$a$b"] = hcat((vcat(st(X), ms(V[k]' * u[k])) for k in 1:4)...); end
    P, (p = p, q = q, r = r, s = s, E = E)
end
runs_of(name) = begin P, _ = programs()
    name == "grover" ? [(n, r) for n in ("grover00", "grover01", "grover10", "grover11") for r in first.(QPU22.RAILS)] : name == "cluster" ? [(name, r) for r in first.(QPU22.RAILS)] :
    name == "cnot" ? [(name, r) for r in (2, 3, 5, 4, 7, 9)] : [(name, r) for r in 2:9]
end

function couplers_(say)
    none = Vector{Float64}[]; say("directional coupler, gap $(SPEC.gap) um, guides 0.4 um, S-bends $(SPEC.Ls) um; power that crosses at 1.29, 1.31, 1.33 um")
    for (h, Lc) in ((0.032, 1.0), (0.032, 4.0), (0.032, 7.0), (0.032, LBS), (0.032, LLINK), (0.02, LBS), (0.02, LLINK))
        s = ChipSpec(; n = 2, columns = [([(1, 2)], Lc)], h, npml = round(Int, 0.768 / h), margin = h == 0.032 ? 1.504 : 1.5); r = chip_run(s, [(1, none), (2, none)]; backend = backend(), lams = [1.29, 1.31, 1.33]); b, x = r.S[1, 1, :], r.S[2, 1, :]
        say(@sprintf("h %.3f um, Lc %5.2f um: crosses %s, sum of both %s, phase between them %s pi, reflected %.1e", h, Lc, round.(abs2.(x) ./ (abs2.(x) + abs2.(b)); digits = 4), round.(abs2.(x) + abs2.(b); digits = 4), round.(angle.(x ./ b) ./ π; digits = 4), r.R[1, 2])); end
    say("coupler, phase section, coupler (Lc = $LBS um): power that stays, wanted sin^2(p/2)")
    for p in (0.0, 1.0, 2.0, 3.0, -2.0); s = ChipSpec(; n = 2, columns = [([(1, 2)], LBS), ([(1, 2)], LBS)]); r = chip_run(s, [(1, [[0.0, p]])]; backend = backend()); say(@sprintf("  p %+.1f rad (index step %+.4f): %.4f, wanted %.4f", p, chip_dn(s, p, 1.31), abs2(r.S[1, 1, 1]), sin(p / 2)^2)); end
end
function chip_(name)
    P, _ = programs(); R = runs_of(name); lams = [1.308, 1.31, 1.312]; t = @elapsed r = chip_run(SPEC, [(g, guides(P[n])) for (n, g) in R]; backend = backend(), lams, settle = 1.15, field = name == "cnot" ? 2 : 0)
    r.field === nothing || (F = r.field; open(io -> write(io, Int32[size(F)...], round.(UInt8, 255 .* F)), joinpath(RES, "field_$name.bin"), "w"))
    d = OCSCAD.obj("program" => name, "wavelengths_um" => lams, "grid" => [r.n...], "steps" => r.steps, "seconds" => round(t; digits = 1), "size_um" => [chip_size(SPEC)...], "field_left" => r.last,
        "runs" => [OCSCAD.obj("settings" => n, "guide" => g, "reflected" => r.R[k, 2], "re" => [real.(r.S[:, k, f]) for f in 1:3], "im" => [imag.(r.S[:, k, f]) for f in 1:3]) for (k, (n, g)) in enumerate(R)])
    write(joinpath(RES, "chip_$name.json"), OCSCAD.json_string(d), "\n"); println(name, " grid ", r.n, " steps ", r.steps, " ", round(t), " s, reflected ", maximum(r.R), ", power out ", round.([sum(abs2, r.S[:, k, 2]) for k in axes(r.S, 2)]; digits = 4))
end
function pairs_(say)
    say("pairs per mode made by the pump, from the idler of a seeded 1D FDTD run, against sinh^2(gL); pump 0.655 um, seed 1.25 um, idler 1.376 um, index 2.2, x = 2 d E(pump)")
    for (x, L) in ((0.002, 20.0), (0.004, 20.0), (0.008, 20.0), (0.004, 40.0)); r = chi2_pairs(; x, L); say(@sprintf("x %.3f (%.1e V/m for d = 25 pm/V), L %2.0f um: %.4e, theory %.4e", x, x / 50e-12, L, r.fdtd, r.theory)); end
end
"Rail matrix measured in the FDTD run for the settings `n` of a program (columns of guides that were not run are zero), at wavelength number f."
function load_chip(name, n; f = 2)
    d = OCSCAD.json_parse(read(joinpath(RES, "chip_$name.json"), String)); S = zeros(ComplexF64, 10, 10)
    for q in d["runs"]; q["settings"] == n || continue; S[:, Int(q["guide"])] = complex.(Float64.(q["re"][f]), Float64.(q["im"][f])); end
    S
end
overlap(a, b) = abs2(dot(a, b)) / (sum(abs2, a) * sum(abs2, b))
bits(m) = join((m >> (4 - q)) & 1 for q in 1:4)
"The marked item (a, b) that a click pattern reports: parities A+B and D+C (the outcomes on the two measured qubits correct the other two)."
answer(m) = (((m >> 3) ⊻ (m >> 2)) & 1, ((m >> 1) ⊻ m) & 1)
grover_success(P, a, b) = sum(P[m+1] for m in 0:15 if answer(m) == (a, b)) / sum(P)
const ALIKE = ones(4, 4); alike(x) = [i == j ? 1.0 : x for i in 1:4, j in 1:4]
const CNOT4 = ComplexF64[1 0 0 0; 0 1 0 0; 0 0 0 1; 0 0 1 0]

function photons_(say)
    P, g = programs(); ix = [8a + 4b + 2 for a in 0:1 for b in 0:1] .+ 1
    say("Everything below: amplitudes between guides from the FDTD run of the whole chip at 1.31 um; photons added exactly (permanents); 'ideal' = lossless couplers of exactly 1/2 and 2/3.")
    say("\n1. one gate on each qubit, all four at once"); S = load_chip("gates", "gates")
    for (q, n) in enumerate(("H", "X", "T", "Y")); r = collect(QPU22.RAILS[q]); say(@sprintf("  qubit %s: %s, fidelity %.5f, photon leaves in its qubit with probability %.4f (ideal 0.3333)", QPU22.QUBITS[q], n, gate_fidelity(S[r, r], GATES[n]), sum(abs2, S[r, r]) / 2)); end
    say("\n2. CNOT, control A, target B (D in |1>, C in |0>)")
    for f in 1:3
        S = load_chip("cnot", "cnot"; f); M = [permanent(S[QPU22.rails(i - 1, 1:4), QPU22.rails(j - 1, 1:4)]) for i in ix, j in ix]; F = gate_fidelity(M, CNOT4)
        say(@sprintf("  %.3f um: process fidelity %.5f, average gate fidelity %.5f, success probability %.5f (ideal 1/81 = %.5f)", (1.308, 1.31, 1.312)[f], F, (4F + 1) / 5, real(tr(M' * M)) / 4, 1 / 81))
        f == 2 || continue; T = abs2.(M) ./ sum(abs2.(M); dims = 1); say("  truth table (columns: in 00 01 10 11; rows: out)"); for i in 1:4; say("    ", join((@sprintf("%.4f", T[i, j]) for j in 1:4), "  ")); end
        psi = M * [1, 0, 1, 0]; say(@sprintf("  control in |0> + |1>, target |0>: overlap with the Bell state %.5f", overlap(ComplexF64[1, 0, 0, 1], psi)))
    end
    say("\n3. four-photon cluster state"); S = load_chip("cluster", "cluster"); v = logical_state(S); t = logical_state(chip_matrix(P["cluster"]))
    say(@sprintf("  fidelity %.5f (above 0.5: all four qubits entangled together), success probability %.5f (ideal %.5f)", overlap(t, v), sum(abs2, v), sum(abs2, t)))
    for x in (0.99, 0.95, 0.9, 0.0); r = density(S, alike(sqrt(x))); say(@sprintf("  photons with two-photon interference visibility %.2f: fidelity %.4f", x, real(t' * r * t) / (real(tr(r)) * sum(abs2, t)))); end
    say("\n4. Grover search over four items with one query, run on the square graph state (one-way: the oracle is the choice of two measurement angles)")
    say("  square $(join((string(QPU22.QUBITS[a], "-", QPU22.QUBITS[b]) for (a, b) in g.E), ", ")); oracle on $(QPU22.QUBITS[g.p]) and $(QPU22.QUBITS[g.q]); answer on $(QPU22.QUBITS[g.r]) and $(QPU22.QUBITS[g.s]). Best classical success with one query: 0.5")
    Gs = [(a, b, load_chip("grover", "grover$a$b")) for a in 0:1 for b in 0:1]
    for (a, b, S) in Gs; W = abs2.(logical_state(S)); say(@sprintf("  marked item %d%d: found with probability %.5f; four photons in place %.5f", a, b, grover_success(W, a, b), sum(W))); end
    say("  average over the four items with imperfect photons:")
    for x in (0.99, 0.95, 0.9, 0.0); say(@sprintf("    interference visibility %.2f: %.4f", x, sum(grover_success(real.(diag(density(S, alike(sqrt(x))))), a, b) for (a, b, S) in Gs) / 4)); end
    say("  and with pair sources (mu pairs per pulse in each source, eta = chance that a photon survives and is detected, detectors that do not count, 80 MHz pulses):")
    for eta in (1.0, 0.5, 0.1), mu in (0.01, 0.03, 0.1); W = [pair_counts(S, mu, eta) for (_, _, S) in Gs]; say(@sprintf("    eta %.1f, mu %.2f: %.4f, %.3g answers per second", eta, mu, sum(grover_success(W[k], Gs[k][1], Gs[k][2]) for k in 1:4) / 4, 80e6 * sum(sum, W) / 4)); end
    say("\n5. nonlinear optics")
    for mu in (0.01, 0.03), L in (1e3, 1e4); x = asinh(sqrt(mu)) * 2 * 2.2 / (sqrt((2π / 1.25) * (2π / 1.37605)) * L); say(@sprintf("  chi2 source, d = 25 pm/V, guide %2.0f mm: mu = %.2f needs a pump field of %.2e V/m", L / 1e3, mu, x / 50e-12)); end
    n2, A, tau, L = 4.5e-18, 0.1e-12, 1e-12, chip_size(SPEC)[2] * 1e-6; E1 = 6.62607e-34 * 2.99792e8 / 1.31e-6; phi = 2 * 2π / 1.31e-6 * n2 * E1 / (tau * A) * L
    say(@sprintf("  chi3 gate without post-selection: one photon (1 ps, 0.1 um^2, n2 = 4.5e-18 m^2/W assumed for silicon) turns the phase of another by %.1e rad over the whole chip; a gate needs pi, %.0e times more", phi, π / phi))
end

function figure_()
    @eval using Plots
    Base.invokelatest(draw)
end
function draw()
    gr(); P, _ = programs(); ink = "#52514e"; blue = "#2a78d6"; io = open(joinpath(RES, "field_cnot.bin")); d = read!(io, zeros(Int32, 2)); F = read!(io, zeros(UInt8, d...)) ./ 255; close(io); h = 4SPEC.h
    y0 = chip_starts(SPEC); fr = (; titlefontsize = 9, guidefontsize = 8, tickfontsize = 7, foreground_color_text = ink, foreground_color_guide = ink, titlelocation = :left, grid = false)
    a = heatmap(h .* (0:d[2]-1), h .* (0:d[1]-1), F; c = cgrad(["#fcfcfb", "#86b6ef", "#256abf", "#0d366b"]), clims = (0, 1), colorbar = false, yflip = true, xlabel = "along the chip (um)", ylabel = "guide",
        yticks = (chip_x.(Ref(SPEC), 1:10), ["empty", "A0", "A1", "B1", "B0", "D0", "D1", "C1", "C0", "empty"]), title = "CNOT program: light sent into guide A1 (|H| in 2D FDTD). Columns: split, phase, split, phase, five link couplers, phase, split, phase, split", fr...)
    ix = [8a + 4b + 2 for a in 0:1 for b in 0:1] .+ 1; S = load_chip("cnot", "cnot"); M = abs2.([permanent(S[QPU22.rails(i - 1, 1:4), QPU22.rails(j - 1, 1:4)]) for i in ix, j in ix]); M ./= sum(M; dims = 1)
    function table(M, xl, yl, x, y, t); q = heatmap(1:size(M, 2), 1:size(M, 1), M; c = cgrad(["#f0efec", "#86b6ef", "#256abf"]), clims = (0, 1), colorbar = false, yflip = true, xticks = (1:size(M, 2), x), yticks = (1:size(M, 1), y), xlabel = xl, ylabel = yl, title = t, fr...)
        for i in axes(M, 1), j in axes(M, 2); annotate!(q, j, i, text(@sprintf("%.3f", M[i, j]), 8, M[i, j] > 0.5 ? :white : ink)); end; q; end
    k = ["00", "01", "10", "11"]; b = table(M, "input A B", "output A B", k, k, "CNOT truth table")
    W = zeros(4, 4); for a in 0:1, b in 0:1; p = abs2.(logical_state(load_chip("grover", "grover$a$b"))); for m in 0:15; r = answer(m); W[2r[1]+r[2]+1, 2a+b+1] += p[m+1] / sum(p); end; end
    c = table(W, "marked item", "item reported", k, k, "Grover search, one query")
    v = logical_state(load_chip("cluster", "cluster")); t = logical_state(chip_matrix(P["cluster"])); v .*= cis(-angle(dot(t, v))) / norm(v); re = real.(v .* sign.(real.(t))); q = scatter(0:15, re; mc = blue, ms = 5, msw = 0, legend = false, ylims = (0, 0.32), xticks = (0:15, bits.(0:15)), xrotation = 90,
        title = "Cluster state: amplitudes times wanted sign", xlabel = "A B D C"); plot!(q; fr...); hline!(q, [0.25]; c = ink, lw = 1)
    savefig(plot(a, plot(b, c, q; layout = (1, 3)); layout = Plots.grid(2, 1; heights = [0.45, 0.55]), size = (1400, 760), dpi = 130, left_margin = 6Plots.mm, bottom_margin = 7Plots.mm), joinpath(RES, "qpu22.png")); println("figure written")
end
S0 = ARGS[1]
S0 == "chip" ? chip_(ARGS[2]) : S0 == "couplers" ? report(couplers_, "couplers") : S0 == "pairs" ? report(pairs_, "pairs") : S0 == "photons" ? report(photons_, "photons") : figure_()
