# Optical matrix unit for the ternary LLM engine (src/opt_tern.jl): the three-level cell by FDTD, error budget, design at equal accuracy, energy and size
# against the digital row of the same engine.
#   julia -t 8 --project=. scripts/95_opt_tern.jl cellrun          FDTD of the cell, about half an hour, writes results/opt_tern/cell_fdtd.toml
#   julia --project=. scripts/95_opt_tern.jl [cell|error|compare|engine|summary|all]        the rest, under a minute
# Inputs from ~/GITHUB/bsc_julia/examples/llm/ternary_optical, copied to results/opt_tern: accuracy.toml (run_optical_tern.jl: a small trained model on the
# engine's fixed-point model) and lane_power.toml (lane_power.jl: digital row, SKY130 netlist). Writes results/opt_tern/.
using MetaFD, Printf, TOML, Random
for f in ("fdtd2d_te.jl", "pic2d.jl", "opt_tern.jl"); include(joinpath(@__DIR__, "..", "src", f)); end
const OUT = mkpath(joinpath(@__DIR__, "..", "results", "opt_tern"))
function section(f, name)
    io = IOBuffer(); K = Dict{String, Any}(); f((a...) -> println(io, a...), K); s = "# $name\n" * String(take!(io))
    write(joinpath(OUT, "$name.txt"), s); open(o -> TOML.print(o, K; sorted = true), joinpath(OUT, "keys_$name.toml"), "w"); println(s)
end
keysof(n) = TOML.parsefile(joinpath(OUT, "keys_$n.toml")); input(n) = TOML.parsefile(joinpath(OUT, "$n.toml"))

# Nitride top layer 1.0 x 0.4 um at 1550 nm, two 3 dB couplers (gap 0.5 um, 9.7 um straight, sine bends of 24 um), arms 48 um. The phase of the electro-optic
# arm is imitated by a path difference: 0, +-0.631 rad (0.9 V on 5 mm) and +-90 degrees around the bias.
const N_SIN = 1.9963; const N_OX = 1.444; const DRIVE = [-π / 2, -0.631, 0.0, 0.631, π / 2]
function cellrun(; h = 0.05)
    nc = pic_slab_mode(N_SIN, N_OX, 0.4, 1.55; pol = :E).neff; ne = pic_slab_mode(nc, N_OX, 1.0, 1.55; pol = :H).neff; th = π / 2 .+ DRIVE
    A = [pic_bump_amp(48.0, 1.25, t * 1.55 / (2π * ne); shape = :sin) for t in th]; lams = collect(range(1.543, 1.557; length = 8)); t0 = time()
    r = pic_winc([(La = 9.7, Lb = 9.7, A = a) for a in A]; gap = 0.5, width = 1.0, n_core = nc, n_clad = N_OX, sep = 4.0, Ls = 24.0, Lm = 48.0, dm = 1.25, h, lams, margin = 2.6, bend = :sin)
    c(M) = [M[:, k] for k in 1:5]
    open(o -> TOML.print(o, Dict("theta" => th, "lams" => lams, "h" => h, "cross" => c(r.cross), "bar" => c(r.bar), "R" => c(r.R), "residual" => r.residual, "seconds" => time() - t0)), joinpath(OUT, "cell_fdtd.toml"), "w")
end

cell() = section("cell") do say, K
    F = input("cell_fdtd"); X = reduce(hcat, F["cross"]); B = reduce(hcat, F["bar"]); D = (X .- B) ./ (X .+ B); th = F["theta"]; w = [-1, -0.631 / (π / 2), 0, 0.631 / (π / 2), 1]; lams = F["lams"]
    say("Three-level cell: two 3 dB couplers and a phase, top-view FDTD (nitride 1.0 x 0.4 um, 1543 ... 1557 nm, h = $(round(Int, 1e3F["h"])) nm, residual field $(@sprintf("%.0e", F["residual"]))).")
    say("  drive phase rad   difference of the outputs over their sum: mean, spread over the 8 wavelengths   ideal cell   light lost dB   reflected dB")
    for k in 1:5
        id = ot_cell(1.0; phi0 = th[k] - π / 2)                                          # a longer arm moves light away from the cross port: opposite sign
        say(@sprintf("  %+8.3f          %+8.4f    %.4f ... %.4f                                            %+8.4f      %.3f          %.0f", th[k] - π / 2, sum(D[:, k]) / 8, extrema(D[:, k])..., -id, -10log10(sum(X[:, k] .+ B[:, k]) / 8), 10log10(maximum(F["R"][k]))))
    end
    K["loss_dB"] = maximum(-10log10.(vec(sum(X .+ B; dims = 1)) ./ 8)); K["zero_mean"] = sum(D[:, 3]) / 8; K["zero_rms"] = sqrt(sum(abs2, D[:, 3] .- K["zero_mean"]) / 8)
    s = (D[:, 2] .- D[:, 4]) ./ 2; K["signal"] = sum(s) / 8; K["signal_ideal"] = sin(0.631); K["signal_spread"] = (maximum(s) - minimum(s)) / K["signal"]
    K["curvature"] = maximum(abs, (D[:, 2] .+ D[:, 4]) ./ 2 .- D[:, 3]); K["extinction_dB"] = -10log10(maximum([maximum(B[:, 1] ./ X[:, 1]), maximum(X[:, 5] ./ B[:, 5])]))
    say(@sprintf("  signal at 0.631 rad: %.4f, ideal %.4f; it varies by %.1f %% over the wavelengths (a fixed gain per channel). Zero level: mean %+.4f (taken out by the bias),", K["signal"], K["signal_ideal"], 100K["signal_spread"], K["zero_mean"]))
    say(@sprintf("  %.4f rms between the wavelengths, which no bias removes: it counts as a bias error of that many rad (budget: %.2f). Loss at most %.3f dB, extinction at full drive %.0f dB.", K["zero_rms"], OTUnit().bias, K["loss_dB"], K["extinction_dB"]))
    f = acos(clamp(K["zero_mean"], -1, 1)) / th[3]; K["phase_scale"] = f; K["fit_dev"] = maximum(abs(sum(D[:, k]) / 8 - cos(f * th[k])) for k in 1:5)
    say(@sprintf("  One factor on the phase (%.3f: the path makes a little more phase than its nominal index gives) brings all five levels onto the ideal cell within %.4f.", f, K["fit_dev"]))
    say("  Two-dimensional effective-index model; the electro-optic phase is imitated by path; nitride to lithium niobate transitions (0.002 dB, branch studio) not included.")
end

const REF = OTUnit(scheme = :pair, B = 8, bits = 5, adc = 7, n0 = 1.0e4, V0 = 0.9, len = 0.5)
errors() = section("errors") do say, K
    say("Relative rms error of a row sum (896 columns, windows of 64 slots of 1 ns) of the unit $(REF.scheme), B = $(REF.B), $(REF.bits) bit activations, $(REF.adc) bit reading, $(round(Int, REF.n0)) electrons, +-$(REF.V0) V on $(10REF.len) mm:")
    e = ot_error(REF); say("  ", join([@sprintf("%s %.3f", k, v) for (k, v) in pairs(e)], ", ")); K["total"] = e.total; K["mc"] = ot_error_mc(REF)
    say(@sprintf("  Monte Carlo of the unit: %.3f", K["mc"])); say("  one figure worse at a time:                    formula   Monte Carlo")
    mk(; k...) = OTUnit(; (f => getfield(REF, f) for f in fieldnames(OTUnit))..., k...)
    for (n, u) in ("bias error 0.05 rad" => mk(bias = 0.05), "bias error 0.10 rad" => mk(bias = 0.1), "slots of 0.25 ns" => mk(T = 0.25), "demultiplexer -15 dB" => mk(xt = 10^-1.5), "5 bit reading" => mk(adc = 5), "a third of the light" => mk(n0 = REF.n0 / 3), "windows not inverted" => mk(chop = false), "sign in the weight (:fold)" => mk(scheme = :fold), "  the same, bias error 0.10 rad" => mk(scheme = :fold, bias = 0.1))
        say(@sprintf("    %-42s %.3f     %.3f", n, ot_error(u).total, ot_error_mc(u)))
    end
    K["dT_K"] = REF.bias / (0.1 / 0.0729 * REF.len); say(@sprintf("  A bias error of %.2f rad is %.3f K between the two arms (0.0729 K for 0.1 rad on 1 cm, branch studio): every cell needs a bias loop.", REF.bias, K["dT_K"]))
end

const SCALE = (sky130_128 = (1.28 / 1.8)^2, n45 = 1 / 11.6, n7 = 1 / 11.6 * 0.007 / 0.03)   # digital energy: V^2; Horowitz ISSCC 2014 with C x 2.9, V^2 x 4; 8-bit add 0.03 -> 0.007 pJ, Jouppi ISCA 2021
const LOSS_LIMITS = (0.03, 0.05, 0.1)
compare() = section("compare") do say, K
    A = input("accuracy"); L = input("lane_power"); dig(b) = L["ternary_$(b)_pJ"]; names = [n for n in ("base", "aware") if any(k -> startswith(k, n * "|"), keys(A))]
    say("Held-out text through the engine's fixed-point model, row sums by each unit. Digital: 32-lane row, SKY130 netlist at 1.8 V, a lower bound (no glitches, no clock tree).")
    rows = Any[]
    for nm in names
        say("model $nm ($(nm == "base" ? "trained with 8 bit activations" : "trained with 5 bits and 15 % noise")): exact $(round(A["$nm|exact, 8 bit"][1]; digits = 3)) bits per character")
        say("  unit                     error of row sums   bits per character lost (spread over 3 dies)   pJ per product")
        for b in (6, 5, 4, 3); a = A["$nm|digital, $b bit"]; push!(rows, (nm, :digital, "digital $b bit", a, dig(b), nothing)); end
        for (sc, B) in ((:fold, 1), (:pair, 8)), t in OT_TARGETS
            k = "$nm|$(sc) B=$(B) err $(t)"; haskey(A, k) || continue; o = ot_best(t; scheme = sc, B); push!(rows, (nm, sc, "$sc B=$B, $(round(Int, 100t)) %", A[k], o.energy.total, o)); end
        for r in rows; r[1] == nm && say(@sprintf("  %-22s   %.3f               %+.3f  (%.3f)                                   %.3f", r[3], r[4][4], r[4][2], r[4][5], r[5])); end
    end
    zero = A["base|exact, 8 bit"][1]; K["exact_bits"] = zero; lab = Dict(:digital => "digital", :fold => "optical, 1 session", :pair => "optical, 8 sessions")
    for lim in LOSS_LIMITS, sc in (:digital, :fold, :pair)
        c = [r for r in rows if r[1] == "base" && r[2] == sc && r[4][2] <= lim]; isempty(c) && continue; r = c[argmin([x[5] for x in c])]; q = "$(sc)_$(round(Int, 100lim))"; K[q] = r[5]; K[q * "_unit"] = r[3]
    end
    say("Cheapest unit for the first model that loses at most:"); at(sc, lim) = (q = "$(sc)_$(round(Int, 100lim))"; haskey(K, q) ? @sprintf("%.2f pJ (%s)", K[q], K[q * "_unit"]) : "none")
    for lim in LOSS_LIMITS; say(@sprintf("  %.2f bits:  digital %s;  optical, 1 session %s;  optical, 8 sessions %s", lim, at(:digital, lim), at(:fold, lim), at(:pair, lim))); end
    if "aware" in names
        g = A["aware|exact, 8 bit"][1] - zero; K["aware_penalty"] = g; best = minimum(r[4][1] for r in rows if r[1] == "aware" && r[2] == :pair) - zero
        say(@sprintf("Training with noise did not pay: that model is %.2f bits worse to begin with and hardly more tolerant; on the optical unit it ends at best %.2f bits behind the first model.", g, best)); K["aware_best_pair"] = best
    end
    say("Parts of the energy (pJ per product), at most 0.05 bits lost:")
    for sc in (:fold, :pair); haskey(K, "$(sc)_5") || continue; r = only(x for x in rows if x[1] == "base" && x[3] == K["$(sc)_5_unit"]); u = r[6].unit
        say("  $(r[3]): $(u.bits) bit in, $(u.adc) bit reading, +-$(u.V0) V on $(10u.len) mm, $(round(Int, u.n0)) electrons:  ", join([@sprintf("%s %.3f", k, v) for (k, v) in pairs(r[6].energy)], ", "))
        K["$(sc)_parts"] = Dict(string(k) => v for (k, v) in pairs(r[6].energy)); K["$(sc)_len"] = u.len; K["$(sc)_n0"] = u.n0; K["$(sc)_floor"] = r[6].energy.laser + r[6].energy.weight; end
    d = K["digital_5"]; K["digital"] = d
    say("The digital row elsewhere (scaled estimates, the optical figures keep their SKY130 electronics):")
    for (n, s) in ("SKY130 at 1.28 V (the row needs under 10 of its 100 ns; energy as V^2)" => SCALE.sky130_128, "45 nm" => SCALE.n45, "7 nm" => SCALE.n7); say(@sprintf("  %-75s %.3f pJ", n, d * s)); end
    K["digital_128"] = d * SCALE.sky130_128; K["digital_45"] = d * SCALE.n45; K["digital_7"] = d * SCALE.n7
end

const ENGINE = (cells = 12 * 64, products = 493_961_216, tok_s = 507.9, tile_um2 = 630.0, lanes = 49_152, stream_B = 151_474_176)   # REPORT.md of the engine; stream: results/pg_bcast
engine() = section("engine") do say, K
    C = keysof("compare"); pJbit = 4.0; mem = ENGINE.stream_B * 8 * pJbit * 1e-9; tok(e) = ENGINE.products * e * 1e-9    # mJ
    say("Engine: 768 rows of 64 lanes at 100 ns. One cell per row: 64 slots of 1 ns, 36 ns to reset and read. Tokens per second stay $(ENGINE.tok_s); the reading arrives one clock later.")
    pitch = 65.0; for sc in ("fold", "pair"); haskey(C, sc * "_len") || continue; K["area_$sc"] = ENGINE.cells * (1e4C[sc * "_len"] + 250) * pitch * 1e-6; end
    say("  weight cells: ", join([@sprintf("%s %.0f mm^2", sc, K["area_$sc"]) for sc in ("fold", "pair") if haskey(K, "area_$sc")], ", "), @sprintf(" (electrode + 0.25 mm, pitch %.0f um, assumed) against %.0f mm^2 of digital rows at 8 bits, %.0f at 4.", pitch, ENGINE.lanes * ENGINE.tile_um2 * 1e-6, ENGINE.lanes * input("lane_power")["ternary_4_um2"] * 1e-6))
    say(@sprintf("  weight stream %.1f MB per token; reading it at %.0f pJ/bit (assumed) %.2f mJ. mJ per token and session:", ENGINE.stream_B / 1e6, pJbit, mem))
    say("    row sums by          sessions on one stream   weight memory   row sums   both"); p = C[haskey(C, "pair_parts") ? "pair_parts" : "fold_parts"]["total"]
    for (n, B, e) in (("digital, 1.8 V", 1, C["digital"]), ("optical, fold", 1, C["fold_parts"]["total"]), ("digital, 1.8 V", 8, C["digital"]), ("digital, 1.28 V", 8, C["digital_128"]), ("optical, pair", 8, p))
        say(@sprintf("    %-20s        %d                 %.2f          %.3f     %.2f", n, B, mem / B, tok(e), mem / B + tok(e))); K[replace(n, r"[ ,.]+" => "_") * "_$B"] = mem / B + tok(e)
    end
    K["memory_mJ"] = mem; K["pads"] = 768 * 3; say("  768 cells need 768 weight drivers, 768 bias loops and, with 8 sessions, 6,144 receivers and converters and $(768 * 16) demultiplexer channels.")
end

summary() = begin
    C, E, X, G = keysof.(("cell", "errors", "compare", "engine")); g(k) = haskey(X, k) ? @sprintf("%.2f", X[k]) : "none"
    s = """
# Optical matrix unit for ternary weights: summary (scripts/95_opt_tern.jl)
Unit: one balanced switch per matrix row, driven to three levels; 64 slots of 1 ns fit one 100 ns clock of the ternary engine; no interference between inputs.
Cell by 2D FDTD: all five drive levels within $(@sprintf("%.3f", C["fit_dev"])) of the ideal curve after one phase factor, loss below $(@sprintf("%.2f", C["loss_dB"])) dB, zero level equal to $(@sprintf("%.3f", C["zero_rms"])) rms over 14 nm.
Error of a row sum, reference unit: $(@sprintf("%.3f", E["total"])) by formula, $(@sprintf("%.3f", E["mc"])) by Monte Carlo.

pJ per product, cheapest unit that loses at most     0.03    0.05    0.10 bits per character (small trained model, $(@sprintf("%.2f", X["exact_bits"])) bits with exact sums)
  digital row, SKY130, 1.8 V                         $(rpad(g("digital_3"), 7)) $(rpad(g("digital_5"), 7)) $(g("digital_10"))
  optical, one session per cell                      $(rpad(g("fold_3"), 7)) $(rpad(g("fold_5"), 7)) $(g("fold_10"))
  optical, eight sessions on one weight drive        $(rpad(g("pair_3"), 7)) $(rpad(g("pair_5"), 7)) $(g("pair_10"))
Digital row, same accuracy, elsewhere (scaled): SKY130 at 1.28 V $(@sprintf("%.2f", X["digital_128"])), 45 nm $(@sprintf("%.3f", X["digital_45"])), 7 nm $(@sprintf("%.3f", X["digital_7"])).
Laser and weight drive alone: $(@sprintf("%.2f", X["fold_floor"])) (one session), $(@sprintf("%.2f", X["pair_floor"])) (eight): advanced electronics do not remove them.
Per token and session with the weight memory (4 pJ/bit assumed): one session $(@sprintf("%.2f", G["digital_1_8_V_1"])) mJ digital, $(@sprintf("%.2f", G["optical_fold_1"])) optical; eight sessions on one weight stream
  $(@sprintf("%.2f", G["digital_1_8_V_8"])) digital, $(@sprintf("%.2f", G["digital_1_28_V_8"])) digital at 1.28 V, $(@sprintf("%.2f", G["optical_pair_8"])) optical. Weight cells $(round(Int, G["area_pair"])) mm^2 against $(round(Int, ENGINE.lanes * ENGINE.tile_um2 * 1e-6)) mm^2 of digital rows.
Modelled, not built: converter (20 fJ per level), losses, laser efficiency (10 %), wires and pitch are assumptions; bias and temperature control are not counted.
"""
    write(joinpath(OUT, "summary.txt"), s); println(s)
end

const SECTIONS = (; cellrun, cell, error = errors, compare, engine, summary)
what = isempty(ARGS) ? "all" : ARGS[1]
what == "all" ? foreach(f -> f(), (cell, errors, compare, engine, summary)) : what == "none" ? nothing : SECTIONS[Symbol(what)]()
