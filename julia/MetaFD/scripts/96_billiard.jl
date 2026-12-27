# Sinai billiard in a hexagonal photonic cavity (src/billiard.jl), stage 1: everything on the ray side and the scales of the cavity.
#   julia -t auto --project=. scripts/96_billiard.jl [horizon|lyapunov|uniform|light|memory|precision|predict|sts|apsk|poster|tex|all]
# `memory` needs keys_pic_walls.toml of `98_billiard_pic.jl walls`. Each section takes under a minute on 8 threads and writes results/billiard/<section>.txt and keys_<section>.toml; `tex` turns the keys into
# LaTeX/billiards_numbers.tex, LaTeX/billiards_tab_*.tex and LaTeX/data/billiards_*.dat. No wave simulation here (stage 2).
using MetaFD, Printf, TOML, Random, Statistics, FFTW, SpecialFunctions
for f in ("fdtd2d_te.jl", "pic2d.jl", "billiard.jl"); include(joinpath(@__DIR__, "..", "src", f)); end
const OUT = mkpath(joinpath(@__DIR__, "..", "results", "billiard")); const TEX = joinpath(@__DIR__, "..", "..", "..", "LaTeX")
function section(f, name)
    t0 = time(); io = IOBuffer(); K = Dict{String, Any}(); f((a...) -> println(io, a...), K); s = "# $name\n" * String(take!(io))
    write(joinpath(OUT, "$name.txt"), s); open(o -> TOML.print(o, K; sorted = true), joinpath(OUT, "keys_$name.toml"), "w"); println(s, @sprintf("[%s: %.0f s]", name, time() - t0))
end
keysof(n) = TOML.parsefile(joinpath(OUT, "keys_$n.toml"))
tmap(f, xs) = (o = Vector{Any}(undef, length(xs)); Threads.@threads :dynamic for i in eachindex(xs); o[i] = f(xs[i]); end; [o...])
const R0 = 0.4; const R1 = 0.76                   # the poster's disc and ours, side = 1

horizon() = section("horizon") do say, K
    say("Orbits that never touch the disc: largest distance from the centre that an orbit of the empty polygon keeps (lattice directions up to 12, 4000 starts each).")
    for n in (3, 4, 6); q = bl_free_orbits(n; m = 4000); K["d$n"] = q.d; K["apothem$n"] = q.apothem; say(@sprintf("  n = %d: %.6f of side, inradius %.6f, direction %s", n, q.d, q.apothem, q.dir)); end
    rs = [0.3, 0.4, 0.5, 0.6, 0.7, 0.74, 0.76, 0.8, 0.84]; N = 10^7; c = tmap(r -> bl_runs(bl_regular(6, r), N), rs)
    say("Wall collisions between two visits to the disc, $(N) visits: longest run, share above 1, 4, 16, 64")
    K["r"] = rs; K["longest"] = [findlast(>(0), v) - 1 for v in c]
    for (r, v, m) in zip(rs, c, K["longest"]); say(@sprintf("  r = %.2f: %6d   %s", r, m, join([@sprintf("%.2e", sum(v[k+2:end]) / N) for k in (1, 4, 16, 64)], "  "))); end
    ks = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256]; K["k"] = ks; for (n, r) in (("tail_poster", R0), ("tail_ours", R1)); v = c[findfirst(==(r), rs)]; K[n] = [sum(v[k+2:end]) / N for k in ks]; end
    i = findall(k -> 16 <= k <= 128, ks); x = log.(ks[i]); y = log.(K["tail_poster"][i]); K["tail_exponent"] = sum((x .- mean(x)) .* (y .- mean(y))) / sum(abs2, x .- mean(x)); say(@sprintf("  slope of the tail at r = 0.4 between 16 and 128: %.2f", K["tail_exponent"]))
end

lyapunov() = section("lyapunov") do say, K
    rs = [0.0; 0.05; 0.1:0.1:0.7; 0.75; 0.76; 0.8; 0.84]; N = 4 * 10^6
    say("Largest Lyapunov exponent, 8 orbits of $N collisions each (error: standard error over the orbits). Lengths in sides.\n   r      per length            per collision         mean path   pi A / L    bits per collision  disc share")
    A = tmap(((r, s),) -> bl_lyapunov(bl_regular(6, r), N; rng = Xoshiro(s)), [(r, s) for r in rs for s in 1:8])
    for (i, r) in enumerate(rs)
        q = A[8i-7:8i]; m(f) = mean(getfield.(q, f)); e(f) = std(getfield.(q, f)) / sqrt(8); s = bl_mean_path(bl_regular(6, r))
        say(@sprintf("  %.2f   %.5f +- %.5f   %.5f +- %.5f   %.6f   %.6f    %.4f              %.4f", r, m(:len), e(:len), m(:col), e(:col), m(:path), s, m(:col) / log(2), m(:disc) / N))
        push!(get!(K, "r", Float64[]), r); push!(get!(K, "len", Float64[]), m(:len)); push!(get!(K, "len_err", Float64[]), e(:len)); push!(get!(K, "col", Float64[]), m(:col)); push!(get!(K, "col_err", Float64[]), e(:col)); push!(get!(K, "path_dev", Float64[]), m(:path) / s - 1); push!(get!(K, "path", Float64[]), s); push!(get!(K, "disc", Float64[]), m(:disc) / N)
    end
    K["path_dev_max"] = maximum(abs, K["path_dev"][2:end]); say(@sprintf("  worst deviation from Santalo's mean path for r > 0: %.1e", K["path_dev_max"]))
end

uniform() = section("uniform") do say, K
    say("Uniformity of the wall coordinates (u, p): one orbit of 10^7 wall collisions in 64 pieces; every 8th collision for chi-square on 100 cells.")
    for (nm, r) in (("poster", R0), ("ours", R1))
        t = bl_regular(6, r); P = tmap(1:64) do s
            S = bl_start(t, Xoshiro(s)); hu = zeros(Int, 100); hp = zeros(Int, 100); a = 0; b = 0
            for i in 1:156_250; S = bl_wall(t, S); u, p = bl_birkhoff(t, S); i % 8 == 0 && (hu[min(floor(Int, 100u) + 1, 100)] += 1; hp[min(floor(Int, 50(p + 1)) + 1, 100)] += 1); a += u < 0.125; b += 0.3 <= u < 0.55; end
            (hu, hp, a, b)
        end
        for (c, i) in (("u", 1), ("p", 2)); h = sum(getindex.(P, i)); x = sum((h .- mean(h)) .^ 2) / mean(h); K["$(nm)_chi_$c"] = x; K["$(nm)_pval_$c"] = bl_igamc(99 / 2, x / 2); end
        q = [2w[3] / w[4] for w in P]; K["$(nm)_ratio"] = 2sum(getindex.(P, 3)) / sum(getindex.(P, 4)); K["$(nm)_ratio_err"] = std(q) / 8
        say(@sprintf("  r = %.2f: chi2(99) for u %.1f (p-value %.3f), for p %.1f (%.3f); twice the visits to 1/8 of the wall over the visits to 1/4: %.5f +- %.5f", r, K["$(nm)_chi_u"], K["$(nm)_pval_u"], K["$(nm)_chi_p"], K["$(nm)_pval_p"], K["$(nm)_ratio"], K["$(nm)_ratio_err"]))
    end
end

memory() = section("memory") do say, K
    ns = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 48, 64, 96, 128, 192, 256]; M = 10^6; rs = [0.4, 0.5, 0.6, 0.7, 0.76, 0.8, 0.84]; K["n"] = ns; K["r"] = rs; no = 32
    say("Autocorrelation along the wall collisions, $no orbits of $M collisions (floor about $(@sprintf("%.0e", 1 / sqrt(no * M)))): angle |p| and corner cos 2 pi u")
    Q = tmap(((r, s),) -> bl_memory(bl_regular(6, r), M, ns; rng = Xoshiro(s)), [(r, s) for r in rs for s in 1:no]); K["p"] = Vector{Float64}[]; K["u"] = Vector{Float64}[]; K["p_err"] = Vector{Float64}[]
    for i in eachindex(rs); q = Q[no*(i-1)+1:no*i]; push!(K["p"], mean(first.(q))); push!(K["u"], mean(last.(q))); push!(K["p_err"], std(first.(q)) ./ sqrt(no)); end
    say("   lag   ", join([@sprintf("r = %.2f: |p|   corner  ", r) for r in rs])); for (i, n) in enumerate(ns); say(@sprintf("  %4d   ", n), join([@sprintf("   %+.5f  %+.5f  ", K["p"][j][i], K["u"][j][i]) for j in eachindex(rs)])); end
    K["corner_time"] = map(5:7) do j; x = K["u"][j]; i = findall(k -> ns[k] >= 4 && x[k] > 0.02, eachindex(ns)); -1 / (([ones(length(i)) ns[i]] \ log.(x[i]))[2]); end
    say("  decay length of the corner signal in wall collisions (exponential fit above 0.02): ", join([@sprintf("%.2f: %.0f", r, c) for (r, c) in zip(rs[5:7], K["corner_time"])], ", "))
    q = 1 / keysof("pic_walls")["Nc"];      # life with the loss of the copper walls in three dimensions (98_billiard_pic walls), not by Fresnel's formula
    K["share_q"] = q; K["share"] = tmap(r -> bl_corner_share(bl_regular(6, r), q; n = 400_000), rs); say(@sprintf("  light that enters anywhere in one corner region and ends with probability %.3f per collision: share per corner, the entry first", q)); for (r, x) in zip(rs, K["share"]); say(@sprintf("    r = %.2f: ", r), join([@sprintf("%.3f", v) for v in x], "  ")); end
end

precision() = section("precision") do say, K
    bs = collect(6:2:18); st = 96; K["b"] = bs; K["starts"] = st; K["random_map"] = sqrt(π / 2)
    say("Wall map rounded to b bits in u and b bits in p: mean number of steps before a state repeats, over 2^b, $st starts. A random map gives $(@sprintf("%.3f", sqrt(π / 2))).")
    for (nm, r) in (("poster", R0), ("ours", R1)); t = bl_regular(6, r); K[nm] = Float64[]; K[nm*"_cycle"] = Float64[]
        for b in bs; q = tmap(s -> bl_orbit_length(t, b; rng = Xoshiro(s)), 1:st); push!(K[nm], mean(x.tail + x.cycle for x in q) / 2.0^b); push!(K[nm*"_cycle"], median(x.cycle for x in q)); end
    end
    for (i, b) in enumerate(bs); say(@sprintf("  b = %2d: r = 0.4  %.3f (median cycle %.0f)   r = 0.76  %.3f (%.0f)", b, K["poster"][i], K["poster_cycle"][i], K["ours"][i], K["ours_cycle"][i])); end
    K["double_steps_log2"] = 52 + log2(sqrt(π / 2)); say(@sprintf("  Extrapolated to 52 bits per coordinate: about 2^%.1f steps (extrapolation, not measured).", K["double_steps_log2"]))
end

predict() = section("predict") do say, K
    ks = [6, 8, 12, 16, 20, 24, 32, 40, 48]; K["k"] = ks; L = keysof("lyapunov"); say("Two consecutive wall positions known to k bits: median number of later positions predicted to 1/32 of the perimeter (2001 trials)")
    for (nm, r) in (("poster", R0), ("ours", R1)); K[nm] = tmap(k -> bl_predict(bl_regular(6, r), k), ks); i = findfirst(==(r), L["r"]); K[nm*"_rate"] = log(2) / (L["col"][i] / (1 - L["disc"][i])); f = [ones(length(ks)) ks] \ K[nm]; K[nm*"_slope"] = f[2]; end
    for (i, k) in enumerate(ks); say(@sprintf("  k = %2d: r = 0.4  %3d    r = 0.76  %3d", k, K["poster"][i], K["ours"][i])); end
    say(@sprintf("  positions gained per known bit: %.2f and %.2f; ln 2 / (exponent per wall collision): %.2f and %.2f", K["poster_slope"], K["ours_slope"], K["poster_rate"], K["ours_rate"]))
end

const CASES = [("no disc, raw", 0.0, 1, 8, 0), ("r = 0.40, raw", R0, 1, 8, 0), ("r = 0.76, raw", R1, 1, 8, 0), ("r = 0.76, every 8th", R1, 8, 8, 0), ("r = 0.76, low bits", R1, 1, 8, 8), ("no disc, 8th, low bits", 0.0, 8, 8, 8), ("r = 0.40, 8th, low bits", R0, 8, 8, 8), ("r = 0.76, 8th, low bits", R1, 8, 8, 8), ("Xoshiro256++", -1.0, 1, 8, 0)]
sts() = section("sts") do say, K
    n = 2^18; m = 100; lo = 95; say("Tests of SP 800-22 on $m strings of $n bits, 8 bits per wall position: strings that pass at 1 % (at least $lo expected with 99.9 %) and in brackets the p-value of the uniformity of the p-values.")
    say("  ", rpad("", 26), join([lpad(split(s)[1][1:min(end, 9)] * (length(split(s)) > 1 ? split(s)[2][1:1] : ""), 13) for s in BL_STS])); K["names"] = [c[1] for c in CASES]; K["tests"] = collect(BL_STS); K["n"] = n; K["m"] = m; K["pass"] = Vector{Int}[]; K["unif"] = Vector{Float64}[]
    for (nm, r, ev, k, dr) in CASES
        P = tmap(1:m) do s; g = Xoshiro(1000 + s); u = r < 0 ? rand(g, n ÷ k) : (t = bl_regular(6, r); bl_sequence(t, rand(g), 2rand(g) - 1, n ÷ k; every = ev)); collect(bl_sts(bl_bits(u, k; drop = dr); fft)); end
        ps = [count(p -> p[j] >= 0.01, P) for j in eachindex(BL_STS)]; h = [[count(p -> min(floor(Int, 10p[j]), 9) == i, P) for i in 0:9] for j in eachindex(BL_STS)]; un = [bl_igamc(4.5, sum((v .- m / 10) .^ 2) / (m / 10) / 2) for v in h]
        push!(K["pass"], ps); push!(K["unif"], un); say("  ", rpad(nm, 26), join([lpad(@sprintf("%d (%.2f)", a, b), 13) for (a, b) in zip(ps, un)]))
    end
end

light() = section("light") do say, K
    say("Metal walls (Rakic's Lorentz-Drude fit): reflectance averaged over the angles of an ergodic cavity, E out of the chip plane")
    ne(n1, tk, lam) = pic_slab_mode(n1, lam < 1 ? 1.452 : 1.444, tk, lam; pol = :H).neff
    ng(f, lam; d = 1e-3) = f(lam) - lam * (f(lam + d) - f(lam - d)) / 2d
    sin_n(l) = sqrt(1 + 3.0249 / (1 - (0.1353406 / l)^2) + 40314 / (1 - (1239.842 / l)^2)); si_n(l) = sqrt(11.6858 + 0.939816 / l^2 + 0.00810461 * 1.1071^2 / (l^2 - 1.1071^2))     # Luke 2015; Li / Salzberg form
    C = [("SiN 0.40 um, 1550 nm, Cu", sin_n, 0.40, 1.55, :Cu, 2.45e-5, "Ge-on-Si"), ("SiN 0.40 um, 1550 nm, Al", sin_n, 0.40, 1.55, :Al, 2.45e-5, "Ge-on-Si"), ("SiN 0.50 um, 940 nm, Cu", sin_n, 0.50, 0.94, :Cu, 2.45e-5, "silicon"), ("Si 0.22 um, 1550 nm, Cu", si_n, 0.22, 1.55, :Cu, 1.8e-4, "Ge-on-Si")]
    L = keysof("lyapunov"); t = bl_regular(6, R1); lyap = L["len"][findfirst(==(R1), L["r"])]; a = 30.0; w = 16.0; K["side"] = a; K["ports"] = 16; K["port_width"] = w / 16; K["names"] = first.(C)
    say(@sprintf("Cavity: side %.0f um, disc radius %.1f um, 16 ports of %.0f um.", a, R1 * a, w / 16))
    for (nm, f, tk, lam, m, dn, det) in C
        g(l) = ne(f(l), tk, l); n = g(lam); gr = ng(g, lam); R = bl_reflect(n, bl_metal_n(m, lam), :E); q = bl_scales(; a, t, n, ng = gr, lam, R, w, lyap, dn); tir = 1 - bl_reflect(n, lam < 1 ? 1.452 : 1.444, :E)
        say(@sprintf("  %-26s neff %.3f ng %.3f R %.4f (oxide wall instead: %.0f %% lost per hit) detector %s", nm, n, gr, R, 100tir, det))
        say(@sprintf("      %.1f collisions, %.2f ps, Q %.0f, line width %.0f GHz (%.1f K), %.0f %% of the light in the ports, %.0f modes, %.1f GHz apart,", q.bounces, q.tau_ps, q.Q, q.dnu_GHz, q.dT, 100q.port, q.modes, q.spacing_GHz))
        say(@sprintf("      wave packet spread after %.1f collisions, %.1f bits of stretching in a lifetime, %.0f open channels, neck %.2f um = %.1f wavelengths", q.ehrenfest, q.stretch_bits, q.channels, q.gap, q.gap * n / lam))
        for (k, v) in pairs(q); push!(get!(K, String(k), Float64[]), v); end; for (k, v) in (("neff", n), ("ng", gr), ("R", R), ("tir_loss", tir)); push!(get!(K, k, Float64[]), v); end
    end
    dl = 0.07; j = 3; Ts = [-40.0, 0.0, 25.0, 85.0, 125.0]; K["laser_nm_K"] = dl; gK = 299792.458 * dl * 1e-3 / 0.94^2; K["laser_GHz_K"] = gK; K["laser_dT"] = K["dnu_GHz"][j] / gK; K["corner_T"] = Ts
    K["corner_cavity"] = [(T - 25) / K["dT"][j] for T in Ts]; K["corner_laser"] = [(T - 25) / K["laser_dT"] for T in Ts]; K["corner_net"] = K["corner_laser"] .- K["corner_cavity"]
    say(@sprintf("Temperature corners of the 940 nm cavity, shift from 25 C in line widths (first order; laser drift of %.2f nm/K ASSUMED, %.1f GHz/K; one line width per %.1f K):", dl, gK, K["laser_dT"]))
    for (i, T) in enumerate(Ts); say(@sprintf("  %4.0f C: cavity resonances %+.2f, free-running laser %+.2f, laser against cavity %+.2f", T, K["corner_cavity"][i], K["corner_laser"][i], K["corner_net"][i])); end
end

apsk() = section("apsk") do say, K
    say("Equiprobable APSK of a circular Gaussian field: ring limits over the rms amplitude, entropy of 4 10^6 symbols, share read wrong against photons per reading")
    for (R, P) in ((2, 8), (4, 16)); rg = bl_apsk_rings(R); g = Xoshiro(3); h = zeros(Int, R * P); n = 4 * 10^6; for _ in 1:n; h[bl_apsk(complex(randn(g), randn(g)) / sqrt(2), R, P; rings = rg)+1] += 1; end
        H = -sum(x -> x / n * log2(x / n), h); hm = -log2(maximum(h) / n); ph = [1e2, 1e3, 1e4, 1e5, 1e6]; e = tmap(q -> bl_apsk_error(q, R, P; n = 10^6), ph); key = "$(R)x$(P)"
        K["photons"] = ph; K["err_$key"] = e; K["rings_$key"] = rg; K["H_$key"] = H; K["Hmin_$key"] = hm
        say("  $R rings x $P phases: rings at ", join([@sprintf("%.4f", x) for x in rg], ", "), @sprintf("; Shannon %.5f, min-entropy %.4f of %d bits; ", H, hm, log2(R * P)), "wrong ", join([@sprintf("%.4f", x) for x in e], ", "), " at 1e2 ... 1e6 photons")
    end
end

poster() = section("poster") do say, K
    T = [(10, 2.0, 2.8), (10, 2.8, 3.6), (100, 3.32, 2.8), (100, 3.28, 2.88), (1000, 3.152, 3.168), (1000, 3.148, 3.188), (10_000, 3.122, 3.1328), (10_000, 3.1616, 3.128), (100_000, 3.1274, 3.11848), (100_000, 3.1526, 3.14552)]
    say("The poster's Table 1 in units of the standard error of the estimate, sqrt(pi (4 - pi) / n):"); σ(n) = sqrt(π * (4 - π) / n)
    for (i, (n, a, b)) in enumerate(T); say(@sprintf("  n = %6d, %d collisions: Julia %+.2f, billiard %+.2f", n, isodd(i) ? 10 : 60, (a - π) / σ(n), (b - π) / σ(n))); end
    for (k, c, o) in (("julia", 2, 1:10), ("bill10", 3, 1:2:10), ("bill60", 3, 2:2:10)); K["chi2_$k"] = sum(((T[i][c] - π) / σ(T[i][1]))^2 for i in o); K["dof_$k"] = length(o); K["pval_$k"] = bl_igamc(length(o) / 2, K["chi2_$k"] / 2); end
    say(@sprintf("  chi-square: Julia %.1f of 10 (p = %.3f), billiard after 10 collisions %.1f of 5 (p = %.4f), after 60 collisions %.1f of 5 (p = %.3f)", K["chi2_julia"], K["pval_julia"], K["chi2_bill10"], K["pval_bill10"], K["chi2_bill60"], K["pval_bill60"]))
    n = 10^7; K["n"] = n; frac(x) = x - floor(x)
    for (nm, r) in (("poster", R0), ("ours", R1)), (wh, f) in (("lead", identity), ("low", x -> frac(256x)))
        t = bl_regular(6, r); h = sum(tmap(s -> (u = f.(bl_sequence(t, rand(Xoshiro(s)), 0.3, 2n ÷ 64; every = 8)); count(i -> (2u[2i-1] - 1)^2 + (2u[2i] - 1)^2 <= 1, 1:n÷64)), 1:64)); m = 64 * (n ÷ 64); K["pi_$(nm)_$wh"] = 4h / m; K["z_$(nm)_$wh"] = (4h / m - π) / σ(m)
        say(@sprintf("  our run, r = %.2f, every 8th wall collision, %s, %d points: %.5f, %+.1f standard errors", r, wh == "lead" ? "position as it is" : "8 leading bits dropped", m, 4h / m, K["z_$(nm)_$wh"]))
    end
end

function orbit(t, S, n); o = [(S[1], S[2])]; for _ in 1:n; S = bl_next(t, S...)[1:5]; push!(o, (S[1], S[2])); end; o; end
function tex()
    D = mkpath(joinpath(TEX, "data")); H, L, U, M, P, Q, S, G, A, W = keysof.(("horizon", "lyapunov", "uniform", "memory", "precision", "predict", "sts", "light", "apsk", "poster")); f3(x) = @sprintf("%.3f", x)
    dat(n, h, c...) = open(o -> (println(o, h); for r in zip(c...); println(o, join(r, " ")); end), joinpath(D, "billiards_$n.dat"), "w")
    dat("runs", "k poster ours", H["k"], [x > 0 ? x : NaN for x in H["tail_poster"]], [x > 0 ? x : NaN for x in H["tail_ours"]]); dat("lyap", "r len col", L["r"], L["len"], L["col"]); jm(r) = findfirst(==(r), M["r"]); dat("memory", "n pa pb ub uc", M["n"], abs.(M["p"][jm(0.4)]), abs.(M["p"][jm(R1)]), abs.(M["u"][jm(R1)]), abs.(M["u"][jm(0.84)]))
    dat("precision", "b poster ours", P["b"], P["poster"], P["ours"]); dat("predict", "k poster ours", Q["k"], Q["poster"], Q["ours"]); dat("apsk", "photons a b", A["photons"], A["err_2x8"], A["err_4x16"])
    q(o) = (first.(o), last.(o)); h = sqrt(3) / 2
    dat("orbit_free", "# x y", q(orbit(bl_regular(6, R0), (-0.37, 0.43 - 0.0, 1.0, 0.0, -1), 40))...); dat("orbit_hex", "# x y", q(orbit(bl_regular(6, 0.74), bl_state(bl_regular(6, 0.74), 1 / 12, h), 6))...); dat("orbit_ours", "# x y", q(orbit(bl_regular(6, R1), bl_state(bl_regular(6, R1), 0.05, 0.31), 60))...); dat("orbit_poster", "# x y", q(orbit(bl_regular(6, R0), bl_state(bl_regular(6, R0), 0.05, 0.31), 60))...)
    i0 = findfirst(==(R0), L["r"]); i1 = findfirst(==(R1), L["r"]); e(x, d = 0) = (k = floor(Int, log10(abs(x))); @sprintf("%.*f\\times10^{%d}", d, x / 10.0^k, k))
    N = ["dhex" => @sprintf("%.4f", H["d6"]), "dsq" => @sprintf("%.4f", H["d4"]), "dtri" => @sprintf("%.4f", H["d3"]), "runsPoster" => H["longest"][findfirst(==(R0), H["r"])], "runsOurs" => H["longest"][findfirst(==(R1), H["r"])], "tailExp" => @sprintf("%.2f", H["tail_exponent"]),
         "lamPoster" => f3(L["len"][i0]), "lamOurs" => f3(L["len"][i1]), "lamcPoster" => f3(L["col"][i0]), "lamcOurs" => f3(L["col"][i1]), "bitsPoster" => @sprintf("%.2f", L["col"][i0] / log(2)), "bitsOurs" => @sprintf("%.2f", L["col"][i1] / log(2)), "pathOurs" => f3(L["path"][i1]), "pathDev" => e(L["path_dev_max"]), "lamZero" => e(L["len"][1]),
         "pvalU" => f3(U["ours_pval_u"]), "pvalP" => f3(U["ours_pval_p"]), "ratioOurs" => @sprintf("%.4f\\pm%.4f", U["ours_ratio"], U["ours_ratio_err"]), "ratioPoster" => @sprintf("%.4f\\pm%.4f", U["poster_ratio"], U["poster_ratio_err"]), "pvalPosterU" => f3(U["poster_pval_u"]), "pvalPosterP" => f3(U["poster_pval_p"]),
         "memPoster" => e(M["p"][jm(0.4)][findfirst(==(64), M["n"])], 1), "memFloor" => e(1 / sqrt(3.2e7), 1), "cornerOurs" => @sprintf("%.0f", M["corner_time"][1]), "cornerEighty" => @sprintf("%.0f", M["corner_time"][2]), "cornerWide" => @sprintf("%.0f", M["corner_time"][3]), "shareNear" => @sprintf("%.0f", 100M["share"][jm(R1)][1]), "shareFar" => @sprintf("%.0f", 100M["share"][jm(R1)][4]), "precMin" => @sprintf("%.2f", minimum(P["ours"])), "precMax" => @sprintf("%.2f", maximum(P["ours"])), "slopePoster" => @sprintf("%.2f", Q["poster_slope"]), "slopeOurs" => @sprintf("%.2f", Q["ours_slope"]), "ratePoster" => @sprintf("%.2f", Q["poster_rate"]), "rateOurs" => @sprintf("%.2f", Q["ours_rate"]), "predTwentyFour" => Q["ours"][findfirst(==(24), Q["k"])], "predFortyEight" => Q["ours"][findfirst(==(48), Q["k"])],
         "chiJulia" => @sprintf("%.1f", W["chi2_julia"]), "chiTen" => @sprintf("%.1f", W["chi2_bill10"]), "chiSixty" => @sprintf("%.1f", W["chi2_bill60"]), "pJulia" => f3(W["pval_julia"]), "pTen" => e(W["pval_bill10"]), "pSixty" => f3(W["pval_bill60"]), "piLead" => @sprintf("%.4f", W["pi_ours_lead"]), "zLead" => @sprintf("%+.0f", W["z_ours_lead"]), "piLow" => @sprintf("%.4f", W["pi_ours_low"]), "zLow" => @sprintf("%+.1f", W["z_ours_low"]), "zPosterLead" => @sprintf("%+.0f", W["z_poster_lead"]),
         "HminA" => @sprintf("%.3f", A["Hmin_2x8"]), "HminB" => @sprintf("%.3f", A["Hmin_4x16"]), "ringA" => f3(A["rings_2x8"][1]), "errAk" => @sprintf("%.1f", 100A["err_2x8"][3]), "errBk" => @sprintf("%.1f", 100A["err_4x16"][3]), "side" => @sprintf("%.0f", G["side"]), "disc" => @sprintf("%.1f", R1 * G["side"]), "rOurs" => R1]
    for (j, s) in enumerate(("A", "B", "C", "D")); append!(N, ["neff$s" => f3(G["neff"][j]), "ng$s" => f3(G["ng"][j]), "R$s" => f3(G["R"][j]), "bounces$s" => @sprintf("%.0f", G["bounces"][j]), "tau$s" => @sprintf("%.2f", G["tau_ps"][j]), "Q$s" => @sprintf("%.0f", G["Q"][j]), "dnu$s" => @sprintf("%.0f", G["dnu_GHz"][j]), "dT$s" => @sprintf("%.0f", G["dT"][j]), "port$s" => @sprintf("%.0f", 100G["port"][j]), "modes$s" => @sprintf("%.0f", G["modes"][j]), "stretch$s" => @sprintf("%.1f", G["stretch_bits"][j]), "ehr$s" => @sprintf("%.1f", G["ehrenfest"][j]), "tir$s" => @sprintf("%.0f", 100G["tir_loss"][j]), "gap$s" => @sprintf("%.1f", G["gap"][j]), "gapw$s" => @sprintf("%.1f", G["gap"][j] * G["neff"][j] / parse(Float64, match(r"(\d+) nm", G["names"][j])[1]) * 1e3), "spacing$s" => @sprintf("%.1f", G["spacing_GHz"][j]), "overlap$s" => @sprintf("%.0f", G["dnu_GHz"][j] / G["spacing_GHz"][j])]); end
    append!(N, ["laserGHz" => @sprintf("%.0f", G["laser_GHz_K"]), "laserK" => @sprintf("%.0f", G["laser_dT"])])
    open(joinpath(TEX, "billiards_numbers.tex"), "w") do o; println(o, "% written by julia/MetaFD/scripts/96_billiard.jl tex; do not edit"); for (k, v) in N; println(o, "\\newcommand{\\bl", k, "}{\\ensuremath{", v, "}}"); end; end
    row(o, c...) = println(o, join(c, " & "), " \\\\")
    open(o -> for (j, r) in enumerate(L["r"]); r in (0.0, 0.1, 0.2, 0.4, 0.6, 0.7, 0.75, 0.76, 0.8, 0.84) && row(o, @sprintf("%.2f", r), @sprintf("%.4f", L["path"][j]), f3(L["len"][j]), f3(L["col"][j]), @sprintf("%.2f", L["col"][j] / log(2)), r < 0.75 ? "no" : "yes"); end, joinpath(TEX, "billiards_tab_lyap.tex"), "w")
    open(o -> for i in eachindex(G["corner_T"]); row(o, @sprintf("\\ensuremath{%.0f}", G["corner_T"][i]), (@sprintf("\\ensuremath{%+.2f}", G[k][i]) for k in ("corner_cavity", "corner_laser", "corner_net"))...); end, joinpath(TEX, "billiards_tab_corner.tex"), "w")
    println("wrote LaTeX/billiards_numbers.tex, three tables, ", 10, " data files")
end
const SECT = (; horizon, lyapunov, uniform, light, memory, precision, predict, sts, apsk, poster, tex)     # memory needs light, light and predict need lyapunov
w = isempty(ARGS) ? ["all"] : ARGS
for s in (w == ["all"] ? keys(SECT) : Symbol.(w)); SECT[s](); end
