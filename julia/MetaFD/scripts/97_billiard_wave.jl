# Sinai billiard in a hexagonal photonic cavity, stage 2: waves (src/billiard_wave.jl) against rays (src/billiard.jl, checked against DynamicalBilliards.jl),
# and the full NIST suite (src/billiard_nist.jl).
#   julia -t auto --project=. scripts/97_billiard_wave.jl [exact|raywave|levels|ports|gain|entropy|kerr|nist|keyflip|field|tex|all]
# gain and entropy need ports; raywave needs `96_billiard.jl lyapunov`. Writes results/billiard/<section>.txt and keys_<section>.toml; `tex` turns them into
# LaTeX/billiards_wave_numbers.tex, tables and LaTeX/data/billiards_*.dat. Run the sections separately: on a busy 8-core machine with
# 4 to 9 threads each, exact, levels, gain and nist take 3 to 5 min, ports 8, kerr about 15, raywave about 30 (most of it for the shortest wavelength), the others below 1.
# Units: side = 1, index of the medium = 1; one unit of time is 30 um x 2.139 / c = 0.21 ps for the group. Two-dimensional model with the effective index.
ENV["GKSwstype"] = "100"
using MetaFD, Printf, TOML, Random, Statistics, FFTW, SpecialFunctions, JLD2, KernelAbstractions, Plots
for f in ("billiard.jl", "billiard_wave.jl", "billiard_nist.jl"); include(joinpath(@__DIR__, "..", "src", f)); end
const OUT = mkpath(joinpath(@__DIR__, "..", "results", "billiard")); const TEX = joinpath(@__DIR__, "..", "..", "..", "LaTeX"); const CACHE = joinpath(OUT, "cache_ports.jld2")
function section(f, name)
    t0 = time(); io = IOBuffer(); K = Dict{String, Any}(); f((a...) -> println(io, a...), K); s = "# $name\n" * String(take!(io))
    write(joinpath(OUT, "$name.txt"), s); open(o -> TOML.print(o, K; sorted = true), joinpath(OUT, "keys_$name.toml"), "w"); println(s, @sprintf("[%s: %.0f s]", name, time() - t0)); flush(stdout)
end
keysof(n) = TOML.parsefile(joinpath(OUT, "keys_$n.toml"))
tmap(f, xs) = (o = Vector{Any}(undef, length(xs)); Threads.@threads :dynamic for i in eachindex(xs); o[i] = f(xs[i]); end; [o...])
const LAM0 = 0.94; const NEFF = 1.872; const NG = 2.139; const SIDE = 30.0; const LAM = LAM0 / NEFF / SIDE; const OM = 2π / LAM; const NM = bl_metal_n(:Cu, LAM0); const WALL = bw_metal(NEFF, NM, OM)
const T76 = bl_regular(6, 0.76); const PW = 1 / SIDE
const FEEDS = [BWPort(k + 0.22, PW) for k in 0:5]; const READS = [[BWPort(k + 0.78, PW) for k in 0:5]; [BWPort(k + 0.40, PW) for k in (0, 1, 3, 4)]]; const PORTS = [FEEDS; READS]
fit(x, y) = (m = mean(x); b = sum((x .- m) .* (y .- mean(y))) / sum(abs2, x .- m); (b, mean(y) - b * m))
centroid(C, S) = ((id, e) = bw_density(S, C); s = sum(e); (sum(bw_xy(C.G, I)[1] * v for (I, v) in zip(id, e)) / s, sum(bw_xy(C.G, I)[2] * v for (I, v) in zip(id, e)) / s))

exact() = section("exact") do say, K
    say("Mirror walls against exact eigenvalues. Equilateral triangle (Lame): k^2 = (4 pi / 3)^2 (m^2 + m n + n^2); relative error of k^2 of levels 1, 2, 6, 12")
    ex = sort([(4π / 3)^2 * (m^2 + m * n + n^2) for m in 1:8 for n in 1:8]); Ns = [20, 40, 80, 160]; K["N"] = Ns
    Q = tmap(N -> (v = bw_eigs(bw_matrix(BWGrid(BWDomain(bl_regular(3, 0.0)), 1 / N))[1], 0.0, 60); [v[i] / ex[i] - 1 for i in (1, 2, 6, 12)]), Ns)
    for (N, q) in zip(Ns, Q); say(@sprintf("  %4d cells per side: ", N), join([@sprintf("%+.2e", x) for x in q], "  ")); end
    K["tri1"] = first.(Q); K["tri12"] = last.(Q); K["order"] = -fit(log.(Ns), log.(abs.(last.(Q))))[1]; say(@sprintf("  order of convergence of level 12: %.2f", K["order"]))
    hx = tmap(N -> sqrt(bw_eigs(bw_matrix(BWGrid(BWDomain(bl_regular(6, 0.0)), 1 / N))[1], 0.0, 40)[1]), [Ns; 320]); K["hex"] = hx; say("Hexagon, lowest k (literature 2.674946): ", join([@sprintf("%.6f", x) for x in hx], ", "), " at ", join([Ns; 320], ", "), " cells per side")
    say("Copper wall: power reflectance of a wide beam (waist 0.09) against Fresnel, wall along the grid and wall at 60 degrees to it"); K["ppw"] = [11, 16]; K["refl"] = Vector{Float64}[]; t = bl_regular(6, 0.0)
    for ppw in (11, 16); r = Float64[]
        for (wall, al) in ((1, -π / 2), (2, -π / 6)), th in (0, 30, 60)
            C = BWCavity(t, LAM / ppw; wall = WALL); d = al + deg2rad(th); vx, vy = cos(d), sin(d); D = 0.32; p = bw_pulse((t.vx[wall] + t.vx[wall+1]) / 2 - D * vx, (t.vy[wall] + t.vy[wall+1]) / 2 - D * vy, vx, vy, 0.09, 0.08, LAM)
            S = BWState(C, (x, y) -> p(x, y, 0.0), (x, y) -> p(x, y, -C.dt)); e0 = bw_energy(S, C); while S.t < 2D; bw_step!(S, C); end
            R = bw_energy(S, C) / e0; F = bl_fresnel(NEFF, NM, deg2rad(th), :E); push!(r, R - F); say(@sprintf("  %2d points per wavelength, wall %d, %2d deg: %.4f, Fresnel %.4f, difference %+.4f", ppw, wall, th, R, F, R - F))
        end; push!(K["refl"], r); end
    K["refl_max"] = maximum(abs, K["refl"][1]); C = BWCavity(T76, LAM / 11); p = bw_pulse(0.4375, 0.7578, cos(0.7), sin(0.7), 0.04, 0.05, LAM); S = BWState(C, (x, y) -> p(x, y, 0.0), (x, y) -> p(x, y, -C.dt)); e0 = bw_energy(S, C)
    m = 0.0; for i in 1:10_000; bw_step!(S, C); i % 1000 == 0 && (m = max(m, abs(bw_energy(S, C) / e0 - 1))); end; K["drift"] = m; say(@sprintf("Mirror cavity with disc, 10 000 steps: relative change of the energy %.1e", m))
end

"Centroids of a pulse in the mirror cavity from the solver of this package (MetaFD.FDTD2D, staircase walls)."
function engine(scheme, ppw, L, w, l, ts)
    x0, y0, vx, vy = L; h = LAM / ppw; D = BWDomain(T76); G = BWGrid(D, h); e = [G.inside[i, j] ? 1.0 : Inf for i in 1:G.nx, j in 1:G.ny, k in 1:1]; st = FDTD2D(CPU(), Float64, e, h; scheme, periodic_x = false, npml_y = 0); p = bw_pulse(x0, y0, vx, vy, w, l, LAM); X(i) = G.x0 + (i - 1) * h; Y(j) = G.y0 + (j - 1) * h
    for j in 1:G.ny, i in 1:G.nx; G.inside[i, j] && (st.Ez[i, j, 1] = p(X(i), Y(j), 0.0)); st.Hx[i, j, 1] = vy * p(X(i), Y(j) + h / 2, -st.dt / 2); st.Hy[i, j, 1] = -vx * p(X(i) + h / 2, Y(j), -st.dt / 2); end
    map(ts) do t
        while st.t < t; step!(st); end; s = 0.0; a = 0.0; b = 0.0
        for j in 2:G.ny, i in 2:G.nx; G.inside[i, j] || continue; v = st.Ez[i, j, 1]^2 + (st.Hx[i, j, 1]^2 + st.Hx[i, j-1, 1]^2 + st.Hy[i, j, 1]^2 + st.Hy[i-1, j, 1]^2) / 2; s += v; a += v * X(i); b += v * Y(j); end; (a / s, b / s)
    end
end
raywave() = section("raywave") do say, K
    L = keysof("lyapunov"); i = findfirst(==(0.76), L["r"]); lyp = L["len"][i]; n = 8; g = Xoshiro(5); dt = 0.05; TT = 2.5; ts = collect(dt:dt:TT)
    starts = [(φ = 2π * rand(g); r = 0.875 .+ 0.01 * randn(g); (r * cos(π / 3), r * sin(π / 3), cos(φ), sin(φ))) for _ in 1:n]; F = [2.0, 1.0, 0.5, 0.25]; K["factor"] = F; K["t"] = ts; K["n"] = n; D0 = 0.2; K["threshold"] = D0
    say("Gaussian pulses in the mirror cavity (disc 0.76), $n launches in one corner, waist 0.04 sqrt(lambda / lambda_0), length 0.05; distance between the centroid of the wave energy and")
    say("(a) the ray with the same start, (b) 20 000 classical particles with the position and angle spread of the beam. Median over the launches. lambda_0 = $(@sprintf("%.5f", LAM)) sides (940 nm).")
    dist(a, b) = hypot.(first.(a) .- b[1], last.(a) .- b[2]); K["ray"] = Vector{Float64}[]; K["bundle"] = Vector{Float64}[]; K["dep"] = Float64[]; K["dep_err"] = Float64[]; K["dep_bundle"] = Float64[]; K["bundle_max"] = Float64[]
    dep(d) = (k = findfirst(>(D0), d); k === nothing ? TT : k == 1 ? ts[1] : ts[k-1] + dt * (D0 - d[k-1]) / (d[k] - d[k-1]))
    for f in F
        lam = LAM * f; w = 0.04sqrt(f); C = BWCavity(T76, lam / 11); R = Vector{Float64}[]; B = Vector{Float64}[]; Z = Vector{Float64}[]
        for s in starts
            p = bw_pulse(s..., w, 0.05, lam); S = BWState(C, (x, y) -> p(x, y, 0.0), (x, y) -> p(x, y, -C.dt)); c = [(while S.t - C.dt / 2 < t; bw_step!(S, C); end; centroid(C, S)) for t in ts]
            r = bw_bundle(T76, s..., w, 0.05, lam, ts; blur = false); b = bw_bundle(T76, s..., w, 0.05, lam, ts); push!(R, dist(c, r)); push!(B, dist(c, b)); push!(Z, hypot.(r[1] .- b[1], r[2] .- b[2]))
        end
        med(Q) = [median(q[k] for q in Q) for k in eachindex(ts)]; d = dep.(R); push!(K["ray"], med(R)); push!(K["bundle"], med(B)); push!(K["dep"], mean(d)); push!(K["dep_err"], std(d) / sqrt(n)); push!(K["dep_bundle"], mean(dep.(Z))); push!(K["bundle_max"], maximum(maximum.(B)))
        say(@sprintf("  lambda / lambda_0 = %.2f: wave leaves the ray (distance %.1f) after %.2f +- %.2f sides; the classical bundle does after %.2f; largest wave - bundle distance in any launch %.3f", f, D0, K["dep"][end], K["dep_err"][end], K["dep_bundle"][end], K["bundle_max"][end]))
    end
    sl = fit(log.(1 ./ F), K["dep"])[1]; K["slope"] = sl; K["slope_theory"] = 1 / 2lyp; K["slope_bundle"] = fit(log.(1 ./ F), K["dep_bundle"])[1]
    say(@sprintf("  growth of that time with ln(1/lambda): %.3f (classical bundle %.3f); 1 / (2 x exponent %.3f) = %.3f", sl, K["slope_bundle"], lyp, 1 / 2lyp)); say("   t      ray, bundle for each wavelength"); for k in 4:4:length(ts); say(@sprintf("  %.2f  ", ts[k]), join([@sprintf("  %.3f %.3f", a[k], b[k]) for (a, b) in zip(K["ray"], K["bundle"])])); end
    say("Directly against orbits computed by DynamicalBilliards.jl (disc 0.4, waist 0.05): distance of the wave centroid from the middle of flights 1, 2, ..."); K["db"] = Vector{Float64}[]
    for o in [q for q in TOML.parsefile(joinpath(@__DIR__, "..", "test", "fixtures", "billiard_dynamicalbilliards.toml"))["orbits"] if q["r"] == 0.4][2:3]
        T = cumsum(o["t"]); x, y, φ = o["start"]; C = BWCavity(bl_regular(6, 0.4), LAM / 11); p = bw_pulse(x, y, cos(φ), sin(φ), 0.05, 0.04, LAM); S = BWState(C, (x, y) -> p(x, y, 0.0), (x, y) -> p(x, y, -C.dt))
        d = map(2:5) do i; while S.t - C.dt / 2 < (T[i] + T[i-1]) / 2; bw_step!(S, C); end; c = centroid(C, S); hypot(c[1] - (o["x"][i] + o["x"][i-1]) / 2, c[2] - (o["y"][i] + o["y"][i-1]) / 2); end; push!(K["db"], d); say("  ", join([@sprintf("%.4f", v) for v in d], "  ")); end
    te = [0.2, 0.4, 0.6, 0.8, 1.0]; K["engine_t"] = te; q = bw_bundle(T76, starts[1]..., 0.04, 0.05, LAM, te); C = BWCavity(T76, LAM / 11); p = bw_pulse(starts[1]..., 0.04, 0.05, LAM); S = BWState(C, (x, y) -> p(x, y, 0.0), (x, y) -> p(x, y, -C.dt)); c = [(while S.t - C.dt / 2 < t; bw_step!(S, C); end; centroid(C, S)) for t in te]
    say("The general solver of this package (staircase walls) on launch 1 at t = ", join(te, ", "), ": distance to the classical bundle"); K["engine_true"] = dist(c, q); say("  true walls, 11 points per wavelength      ", join([@sprintf("%.4f", x) for x in dist(c, q)], "  "))
    for sc in (:yee2, :compact4), pp in (11, 22); d = dist(engine(sc, pp, starts[1], 0.04, 0.05, te), q); K["engine_$(sc)_$pp"] = d; say(@sprintf("  %-9s staircase, %d points per wavelength ", sc, pp), join([@sprintf("%.4f", x) for x in d], "  ")); end
end

levels() = section("levels") do say, K
    say("Level spacings of the closed cavity in one symmetry class (one twelfth of the hexagon, mirrors on both axes). s = spacing of the unfolded levels N(k^2) = A k^2/4pi - L k/4pi + c."); K["r"] = [0.0, 0.4, 0.76]; K["count"] = Int[]; K["wig"] = Float64[]; K["poi"] = Float64[]; K["pw"] = Float64[]; K["pp"] = Float64[]; K["r1"] = Float64[]
    Q = tmap(K["r"]) do r
        local A, P, N, k2, h, M, L, x, d, s, ex                                                        # A and N are also names of the enclosing function: without this the threads share them
        A = (3sqrt(3) / 2 - π * r^2) / 12; P = sqrt(3) / 2 - r + 1 - r + 0.5 + r * π / 6; N = 700; k2 = 4π / A * (N + P * sqrt(4π * N / A) / 4π); h = 2π / sqrt(k2) / 16
        if r == 0; ex = sort([(4π / 3)^2 * (m^2 + m * n + n^2) for m in 1:200 for n in 1:m-1]); L = (levels = filter(<(k2), ex), count = count(<(k2), ex)); W0(e) = A * e / 4π - P * sqrt(e) / 4π; x = W0.(L.levels); d = x .- (eachindex(x) .- 0.5); s = diff(x[51:end]); return (L.count, s ./ mean(s), mean(d), std(d)); end      # exact, with multiple levels
        M, _ = bw_matrix(BWGrid(bw_wedge(r), h)); L = bw_levels(M, k2; m = 200, dens = A / 4π)
        length(L.levels) == L.count || error("levels missed: $(length(L.levels)) of $(L.count)"); W(e) = A * e / 4π - P * sqrt(e) / 4π; x = W.(L.levels); d = x .- (eachindex(x) .- 0.5); s = diff(x[51:end]); (L.count, s ./ mean(s), mean(d), std(d))
    end
    for (r, q) in zip(K["r"], Q); s = q[2]; a = bw_ks(s, bw_wigner); b = bw_ks(s, bw_poisson); u = [min(s[i], s[i+1]) / max(s[i], s[i+1], 1e-300) for i in 1:length(s)-1]; push!(K["count"], q[1]); push!(K["wig"], a.D); push!(K["poi"], b.D); push!(K["pw"], a.p); push!(K["pp"], b.p); push!(K["r1"], mean(u))
        say(@sprintf("  disc %.2f: %d levels (disc 0: exact formula, others: checked by the inertia of the matrix), smooth count off by %.2f +- %.2f; distance from Wigner %.3f (p = %.2g), from Poisson %.3f (p = %.2g); mean ratio of neighbours %.3f (random matrices 0.531, Poisson 0.386)", r, q[1], q[3], q[4], a.D, a.p, b.D, b.p, mean(u))); end
    e = 0:0.25:4; K["bins"] = collect(e[1:end-1] .+ 0.125); for (nm, j) in (("h0", 1), ("h40", 2), ("h76", 3)); s = Q[j][2]; K[nm] = [count(x -> a <= x < a + 0.25, s) / length(s) / 0.25 for a in e[1:end-1]]; end
    N = [(M = bw_matrix(BWGrid(bw_wedge(0.76), LAM / p))[1]; (bw_eigs(M, OM^2, 60))) for p in (16, 24)]; v = [x[argmin(abs.(x .- OM^2)) .+ (-5:5)] for x in N]; A = (3sqrt(3) / 2 - π * 0.76^2) / 12; K["level_shift"] = maximum(abs, v[1] .- v[2]) * A / 4π
    say(@sprintf("  Grid check at 940 nm: 11 levels move by at most %.3f of a mean spacing between 16 and 24 points per wavelength", K["level_shift"]))
end

"Impulse responses of the 16 ports for the six feeds, and the energy each port absorbs."
function responses(; ppw = 11, Tmax = 45.0, feeds = 1:6)
    C = BWCavity(T76, LAM / ppw; wall = WALL, ports = PORTS); nt = floor(Int, Tmax / C.dt); np = length(PORTS); Y = zeros(nt, np, length(feeds)); P = zeros(np, length(feeds)); τ = 0.02; x = [exp(-((i * C.dt - 0.1) / τ)^2) * cos(OM * (i * C.dt - 0.1)) for i in 0:nt-1]
    for (jf, f) in enumerate(feeds); S = BWState(C); o = zeros(np); a = zeros(np); for i in 1:nt; a[f] = x[i]; bw_step!(S, C, a, o); Y[i, :, jf] = o; for m in C.pe; P[C.port[m], jf] += C.dt * C.G.h * S.q[m]^2 / C.G.edges[m].c; end; end; end
    (Y = Y, x = x, dt = C.dt, P = P, Ein = sum(abs2, x) * C.dt)
end
"Rays from the feed ports with the position and angle spread of the port mode, metal loss by Fresnel, ports that absorb (their own reflection included): share of the light in each port."
function rayports(f; n = 400_000, rng = Xoshiro(f))
    h = zeros(length(PORTS)); P = PORTS[f]; k = OM; w = P.w; ps = range(-0.999, 0.999; length = 4001); a = [(u = k * w * p / 2; abs(abs(2u) - π) < 1e-6 ? 0.25 : cos(u)^2 / (1 - (2u / π)^2)^2) for p in ps]; cdf = cumsum(a) ./ sum(a)
    for _ in 1:n
        s = 0.0; while true; s = rand(rng) - 0.5; rand(rng) < cospi(s)^2 && break; end; p = ps[min(searchsortedfirst(cdf, rand(rng)), 4001)]; S = bl_state(T76, (P.s + s * w) / 6, p); g = 1.0
        while g > 1e-3
            x, y, vx, vy, wl, τ, c = bl_next(T76, S...); S = (x, y, vx, vy, wl); if wl > 0; u, q = bl_birkhoff(T76, S); c = sqrt(max(0.0, 1 - q^2)); j = findfirst(R -> abs(6u - R.s) < R.w / 2, PORTS); if j !== nothing; r = ((1 - c) / (1 + c))^2; h[j] += g * (1 - r); g *= r; continue; end; end
            g *= bl_fresnel(NEFF, NM, acos(min(c, 1.0)), :E)
        end
    end
    h ./ n
end
ports() = section("ports") do say, K
    R = responses(); jldsave(CACHE; R.Y, R.x, R.dt, R.P, R.Ein); nt = length(R.x); X = tmap(rayports, 1:6); W = R.P ./ R.Ein; back = [sum(abs2, R.Y[:, f, f]) * R.dt / R.Ein for f in 1:6]
    say("Six feeds, ten readings, ports of 1 um, copper walls, $nt steps of $(@sprintf("%.2e", R.dt)). Share of the light of each feed that ends in the ports: wave, rays")
    A = [f == p ? NaN : W[p, f] for p in 1:16, f in 1:6]; B = [f == p ? NaN : X[f][p] for p in 1:16, f in 1:6]; i = findall(!isnan, vec(A)); a = vec(A)[i]; b = vec(B)[i]; K["wave"] = a; K["rays"] = b; K["corr"] = cor(a, b); K["corr_log"] = cor(log.(a), log.(b)); K["wave_total"] = sum(a) / 6; K["ray_total"] = sum(b) / 6; K["ratio_scatter"] = std(log.(a ./ b))
    say(@sprintf("  all other ports together, mean over feeds: wave %.3f, rays %.3f; correlation over the %d port pairs %.3f (of the logarithms %.3f), scatter of the ratio %.0f %%", K["wave_total"], K["ray_total"], length(a), K["corr"], K["corr_log"], 100 * K["ratio_scatter"]))
    e = [sum(abs2, R.Y[round(Int, t / R.dt)+1:round(Int, (t + 1) / R.dt), 7:16, :]) for t in 0:43]; K["decay_t"] = collect(0.5:43.5); K["decay"] = e ./ maximum(e); s = fit(3.5:9.5, log.(e[4:10]))[1]; l = fit(25.5:43.5, log.(e[26:44]))[1]; K["loss"] = -s; K["loss_late"] = -l
    t = T76; q = 1 - bl_reflect(NEFF, NM, :E) + 16PW / (t.per + 2π * t.r); K["loss_ray"] = q / bl_mean_path(t); say(@sprintf("  decay of the energy in the readings: rate %.3f per side at 3 to 10 sides, %.3f after 25 sides; ergodic rays %.3f", -s, -l, K["loss_ray"]))
    H, om = spectrum(R, 0.0); K["nf"] = length(om); lw = K["loss"]; I = abs2.(H); sp = max(1, round(Int, 2lw / (om[2] - om[1]))); c = [mean(I[:, p, f] .^ 2) / mean(I[:, p, f])^2 - 1 for p in 1:10, f in 1:6]; K["contrast"] = mean(c); K["contrast_sd"] = std(c)
    pi_ = Float64[]; pp = Float64[]; for p in 1:10, f in 1:6; x = I[1:sp:end, p, f]; push!(pi_, bw_ks(x ./ mean(x), v -> 1 - exp(-v)).p); push!(pp, bw_ks(mod.(angle.(H[1:sp:end, p, f]), 2π) ./ 2π, identity).p); end; K["samples"] = length(1:sp:size(H, 1)); K["int_ok"] = count(>=(0.01), pi_); K["pha_ok"] = count(>=(0.01), pp)
    say(@sprintf("  transfer amplitudes over +-10 %% in frequency, one sample every two line widths (%d per pair): intensity contrast %.2f +- %.2f over the 60 pairs (exponential law: 1);", K["samples"], K["contrast"], K["contrast_sd"])); say("  pairs that pass a Kolmogorov-Smirnov test at 1 %: exponential intensity $(K["int_ok"]) of 60, uniform phase $(K["pha_ok"]) of 60")
    z = vec([H[k, p, f] / sqrt(mean(I[:, p, f])) for k in 1:sp:size(H, 1), p in 1:10, f in 1:6]); e = 0:0.25:4; K["bins"] = collect(e[1:end-1] .+ 0.125); K["hist"] = [count(v -> a <= abs2(v) < a + 0.25, z) / length(z) / 0.25 for a in e[1:end-1]]; say(@sprintf("  mean square of the normalised amplitudes without complex conjugate |<z^2>| = %.3f (circular: 0)", abs(mean(z .^ 2)))); K["circ"] = abs(mean(z .^ 2))
end
"Transfer functions reading x feed over +-10 % around the carrier, for a uniform power gain `g` per side: the response is multiplied by exp(g t / 2)."
function spectrum(R, g; band = 0.1); nt = length(R.x); N = nextpow(2, nt); t = (0:nt-1) .* R.dt; X = fft([R.x; zeros(N - nt)]); om = 2π .* (0:N-1) ./ (N * R.dt); k = findall(w -> abs(w / OM - 1) < band, om); H = zeros(ComplexF64, length(k), 10, 6)
    for p in 1:10, f in 1:6; H[:, p, f] = fft([R.Y[:, 6+p, f] .* exp.(g / 2 .* t); zeros(N - nt)])[k] ./ X[k]; end; H, om[k]; end
loadports() = (d = load(CACHE); (Y = d["Y"], x = d["x"], dt = d["dt"], P = d["P"], Ein = d["Ein"]))

gain() = section("gain") do say, K
    R = loadports(); L = keysof("ports"); say(@sprintf("Pumped medium with power gain g per side. Losses %.3f per side = %.0f /cm at a side of %.0f um; the slowest decay seen is %.3f: lasing starts near there.", L["loss"], L["loss"] / SIDE * 1e4, SIDE, L["loss_late"])); K["loss_cm"] = L["loss"] / SIDE * 1e4; K["thr_cm"] = L["loss_late"] / SIDE * 1e4
    c = BWCavity(T76, LAM / 11; wall = WALL, ports = PORTS, gain = 0.2); nt = round(Int, 8 / c.dt); S = BWState(c); o = zeros(16); a = zeros(16); Y = zeros(nt, 10); for i in 1:nt; a[1] = R.x[i]; bw_step!(S, c, a, o); Y[i, :] = o[7:16]; end; z = R.Y[1:nt, 7:16, 1] .* exp.(0.1 .* ((0:nt-1) .* c.dt .- 0.1)); K["identity"] = norm(Y - z) / norm(z)
    say(@sprintf("  check: simulated response with g = 0.2 against exp(g t / 2) x the response without gain, eight sides: relative difference %.1e", K["identity"])); gs = [0.0, 0.05, 0.1, 0.15, 0.2, 0.25]; K["g"] = Float64[]; K["amp"] = Float64[]; K["coll"] = Float64[]; K["corr"] = Float64[]; K["width"] = Float64[]; H0, om = spectrum(R, 0.0); ℓ = bl_mean_path(T76)
    for g in gs
        g < 0.8L["loss_late"] || continue; H, _ = spectrum(R, g); I = sum(abs2, H); k0 = argmin(abs.(om .- OM)); h0 = H0[k0, :, :]; h = H[k0, :, :]; cr = abs(dot(h0, h)) / norm(h0) / norm(h); lt = 1 / (L["loss"] - g)
        ac(d) = abs(sum(conj.(H[1:end-d, :, :]) .* H[1+d:end, :, :])) / I * size(H, 1) / (size(H, 1) - d); d = findfirst(d -> ac(d)^2 < 0.5, 1:size(H, 1)÷4); w = d * (om[2] - om[1]); push!(K["g"], g); push!(K["amp"], I / sum(abs2, H0)); push!(K["coll"], lt / ℓ); push!(K["corr"], cr); push!(K["width"], w)
        say(@sprintf("  g = %.2f (%4.0f /cm): light lasts %.0f collisions, mean power at the readings x %.2f, frequency that halves the pattern correlation %.3f, similarity to the pattern without gain %.2f", g, g / SIDE * 1e4, lt / ℓ, I / sum(abs2, H0), w, cr))
    end
    say("Saturation: narrow-band pulse (length 4 sides) in feed 1, g = 0.2, local saturation. Peak input over saturation level, energy gain at the readings, similarity to the unsaturated output"); K["sat_in"] = Float64[]; K["sat_gain"] = Float64[]; K["sat_corr"] = Float64[]
    run1(A, g, sat) = (c = BWCavity(T76, LAM / 11; wall = WALL, ports = PORTS, gain = g, sat, om = OM); S = BWState(c); o = zeros(16); a = zeros(16); n = round(Int, 14 / c.dt); Y = zeros(n, 10); for i in 1:n; t = (i - 1) * c.dt; a[1] = A * exp(-((t - 5) / 2)^2) * cos(OM * (t - 5)); bw_step!(S, c, a, o); Y[i, :] = o[7:16] ./ A; end; Y)
    y0 = run1(1.0, 0.0, Inf); y1 = run1(1.0, 0.2, Inf); for x in (0.0, 1.0, 10.0, 100.0, 1000.0); y = x == 0 ? y1 : run1(1.0, 0.2, 2 / PW / x / 2); push!(K["sat_in"], x); push!(K["sat_gain"], sum(abs2, y) / sum(abs2, y0)); push!(K["sat_corr"], abs(dot(y, y1)) / norm(y) / norm(y1)); say(@sprintf("  %6.0f: %.3f  %.4f", x, K["sat_gain"][end], K["sat_corr"][end])); end
end

"Reading of the ten ports for challenges (six phases of `b` bits), normalised so that every port has mean power 1 over the challenges."
function frames(h, n; b = 8, rng = Xoshiro(1)); s = [1 / norm(h[p, :]) for p in 1:10]; [(c = [cispi(2rand(rng, 0:2^b-1) / 2^b) for _ in 1:6]; s .* (h * c)) for _ in 1:n]; end
entropy() = section("entropy") do say, K
    R = loadports(); H, om = spectrum(R, 0.0); h = H[argmin(abs.(om .- OM)), :, :]; K["cond"] = cond(h); g = Xoshiro(3); say("Symbols of the simulated cavity at 940 nm, 2 rings x 8 sectors, ten readings per frame, a new random challenge (six phases of 8 bits) for each frame, no noise.")
    F = frames(h, 100_000; rng = g); s = [bl_apsk(x, 2, 8) for f in F for x in f]; K["mcv"] = bw_mcv(s); K["ttuple"] = bw_ttuple(s); K["lrs"] = bw_lrs(s); b = bw_unpack(s, 4); K["coll"] = bw_collision(b); K["markov"] = bw_markov(b)
    K["ports_min"] = minimum(bw_mcv([bl_apsk(f[p], 2, 8) for f in F]) for p in 1:10); say(@sprintf("  estimators of SP 800-90B, bits per 4-bit symbol: most common value %.3f (worst port %.3f), t-tuple %.3f, longest repeated substring %.3f; per bit: collision %.3f, Markov %.3f", K["mcv"], K["ports_min"], K["ttuple"], K["lrs"], K["coll"], K["markov"]))
    x = reduce(hcat, F[1:2000]); M = x[7:10, :] / x[1:6, :]; K["learned"] = maximum(abs, M * x[1:6, :] - x[7:10, :]); say(@sprintf("  yet the frame has only 48 bits of input, and four of the ten readings follow from the other six: linear fit, largest error %.0e", K["learned"]))
    A = reduce(hcat, [([cispi(2rand(g, 0:255) / 256) for _ in 1:6]) for _ in 1:12]); Y = h * A; hh = Y / A; K["attack"] = norm(hh - h) / norm(h); say(@sprintf("  an observer of 12 raw input-output pairs recovers the whole transfer matrix: relative error %.0e", K["attack"]))
    say("Entropy left to an attacker who knows cavity and challenge: -log2 of the mean chance to guess a symbol, against the photons per reading (shot noise of dual homodyne reading), 2 x 8 and 4 x 16"); K["photons"] = [0.0, 0.1, 1.0, 10.0, 100.0, 1e3, 1e4, 1e5, 1e6]; f = [x for q in F[1:300] for x in q]
    for (nm, P, S) in (("a", 2, 8), ("b", 4, 16)); K["cond_$nm"] = tmap(N -> (r = Xoshiro(9); -log2(mean(bw_guess(x, 1 / N, P, S; n = 4000, rng = r) for x in f))), K["photons"]); end; K["cond_none"] = -log2(mean(bw_guess(x, 0.0, 2, 8; n = 100) for x in f))
    for (i, N) in enumerate(K["photons"]); say(@sprintf("  %8.0e: %.3f of 4    %.3f of 6", N, K["cond_a"][i], K["cond_b"][i])); end; say(@sprintf("  without noise: %.3f (control)", K["cond_none"])); c = fill(bl_apsk(F[1][1], 2, 8), 100_000); K["fixed"] = bw_mcv(c); say(@sprintf("  fixed challenge, no noise: most common value estimate %.3f", K["fixed"]))
end

kerr() = section("kerr") do say, K
    n2 = 2.4e-19; K["n2"] = n2; say("Kerr medium: pulse (length 1.5 sides) in feed 1, ten sides of time. Mean index change dn/n over the cavity when the pulse has entered; similarity of the ten output traces with the linear run"); D = Float64[]; Q = Float64[]
    function run1(χ); C = BWCavity(T76, LAM / 11; wall = WALL, ports = PORTS, chi = χ); S = BWState(C); o = zeros(16); a = zeros(16); n = round(Int, 10 / C.dt); Y = zeros(n, 10); m = 0.0; id = findall(vec(C.G.inside))
        for i in 1:n; t = (i - 1) * C.dt; a[1] = exp(-((t - 2) / 0.75)^2) * cos(OM * (t - 2)); bw_step!(S, C, a, o); Y[i, :] = o[7:16]; if i % 50 == 0; e = mean(((S.u[I] - S.um[I]) / C.dt)^2 for I in id); m = max(m, e); end; end; Y, m; end
    y0, e0 = run1(0.0); for d in (1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2); y, e = run1(d / 0.75 / e0); push!(D, 0.75d / 0.75 / e0 * e); push!(Q, abs(dot(y, y0)) / norm(y) / norm(y0)); say(@sprintf("  dn/n = %.1e: similarity %.4f, intensity in nitride %.1e W/cm2", D[end], Q[end], D[end] * NEFF / n2 / 1e4)); end
    K["dn"] = D; K["sim"] = Q; i = findfirst(<(0.5), Q); K["half"] = i === nothing ? NaN : exp(log(D[i-1]) + (0.5 - Q[i-1]) / (Q[i] - Q[i-1]) * log(D[i] / D[i-1])); K["half_W"] = K["half"] * NEFF / n2 / 1e4; K["power_W"] = K["half_W"] * 1e4 * 30e-6 * 0.5e-6
    say(@sprintf("  similarity one half at dn/n = %.1e, that is %.1e W/cm2 in nitride (n2 = %.1e m2/W)", K["half"], K["half_W"], n2)); C = BWCavity(T76, LAM / 11; chi = 3e-3 / 0.375 / OM^2); p = bw_pulse(0.4375, 0.7578, cos(0.7), sin(0.7), 0.04, 0.05, LAM); S = BWState(C, (x, y) -> p(x, y, 0.0), (x, y) -> p(x, y, -C.dt)); e0 = bw_energy(S, C); m = 0.0
    for i in 1:3000; bw_step!(S, C); i % 500 == 0 && (m = max(m, abs(bw_energy(S, C) / e0 - 1))); end; K["drift"] = m; say(@sprintf("  mirror cavity with Kerr medium, 3000 steps: relative change of the energy %.1e", m))
end

const SUITE_CASES = [("r = 0.76, bits 1-8", 1000, "ours_raw"), ("r = 0.76, bits 9-16", 1000, "ours_low"), ("r = 0.40, bits 9-16", 1000, "poster_low"), ("Xoshiro256++", 1000, "xoshiro"), ("cavity frames, no noise", 100, "frames"), ("shot noise model", 100, "noise")]
nist() = section("nist") do say, K
    n = 10^6; FFTW.set_num_threads(1); say("NIST SP 800-22 rev. 1a, all 15 tests (188 p-values) on strings of 10^6 bits, level 1 %. For each test: strings that pass, for tests with several p-values the smallest number over them;"); say("in brackets the smallest p-value of the uniformity test over ten bins. NIST asks for at least $(bl_need(1000)) of 1000 ($(bl_need(100)) of 100) and 0.0001. Excursion tests use only strings with 500 cycles.")
    h = isfile(CACHE) ? (R = loadports(); (H, om) = spectrum(R, 0.0); H[argmin(abs.(om .- OM)), :, :]) : nothing; K["names"] = String[]; K["labels"] = String[]; K["m"] = Int[]; K["pass"] = Vector{Int}[]; K["need"] = Vector{Int}[]; K["unif"] = Vector{Float64}[]; K["fail"] = Int[]; K["below"] = Int[]
    for (nm, m, key) in SUITE_CASES
        file = joinpath(OUT, "cache_nist_$key.jld2")                                                       # a case that is done is not run again; delete the file to repeat it
        P = isfile(file) ? load(file, "P") : tmap(1:m) do s; g = Xoshiro(7000 + s)
            e = key == "xoshiro" ? rand(g, Bool, n) : key == "noise" ? Bool.(bw_unpack([bl_apsk(complex(randn(g), randn(g)) / sqrt(2), 2, 8) for _ in 1:n÷4], 4)) : key == "frames" ? Bool.(bw_unpack([bl_apsk(x, 2, 8) for f in frames(h, n ÷ 40; rng = g) for x in f], 4)) :
                collect(bl_bits(bl_sequence(key == "poster_low" ? bl_regular(6, 0.4) : T76, rand(g), 2rand(g) - 1, n ÷ 8), 8; drop = key == "ours_raw" ? 0 : 8)); bl_suite(e; fft); end; jldsave(file; P)
        a = Int[]; nd = Int[]; u = Float64[]; bad = 0; lowu = 0
        for j in eachindex(BL_SUITE); Q = [p[j] for p in P if !isempty(p[j])]; isempty(Q) && (push!(a, 0); push!(nd, 0); push!(u, NaN); continue); c = [count(p -> p[i] >= 0.01, Q) for i in eachindex(Q[1])]; v = [bl_uniform([p[i] for p in Q]) for i in eachindex(Q[1])]; r = bl_need(length(Q)); push!(a, minimum(c)); push!(nd, r); push!(u, minimum(v)); bad += count(<(r), c); lowu += count(<(1e-4), v); end
        push!(K["names"], nm); push!(K["labels"], key); push!(K["m"], m); push!(K["pass"], a); push!(K["need"], nd); push!(K["unif"], u); push!(K["fail"], bad); push!(K["below"], lowu); say("  $nm ($m strings): $bad of $(sum(j -> maximum(p -> length(p[j]), P), eachindex(BL_SUITE))) proportions below the limit, $lowu uniformity values below 0.0001"); say("     ", join([@sprintf("%s %d/%d (%.4f)", t, x, r, y) for (t, x, r, y) in zip(BL_SUITE, a, nd, u)], "; "))
    end
end

keyflip() = section("keyflip") do say, K
    n = 10^6; say("Key flip (as in Charif et al. 2017): the key is the start (u, p) with 52 bits each, 104 bits; one key bit is flipped; share of different bits in 10^6 output bits (bits 9-16 of every wall position, disc 0.76)")
    st(k) = (Float64(k >> 52) / 2.0^52, 2 * (Float64(k & (UInt128(1) << 52 - 1)) + 0.5) / 2.0^52 - 1); bits(k) = bl_bits(bl_sequence(T76, st(k)..., n ÷ 8), 8; drop = 8); keys = [rand(Xoshiro(s), UInt128) & (UInt128(1) << 104 - 1) for s in 1:8]; ref = tmap(bits, keys)
    q = tmap(((a, b),) -> (d = bits(keys[a] ⊻ UInt128(1) << b) .⊻ ref[a]; (count(d) / n, something(findfirst(d), n) ÷ 8, count(@view d[401:end]) / (n - 400))), [(a, b) for a in 1:8 for b in 0:103]); h = first.(q); z = (last.(q) .- 0.5) .* 2sqrt(n - 400)
    K["mean"] = mean(h); K["min"] = minimum(h); K["max"] = maximum(h); K["first_max"] = maximum(getindex.(q, 2)); K["sd"] = std(z); K["trials"] = length(q); say(@sprintf("  %d flips: mean %.5f, smallest %.5f, largest %.5f; after the first 50 positions the spread is %.2f of the binomial value", length(q), K["mean"], K["min"], K["max"], K["sd"])); say("  the outputs of the two keys are equal for up to $(K["first_max"]) positions at the start: these must be thrown away")
end

field() = section("field") do say, K
    C = BWCavity(T76, LAM / 11; wall = WALL, ports = PORTS); S = BWState(C); a = zeros(16); n = round(Int, 9 / C.dt); G = C.G; pic(v, lim, file; c = :balance) = (z = fill(NaN, G.nx, G.ny); id = findall(vec(G.inside)); z[id] = v[id]; heatmap(z'; aspect_ratio = 1, c, clims = lim, axis = false, colorbar = false, grid = false, size = (900, 790), background_color = :white, dpi = 120, margin = -4Plots.mm); savefig(joinpath(TEX, file)))
    for i in 1:n; t = S.t; a[1] = min(1, t / 0.5) * cos(OM * t); bw_step!(S, C, a); if i == round(Int, 0.6 / C.dt); e = (S.u .- S.um) ./ C.dt; m = 0.35maximum(abs, e); pic(e, (-m, m), "billiards_field_early.png"); end; end
    e = (S.u .- S.um) ./ C.dt; I = (e .^ 2 .+ (OM .* (S.u .+ S.um) ./ 2) .^ 2) ./ 2; id = findall(vec(G.inside)); m = mean(I[id]); K["mean"] = m; K["contrast"] = mean(I[id] .^ 2) / m^2 - 1; pic(sqrt.(I ./ m), (0, 2.5), "billiards_field_late.png"; c = :inferno); say(@sprintf("continuous light in feed 1, after nine sides: intensity contrast over the whole cavity %.2f", K["contrast"]))
end

function tex()
    D = mkpath(joinpath(TEX, "data")); E, R, L, P, G, S, Q, N, F = keysof.(("exact", "raywave", "levels", "ports", "gain", "entropy", "kerr", "nist", "keyflip")); f(x, d) = @sprintf("%.*f", d, x); e(x, d = 0) = (k = floor(Int, log10(abs(x)) + 1e-9); @sprintf("%.*f\\times10^{%d}", d, x / 10.0^k, k))
    dat(n, h, c...) = open(o -> (println(o, h); for r in zip(c...); println(o, join(r, " ")); end), joinpath(D, "billiards_$n.dat"), "w"); dat("raywave", "t rA rB rC rD bA bB bC bD", R["t"], R["ray"]..., R["bundle"]...); dat("depart", "x wave err bundle", log.(1 ./ R["factor"]), R["dep"], R["dep_err"], R["dep_bundle"])
    dat("levels", "s h0 h40 h76", L["bins"], L["h0"], L["h40"], L["h76"]); dat("ports", "ray wave", P["rays"], P["wave"]); dat("speckle", "I p", P["bins"], P["hist"]); dat("cond", "photons a b", max.(S["photons"], 1e-2), S["cond_a"], S["cond_b"]); dat("kerr", "dn sim", Q["dn"], Q["sim"]); dat("gain", "g amp coll corr", G["g"], G["amp"], G["coll"], G["corr"]); j = findfirst(==(0.76), L["r"])
    V = ["hexk" => f(E["hex"][4], 6), "triOrder" => f(E["order"], 1), "triErr" => e(abs(E["tri12"][3]), 1), "reflMax" => f(E["refl_max"], 3), "drift" => e(E["drift"]), "bundleMax" => f(maximum(R["bundle_max"][2:end]), 2), "depShort" => f(R["dep"][1], 2), "depOurs" => f(R["dep"][2], 2), "depLong" => f(R["dep"][4], 2), "depSlope" => f(R["slope"], 2), "depTheory" => f(R["slope_theory"], 2), "depBundle" => f(R["slope_bundle"], 2), "engineErr" => f(maximum(maximum(R["engine_$(s)_22"]) for s in ("yee2", "compact4")), 3), "dbMax" => f(maximum(maximum(d[1:3]) for d in R["db"]), 3), "engineTrue" => f(maximum(R["engine_true"]), 3),
         "levN" => L["count"][j], "wigOurs" => f(L["wig"][j], 3), "poiOurs" => f(L["poi"][j], 3), "wigOursP" => f(L["pw"][j], 2), "ratioOurs2" => f(L["r1"][j], 3), "ratioPoster2" => f(L["r1"][2], 3), "wigPoster" => f(L["wig"][2], 3), "wigPosterP" => f(L["pw"][2], 2), "wigZero" => f(L["wig"][1], 3), "ratioZero" => f(L["r1"][1], 3),
         "portWave" => f(100P["wave_total"], 0), "portRay" => f(100P["ray_total"], 0), "portCorr" => f(P["corr"], 2), "portScatter" => f(100P["ratio_scatter"], 0), "lossWave" => f(P["loss"], 2), "lossRay" => f(P["loss_ray"], 2), "lossLate" => f(P["loss_late"], 2), "contrast" => f(P["contrast"], 2), "contrastSd" => f(P["contrast_sd"], 2), "intOk" => P["int_ok"], "phaOk" => P["pha_ok"], "speckleN" => P["samples"],
         "lossCm" => f(G["loss_cm"], 0), "thrCm" => f(G["thr_cm"], 0), "gainId" => f(100G["identity"], 1), "gainLast" => f(G["g"][end], 2), "gainLastCm" => f(G["g"][end] / SIDE * 1e4, 0), "gainAmp" => f(G["amp"][end], 1), "gainColl" => f(G["coll"][end], 0), "gainCollZero" => f(G["coll"][1], 0), "gainCorr" => f(G["corr"][end], 2), "satLow" => f(G["sat_corr"][2], 3), "satHigh" => f(G["sat_corr"][end], 2), "satGainLow" => f(G["sat_gain"][1], 2), "satGainHigh" => f(G["sat_gain"][end], 2),
         "mcv" => f(S["mcv"], 2), "ttuple" => f(S["ttuple"], 2), "lrs" => f(S["lrs"], 2), "condZero" => f(S["cond_a"][1], 2), "condTen" => f(S["cond_a"][4], 2), "condHund" => f(S["cond_a"][5], 2), "condK" => f(S["cond_a"][6], 2), "condTenK" => f(S["cond_a"][7], 2), "kerrHalf" => e(Q["half"], 1), "kerrW" => e(Q["half_W"], 0), "kerrDrift" => e(Q["drift"]), "flipMean" => f(F["mean"], 4), "flipMin" => f(F["min"], 4), "flipMax" => f(F["max"], 4), "flipFirst" => F["first_max"], "flipN" => F["trials"]]
    for (k, l) in zip(("OursRaw", "OursLow", "PosterLow", "Xo", "Frames", "Noise"), eachindex(N["fail"])); push!(V, "nist$k" => N["fail"][l]); push!(V, "nistU$k" => N["below"][l]); end
    open(o -> (println(o, "% written by julia/MetaFD/scripts/97_billiard_wave.jl tex; do not edit"); for (k, v) in V; k = replace(k, r"\d" => "x"); println(o, "\\newcommand{\\bw", k, "}{\\ensuremath{", v, "}}"); end), joinpath(TEX, "billiards_wave_numbers.tex"), "w")
    open(o -> for j in eachindex(BL_SUITE); println(o, BL_SUITE[j], " & ", join([(c = N["need"][k][j] == 0 ? "--" : "$(N["pass"][k][j])/$(N["need"][k][j])"; N["pass"][k][j] < N["need"][k][j] ? "\\textbf{$c}" : c) for k in eachindex(N["names"])], " & "), " \\\\"); end, joinpath(TEX, "billiards_tab_nist.tex"), "w"); println("wrote LaTeX/billiards_wave_numbers.tex, billiards_tab_nist.tex, data files")
end
const SECT = (; exact, raywave, levels, ports, gain, entropy, kerr, nist, keyflip, field, tex)
w = isempty(ARGS) ? ["all"] : ARGS
for s in (w == ["all"] ? keys(SECT) : Symbol.(w)); SECT[s](); end
