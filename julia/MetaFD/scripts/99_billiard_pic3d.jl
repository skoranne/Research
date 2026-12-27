# The parts of the billiard chip in three dimensions (src/billiard_pic3d.jl) against the two-dimensional models of 98_billiard_pic.jl.
#   julia -t auto --project=. scripts/99_billiard_pic3d.jl check|wall|oblique|bend|crossing|port|split2|coupler|split6|split10|hybrid (or hybrid_coarse, hybrid_fine) [cpu]
# Meant for a GPU: on the shared GB10 run every section under the lock and the guard,
#   flock /tmp/metafd_gpu.lock timeout 3600 ./scripts/guard.sh 25 julia --project=. scripts/99_billiard_pic3d.jl <section>
# Writes results/billiard/pic3d_<section>.txt and keys_pic3d_<section>.toml. check and wall also run on a CPU in a minute.
using MetaFD, Printf, TOML, LinearAlgebra, SparseArrays, SpecialFunctions, Random, KernelAbstractions
for f in ("fdtd2d_te.jl", "pic2d.jl", "pic_trans.jl", "billiard.jl", "billiard_wave.jl", "billiard_pic.jl", "billiard_pic3d.jl"); include(joinpath(@__DIR__, "..", "src", f)); end
const BE = "cpu" in ARGS ? CPU() : (@eval using CUDA; Base.invokelatest(CUDA.functional) ? CUDABackend() : CPU()); const OUT = mkpath(joinpath(@__DIR__, "..", "results", "billiard")); dB(x) = -10log10(x)
function section(f, name)
    t0 = time(); io = IOBuffer(); K = Dict{String, Any}(); f((a...) -> (println(io, a...); println(a...); flush(stdout)), K)
    write(joinpath(OUT, "pic3d_$name.txt"), "# $name\n" * String(take!(io))); open(o -> TOML.print(o, K; sorted = true), joinpath(OUT, "keys_pic3d_$name.toml"), "w"); println(@sprintf("[%s: %.0f s]", name, time() - t0)); flush(stdout)
end
cost(i) = @sprintf("%.0f M cells, %d steps, %.0f s", i.cells / 1e6, i.steps, i.seconds)
check() = section("check") do say, K
    m = bp3_mode(Inf, 0.0, 1, 0.04, 0.0125, 160); K["film"] = m.n; say(@sprintf("Film: mode index %.5f, slab equation %.5f", m.n, bp_neff()))
    for (h, hz) in ((0.05, 0.05), (0.04, 0.25 / 6), (0.03, 0.025))
        q, l, i = bp3_run((x, y) -> abs(x - 3) <= BP.wg / 2, 6.0, 10.0, h; srcs = [(:y, 1.9, 3.0, BP.wg)], mons = [(:y, 2.8, 3.0, BP.wg), (:y, 7.8, 3.0, BP.wg)], Tend = 75.0, hz, be = BE); a = q[2][1] / q[1][1]; s = (round(Int, 7.8 / h) - round(Int, 2.8 / h)) * h; d = rem2pi(angle(a) - i.index * 2π / BP.lam * s, RoundNearest)      # s: distance between the grid lines used
        K["guide"] = i.index; K["T"] = abs2(a); K["dn"] = d * BP.lam / 2π / s; say(@sprintf("  guide, h %.3f, hz %.4f: mode index %.4f (two-dimensional method %.4f), power after 5 um %.5f, reflection %.0e, index error of the time stepping %.1e; %s", h, hz, i.index, pic_slab_mode(bp_neff(), bp_ox(), BP.wg, BP.lam; pol = :E).neff, abs2(a), abs2(q[1][2] / q[1][1]), K["dn"], cost(i)))
    end
end
wall() = section("wall") do say, K
    nm = bl_metal_n(:Cu, BP.lam); K["fresnel"] = abs2((bp_neff() - nm) / (bp_neff() + nm)); say(@sprintf("Copper wall of 0.3 um across the film, normal incidence. Fresnel with the film index: %.4f. Share of the film mode reflected into the film mode, against the height of the wall above (and below) the film", K["fresnel"])); K["z"] = [0.0, 0.1, 0.2, 0.3, 0.5, 0.8, 9.0]; K["R"] = Float64[]
    for z in K["z"]; r = [bp3_wall(; zmetal = BP.t / 2 + z, h, hz = 0.025, be = BE).R for h in (0.01, 0.005)]; push!(K["R"], r[2]); say(@sprintf("  %4.1f um: %.4f (step 0.010), %.4f (step 0.005)", z, r...)); end
end
"""
Independent check of bp3_wall_exact: second-order Yee code in the plane (y across the wall, z normal to the chip), waves exp(i ku x) along the wall, film mode at `deg` from the normal, 0.6 um of copper
as a Drude metal. The forward and backward film mode are read from eleven lines before the wall. Tall domain: near 60 degrees the surface wave of the copper leaves almost along the wall.
"""
function yee_wall(deg, dy; dz = 0.05, yw = 6.0, Tend = 170.0, lam = BP.lam)
    n1, n2, k0 = bp_sin(lam), bp_ox(), 2π / lam; kf = round(Int, BP.t / 2 / dz); nz = round(Int, 7.0 / dz); ny = round(Int, (yw + 0.6) / dy); m = bp3_mode(Inf, 0.0, 1, dy, dz, nz); ku = k0 * m.n * sind(deg); kn = k0 * m.n * cosd(deg); Y(j) = (j - 1) * dy; Z(k) = (k - 0.5) * dz
    dt = 0.55 / sqrt(1 / dy^2 + 1 / dz^2 + ku^2 / 4); c = 1 - bl_metal_n(:Cu, lam)^2; wp2 = k0^2 / real(1 / c); γ = wp2 * imag(1 / c) / k0; ja = (1 - γ * dt / 2) / (1 + γ * dt / 2); jb = wp2 * dt / (1 + γ * dt / 2); half(k) = k <= kf ? n1^2 : n2^2; whole(k) = k == kf + 1 ? (n1^2 + n2^2) / 2 : half(k)
    ry(y) = y < 1.5 ? 3 * ((1.5 - y) / 1.5)^3 * dt / n2 : 0.0; rz(z) = z > 2.5 ? 3 * ((z - 2.5) / 4.5)^3 * dt / n2 : 0.0; Ex, Ey, Ez, Hx, Hy, Hz, Jx, Jy, Jz = (zeros(ComplexF64, ny + 1, nz + 1) for _ in 1:9); I = im * ku; w = vec(m.Hu); js = round(Int, 2.2 / dy) + 1
    lines = [round(Int, y / dy) + 1 for y in 3.6:0.09:4.5]; D = zeros(ComplexF64, length(lines))
    for n in 1:ceil(Int, Tend / dt); t = (n - 0.5) * dt
        Threads.@threads for k in 1:nz; for j in 1:ny; a, a2, q, q0 = ry(Y(j)), ry(Y(j) + dy / 2), rz(Z(k)), rz(Z(k) - dz / 2)
            Hx[j, k] = ((1 - a2 - q) * Hx[j, k] - dt * ((Ez[j+1, k] - Ez[j, k]) / dy - (Ey[j, k+1] - Ey[j, k]) / dz)) / (1 + a2 + q); Hy[j, k] = ((1 - a - q) * Hy[j, k] - dt * ((Ex[j, k+1] - Ex[j, k]) / dz - I * Ez[j, k])) / (1 + a + q)
            Hz[j, k] = ((1 - a2 - q0) * Hz[j, k] - dt * (I * Ey[j, k] - (Ex[j+1, k] - Ex[j, k]) / dy)) / (1 + a2 + q0); end; end
        Threads.@threads for k in 1:nz; for j in 2:ny; a, a2, q, q0 = ry(Y(j)), ry(Y(j) + dy / 2), rz(Z(k)), rz(Z(k) - dz / 2); M = Y(j) >= yw; M2 = Y(j) + dy / 2 >= yw
            if k > 1
                M && (Jx[j, k] = ja * Jx[j, k] + jb * Ex[j, k]); Ex[j, k] = ((1 - a - q0) * Ex[j, k] + dt / (M ? 1.0 : whole(k)) * ((Hz[j, k] - Hz[j-1, k]) / dy - (Hy[j, k] - Hy[j, k-1]) / dz - Jx[j, k])) / (1 + a + q0)
                M2 && (Jy[j, k] = ja * Jy[j, k] + jb * Ey[j, k]); Ey[j, k] = ((1 - a2 - q0) * Ey[j, k] + dt / (M2 ? 1.0 : whole(k)) * ((Hx[j, k] - Hx[j, k-1]) / dz - I * Hz[j, k] - Jy[j, k])) / (1 + a2 + q0)
            end
            M && (Jz[j, k] = ja * Jz[j, k] + jb * Ez[j, k]); Ez[j, k] = ((1 - a - q) * Ez[j, k] + dt / (M ? 1.0 : half(k)) * (I * Hy[j, k] - (Hx[j, k] - Hx[j-1, k]) / dy - Jz[j, k])) / (1 + a + q); end; end
        t < 100 && for k in 1:nz; Ez[js, k] += dt / dy * exp(-4Z(k)) * exp(-((t - 50) / 14)^2) * cis(-k0 * t); end      # a current normal to the film does not excite the second mode, whose field lies in the plane; the pulse is long, because oblique light of longer wavelength lingers at the wall
        for (i, j) in enumerate(lines); D[i] += cis(k0 * n * dt) * sum(Ez[j, k] * w[k] for k in 1:nz); end
    end
    y = Y.(lines); best = (Inf, NaN); for g in range(0.97, 1.03, 61); A = [cis.(g * kn .* y) cis.(-g * kn .* y)]; x = A \ D; r = norm(A * x - D) / norm(D); r < best[1] && (best = (r, abs2(x[2] / x[1]))); end; best
end
oblique() = section("oblique") do say, K
    say("Film mode at a copper wall without end, share reflected into the film mode: second-order Yee code at steps of 20, 10, 5 nm across the wall (CPU, 40 min with the scan), linear limit of the last two, matching of the waves")
    for d in (0.0, 45.0); r = [yee_wall(d, dy)[2] for dy in (0.02, 0.01, 0.005)]; e = bp3_wall_exact(; deg = d, dz = 0.05).R; K["deg$(d)"] = [r; 2r[3] - r[2]; e]; say(@sprintf("  %4.1f degrees: %.4f, %.4f, %.4f; limit %.4f; matching %.4f", d, r..., 2r[3] - r[2], e)); end
    say("The narrow dip where the light couples to a wave bound to the copper: its place moves with the grid"); f = 62.0:0.5:68.0; m = [bp3_wall_exact(; deg = d, dz = 0.05).R for d in f]
    for (dy, ds) in ((0.02, 60.0:1.0:64.0), (0.01, 61.0:1.0:65.0), (0.005, 63.0:1.0:66.0)); r = [yee_wall(d, dy)[2] for d in ds]; K["dip_$(round(Int, 1e3dy))nm"] = [ds[argmin(r)], minimum(r)]; say(@sprintf("  step %2.0f nm: ", 1e3dy), join([@sprintf("%.0f: %.3f", d, x) for (d, x) in zip(ds, r)], ", ")); end
    K["dip_matching"] = [f[argmin(m)], minimum(m)]; say(@sprintf("  matching: lowest %.3f at %.1f degrees", minimum(m), f[argmin(m)]))
end
two(name, f, show, hs) = section(name) do say, K; for (h, hz) in hs; q = f(h, hz); for (k, v) in pairs(show(q)); K["$(k)"] = v; end; say("  h $h, hz $hz: ", join(["$k $(round.(v; digits = 4))" for (k, v) in pairs(show(q))], ", "), @sprintf(", field left %.0e; %s", q.residual, cost(q.info))); end; end
const G1 = ((0.05, 0.05), (0.04, 0.25 / 6), (0.03, 0.03125)); const G2 = ((0.05, 0.05), (0.04, 0.25 / 6))
bend() = two("bend", (h, hz) -> bp3_bend(BP.R; h, hz, be = BE), q -> (loss = dB(q.through), back = -dB(q.back)), G1)
crossing() = two("crossing", (h, hz) -> bp3_crossing(BP.cross.wc, BP.cross.Lt; BP.cross.Lb, h, hz, be = BE), q -> (loss = dB(q.through), side = -dB(q.side), back = -dB(q.back)), G1)
"Share of the film mode that flows within 0.5 um of the film: a wave with this share is entirely guided."
near(hz) = (m = bp3_mode(Inf, 0.0, 1, 0.03, hz, round(Int, 2.05 / hz)); f = -vec(m.Ez .* m.Hu .- m.Eu .* m.Hz); sum(f[1:round(Int, (BP.t / 2 + 0.5) / hz)]) / sum(f))
port() = two("port", (h, hz) -> (; bp3_port(; h, hz, be = BE)..., hz), q -> (back = q.back, through = q.through, film = q.film, guided = q.film / near(q.hz)), ((0.04, 0.25 / 6), (0.03, 0.03125), (0.02, 0.025)))
figs(q) = (s = abs2.(q.S); (loss = [dB(sum(s[:, j])) for j in axes(s, 2)], spread = [dB(minimum(s[:, j]) / maximum(s[:, j])) for j in axes(s, 2)], back = -dB(maximum(q.R)), outputs = vec(s)))
box(k; o...) = (e = bp_ends(k); bp3_mmi(BP[k].W, BP[k].L, e...; be = BE, o...))
split2() = two("split2", (h, hz) -> box(:split2; h, hz), figs, G1); coupler() = two("coupler", (h, hz) -> box(:coupler; h, hz), figs, G2); split6() = two("split6", (h, hz) -> box(:split6; h, hz), figs, G2); split10() = two("split10", (h, hz) -> box(:split10; h, hz), figs, G2)
hybrid(name = "hybrid", grids = G2) = two(name, (h, hz) -> box(:hybrid; h, hz), q -> (f = bp_hybrid(q.S); p = abs2.(q.S[:, 2]); (loss = f.loss_dB, angle = f.angle, ratio = f.ratio, cm = f.cm, eff = f.efficiency, pairs = [p[1] + p[4], p[2] + p[3]] ./ sum(p), back = -dB(maximum(q.R)), S_re = vec(real.(q.S)), S_im = vec(imag.(q.S)))), grids)
hybrid_coarse() = hybrid("hybrid_coarse", G2[1:1]); hybrid_fine() = hybrid("hybrid", G2[2:2])        # one grid at a time: half an hour and more than an hour on a shared GPU
const SECT = (; check, wall, oblique, bend, crossing, port, split2, coupler, split6, split10, hybrid, hybrid_coarse, hybrid_fine)
for s in ARGS; s == "cpu" || SECT[Symbol(s)](); end
