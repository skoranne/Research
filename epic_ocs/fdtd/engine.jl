# CW engine on MetaFD's 2D TE_z solver (compact 4th order): complex field maps and modal powers of photonic parts seen from above.
# Every batch member is a `Part`: outline, core index, wavelength, straight guides crossing x = const for the source and the monitors. Used by epic_fdtd.jl.
# 0.4 um SiN core as an effective index (slab mode of the film); quasi-TE light, E in the plane, Hz stored. exp(-i w t): a wave to +x has phase +k x.
using MetaFD, KernelAbstractions, Printf, LinearAlgebra, Random
const SRC = joinpath(pkgdir(MetaFD), "src"); include(joinpath(SRC, "fdtd2d_te.jl")); include(joinpath(SRC, "pic2d.jl"))
const BACKEND = get(ENV, "EPIC_GPU", "0") == "1" ? (@eval using CUDA; Base.invokelatest(() -> CUDABackend())) : CPU()
struct Guide; x::Float64; y::Float64; w::Float64; end                                  # guide of width w centred at y, looked at on the line x
Base.@kwdef struct Part; name::String = ""; inside::Function; ncore::Float64; nclad::Float64; lam::Float64 = 1.31; src::Vector{Tuple{Guide,ComplexF64}}; mon::Vector{Pair{String,Guide}}; dn::Function = (x, y) -> 0.0; end
sin_n(lam = 1.31) = sqrt(1 + 3.0249lam^2 / (lam^2 - 0.1353406^2) + 40314lam^2 / (lam^2 - 1239.842^2))      # Si3N4, Luke 2015
sio2_n(lam = 1.31) = sqrt(1 + 0.6961663lam^2 / (lam^2 - 0.0684043^2) + 0.4079426lam^2 / (lam^2 - 0.1162414^2) + 0.8974794lam^2 / (lam^2 - 9.896161^2))
"Core and cladding index at thickness t (um) and dT (K) from 27 C: dn/dT 2.45e-5 (SiN), 0.95e-5 (SiO2), assumed film values."
index(; lam = 1.31, t = 0.4, dT = 0.0) = (nc = sio2_n(lam) + 0.95e-5dT; (pic_slab_mode(sin_n(lam) + 2.45e-5dT, nc, t, lam; pol = :E).neff, nc))
struct Result; fields::Array{ComplexF32,3}; core::Array{Float32,3}; h::Float64; P::Vector{Dict{String,Float64}}; A::Vector{Dict{String,ComplexF64}}; B::Vector{Dict{String,Float64}}; settled::Float64; secs::Float64; end
function solve(parts, Lx, Ly; h = 0.05, passes = 2.6, npml = 24, T = Float32, backend = BACKEND, scheme = :compact4)
    t0 = time(); nx = round(Int, Lx / h) + 1; ny = round(Int, Ly / h) + 1; nb = length(parts); ex = zeros(nx, ny, nb); ey = similar(ex); cm = zeros(Float32, nx, ny, nb)
    for (k, p) in enumerate(parts); eb = p.nclad^2; ec(x, y) = (p.ncore + p.dn(x, y))^2
        w, n1, _ = pic_fill(p.inside, [(i - 0.5) * h for i in 1:nx], [(j - 1) * h for j in 1:ny], h); cm[:, :, k] .= w
        ex[:, :, k] .= [w[i, j] == 0 ? eb : pic_eps_inplane(w[i, j], n1[i, j], ec((i - 0.5) * h, (j - 1) * h), eb) for i in 1:nx, j in 1:ny]
        w, _, n2 = pic_fill(p.inside, [(i - 1) * h for i in 1:nx], [(j - 0.5) * h for j in 1:ny], h)
        ey[:, :, k] .= [w[i, j] == 0 ? eb : pic_eps_inplane(w[i, j], n2[i, j], ec((i - 1) * h, (j - 0.5) * h), eb) for i in 1:nx, j in 1:ny]; end
    z = zeros(nx, ny, nb); st = FDTD2DTE(backend, T, h, ex, ey, z, copy(z), Material(eps_inf = minimum(p.nclad^2 for p in parts)), [p.nclad^2 for p in parts]; scheme = scheme, npml = npml, courant = 0.95 / (sqrt(2) * MetaFD.stability_rho(MetaFD.STAGGERED[scheme])) * 0.95 * minimum(p.nclad for p in parts), amp = 0.0, t0 = 0.0, tw = 1.0)
    dt = Float64(st.dt); ys = [(j - 0.5) * h for j in 1:ny]; om = [2π / p.lam for p in parts]
    prof(p, g) = begin m = pic_slab_mode(p.ncore, p.nclad, g.w, p.lam; pol = :H); u = ys .- g.y; ((abs.(u) .<= max(1.3, g.w)) .* m.profile.(u), [abs(v) <= g.w / 2 ? 1 / p.ncore^2 : 1 / p.nclad^2 for v in u], m.neff) end
    S = [(round(Int, g.x / h + 0.5), k, a, todev(backend, T, prof(p, g)[1])) for (k, p) in enumerate(parts) for (g, a) in p.src]
    Tend = passes * 2.05Lx + 30; ramp = 25.0; nst = ceil(Int, Tend / dt); per = maximum(p.lam for p in parts); win = 12per; n0 = nst - ceil(Int, win / dt); half = n0 + (nst - n0) ÷ 2
    F = [KernelAbstractions.zeros(backend, ComplexF32, nx, ny, nb) for _ in 1:2]; W = zeros(2, nb); ph = todev(backend, Float64, reshape(om, 1, 1, nb)); set = 0.0; every = 3
    for n in 1:nst
        te_step!(st); t = Float64(st.t); r = t < ramp ? sinpi(t / 2ramp)^2 : 1.0
        for (i, k, a, f) in S; g = T(dt * r * real(a * cis(-om[k] * t))); @views st.Hz[i, :, k] .+= g .* f; end
        if n > n0 && n % every == 0
            s = n <= half ? 1 : 2; u = (n <= half ? (n - n0) / (half - n0) : (n - half) / (nst - half)); hann = T(sinpi(u)^2); c = ComplexF32.(cis.(om .* t)) .* hann; W[s, :] .+= hann
            for k in 1:nb; @views F[s][:, :, k] .+= c[k] .* st.Hz[:, :, k]; end
        end
    end
    A1, A2 = Array(F[1]), Array(F[2]); for k in 1:nb; A1[:, :, k] .*= 2 / W[1, k]; A2[:, :, k] .*= 2 / W[2, k]; end
    P = [Dict{String,Float64}() for _ in parts]; Aa = [Dict{String,ComplexF64}() for _ in parts]; B = [Dict{String,Float64}() for _ in parts]
    for (k, p) in enumerate(parts), (name, g) in p.mon
        f, wt, ne = prof(p, g); i = round(Int, g.x / h + 0.5); nr = sum(abs2.(f) .* wt) * h; D = 4; c(q, A) = sum(ComplexF64.(A[q, :, k]) .* f .* wt) * h / nr
        c1, c2, c3 = c(i - D, A2), c(i, A2), c(i + D, A2); th = ne * 2π / p.lam * D * h; a = (c3 - c2 * cis(-th)) / (2im * sin(th)); s = sqrt(ne * nr)
        P[k][name] = abs2(a * s); Aa[k][name] = a * s; B[k][name] = abs2((c2 - a) * s); set = max(set, abs(c(i, A1) - c2) * s); end
    Result(A2, cm, h, P, Aa, B, set, time() - t0)
end
# --------------------------------------------------------------- outlines (seen from above, light to +x)
"Rough edge: sum of cosines with rms sigma and Gaussian correlation length Lc, one seed per edge."
function rough(sigma, Lc, seed; n = 60)
    sigma == 0 && return x -> 0.0
    r = MersenneTwister(seed); k = abs.(randn(r, n)) .* sqrt(2) ./ Lc; f = 2π .* rand(r, n); a = sigma * sqrt(2 / n)
    tab = [a * sum(cos(k[i] * x + f[i]) for i in 1:n) for x in 0:0.005:150]; x -> (u = clamp(x / 0.005, 0, length(tab) - 2); i = floor(Int, u); tab[i+1] + (u - i) * (tab[i+2] - tab[i+1]))
end
between(y, lo, hi) = lo <= y <= hi
sb(x, x0, L, a, b) = x <= x0 ? a : x >= x0 + L ? b : a + (b - a) * (1 - cospi((x - x0) / L)) / 2

"Write a map (complex field, core outline) for pictures.jl: Int32 nx, ny, Float32 step, then the arrays, thinned by `st`."
function save_map(file, F, core, h; st = 2)
    A = ComplexF32.(F[1:st:end, 1:st:end]); C = Float32.(core[1:st:end, 1:st:end]); open(file, "w") do io; write(io, Int32(size(A, 1)), Int32(size(A, 2)), Float32(h * st), A, C); end
end
"Power in a guide along y crossing the line y = y0 at x = xc (both directions together)."
function vpower(r, k, p, xc, y0, w)
    m = pic_slab_mode(p.ncore, p.nclad, w, p.lam; pol = :H); nx = size(r.fields, 1); u = [(i - 0.5) * r.h - xc for i in 1:nx]; f = (abs.(u) .<= 1.3) .* m.profile.(u)
    wt = [abs(v) <= w / 2 ? 1 / p.ncore^2 : 1 / p.nclad^2 for v in u]; nr = sum(abs2.(f) .* wt) * r.h; abs2(sum(ComplexF64.(r.fields[:, round(Int, y0 / r.h + 0.5), k]) .* f .* wt) * r.h / nr) * m.neff * nr
end
