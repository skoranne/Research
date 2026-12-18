# Workloads for t_fdtd2d.jl (2D TM_z FDTD of src/fdtd2d.jl, TE_z add-on src/fdtd2d_te.jl), run on the
# KernelAbstractions CPU backend, normally in a single-threaded child (see lib_ka.jl). Returns plain Dicts.
using MetaFD, KernelAbstractions, SpecialFunctions, LinearAlgebra, Random, Printf
isdefined(Main, :FDTD2DTE) || include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))

"plane wave k = (2π, 2π) on the periodic unit square, one period, Yoshida-6 (scripts/02_convergence.jl (c))"
function fd2_plane_wave_error(n, key; T = Float64, courant = 0.3, backend = CPU())
    h = 1.0 / n; kx = 2π; ky = 2π; ω = sqrt(kx^2 + ky^2)
    st = FDTD2D(backend, T, ones(n, n, 1), h; scheme = key, periodic_x = true, periodic_y = true, npml_y = 0, courant = courant)
    x = (0:n-1) .* h
    copyto!(st.Ez, T.(reshape([cos(kx * a + ky * b) for a in x, b in x], n, n, 1)))
    copyto!(st.Hx, T.(reshape([(ky / ω) * cos(kx * a + ky * (b + h / 2)) for a in x, b in x], n, n, 1)))
    copyto!(st.Hy, T.(reshape([-(kx / ω) * cos(kx * (a + h / 2) + ky * b) for a in x, b in x], n, n, 1)))
    Tend = 2π / ω; nst = ceil(Int, Tend / (courant * h)); dt = Tend / nst
    for _ in 1:nst; step_composed!(st, YOSHIDA6, dt); end
    maximum(abs.(Array(st.Ez)[:, :, 1] .- [cos(kx * a + ky * b - ω * Tend) for a in x, b in x]))
end

"inhomogeneous periodic box, leapfrog: max relative drift of W = ½Σε E² + ½Σ H^{n+1/2}·H^{n-1/2}"
function fd2_energy_drift(key, n, nsteps; S = 0.95)
    rng = MersenneTwister(11); h = 1 / n
    eps = [1 + 3 * exp(-((i - n / 2)^2 + (j - n / 3)^2) / 20) for i in 1:n, j in 1:n]
    st = FDTD2D(CPU(), Float64, reshape(eps, n, n, 1), h; scheme = key, periodic_x = true, periodic_y = true, npml_y = 0,
                courant = S / (sqrt(2) * stability_rho(STAGGERED[key])))
    x = (0:n-1) .* h
    copyto!(st.Ez, reshape([exp(-((a - 0.5)^2 + (b - 0.5)^2) / 0.01) for a in x, b in x], n, n, 1))
    W = Float64[]
    for _ in 1:nsteps
        Ue = 0.5sum(eps .* Array(st.Ez)[:, :, 1] .^ 2); Hx0 = Array(st.Hx); Hy0 = Array(st.Hy)
        update_H!(st)
        push!(W, Ue + 0.5sum(Array(st.Hx) .* Hx0 .+ Array(st.Hy) .* Hy0))
        update_E!(st); st.t += st.dt
    end
    maximum(abs.(W .- W[1])) / W[1]
end

"growth of max|Ez| of a checkerboard-seeded periodic box at Courant S·(1/(√2ρ)) (stops at 1e8)"
function fd2_cfl_growth(key, S; n = 16, nsteps = 400)
    st = FDTD2D(CPU(), Float64, ones(n, n, 1), 1 / n; scheme = key, periodic_x = true, periodic_y = true, npml_y = 0,
                courant = S / (sqrt(2) * stability_rho(STAGGERED[key])))
    copyto!(st.Ez, reshape([1e-3 * (-1)^(i + j) + 1e-3 * sin(2π * i / n) for i in 1:n, j in 1:n], n, n, 1))
    g = 0.0
    for _ in 1:nsteps
        step!(st); g = maximum(abs.(Array(st.Ez))) / 2e-3
        (g > 1e8 || !isfinite(g)) && break
    end
    g
end

"Gaussian-pulse line source in a y-bounded CPML slab (periodic x): residual max|Ez| in the interior after the pulse left"
function fd2_pml_residual(npml; key = :compact4, h = 0.02, ny = 300)
    nx = 4
    st = FDTD2D(CPU(), Float64, ones(nx, ny, 1), h; scheme = key, periodic_x = true, npml_y = npml)
    prof = ones(nx); j0 = ny ÷ 2; peak = 0.0
    for n in 1:round(Int, (ny * h / 2 + 6) / st.dt)
        step!(st)
        ts = st.t - st.dt / 2
        add_line_source!(st, prof, j0, exp(-((ts - 2) / 0.4)^2) * sin(2π * 1.5 * (ts - 2)))
        peak = max(peak, maximum(abs.(st.Ez)))
    end
    maximum(abs.(st.Ez[:, npml+1:ny-npml, 1])) / peak
end

"mirror symmetry in x (periodic): ε, source and fields even about node 1"
function fd2_symmetry(key)
    n = 40; ny = 80; h = 0.025
    d(i) = min(i - 1, n + 1 - i)
    eps = [1 + 3 * (d(i) <= 5 && 30 <= j <= 45) + 1.0 * exp(-d(i)^2 / 30) for i in 1:n, j in 1:ny]
    st = FDTD2D(CPU(), Float64, reshape(eps, n, ny, 1), h; scheme = key, periodic_x = true, npml_y = 15)
    prof = [exp(-d(i)^2 / 40) for i in 1:n]
    for _ in 1:300
        step!(st); add_line_source!(st, prof, 20, sin(2π * 1.2 * st.t))
    end
    E = Array(st.Ez)[:, :, 1]; mir = [mod1(2 - i, n) for i in 1:n]
    maximum(abs.(E .- E[mir, :])) / maximum(abs.(E))
end

"""open y boundary without CPML = PEC wall at y = ny h (Ez_{ny+1} = 0): a y-going Gaussian reflects with the image
solution g(y - t) - g(2L - y - t); max error at t = 6 (pins the explicit closure rows of AxisOp)"""
function fd2_pec_wall(h; key = :compact4)
    nx = 4; ny = round(Int, 8 / h); y = (0:ny-1) .* h; Lw = ny * h
    g(x) = exp(-((x - 5) / 0.4)^2)
    st = FDTD2D(CPU(), Float64, ones(nx, ny, 1), h; scheme = key, periodic_x = true, npml_y = 0)
    copyto!(st.Ez, reshape(repeat(g.(y)', nx), nx, ny, 1))
    copyto!(st.Hx, reshape(repeat(g.(y .+ h / 2 .+ st.dt / 2)', nx), nx, ny, 1))
    nst = round(Int, 6 / st.dt)
    for _ in 1:nst; step!(st); end
    T = nst * st.dt
    maximum(abs.(Array(st.Ez)[2, :, 1] .- (g.(y .- T) .- g.(2Lw .- y .- T))))
end

"batch member independence and Float32 vs Float64"
function fd2_batch()
    n = 24; ny = 60; h = 0.04
    eps1 = [1 + 2.0 * (8 <= i <= 14 && 25 <= j <= 35) for i in 1:n, j in 1:ny]
    eps2 = [1 + 5.0 * (3 <= i <= 20 && 20 <= j <= 30) for i in 1:n, j in 1:ny]
    run(T, e) = begin
        st = FDTD2D(CPU(), T, e, h; scheme = :compact4, periodic_x = true, npml_y = 12)
        prof = ones(T, n)
        for _ in 1:250
            step!(st); add_line_source!(st, prof, 10, exp(-((st.t - 2) / 0.5)^2) * sin(2π * st.t))
        end
        Array{Float64}(Array(st.Ez))
    end
    both = run(Float64, cat(eps1, eps2; dims = 3)); solo = run(Float64, reshape(eps1, n, ny, 1))
    s32 = run(Float32, reshape(eps1, n, ny, 1))
    Dict("batch_vs_solo" => maximum(abs.(both[:, :, 1] .- solo[:, :, 1])), "f32_vs_f64" => maximum(abs.(s32 .- solo)) / maximum(abs.(solo)),
         "members_differ" => maximum(abs.(both[:, :, 1] .- both[:, :, 2])))
end

# ------------------------------------------------------------------ TE_z: cylinder vs Mie (independent implementation)
fd2_dJ(n, z) = (besselj(n - 1, z) - besselj(n + 1, z)) / 2
fd2_dH(n, z) = (hankelh1(n - 1, z) - hankelh1(n + 1, z)) / 2
"Mie efficiencies (Qext, Qsca, Qabs) of an infinite cylinder, H parallel to the axis (Bohren & Huffman case II)."
function fd2_mie_te(eps, nh, a, λ)
    x = 2π * nh * a / λ; m = sqrt(complex(eps)) / nh; mx = m * x
    an(n) = (m * besselj(n, mx) * fd2_dJ(n, x) - besselj(n, x) * fd2_dJ(n, mx)) /
            (m * besselj(n, mx) * fd2_dH(n, x) - hankelh1(n, x) * fd2_dJ(n, mx))
    se = an(0); ss = abs2(se)
    for n in 1:ceil(Int, x + 4x^(1 / 3) + 6); v = an(n); se += 2v; ss += 2abs2(v); end
    2 / x * real(se), 2 / x * ss, 2 / x * (real(se) - ss)
end
"TE rod of radius r (Kottke subpixel interface) in vacuum: (Qext, Qsca, Qabs) at λs"
function fd2_te_rod(h, r, metal; λs = [0.5, 0.6, 0.7, 0.8], box = 0.03, pad = 0.1, pml = 0.3, Tdec = 15.0, uniform = false)
    nbx = round(Int, (r + box) / h); npml = round(Int, pml / h); half = nbx + round(Int, pad / h) + npml
    nx = 2half + 1; xc = half * h
    ins(x, y) = !uniform && hypot(x - xc, y - xc) <= r
    nr(x, y) = abs(hypot(x - xc, y - xc) - r) < 0.75h
    vx, n1, _ = subpixel(ins, nx, nx, h; offx = 0.5, near = nr); vy, _, n2 = subpixel(ins, nx, nx, h; offy = 0.5, near = nr)
    R3(a) = reshape(a, nx, nx, 1); EI = ones(nx, nx, 1)
    st = FDTD2DTE(CPU(), Float64, h, EI, copy(EI), R3(vx), R3(vy), metal, [1.0]; nnx = R3(n1), nny = R3(n2),
                  scheme = :compact4, npml = npml, x0 = xc, Lmax = (half + 1) * h)
    fb = FluxBox(st, half + 1 - nbx, half + 1 + nbx, half + 1 - nbx, half + 1 + nbx, 2π ./ λs)
    σs, σa, σe = run_scatter!(st, fb; T_end = st.t0 + Tdec)
    Dict("Qe" => σe[:, 1] ./ 2r, "Qs" => σs[:, 1] ./ 2r, "Qa" => σa[:, 1] ./ 2r, "maxE" => maximum(abs.(Array(st.Ex))),
         "mie" => [fd2_mie_te(epsilon_lambda(metal, λ), 1.0, r, λ) for λ in λs])
end

const FD2_DIEL = Material(eps_inf = 4.0)
const FD2_LOSSY = Material(eps_inf = 2.0, poles = [lorentz(1.5, 2π / 0.55, 2.0)])

"everything t_fdtd2d.jl needs, in one child process"
function fd2_all(full::Bool)
    R = Dict{String, Any}()
    ns = full ? [16, 32, 64, 128] : [16, 32, 64]
    for key in (full ? (:compact4, :yee2, :exp4, :compact6) : (:compact4, :yee2))
        R["pw_$(key)"] = [fd2_plane_wave_error(n, key) for n in ns]
    end
    R["pw_ns"] = ns
    for key in (:compact4, :yee2)
        R["energy_$(key)"] = fd2_energy_drift(key, 32, full ? 4000 : 600)
        R["cfl_lo_$(key)"] = fd2_cfl_growth(key, 0.98)
        R["cfl_hi_$(key)"] = fd2_cfl_growth(key, 1.03)
        R["sym_$(key)"] = fd2_symmetry(key)
    end
    R["pml20"] = fd2_pml_residual(20); R["pml40"] = fd2_pml_residual(40)
    R["pec_wall"] = [fd2_pec_wall(h) for h in (0.04, 0.02, 0.01)]
    merge!(R, fd2_batch())
    R["te_diel_h0.02"] = fd2_te_rod(0.02, 0.15, FD2_DIEL)
    R["te_lossy_h0.02"] = fd2_te_rod(0.02, 0.15, FD2_LOSSY)
    R["te_uniform"] = fd2_te_rod(0.02, 0.15, FD2_LOSSY; uniform = true, λs = [0.6])
    full && (R["te_diel_h0.01"] = fd2_te_rod(0.01, 0.15, FD2_DIEL))
    R
end
