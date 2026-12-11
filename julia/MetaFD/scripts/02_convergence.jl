# Convergence / accuracy of the compact and explicit high-order operators.
#  (a) truncation error of the 1D operators on a smooth periodic function (CPU, Float64)
#  (b) numerical dispersion (phase-velocity error vs points per wavelength)
#  (c) full 2D TM FDTD on a doubly periodic box, plane wave, Yoshida-6 time stepping so that
#      the measured order is the spatial one; run on GPU (Float64) and checked on CPU.
#   julia --project=. scripts/02_convergence.jl
ENV["GKSwstype"] = "100"
using MetaFD, Plots, Printf, DelimitedFiles, KernelAbstractions, CUDA
const OUT = joinpath(@__DIR__, "..", "results", "convergence"); mkpath(OUT)
log = open(joinpath(OUT, "summary.txt"), "w")
say(a...) = (s = string(a...); println(s); println(log, s); flush(log))
rate(e) = [log2(e[i] / e[i+1]) for i in 1:length(e)-1]

# ---------------- (a) operator truncation
f(x) = sin(2π * x) + 0.5cos(6π * x)
df(x) = 2π * cos(2π * x) - 3π * sin(6π * x)
d2f(x) = -(2π)^2 * sin(2π * x) - 0.5 * (6π)^2 * cos(6π * x)
ns = [16, 32, 64, 128, 256]
say("== (a) 1D operator truncation error, f = sin 2pi x + 0.5 cos 6pi x on [0,1) ==")
pa = plot(; xscale = :log10, yscale = :log10, xlabel = "N", ylabel = "max error", title = "staggered d/dx", legend = :bottomleft)
for key in (:yee2, :exp4, :compact4, :compact6)
    s = STAGGERED[key]; errs = Float64[]
    for n in ns
        h = 1 / n; x = (0:n-1) .* h
        d = staggered_derivative(f.(x), h, s; fwd = true)
        push!(errs, maximum(abs.(d .- df.(x .+ h / 2))))
    end
    plot!(pa, ns, errs; marker = :o, label = string(key))
    say(@sprintf("  %-9s errors %s  rates %s", key, join(map(e -> @sprintf("%.2e", e), errs), " "),
                 join(map(r -> @sprintf("%.2f", r), rate(errs)), " ")))
end
pb = plot(; xscale = :log10, yscale = :log10, xlabel = "N", ylabel = "max error", title = "collocated d2/dx2 (wave_eqn.jl)", legend = :bottomleft)
for key in (:c2, :e4, :p4, :p6)
    s = COLLOCATED2[key]; errs = Float64[]
    for n in ns
        h = 1 / n; x = (0:n-1) .* h
        push!(errs, maximum(abs.(collocated_d2(f.(x), h, s) .- d2f.(x))))
    end
    plot!(pb, ns, errs; marker = :o, label = string(key))
    say(@sprintf("  %-9s errors %s  rates %s", key, join(map(e -> @sprintf("%.2e", e), errs), " "),
                 join(map(r -> @sprintf("%.2f", r), rate(errs)), " ")))
end

# ---------------- (b) dispersion
θ = range(0.01, π; length = 400)
pc = plot(; xlabel = "points per wavelength", ylabel = "|k'/k - 1|", yscale = :log10, xscale = :log10,
          title = "1D semi-discrete phase error", legend = :bottomleft)
say("\n== (b) phase error |k'/k-1| at 10 and 20 points per wavelength, stability factor rho ==")
for key in (:yee2, :exp4, :compact4, :compact6)
    s = STAGGERED[key]
    err = abs.(modified_wavenumber.(Ref(s), θ) ./ θ .- 1)
    plot!(pc, 2π ./ θ, err; label = string(key))
    e10 = abs(modified_wavenumber(s, 2π / 10) / (2π / 10) - 1); e20 = abs(modified_wavenumber(s, 2π / 20) / (2π / 20) - 1)
    say(@sprintf("  %-9s ppw=10: %.2e  ppw=20: %.2e  rho=%.4f  max 2D Courant=%.4f", key, e10, e20, stability_rho(s),
                 1 / (sqrt(2) * stability_rho(s))))
end

# ---------------- (c) 2D FDTD convergence
function plane_wave_error(backend, T, n, key; periods = 1.0, courant = 0.08)
    h = 1.0 / n; kx = 2π; ky = 2π; ω = sqrt(kx^2 + ky^2)
    eps = ones(n, n, 1)
    st = FDTD2D(backend, T, eps, h; scheme = key, periodic_x = true, periodic_y = true, npml_y = 0, courant = courant)
    x = (0:n-1) .* h
    Ez0 = [cos(kx * xi + ky * yj) for xi in x, yj in x]
    Hx0 = [(ky / ω) * cos(kx * xi + ky * (yj + h / 2)) for xi in x, yj in x]
    Hy0 = [-(kx / ω) * cos(kx * (xi + h / 2) + ky * yj) for xi in x, yj in x]
    copyto!(st.Ez, T.(reshape(Ez0, n, n, 1))); copyto!(st.Hx, T.(reshape(Hx0, n, n, 1))); copyto!(st.Hy, T.(reshape(Hy0, n, n, 1)))
    Tend = periods * 2π / ω
    nst = ceil(Int, Tend / (courant * h)); dt = Tend / nst
    for _ in 1:nst; step_composed!(st, YOSHIDA6, dt); end
    KernelAbstractions.synchronize(backend)
    Ez = Array(st.Ez)[:, :, 1]
    ex = [cos(kx * xi + ky * yj - ω * Tend) for xi in x, yj in x]
    maximum(abs.(Ez .- ex))
end
say("\n== (c) 2D TM FDTD, periodic box, plane wave k=(2pi,2pi), one period, Yoshida-6 in time ==")
gpu = CUDA.functional()
backend = gpu ? CUDABackend() : CPU()
say("backend: ", backend, gpu ? " ($(CUDA.name(CUDA.device())))" : "")
n2 = [16, 32, 64, 128]
pd = plot(; xscale = :log10, yscale = :log10, xlabel = "N per unit length", ylabel = "max |Ez - exact|",
          title = "2D FDTD plane wave (Float64)", legend = :bottomleft)
rows = []
for key in (:yee2, :exp4, :compact4, :compact6)
    errs = [plane_wave_error(backend, Float64, n, key) for n in n2]
    plot!(pd, n2, errs; marker = :o, label = string(key))
    say(@sprintf("  %-9s errors %s  rates %s", key, join(map(e -> @sprintf("%.2e", e), errs), " "),
                 join(map(r -> @sprintf("%.2f", r), rate(errs)), " ")))
    push!(rows, (key, errs))
end
# CPU cross-check of the KernelAbstractions code path (same kernels on threads)
ec = plane_wave_error(CPU(), Float64, 32, :compact6); eg = rows[4][2][2]
say(@sprintf("  CPU vs GPU, compact6 N=32: %.3e vs %.3e (rel diff %.1e)", ec, eg, abs(ec - eg) / eg))
plot!(pd, n2, 3e2 .* (n2 ./ 16.0) .^ -2 .* rows[1][2][1] / 3e2; ls = :dot, lc = :gray, label = "slope 2")
savefig(plot(pa, pb, pc, pd; layout = (2, 2), size = (1300, 1000)), joinpath(OUT, "convergence.png"))
close(log)
