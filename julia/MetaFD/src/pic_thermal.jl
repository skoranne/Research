# Thermo-optic phase shifter: two-dimensional heat conduction in the waveguide cross-section.
# Add-on file (not part of the MetaFD module, no dependency beyond LinearAlgebra). It gives what the optical FDTD
# cannot: the heater power for a phase of pi and the switching time of a Mach-Zehnder element.
#
# Cross-section (um): y = 0 is the top of the Si substrate, taken as an ideal heat sink (T = 0); buried oxide of
# thickness t_box; the Si core (w_core x t_core) on it, centred at x = 0; oxide cladding t_clad thick above the
# core; a metal heater (w_heat x t_heat) on the cladding above the core; the top and the sides are adiabatic.
# Finite volumes on a uniform grid h, harmonic-mean conductances, per unit length along the waveguide:
#   steady state   K T = q            (banded Cholesky, below)
#   transient      C dT/dt = -K T + q (backward Euler, one factorisation)
# With R' = (mean core temperature) / (heater power per unit length) [K m / W]:
#   phase = (2 pi / lambda) (dn/dT) R' P      ->      P_pi = lambda / (2 (dn/dT) R').

"""
    band_cholesky!(AB, kd) -> AB

Cholesky factor U (A = U' U) of a symmetric positive definite band matrix in upper band storage,
AB[kd + 1 + i - j, j] = A[i, j] for max(1, j - kd) <= i <= j, in place.
"""
function band_cholesky!(AB::Matrix{Float64}, kd::Int)
    n = size(AB, 2)
    @inbounds for j in 1:n
        lo = max(1, j - kd)
        for i in lo:j-1
            s = AB[kd+1+i-j, j]
            for k in max(lo, i - kd):i-1
                s -= AB[kd+1+k-i, i] * AB[kd+1+k-j, j]
            end
            AB[kd+1+i-j, j] = s / AB[kd+1, i]
        end
        s = AB[kd+1, j]
        for k in lo:j-1; s -= AB[kd+1+k-j, j]^2; end
        s > 0 || throw(ArgumentError("band_cholesky!: the matrix is not positive definite (pivot $j)"))
        AB[kd+1, j] = sqrt(s)
    end
    AB
end
"Solve U' U x = b in place with the factor of `band_cholesky!`."
function band_solve!(AB::Matrix{Float64}, kd::Int, b::Vector{Float64})
    n = size(AB, 2)
    @inbounds for j in 1:n                                       # U' y = b
        s = b[j]
        for k in max(1, j - kd):j-1; s -= AB[kd+1+k-j, j] * b[k]; end
        b[j] = s / AB[kd+1, j]
    end
    @inbounds for j in n:-1:1                                    # U x = y
        b[j] /= AB[kd+1, j]
        for k in max(1, j - kd):j-1; b[k] -= AB[kd+1+k-j, j] * b[j]; end
    end
    b
end

"""
    thermal_phase_shifter(; w_core=0.40, t_core=0.22, t_box=2.0, t_clad=1.0, w_heat=2.0, t_heat=0.12, width=40.0,
                          h=0.05, lam=1.31, dndT=1.86e-4, k_si=148.0, k_ox=1.38, k_heat=29.0, c_si=1.63e6,
                          c_ox=1.64e6, c_heat=3.2e6, dt=0.1e-6, t_end=120e-6, x_probe=25.0) -> NamedTuple

Lengths in um, conductivities in W/(m K), volumetric heat capacities in J/(m^3 K), times in s.
Returns `R` (K m / W), `P_pi_mW`, the 10-90 % rise time `t_rise_us` and the 1/e time `tau_us` of the core
temperature after a power step, `settle99_us` (time to 99 % of the final value), and `leak`: the temperature of a
core-height point `x_probe` um to the side relative to the driven core (thermal crosstalk to a neighbour).
The core may be any material (`k_si`, `c_si`, `dndT` are its conductivity, heat capacity and the thermo-optic
coefficient of the mode). `trench_at` (um from the centre) puts an air trench `trench_w` wide on each side, etched
from the top of the cladding down by `trench_depth` (default: to the substrate).
"""
function thermal_phase_shifter(; w_core = 0.40, t_core = 0.22, t_box = 2.0, t_clad = 1.0, w_heat = 2.0, t_heat = 0.12,
                               width = 40.0, h = 0.05, lam = 1.31, dndT = 1.86e-4, k_si = 148.0, k_ox = 1.38, k_heat = 29.0,
                               c_si = 1.63e6, c_ox = 1.64e6, c_heat = 3.2e6, dt = 0.1e-6, t_end = 120e-6, x_probe = 25.0,
                               uniform::Bool = false, trench_at = nothing, trench_w = 4.0, trench_depth = nothing)
    nx = round(Int, width / h); ny = round(Int, (t_box + t_core + t_clad + t_heat) / h)
    xs = [(i - 0.5) * h - width / 2 for i in 1:nx]; ys = [(j - 0.5) * h for j in 1:ny]
    ytop = t_box + t_core + t_clad
    incore(x, y) = abs(x) <= w_core / 2 && t_box <= y <= t_box + t_core
    inheat(x, y) = abs(x) <= w_heat / 2 && y >= ytop
    k = fill(Float64(k_ox), nx, ny); c = fill(Float64(c_ox), nx, ny); src = zeros(nx, ny)
    for j in 1:ny, i in 1:nx
        x = xs[i]; y = ys[j]
        if !uniform && incore(x, y); k[i, j] = k_si; c[i, j] = c_si; end
        if inheat(x, y)
            uniform || (k[i, j] = k_heat; c[i, j] = c_heat); src[i, j] = 1.0
        elseif y >= ytop && !uniform
            k[i, j] = 1e-6; c[i, j] = 1e-3                       # air beside the heater: no conduction, no capacity
        end
    end
    if trench_at !== nothing                                     # air trenches on both sides, etched down from the top of the cladding
        trench_at > max(w_core, w_heat) / 2 || throw(ArgumentError("trench_at must lie outside the core and the heater"))
        ybot = trench_depth === nothing ? 0.0 : ytop - trench_depth
        for j in 1:ny, i in 1:nx
            (trench_at <= abs(xs[i]) <= trench_at + trench_w && ybot <= ys[j] < ytop) && (k[i, j] = 1e-6; c[i, j] = 1e-3)
        end
    end
    src ./= sum(src)                                             # 1 W per metre of waveguide over the heater cells
    n = nx * ny; kd = ny; idx(i, j) = (i - 1) * ny + j
    hm(a, b) = 2a * b / (a + b)
    AB = zeros(kd + 1, n)                                        # upper band storage: AB[kd+1+r-col, col]
    add(r, col, v) = (AB[kd+1+r-col, col] += v)
    for i in 1:nx, j in 1:ny
        me = idx(i, j)
        j == 1 && add(me, me, 2k[i, j])                          # half a cell to the heat sink at y = 0
        if j < ny
            g = hm(k[i, j], k[i, j+1]); add(me, me, g); add(me + 1, me + 1, g); add(me, me + 1, -g)
        end
        if i < nx
            g = hm(k[i, j], k[i+1, j]); add(me, me, g); add(me + ny, me + ny, g); add(me, me + ny, -g)
        end
    end
    q = [src[i, j] for i in 1:nx for j in 1:ny]                  # i outer, j inner: matches idx
    core = [idx(i, j) for i in 1:nx for j in 1:ny if incore(xs[i], ys[j])]
    jc = argmin(abs.(ys .- (t_box + t_core / 2))); probe = idx(argmin(abs.(xs .- x_probe)), jc)
    Ks = band_cholesky!(copy(AB), kd)
    T = band_solve!(Ks, kd, copy(q))
    R = sum(T[core]) / length(core)                              # K per (W/m)
    # transient: (C/dt + K) T+ = C/dt T + q
    cap = [c[i, j] * (h * 1e-6)^2 for i in 1:nx for j in 1:ny]
    M = copy(AB); for m in 1:n; M[kd+1, m] += cap[m] / dt; end
    band_cholesky!(M, kd)
    Tn = zeros(n); nt = ceil(Int, t_end / dt); tr = zeros(nt)
    for s in 1:nt
        Tn = band_solve!(M, kd, cap ./ dt .* Tn .+ q)
        tr[s] = sum(@view Tn[core]) / length(core)
    end
    tcross(f) = (s = findfirst(>=(f * R), tr); s === nothing ? NaN : (s == 1 ? dt : (s - 1 + (f * R - tr[s-1]) / (tr[s] - tr[s-1])) * dt))
    (R = R, P_pi_mW = 1e3 * lam * 1e-6 / (2 * dndT * R), t_rise_us = 1e6 * (tcross(0.9) - tcross(0.1)), tau_us = 1e6 * tcross(1 - exp(-1)),
     settle99_us = 1e6 * tcross(0.99), leak = T[probe] / R, final_fraction = tr[end] / R, trace = tr, dt = dt)
end
