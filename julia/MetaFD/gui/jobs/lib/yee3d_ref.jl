# Reference for the NESL 3D Yee kernel (nesl/src/yee3d.nesl): the same inputs and the same arithmetic in the same
# order, as threaded Julia loops. Used by the runner gui/jobs/run_nesl_yee3d.jl to check every NESL/VCODE result, by
# the Studio server for the dispersion test, and by gui/test/t_yee3d.jl.
#
# Layout as in the kernel: arrays are (nx, ny, nz) and the column-major linear index is the NESL node id + 1.
# One step is  H_a -= c (D+_b E_c - D+_c E_b)  then  E_a += ce_a (D-_b H_c - D-_c H_b)  with periodic wrap, c = dt/h
# (c0 = 1) and ce_a = c / eps_a. This is the Yee scheme with H half a cell and half a step ahead of E.
module Yee3DRef
export hrand, yee_inputs, yee_step!, yee_run!, yee_energy, yee_proj, plane_wave, mode_phase

"same hash as hrand in nesl/src/yee3d.nesl, nesl/src/cfd.nesl and nesl/scripts/common.jl (0-based i)"
function hrand(i::Integer, s::Integer)
    u = mod(mod(i + 7s, 46337) * 7919 + 13, 46337)
    v = mod(u * u + 17, 46337)
    w = mod(v * v + 31, 46337)
    w / 46337.0 - 0.5
end

"the kernel's own inputs (yee_init, yee_coef): six hrand fields and the three coefficient arrays c/eps"
function yee_inputs(::Type{T}, nx, ny, nz, c, vac) where {T}
    n = nx * ny * nz
    f(s) = reshape(T[T(T(hrand(q, s) + 0.5) - T(0.5)) for q in 0:n-1], nx, ny, nz)
    st = ntuple(f, 6)
    ce = vac == 1 ? ntuple(_ -> fill(T(c), nx, ny, nz), 3) :
         ntuple(a -> reshape(T[T(c) / (T(2.5) + T(3) * T(hrand(q, 6 + a))) for q in 0:n-1], nx, ny, nz), 3)
    st, ce
end

@inline wp(i, n) = i == n ? 1 : i + 1
@inline wm(i, n) = i == 1 ? n : i - 1

"one leapfrog step in place; `st` = (ex, ey, ez, hx, hy, hz), `ce` = (cx, cy, cz), `c` = dt/h"
function yee_step!(st, ce, c)
    ex, ey, ez, hx, hy, hz = st; cx, cy, cz = ce
    nx, ny, nz = size(ex)
    Threads.@threads for k in 1:nz
        kp = wp(k, nz)
        @inbounds for j in 1:ny
            jp = wp(j, ny)
            for i in 1:nx
                ip = wp(i, nx)
                hx[i, j, k] -= c * ((ez[i, jp, k] - ez[i, j, k]) - (ey[i, j, kp] - ey[i, j, k]))
                hy[i, j, k] -= c * ((ex[i, j, kp] - ex[i, j, k]) - (ez[ip, j, k] - ez[i, j, k]))
                hz[i, j, k] -= c * ((ey[ip, j, k] - ey[i, j, k]) - (ex[i, jp, k] - ex[i, j, k]))
            end
        end
    end
    Threads.@threads for k in 1:nz
        km = wm(k, nz)
        @inbounds for j in 1:ny
            jm = wm(j, ny)
            for i in 1:nx
                im = wm(i, nx)
                ex[i, j, k] += cx[i, j, k] * ((hz[i, j, k] - hz[i, jm, k]) - (hy[i, j, k] - hy[i, j, km]))
                ey[i, j, k] += cy[i, j, k] * ((hx[i, j, k] - hx[i, j, km]) - (hz[i, j, k] - hz[im, j, k]))
                ez[i, j, k] += cz[i, j, k] * ((hy[i, j, k] - hy[im, j, k]) - (hx[i, j, k] - hx[i, jm, k]))
            end
        end
    end
    st
end
function yee_run!(st, ce, c, k)
    for _ in 1:k
        yee_step!(st, ce, c)
    end
    st
end

"twice the energy per cell volume, as yee_energy in yee3d.nesl (accumulated in Float64)"
yee_energy(st, ce, c) = sum(i -> sum(Float64.(c ./ ce[i]) .* Float64.(st[i]) .^ 2), 1:3) + sum(i -> sum(Float64.(st[i]) .^ 2), 4:6)

"the six projections of yee_proj in yee3d.nesl, and the sums of |f w| that scale their rounding error"
function yee_proj(st)
    n = length(st[1])
    w(a) = [hrand(q, 10 + a) for q in 0:n-1]
    [sum(Float64.(vec(st[a])) .* w(a)) for a in 1:6], [sum(abs.(Float64.(vec(st[a])) .* w(a))) for a in 1:6]
end

"""
    plane_wave(T, nx, ny, nz, m, eps, S) -> (st, ce, c, w)

A plane wave along +x with `m` periods across the box, E along y and H along z, in a uniform medium `eps`, set up
as an exact eigenmode of the discrete scheme: Ey(i) = cos(k x_i) at step 0 and Hz(i) half a cell ahead and half
a step behind, with the amplitude ratio the discrete equations fix. After n steps Ey = cos(k x_i - n w). `S` = c0 dt / h is the Courant number, so the
kernel's c is `S` and its E coefficient `S / eps`. `w` is the phase the mode advances per step, from
sin(w/2) = (S / sqrt(eps)) sin(k h / 2).
"""
function plane_wave(::Type{T}, nx, ny, nz, m, eps, S) where {T}
    kh = 2π * m / nx
    q = S / sqrt(eps) * sin(kh / 2)
    abs(q) <= 1 || error("unstable: (S / n) sin(k h / 2) = $(q) > 1")
    w = 2asin(q)
    z = fill(zero(T), nx, ny, nz)
    ey = T[cos(kh * (i - 1)) for i in 1:nx, _ in 1:ny, _ in 1:nz]
    # A step updates H first, from step n - 1/2 to n + 1/2 with E at step n, so the stored Hz is half a step BEHIND
    # Ey: Hz = A cos(k (x + h/2) - w (n - 1/2)), and  A sin(w/2) = S sin(k h / 2)  from the H update.
    A = S * sin(kh / 2) / sin(w / 2)
    hz = T[A * cos(kh * (i - 1 + 0.5) + w / 2) for i in 1:nx, _ in 1:ny, _ in 1:nz]
    st = (copy(z), ey, copy(z), copy(z), copy(z), hz)
    ce = ntuple(_ -> fill(T(S / eps), nx, ny, nz), 3)
    st, ce, T(S), w
end

"phase (rad) of the m-period Fourier component along x of the field `f` (first y, z line)"
function mode_phase(f, m)
    nx = size(f, 1)
    s = sum(f[i, 1, 1] * cis(-2π * m * (i - 1) / nx) for i in 1:nx)
    angle(s)
end
end
