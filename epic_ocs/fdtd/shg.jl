# Second harmonic in a suspended lithium niobate film with the 3D nonlinear solver (julia/MetaFD/src/fdtd3d.jl). Used by epic_fdtd.jl (stage shg) and nonlinear.jl.
include(joinpath(SRC, "fdtd3d.jl"))
function shg_run(E1, poled; h = 0.03, nt = round(Int, 0.6 / h), Lc = 36.0, lam = 1.31, T = Float32, tol = 1e-6, scheme = :compact4)
    np = round(Int, 0.72 / h); nx = round(Int, Lc / h) + 2np; ny = 2round(Int, 1.5 / h); t = nt * h; j0 = ny ÷ 2 - nt ÷ 2; n1, n2 = MetaFD.sellmeier_LN(lam), MetaFD.sellmeier_LN(lam / 2)
    m1, m2 = pic_slab_mode(n1, 1.0, t, lam; pol = :E), pic_slab_mode(n2, 1.0, t, lam / 2; pol = :E); per = lam / 2 / (m2.neff - m1.neff); xs = np * h + 1.2
    mask = zeros(nx, ny, 2); for i in 1:nx, j in j0+1:j0+nt; mask[i, j, :] .= poled && (i - 1) * h > xs && isodd(floor(Int, ((i - 1) * h - xs) / (per / 2))) ? -1 : 1; end
    u = MetaFD.Units(); c(d) = MetaFD.chi2_norm(u, d); chi = c(25.2)
    st = FDTD3D(BACKEND, T, (nx, ny, 2), h; periodic = (false, false, true), npml = (np, np, 0), mats = (MetaFD.lithium_niobate(:o), MetaFD.lithium_niobate(:o), MetaFD.lithium_niobate(:e)), chi2 = (c(4.4), c(2.1), chi), mask = mask, tol = tol, scheme = scheme)
    yc = (j0 + (nt + 1) / 2 - 1) * h; ys = [(j - 1) * h - yc for j in 1:ny]; ph1, ph2 = m1.profile.(ys), m2.profile.(ys); prof = todev3(BACKEND, T, repeat(ph1, 1, 2)); om = 2π / lam
    Tend = 1.35 * 2.4 * Lc + 30; dt = Float64(st.dt); nst = ceil(Int, Tend / dt); n0 = nst - round(Int, 16lam / dt); A = [KernelAbstractions.zeros(BACKEND, ComplexF32, nx, ny) for _ in 1:2]; W = 0.0; tw = @elapsed for n in 1:nst
        r = st.t < 25 ? sinpi(st.t / 50)^2 : 1.0; step!(st; src = (3, 1, np + 4, prof, 2 * m1.neff * E1 / h * r * sin(om * st.t)))
        if n > n0; w = sinpi((n - n0) / (nst - n0))^2; W += w; for q in 1:2; @views A[q] .+= ComplexF32(w * cis(q * om * st.t)) .* st.E[3][:, :, 1]; end; end
    end
    F = [Array(a) .* (2 / W) for a in A]; pj(F, p) = [sum(F[i, :] .* p) / sum(p .^ 2) for i in 1:nx]; a1, a2 = pj(F[1], ph1), pj(F[2], ph2); core = abs.(mask[:, :, 1])
    ov = sum(ph1[j]^2 * ph2[j] * core[1, j] for j in 1:ny) / sum(ph2 .^ 2); (F = F, core = core, dom = mask[:, :, 1], a1 = a1, a2 = a2, m1 = m1, m2 = m2, per = per, xs = xs, kap = 2π / (lam / 2) / (4m2.neff) * chi * ov, h = h, np = np, t = t, secs = tw, iters = st.iters / max(st.solves, 1), fails = st.fails, cells = nx * ny * 2, steps = nst)
end
"Coupled-mode theory without depletion, integrated over the drawn domains from the source plane: field of the harmonic along the film, last index, pump amplitude."
function shg_theory(s)
    i1 = round(Int, s.xs / s.h) + 1; i2 = size(s.F[1], 1) - s.np - round(Int, 0.6 / s.h); a = sum(abs, s.a1[i1:i1+round(Int, 1.2 / s.h)]) / (round(Int, 1.2 / s.h) + 1); dk = 2π / s.per; x0 = (s.np + 4) * s.h; g = 0.0 + 0im; th = zeros(size(s.F[1], 1))
    for i in s.np+5:i2; g += im * s.kap * a^2 * s.dom[i, round(Int, size(s.dom, 2) / 2)] * cis(-dk * ((i - 1) * s.h - x0)) * s.h; th[i] = abs(g); end; th, i2, a
end
