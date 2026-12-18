# Helpers for t_subgrid.jl, transcribed from scripts/50_subgrid.jl (same layouts, so the numbers are comparable with
# results/subgrid/summary.txt). Requires `using .SubGrid1D`.
const SG_RHO = Dict(:yee2 => 1.0, :compact4 => 1.2)

"coarse [0,Lc] (PEC at 0) | fine [Lc, Lc+Lf] | coarse (PEC at the right end)"
function sg_make_problem(s, hc, r, ν; nexp = 0, epsF = 1.0, Lc = 20.0, Lf = 20.0)
    Nc = round(Int, Lc / hc); Nf = round(Int, Lf / hc) * r
    L = SGBlock(Nc, hc, 0.0; scheme = s, pecL = true, nexp = nexp)
    F = SGBlock(Nf, hc / r, Lc; scheme = s, nexp = nexp, eps = epsF)
    R = SGBlock(Nc, hc, Lc + Lf; scheme = s, pecR = true, nexp = nexp)
    SGProblem(L, F, R, r, ν * hc)
end
sg_make_uniform(s, hc, ν; Ltot = 60.0) = SGUniform(SGBlock(round(Int, Ltot / hc), hc, 0.0; scheme = s, pecL = true, pecR = true), ν * hc, 0.0)
sg_gauss(x0, w) = (x, t) -> exp(-((x - t - x0) / w)^2)
sg_hgauss(x0, w) = (x, t) -> -exp(-((x - t - x0) / w)^2)
sg_init!(U::SGUniform, x0, w) = (U.B.E .= sg_gauss(x0, w).(xE(U.B), 0); U.B.H .= sg_hgauss(x0, w).(xH(U.B), -U.dt / 2); U)
sg_init!(P::SGProblem, x0, w) = set_pulse!(P, x -> sg_gauss(x0, w)(x, 0), sg_hgauss(x0, w))

"max relative energy drift over nsteps (summary section 2)"
function sg_energy_drift(s, r, epsF, nsteps)
    P = sg_make_problem(s, 0.1, r, 0.99 / SG_RHO[s]; epsF = epsF); sg_init!(P, 10, 1)
    W0 = sg_step!(P); mx = 0.0
    for _ in 1:nsteps; mx = max(mx, abs(sg_step!(P) - W0) / W0); end
    mx
end

"max |E| over nsteps at nu*rho = f (summary section 3); stops at blow-up, returns (max, step of blow-up or 0)"
function sg_cfl(s, f, nsteps; r = 4)
    P = sg_make_problem(s, 0.1, r, f / SG_RHO[s]); sg_init!(P, 10, 1)
    mx = 0.0
    for n in 1:nsteps
        sg_step!(P); m = max(maximum(abs, P.L.E), maximum(abs, P.F.E), maximum(abs, P.R.E)); mx = max(mx, m)
        (!isfinite(m) || m > 1e6) && return (mx, n)
    end
    (mx, 0)
end

"L2 error of the Gaussian through the fine patch at t = 40 (summary section 5); r = 0: uniform grid"
function sg_conv_error(s, νf, r, hc)
    ν = νf / SG_RHO[s]; T = 40.0
    nst = ceil(Int, T / (ν * hc)); ν = T / nst / hc
    Eex(x) = sg_gauss(10, 1)(x, T)
    if r == 0
        U = sg_init!(sg_make_uniform(s, hc, ν), 10, 1)
        for _ in 1:nst; sg_step!(U); end
        return l2err(U, Eex)
    end
    P = sg_make_problem(s, hc, r, ν); sg_init!(P, 10, 1)
    for _ in 1:nst; sg_step!(P); end
    l2err(P, Eex)
end

"interface reflection |R(kh)| and fitted slope on kh ∈ [0.1, 0.5] (summary section 4)"
function sg_reflection(s, hc, r, νρ; nexp = 0)
    ν = νρ / SG_RHO[s]
    P = sg_make_problem(s, hc, r, ν; nexp = nexp); U = sg_make_uniform(s, hc, ν)
    sg_init!(P, 6, 0.4); sg_init!(U, 6, 0.4)
    ip = round(Int, 10 / hc) + 1
    nst = round(Int, 38.0 / P.dt)
    sp = zeros(nst); su = zeros(nst); tt = zeros(nst)
    for n in 1:nst
        sg_step!(P); sg_step!(U); sp[n] = P.L.E[ip]; su[n] = U.B.E[ip]; tt[n] = P.t
    end
    inc = [t < 14 ? su[n] : 0.0 for (n, t) in enumerate(tt)]
    rf = [t >= 14 ? sp[n] - su[n] : 0.0 for (n, t) in enumerate(tt)]
    ks = exp.(range(log(0.02 / hc), log(1.6 / hc); length = 60))
    dft(sig) = [abs(sum(sig[n] * cis(k * (n - 1) * P.dt) for n in eachindex(sig))) * P.dt for k in ks]
    Ai = dft(inc); Ar = dft(rf)
    ok = Ai .> 1e-6 * maximum(Ai)
    R = Ar[ok] ./ Ai[ok]; kh = ks[ok] .* hc
    sel = (kh .>= 0.1) .& (kh .<= 0.5)
    X = [ones(count(sel)) log.(kh[sel])]; c = X \ log.(R[sel])
    R[argmin(abs.(kh .- 0.1))], c[2]
end
