# 1D nonlinear dispersive Maxwell (E_x, H_y, propagation z), normalised units (c = eps0 = mu0 = 1):
#   dH/dt = dE/dz            (H at half nodes z_{i+1/2}, half time steps)
#   dD/dt = dH/dz - J_src    (D, E, ADE states at integer nodes / integer steps)
#   D = eps_inf E + sum_p P_p + chi2 E^2 + chi3 E^3
# Space: staggered operator from compact.jl (:yee2, :exp4, :compact4, :compact6); periodic
# (cyclic tridiagonal) or open (CPML + explicit boundary rows).
# Time: leapfrog for (H, D); Crank–Nicolson for every ADE pole (unconditionally stable,
# dissipative iff b1 > 0); nonlinear constitutive law solved pointwise by Newton.
# kerr = :pointwise   D^{n+1} = D(E^{n+1})                      (standard)
# kerr = :energy      D^{n+1} - D^n = eps_inf dE + (3/2) chi3 dE (a^2 + b^2) + chi2-pointwise + dP
#                     (discrete-gradient law: (a+b)/2 dD_kerr = (3/4) chi3 (a^4 - b^4) exactly,
#                      gives exact conservation of the discrete energy in the lossless chi3 case)

mutable struct NLMaxwell1D{S}
    N::Int; h::Float64; dt::Float64
    scheme::StaggeredScheme
    periodic::Bool
    E::Vector{Float64}; D::Vector{Float64}; H::Vector{Float64}
    mat::Vector{Int}                         # material id per E node
    mats::Vector{Material}
    F::Matrix{Float64}; J::Matrix{Float64}   # Pole2 states (pole slot, node)
    Pd::Matrix{Float64}                      # Debye states
    # per-material CN coefficients
    cn2::Vector{Vector{NTuple{6, Float64}}}  # (q, 2-q, dt*b0, dt*a0/2 - a1, dt*a0/2 + a1, h=dt/2)
    cnd::Vector{Vector{NTuple{2, Float64}}}  # Debye ( (tau-h)/(tau+h), h de/(tau+h) )
    trif::Union{Nothing, TriFactor}; trib::Union{Nothing, TriFactor}
    af::Vector{Float64}; bf::Vector{Float64}; ab::Vector{Float64}; bb::Vector{Float64}
    bE::Vector{Float64}; aE::Vector{Float64}; bH::Vector{Float64}; aH::Vector{Float64}
    ψE::Vector{Float64}; ψH::Vector{Float64}
    wk::Vector{Float64}
    kerr::Symbol
    t::Float64
    newton_iters::Int
    newton_fail::Int                         # node solves that did not converge or left the monotone branch
end

function NLMaxwell1D(N, h, mats::Vector{Material}, mat::Vector{Int}; scheme = :compact4, periodic = false,
                     npml = 40, courant = nothing, dt = nothing, kerr = :pointwise)
    s = STAGGERED[scheme]
    dt = dt === nothing ? (courant === nothing ? 0.9 / stability_rho(s) : courant) * h : dt
    np = maximum(length(m.poles) for m in mats; init = 0); nd = maximum(length(m.debye) for m in mats; init = 0)
    cn2 = [[begin
                q = 1 + dt * p.b1 / 2 + dt^2 * p.b0 / 4
                (q, 2 - q, dt * p.b0, dt * p.a0 / 2 - p.a1, dt * p.a0 / 2 + p.a1, dt / 2)
            end for p in m.poles] for m in mats]
    cnd = [[((d.τ - dt / 2) / (d.τ + dt / 2), dt / 2 * d.de / (d.τ + dt / 2)) for d in m.debye] for m in mats]
    af = fill(s.a / h, N); bf = fill(s.b / 3 / h, N); ab = copy(af); bb = copy(bf)
    explf = Int[]; explb = Int[]
    if !periodic
        explf = [1, N - 1, N]; explb = [1, 2, N]
        for r in explf; af[r] = 1 / h; bf[r] = 0; end
        for r in explb; ab[r] = 1 / h; bb[r] = 0; end
    end
    trif = s.α == 0 ? nothing : TriFactor(N, s.α; periodic = periodic, explicit_rows = explf)
    trib = s.α == 0 ? nothing : TriFactor(N, s.α; periodic = periodic, explicit_rows = explb)
    npml = periodic ? 0 : npml
    bE, aE = cpml_profile(N, npml, h, dt; half = false); bH, aH = cpml_profile(N, npml, h, dt; half = true)
    st = NLMaxwell1D{Nothing}(N, h, dt, s, periodic, zeros(N), zeros(N), zeros(N), mat, mats,
        zeros(max(np, 1), N), zeros(max(np, 1), N), zeros(max(nd, 1), N), cn2, cnd, trif, trib, af, bf, ab, bb,
        bE, aE, bH, aH, zeros(N), zeros(N), zeros(N), kerr, 0.0, 0, 0)
    for i in 1:N; st.D[i] = 0.0; end
    st
end

@inline idx(st, i) = st.periodic ? mod1(i, st.N) : i
@inline getv(st, v, i) = st.periodic ? v[mod1(i, st.N)] : ((1 <= i <= st.N) ? v[i] : 0.0)

"Forward staggered derivative of E into wk (values at i+1/2)."
function dfwd!(st::NLMaxwell1D, out, f)
    @inbounds for i in 1:st.N
        out[i] = st.af[i] * (getv(st, f, i + 1) - f[i]) + st.bf[i] * (getv(st, f, i + 2) - getv(st, f, i - 1))
    end
    st.trif === nothing || solve!(out, st.trif)
    out
end
function dbwd!(st::NLMaxwell1D, out, f)
    @inbounds for i in 1:st.N
        out[i] = st.ab[i] * (f[i] - getv(st, f, i - 1)) + st.bb[i] * (getv(st, f, i + 1) - getv(st, f, i - 2))
    end
    st.trib === nothing || solve!(out, st.trib)
    out
end

"Set E (and D, P consistently at rest: J = 0, P = chi_static E is NOT assumed; P = given or 0)."
function set_state!(st::NLMaxwell1D, E, H; P = nothing, Jp = nothing)
    st.E .= E; st.H .= H
    P === nothing || (st.F .= P); Jp === nothing || (st.J .= Jp)
    for i in 1:st.N
        m = st.mats[st.mat[i]]
        st.D[i] = m.eps_inf * E[i] + m.chi2 * E[i]^2 + m.chi3 * E[i]^3 +
                  sum(st.F[p, i] for p in 1:length(m.poles); init = 0.0) + sum(st.Pd[p, i] for p in 1:length(m.debye); init = 0.0)
    end
end

"One time step. `src` = (node, amplitude) soft current: D[node] += dt*amp."
function step!(st::NLMaxwell1D; src = nothing)
    N = st.N; dt = st.dt
    # H^{n+1/2}
    dfwd!(st, st.wk, st.E)
    @inbounds for i in 1:N
        d = st.wk[i]
        if st.aH[i] != 0
            st.ψH[i] = st.bH[i] * st.ψH[i] + st.aH[i] * d; d += st.ψH[i]
        end
        st.H[i] += dt * d
    end
    # D^{n+1}
    dbwd!(st, st.wk, st.H)
    Dold = 0.0
    @inbounds for i in 1:N
        d = st.wk[i]
        if st.aE[i] != 0
            st.ψE[i] = st.bE[i] * st.ψE[i] + st.aE[i] * d; d += st.ψE[i]
        end
        Dold = st.D[i]
        st.D[i] += dt * d
        if src !== nothing && i == src[1]
            st.D[i] += dt * src[2]
        end
        # constitutive solve with CN ADEs: P^{n+1} = c + k E^{n+1}
        m = st.mats[st.mat[i]]; mi = st.mat[i]
        Eo = st.E[i]
        csum = 0.0; ksum = 0.0
        for (p, co) in enumerate(st.cn2[mi])
            q, q2, dtb0, cE0, cE1, hh = co
            jc = (st.J[p, i] * q2 - dtb0 * st.F[p, i] + cE0 * Eo) / q
            jk = cE1 / q
            csum += st.F[p, i] + hh * (st.J[p, i] + jc); ksum += hh * jk
        end
        for (p, co) in enumerate(st.cnd[mi])
            r, g = co
            csum += r * st.Pd[p, i] + g * Eo; ksum += g
        end
        a = Eo
        if st.kerr === :energy
            # D_new - D_old = eps_inf (a-Eo) + 1.5 chi3 (a-Eo)(a^2+Eo^2) + chi2 (a^2-Eo^2) + (P_new - P_old)
            Pold = sum(st.F[p, i] for p in 1:length(m.poles); init = 0.0) + sum(st.Pd[p, i] for p in 1:length(m.debye); init = 0.0)
            R = st.D[i] - Dold + Pold - csum
            conv = false; gp = 1.0
            for it in 1:30
                dE = a - Eo
                g = m.eps_inf * dE + 1.5m.chi3 * dE * (a^2 + Eo^2) + m.chi2 * (a^2 - Eo^2) + ksum * a - R
                gp = m.eps_inf + 1.5m.chi3 * ((a^2 + Eo^2) + 2a * dE) + 2m.chi2 * a + ksum
                δ = g / gp; a -= δ; st.newton_iters += 1
                if abs(δ) < 1e-15 * (1 + abs(a)); conv = true; break; end
            end
            newton_check!(st, conv, a, gp, i)
        else
            R = st.D[i] - csum
            A = m.eps_inf + ksum
            conv = false; gp = 1.0
            for it in 1:30
                g = A * a + m.chi2 * a^2 + m.chi3 * a^3 - R
                gp = A + 2m.chi2 * a + 3m.chi3 * a^2
                δ = g / gp; a -= δ; st.newton_iters += 1
                if abs(δ) < 1e-15 * (1 + abs(a)); conv = true; break; end
            end
            newton_check!(st, conv, a, gp, i)
        end
        st.E[i] = a
        for (p, co) in enumerate(st.cn2[mi])
            q, q2, dtb0, cE0, cE1, hh = co
            Jn = (st.J[p, i] * q2 - dtb0 * st.F[p, i] + cE0 * Eo + cE1 * a) / q
            st.F[p, i] += hh * (st.J[p, i] + Jn); st.J[p, i] = Jn
        end
        for (p, co) in enumerate(st.cnd[mi])
            r, g = co
            st.Pd[p, i] = r * st.Pd[p, i] + g * (Eo + a)
        end
    end
    st.t += dt
    st
end

"""
Discrete energy of the leapfrog/CN scheme (periodic, lossless):
    W^n = electric_energy(E^n, P^n, J^n) + 1/2 h sum_i H_i^{n+1/2} H_i^{n-1/2}
Usage: Ue = electric_energy(st); Hold = copy(st.H); step!(st); W = Ue + magnetic_cross(st, Hold).
(the chi3 part is exact with kerr = :energy; chi2 contributes an O(dt^2) defect)
"""
function electric_energy(st::NLMaxwell1D)
    U = 0.0
    @inbounds for i in 1:st.N
        m = st.mats[st.mat[i]]; e = st.E[i]
        U += 0.5m.eps_inf * e^2 + (2 / 3) * m.chi2 * e^3 + 0.75m.chi3 * e^4
        for (p, pl) in enumerate(m.poles)
            pl.a0 > 0 && (U += (st.J[p, i]^2 + pl.b0 * st.F[p, i]^2) / (2pl.a0))
        end
    end
    U * st.h
end
magnetic_cross(st::NLMaxwell1D, Hold) = 0.5 * st.h * sum(st.H .* Hold)

"""Guard for the per-node constitutive Newton solve: a non-finite E is an error; non-convergence within
30 iterations, or dD/dE <= 0 at the root (the solve jumped past a fold of D(E), e.g. negative Kerr), is
counted in `st.newton_fail` and warned about once."""
function newton_check!(st::NLMaxwell1D, conv, a, gp, i)
    isfinite(a) || error("NLMaxwell1D: constitutive Newton solve produced non-finite E at node $i, t = $(st.t)")
    if !conv || gp <= 0
        st.newton_fail += 1
        @warn "NLMaxwell1D: constitutive solve failed at node $i, t = $(st.t) (converged=$conv, dD/dE=$gp); see newton_fail" maxlog = 1
    end
    nothing
end
