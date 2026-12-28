# Nanobeam photonic-crystal cavity by 3D FDTD: resonance, quality factor and mode volume, for the ion-photon interface of TLSQPU. Add-on file: include fdtd3d.jl, then this file.
#
# The mode volume is obtained twice: from the field energy, V = Int eps E^2 / max(eps E^2), and from the work that a point current does on the mode. A current moment J(t) at r0 leaves the energy
# U = |Int J exp(i w t) dt|^2 E_m(r0)^2 / 2 with E_m the mode normalised to Int eps E_m^2 = 1, so |J~|^2/(2 eps(r0) U) = 1/(eps(r0) E_m(r0)^2) is the volume seen by an emitter at r0 (its local density of states).
# Lossless, dispersion-free dielectrics; lengths scale: V/lambda^3 and Q do not change when the whole structure and lambda are multiplied by the same number.
using KernelAbstractions

@kernel function eps_update!(E, @Const(D), @Const(ie)); I = @index(Global); @inbounds E[I] += D[I] * ie[I]; end
@kernel function energy2!(w, @Const(E1), @Const(E2), @Const(E3), @Const(i1), @Const(i2), @Const(i3), add)
    I = @index(Global); @inbounds begin
        v = zero(eltype(w)); i1[I] > 0 && (v += E1[I]^2 / i1[I]); i2[I] > 0 && (v += E2[I]^2 / i2[I]); i3[I] > 0 && (v += E3[I]^2 / i3[I]); w[I] = add ? w[I] + v : v
    end
end

"""nanobeam(; a, w, t, f0, f1, ntaper, nmirror, nright, eps_core) -> (eps(x, y, z), half length). Suspended beam along x, centred on the solid between the two middle holes. Round holes at (j - 1/2) a; the area
fraction pi r^2/(a w) goes quadratically from f0 at the centre to f1 over `ntaper` holes, then `nmirror` holes of f1 (`nright` on the +x side, fewer = output guide)."""
function nanobeam(; a = 0.5, w = 0.75, t = 0.3, f0 = 0.2, f1 = 0.1, ntaper = 15, nmirror = 8, nright = nmirror, eps_core = 2.211^2)
    r = [sqrt((j <= ntaper ? f0 + (f1 - f0) * ((j - 1) / max(ntaper - 1, 1))^2 : f1) * a * w / π) for j in 1:ntaper+max(nmirror, nright)]
    maximum(r) < 0.48min(a, w) || throw(ArgumentError("nanobeam: holes touch"))
    function ε(x, y, z)
        (abs(y) <= w / 2 && abs(z) <= t / 2) || return 1.0
        j = floor(Int, abs(x) / a) + 1; n = ntaper + (x > 0 ? nright : nmirror)
        j <= n && (abs(x) - (j - 0.5) * a)^2 + y^2 < r[j]^2 ? 1.0 : eps_core
    end
    ε, (ntaper + max(nmirror, nright)) * a
end

"""cavity_mode(backend, T, eps, box, h; f0, bw, periods, npml, scheme) -> NamedTuple(lambda, Q, V, V0, V_ldos, eps0, ...): V at the field maximum, V0 and V_ldos (field energy, source work) at the origin. `eps(x, y, z)` about the origin (Inf = metal), `box` the half sizes. A y-directed point current at the origin
with centre frequency f0 = 1/lambda and relative bandwidth bw rings the mode up; the energy is read twice (exact discrete energy), `periods` apart."""
function cavity_mode(backend, ::Type{T}, eps, box, h; f0, bw = 0.03, periods = 40, npml = 12, settle = 10, scheme = :compact4, metal = false) where {T}
    n = ntuple(a -> 2ceil(Int, box[a] / h) + 1 + (metal ? 4 : 2npml), 3); c = (n .+ 1) .÷ 2; np = metal ? (0, 0, 0) : (npml, npml, npml)
    st = FDTD3D(backend, T, n, h; scheme, periodic = (metal, metal, metal), npml = np)
    m = 4; q = [(2i - 1 - m) / 2m for i in 1:m] .* h                              # permittivity averaged over the cell of each component
    ie = ntuple(3) do ax
        A = Array{T}(undef, n)
        Threads.@threads for k in 1:n[3]
            for j in 1:n[2], i in 1:n[1]
                x, y, z = (i - c[1] + (ax == 1) / 2) * h, (j - c[2] + (ax == 2) / 2 - 0.5) * h, (k - c[3] + (ax == 3) / 2) * h
                s = 0.0; for u in q, v in q, e in q; s += eps(x + u, y + v, z + e); end
                A[i, j, k] = m^3 / s
            end
        end
        todev3(backend, T, A)
    end
    up = eps_update!(backend); en = energy2!(backend); ndr = prod(n)
    P0 = 1 / f0; tau = 1 / (π * bw * f0); tc = 3.5tau; J(t) = exp(-((t - tc) / tau)^2) * sin(2π * f0 * (t - tc))
    ts = Float64[]; pr = Float64[]; js = Float64[]; every = max(1, floor(Int, P0 / st.dt / 10)); s0 = view(st.dD[2], c[1]:c[1], c[2]:c[2], c[3]:c[3]); p0 = view(st.E[2], c[1]:c[1], c[2]:c[2], c[3]:c[3]); it = 0
    function advance(tend; src = false)
        while st.t < tend
            update_H!(st); curl_H!(st)
            if src; j = J(st.t + st.dt / 2); push!(js, j); KA3.synchronize(backend); s0 .-= T(j * st.dt / h^3); end
            for a in 1:3; up(st.E[a], st.dD[a], ie[a]; ndrange = ndr); end
            st.t += st.dt; it += 1; it % every == 0 && !src && (KA3.synchronize(backend); push!(ts, st.t); push!(pr, Float64(Array(p0)[1])))
        end
    end
    advance(7tau; src = true); t1 = st.t + settle * P0; advance(t1 + 20P0)
    f = _peak(ts, pr, f0, 4bw); quarter = round(Int, 1 / (4f * st.dt))
    Hold = ntuple(_ -> KA3.zeros(backend, T, n...), 3)
    function total()                                                                 # exact discrete energy eps E^2/2 + H(n+1/2).H(n-1/2)/2: no beating between modes, one step taken
        for a in 1:3; copyto!(Hold[a], st.H[a]); end; update_H!(st); KA3.synchronize(backend); m = magnetic_cross(st, Hold)
        en(st.wB, st.E..., ie..., false; ndrange = ndr); KA3.synchronize(backend); u = m + 0.5h^3 * Float64(sum(st.wB)); curl_H!(st)
        for a in 1:3; up(st.E[a], st.dD[a], ie[a]; ndrange = ndr); end; st.t += st.dt; it += 1; (st.t - st.dt, u)
    end
    W = KA3.zeros(backend, T, n...)                                                  # st.wA is scratch of the solver
    function snap()                                                                  # total energy and densities from two instants a quarter period apart
        KA3.synchronize(backend); t = st.t; e2 = Float64(Array(p0)[1])^2; en(W, st.E..., ie..., false; ndrange = ndr); advance(t + (quarter - 0.5) * st.dt); en(W, st.E..., ie..., true; ndrange = ndr); KA3.synchronize(backend)
        (t, 0.5h^3 * Float64(sum(W)), Float64(maximum(W)), e2 + Float64(Array(p0)[1])^2)
    end
    (ta, Ua) = total(); advance(ta + periods * P0); (tb, Ub) = total(); (_, Us, M, E2) = snap()
    k = ts .> t1; f = _peak(ts[k], pr[k], f, 1.5 / (f0 * (ts[end] - t1)))
    e0 = 1 / Float64(Array(view(ie[2], c[1]:c[1], c[2]:c[2], c[3]:c[3]))[1]); Jt = sum(j * cis(2π * f * (i - 0.5) * st.dt) for (i, j) in enumerate(js)) * st.dt
    Q = 2π * f * (tb - ta) / log(Ua / Ub); U0 = Ub * exp(2π * f * (tb - 3.5tau) / (Q > 0 ? Q : Inf))
    (lambda = 1 / f, Q = Q, V = 2Us / M, V0 = 2Us / (e0 * E2), V_ldos = abs2(Jt) / (2 * e0 * U0), eps0 = e0, U = (Ua, Ub), n = n, steps = it, t = ts, probe = pr)
end
"Strongest line of a real signal within f0 (1 +- rel): Hann window, scan, then parabola through the logarithm of the peak."
function _peak(t, y, f0, rel)
    w = [sinpi((x - t[1]) / (t[end] - t[1]))^2 for x in t]; F(f) = abs2(sum(w[i] * y[i] * cispi(2f * t[i]) for i in eachindex(t))); d = 0.05 / (t[end] - t[1])
    r = max(rel * f0, 4d); g = f0-r:d:f0+r; v = F.(g); i = clamp(argmax(v), 2, length(g) - 1); a, b, c = log.(v[i-1:i+1]); g[i] + d / 2 * (a - c) / (a - 2b + c)
end
"Purcell factor of a dipole at the field maximum, along the field, that emits only this line: 3/(4 pi^2) (lambda/n)^3 Q/V."
purcell(lambda, n, Q, V) = 3 / (4π^2) * (lambda / n)^3 * Q / V
