# Studies from the Kronos gallery (kronosai.co/gallery) set up on the MetaFD solvers, each with the
# independent check the gallery study itself uses. Add-on file: `include` it after `using MetaFD`, then
# `using .KronosGallery`. Units as everywhere in MetaFD: lengths in um, c = eps0 = mu0 = 1.
#
#   Bragg Mirror Reflectance (gallery.kronosai.co/s/bragg-mirror-reflectance-q2lfh):
#     air | (ZnS n = 2.32 / MgF2 n = 1.38) x 5, quarter-wave at 550 nm | glass n = 1.5, normal incidence,
#     constant indices, no absorption, no substrate back surface. Published: R(550 nm) = 98.53 %,
#     layers 59.27 nm and 99.64 nm, coating 794.5 nm, spectrum 400-750 nm.
module KronosGallery
using MetaFD
export bragg_design, bragg_tmm, bragg_fdtd

const BRAGG = (λ0 = 0.55, nH = 2.32, nL = 1.38, ns = 1.5, n0 = 1.0, pairs = 5)

"Quarter-wave thicknesses and the admittance formula R = ((Y - n0)/(Y + n0))^2, Y = ns (nH/nL)^(2 pairs)."
function bragg_design(; λ0 = BRAGG.λ0, nH = BRAGG.nH, nL = BRAGG.nL, ns = BRAGG.ns, n0 = BRAGG.n0, pairs = BRAGG.pairs)
    dH = λ0 / 4nH; dL = λ0 / 4nL
    Y = ns * (nH / nL)^(2pairs)
    (dH = dH, dL = dL, total = pairs * (dH + dL), R0 = ((Y - n0) / (Y + n0))^2)
end

"Exact (R, T) of the stack at wavelength λ by the characteristic-matrix method."
function bragg_tmm(λ; λ0 = BRAGG.λ0, nH = BRAGG.nH, nL = BRAGG.nL, ns = BRAGG.ns, n0 = BRAGG.n0, pairs = BRAGG.pairs)
    d = bragg_design(; λ0, nH, nL, ns, n0, pairs)
    M = ComplexF64[1 0; 0 1]
    for _ in 1:pairs, (n, t) in ((nH, d.dH), (nL, d.dL))
        δ = 2π * n * t / λ
        M = M * ComplexF64[cos(δ) im*sin(δ)/n; im*n*sin(δ) cos(δ)]
    end
    B = M[1, 1] + M[1, 2] * ns; C = M[2, 1] + M[2, 2] * ns
    abs2((n0 * B - C) / (n0 * B + C)), 4n0 * ns / abs2(n0 * B + C)
end

"Mean of the piecewise-constant permittivity (values `ev`, breakpoints `bnd`) over [a, b]."
function cellavg(a, b, bnd, ev)
    s = 0.0
    for k in eachindex(ev)
        lo = k == 1 ? -Inf : bnd[k-1]; hi = k == length(ev) ? Inf : bnd[k]
        s += ev[k] * max(0.0, min(b, hi) - max(a, lo))
    end
    s / (b - a)
end

"""
    bragg_fdtd(; h = 0.002, scheme = :compact4, subcell = true, λs = 0.40:0.005:0.75, tmax = 40, ...)

Broadband 1D FDTD (NLMaxwell1D, CPML at both ends) of the mirror. A soft current source in the air
launches a Gaussian pulse. The reflected field is the total field at a probe in front of the coating
minus the field of the same run without the coating; the transmitted field is read in the glass. Both
are Fourier transformed during the run at the wavelengths `λs`.
`subcell = true` gives every E node the mean permittivity of its cell (exact to second order for a
field parallel to the interfaces); `false` samples the permittivity at the node (staircase).
Returns `(λ, R, T, Rtmm, Ttmm, design, cells, steps, residual)`; `residual` is the last field amplitude
at the probes over the largest one.
"""
function bragg_fdtd(; λ0 = BRAGG.λ0, nH = BRAGG.nH, nL = BRAGG.nL, ns = BRAGG.ns, n0 = BRAGG.n0, pairs = BRAGG.pairs,
                    h = 0.002, scheme = :compact4, subcell = true, λs = 0.40:0.005:0.75, tmax = 40.0, pad = 0.4, npml = 60)
    d = bragg_design(; λ0, nH, nL, ns, n0, pairs)
    zs = npml * h + pad                                   # air side of the coating
    bnd = [zs]; ev = [n0^2]
    for _ in 1:pairs, (n, t) in ((nH, d.dH), (nL, d.dL))
        push!(ev, n^2); push!(bnd, bnd[end] + t)
    end
    push!(ev, ns^2)
    N = round(Int, (bnd[end] + pad + npml * h) / h) + 1
    z(i) = (i - 1) * h
    epsn = [subcell ? cellavg(z(i) - h / 2, z(i) + h / 2, bnd, ev) : cellavg(z(i), z(i) + 1e-9h, bnd, ev) for i in 1:N]
    is = npml + round(Int, 0.25pad / h); iR = npml + round(Int, 0.5pad / h); iT = round(Int, (bnd[end] + 0.5pad) / h) + 1
    ω = 2π ./ collect(λs); f0 = 1 / λ0; τ = 0.6; t0 = 4τ
    function onerun(epsv)      # its locals must not share names with the caller: a closure would overwrite them
        u = unique(epsv)
        st = NLMaxwell1D(N, h, [Material(eps_inf = e) for e in u], [findfirst(==(e), u) for e in epsv]; scheme = scheme, npml = npml)
        aR = zeros(ComplexF64, length(ω)); aT = zeros(ComplexF64, length(ω))
        rot = cis.(ω .* st.dt); ph = ones(ComplexF64, length(ω))
        nst = ceil(Int, tmax / st.dt); peak = 0.0
        for _ in 1:nst
            amp = exp(-((st.t - t0) / τ)^2) * sin(2π * f0 * (st.t - t0))
            MetaFD.step!(st; src = (is, amp))
            ph .*= rot
            aR .+= st.E[iR] .* ph; aT .+= st.E[iT] .* ph
            peak = max(peak, abs(st.E[iR]), abs(st.E[iT]))
        end
        aR, aT, nst, max(abs(st.E[iR]), abs(st.E[iT])) / peak
    end
    FR, FT, steps, res = onerun(epsn)
    F0, _, _, _ = onerun(fill(n0^2, N))
    R = abs2.(FR .- F0) ./ abs2.(F0); T = (ns / n0) .* abs2.(FT) ./ abs2.(F0)
    tm = [bragg_tmm(λ; λ0, nH, nL, ns, n0, pairs) for λ in λs]
    (λ = collect(λs), R = R, T = T, Rtmm = first.(tm), Ttmm = last.(tm), design = d, cells = N, steps = steps, residual = res)
end

end # module
