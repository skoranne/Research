# Dynamical-system stability / equipartition diagnostics for nonlinear-optics trajectories.
# Methods: VACF, VDOS (cosine transform), ISRA purification for GLE-perturbed spectra.
# Refs:
# - Spies et al., "Simulating Long Timescale Processes with a Force-Free Integrator", arXiv:2612.20905v1 (2026).
# - Bonati et al., "Time correlation functions with stochastic thermostats", JCTC 2018 (ISRA purification).

module NLOStability

using LinearAlgebra, Statistics, FFTW, Printf

export vacf, vdos, isragle_purify, equipartition_report, soliton_metrics

"""Mass-weighted velocity autocorrelation C(t) = (1/N) Σ_i m_i <v_i(t')·v_i(t'-t)>."""
function vacf(V::AbstractMatrix, m::AbstractVector, dt::Real; maxlag::Int=min(size(V,1)-1, 20000))
    # V: (nt, ndof) velocities; m: (ndof,) masses (or 1)
    nt, nd = size(V)
    maxlag = min(maxlag, nt-1)
    C = zeros(Float64, maxlag+1)
    w = m
    @inbounds for τ in 0:maxlag
        s = 0.0
        n = nt - τ
        for t in 1:n
            acc = 0.0
            @simd for j in 1:nd
                acc += w[j] * V[t+τ, j] * V[t, j]
            end
            s += acc
        end
        C[τ+1] = s / (n * length(m))
    end
    return 0:dt:maxlag*dt, C
end

"""VDOS C̃(ω) from VACF by cosine transform (Hann window)."""
function vdos(t::AbstractVector, C::AbstractVector)
    n = length(C)
    w = 0.5 .- 0.5 .* cos.(2π .* (0:n-1) ./ max(n-1,1))
    S = abs.(rfft(C .* w))
    f = rfftfreq(n, 1/(t[2]-t[1]))
    return f, S
end

"""
ISRA purification for GLE-distorted VDOS.
K(ω) is the thermostat kernel attenuation in frequency domain (diagonal approximation).
Simple model: K(ω)=ω^2/(ω^2 + γ(ω)^2) with scalar friction γ; pass kernel values directly.
"""
function isragle_purify(S::AbstractVector, K::AbstractVector; iters::Int=64, eps=1e-30)
    x = copy(S)
    K2 = K .* K
    @inbounds for _ in 1:iters
        denom = K2 .* x .+ eps
        x .= x .* (K .* S ./ denom)
    end
    return x
end

"""Equipartition / stability report from per-mode kinetic energies."""
function equipartition_report(mode_energies::AbstractVector; Tref=nothing)
    μ = mean(mode_energies)
    σ = std(mode_energies)
    rel = σ / max(abs(μ), eps())
    out = Dict("mean_Ek"=>μ, "std_Ek"=>σ, "rel_std"=>rel)
    if Tref !== nothing
        out["Tref"] = Tref
    end
    return out
end

"""Soliton/pulse metrics: peak, FWHM, center, energy in window."""
function soliton_metrics(z::AbstractVector, E::AbstractVector; window=(minimum(z), maximum(z)))
    idx = findall(i -> window[1] <= z[i] <= window[2], eachindex(z))
    zz = z[idx]; ee = abs.(E[idx])
    peak, imax = findmax(ee)
    thr = peak/2
    above = findall(ee .>= thr)
    fwhm = isempty(above) ? NaN : zz[above[end]] - zz[above[1]]
    center = sum(zz .* ee.^2) / max(sum(ee.^2), eps())
    energy = sum(E[idx].^2) * (length(zz) > 1 ? (zz[2]-zz[1]) : 1.0)
    return (peak=peak, fwhm=fwhm, center=center, energy=energy, z_peak=zz[imax])
end

end # module
