# Dispersive / nonlinear material models in normalised units (length unit a = 1 um,
# time unit a/c = 3.3356 fs, angular frequency w = 2 pi f with f = 1/lambda[um]).
# Time convention e^{-i w t}.  D = eps_inf E + sum_p P_p + chi2 E^2 + chi3 E^3.
#
# Generic second-order pole:  P'' + b1 P' + b0 P = a0 E + a1 E'
#   Lorentz:  a0 = de w0^2, b0 = w0^2, b1 = delta            chi(w) = de w0^2/(w0^2 - w^2 - i w delta)
#   Drude:    a0 = wp^2,    b0 = 0,    b1 = gamma            chi(w) = -wp^2/(w^2 + i w gamma)
#   critical point (Etchegoin): A W [e^{i phi}/(W - w - i G) + e^{-i phi}/(W + w + i G)]
#             -> b0 = W^2 + G^2, b1 = 2G, a0 = 2 A W (W cos phi - G sin phi), a1 = -2 A W sin phi
# First-order Debye pole: tau P' + P = de E.

struct Pole2
    a0::Float64; a1::Float64; b0::Float64; b1::Float64
end
lorentz(de, w0, δ = 0.0) = Pole2(de * w0^2, 0.0, w0^2, δ)
drude(wp, γ) = Pole2(wp^2, 0.0, 0.0, γ)
function critical_point(A, φ, Ω, Γ)
    Pole2(2A * Ω * (Ω * cos(φ) - Γ * sin(φ)), -2A * Ω * sin(φ), Ω^2 + Γ^2, 2Γ)
end
struct Debye
    de::Float64; τ::Float64
end
Base.@kwdef struct Material
    name::String = "vacuum"
    eps_inf::Float64 = 1.0
    poles::Vector{Pole2} = Pole2[]
    debye::Vector{Debye} = Debye[]
    chi2::Float64 = 0.0
    chi3::Float64 = 0.0
end
susceptibility(p::Pole2, ω) = (p.a0 - im * ω * p.a1) / (p.b0 - im * ω * p.b1 - ω^2)
susceptibility(d::Debye, ω) = d.de / (1 - im * ω * d.τ)
"Relative permittivity eps(w) (normalised angular frequency w = 2 pi / lambda[um])."
epsilon(m::Material, ω) = m.eps_inf + sum((susceptibility(p, ω) for p in m.poles); init = 0.0im) +
                          sum((susceptibility(d, ω) for d in m.debye); init = 0.0im)
epsilon_lambda(m::Material, λum) = epsilon(m, 2π / λum)
refindex(m::Material, λum) = sqrt(epsilon_lambda(m, λum))

# ------------------------------------------------------------------------------ units / lasers
const C0 = 299_792_458.0
const EPS0 = 8.8541878128e-12
const ETA0 = 376.730313668
"Normalisation: length unit a (m), field unit Eu (V/m)."
Base.@kwdef struct Units
    a::Float64 = 1e-6
    Eu::Float64 = 1e9          # 1 V/nm
end
time_unit(u::Units) = u.a / C0
"normalised frequency of a laser line given in nm"
freq_norm(u::Units, λnm) = u.a / (λnm * 1e-9)
"SI peak field (V/m) of a plane wave of intensity I (W/cm^2) in a medium of index n: I = n |E|^2 /(2 eta0)"
field_from_intensity(I_Wcm2, n) = sqrt(2 * ETA0 * I_Wcm2 * 1e4 / n)
"normalised chi2 from d (pm/V): chi2 = 2 d (SI, m/V) times field unit"
chi2_norm(u::Units, d_pmV) = 2 * d_pmV * 1e-12 * u.Eu
"normalised chi3 (D = ... + chi3 E^3) from n2 (m^2/W) at index n: chi3_SI = 4 n^2 eps0 c n2 / 3"
chi3_norm(u::Units, n2, n) = 4 * n^2 * EPS0 * C0 * n2 / 3 * u.Eu^2

struct LaserLine
    name::String; λnm::Float64
end
const LASERS = Dict(
    :NdYAG => LaserLine("Nd:YAG / Yb fibre", 1064.0),
    :NdYAG_SHG => LaserLine("Nd:YAG SHG (green)", 532.0),
    :Er => LaserLine("Er fibre (telecom C-band)", 1550.0),
    :Er_SHG => LaserLine("Er SHG", 775.0),
    :TiSa => LaserLine("Ti:sapphire", 800.0),
    :HeNe => LaserLine("HeNe", 632.8),
)

"""
Laser pulse/CW envelope in normalised time. kind = :cw (smooth tanh ramp of `ramp` periods),
:gauss (intensity FWHM `fwhm_fs`), :sech2 (intensity FWHM `fwhm_fs`).
"""
struct LaserSource
    line::LaserLine
    f::Float64          # normalised frequency
    E0::Float64         # normalised peak field (in the launch medium)
    kind::Symbol
    T::Float64          # envelope parameter (normalised time)
    t0::Float64
end
function LaserSource(u::Units, line::LaserLine; kind = :gauss, fwhm_fs = 100.0, I_Wcm2 = 1e9, n = 1.0,
                     ramp_periods = 10, delay = nothing)
    f = freq_norm(u, line.λnm)
    E0 = field_from_intensity(I_Wcm2, n) / u.Eu
    tu = time_unit(u) * 1e15            # fs per normalised time unit
    if kind === :gauss
        T = fwhm_fs / tu / sqrt(2 * log(2))            # field exp(-(t/T)^2): intensity FWHM = T sqrt(2 ln 2)
        t0 = delay === nothing ? 3T : delay
    elseif kind === :sech2
        T = fwhm_fs / tu / 1.7627
        t0 = delay === nothing ? 8T : delay
    else
        T = ramp_periods / f
        t0 = 0.0
    end
    LaserSource(line, f, E0, kind, T, t0)
end
function envelope(s::LaserSource, t)
    if s.kind === :gauss
        exp(-((t - s.t0) / s.T)^2)
    elseif s.kind === :sech2
        sech((t - s.t0) / s.T)
    else
        0.5 * (1 + tanh(2 * (t - 1.5s.T) / s.T))      # smooth turn-on over ~T
    end
end
"Field waveform E(t) = E0 env(t) sin(2 pi f (t - t0))."
waveform(s::LaserSource, t) = s.E0 * envelope(s, t) * sin(2π * s.f * (t - s.t0))

# ------------------------------------------------------------------------------ material library
"Lithium niobate (congruent), Zelmon et al. JOSA B 14, 3319 (1997) Sellmeier -> 3 lossless Lorentz poles."
function lithium_niobate(axis::Symbol = :e; u::Units = Units(), d_pmV = 25.0, n2 = 1.8e-19, λ_kerr_um = 1.55)
    BC = axis === :e ? ((2.9804, 0.02047), (0.5981, 0.0666), (8.9543, 416.08)) :
                       ((2.6734, 0.01764), (1.2290, 0.05914), (12.614, 474.6))
    # Sellmeier C_j in um^2: resonance a/λ_j = (u.a / 1 um) / sqrt(C_j) in normalised frequency
    poles = [lorentz(B, 2π * (u.a / 1e-6) / sqrt(C)) for (B, C) in BC]
    Material(name = "LiNbO3-$(axis)", eps_inf = 1.0, poles = poles,
             chi2 = axis === :e ? chi2_norm(u, d_pmV) : 0.0, chi3 = chi3_norm(u, n2, sellmeier_LN(λ_kerr_um, axis)))
end
sellmeier_LN(λ, axis = :e) = begin
    BC = axis === :e ? ((2.9804, 0.02047), (0.5981, 0.0666), (8.9543, 416.08)) :
                       ((2.6734, 0.01764), (1.2290, 0.05914), (12.614, 474.6))
    sqrt(1 + sum(B * λ^2 / (λ^2 - C) for (B, C) in BC))
end
"Water: single Debye relaxation (eps_s 78.4, eps_inf 5.2, tau 8.27 ps) + optical eps 1.77 (illustrative)."
water_debye(u::Units = Units()) = Material(name = "water(Debye)", eps_inf = 1.77,
                                           debye = [Debye(78.4 - 5.2, 8.27e-12 / time_unit(u))])
