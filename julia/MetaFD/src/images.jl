# Images: electromagnetic vacuum between perfectly conducting plates by the method of images.
# Add-on file, no dependencies:  include(".../src/images.jl"); using .Images
#
# L. S. Brown and G. J. Maclay, "Vacuum Stress between Conducting Plates: An Image Solution", Phys. Rev. 184, 1272 (1969); equation numbers below are theirs.
# Metric (-1, 1, 1, 1), hbar = c = k = 1: with lengths in um, T is in 1/um (Images.kelvin converts) and stresses are in 1/um^4 (times Images.HBARC for J/m^3).
#
# The field at x is that of the source at x' plus its images. Between plates at z = 0 and a (61, 66, 80, 81):
#     G = d Sum_{l,m} D+(x - x' - 2al z - i m beta n)  -  dbar Sum_{l,m} D+(x - xbar' - 2al z - i m beta n),   D+(x) = (i/4 pi^2)/(x^2 + i eps),
# xbar' the mirror point. The term l = m = 0 of the first sum is the infinite vacuum and is left out. Images displaced by 2al give a uniform, traceless tensor;
# mirror images change <E^2> and <B^2> by +-S(z) and cancel in the stress tensor.
#
# The paper's low-temperature limit of the energy density, (32) and (34), prints zeta(3)/pi^2; (30) with (24), and a two-dimensional photon gas, give zeta(3)/pi.
#
# Speed: every double sum is reduced to one exponentially convergent sum. Nothing allocates.
module Images
export Stress, plate_stress, free_energy, thermal_functions, field_squares, dipole_rate, fabry_perot_1d, null_margin, trace_margin, kelvin, HBARC

const HBARC = 1.054571817e-34 * 299_792_458.0 / 1e-24            # J/m^3 per um^-4
"Temperature in kelvin -> kT/(hbar c) in 1/um."
kelvin(T) = 1.380649e-23 * T / (1.054571817e-34 * 299_792_458.0) * 1e-6
const ZETA3 = 1.2020569031595942

"Diagonal stress-energy tensor: energy density rho = T^00, in-plane stress par = T^11 = T^22, pressure on a plate P = T^33."
struct Stress{F<:AbstractFloat}
    rho::F
    par::F
    P::F
end
Base.:+(a::Stress, b::Stress) = Stress(a.rho + b.rho, a.par + b.par, a.P + b.P)
"rho + T^11: <T(k,k)> for a null vector k along the plates; the statement checked is that it is never negative."
null_margin(s::Stress) = s.rho + s.par
"3 rho - P; equal to 2 null_margin for a traceless tensor."
trace_margin(s::Stress) = 3s.rho - s.P
Base.Matrix(s::Stress{F}) where {F} = F[s.rho 0 0 0; 0 s.par 0 0; 0 0 s.par 0; 0 0 0 s.P]

"""thermal_functions(xi) -> (f, s) of eqs. (22) and (21), xi = kTa/(hbar c): f = -(1/4 pi^2) Sum_{l,m>=1} (2 xi)^4/[l^2 + (2 xi)^2 m^2]^2, s = -df/dxi. The m-sum is
closed (29); the inversion f(1/(4 xi)) = f(xi)/(2 xi)^4 (28) keeps the argument at or below 1/2, where the l-sum falls faster than exp(-2 pi l)."""
function thermal_functions(xi::F) where {F<:AbstractFloat}
    xi > 0 || return zero(F), zero(F)
    xi <= F(0.5) && ((g, d) = _low(xi); return g, -d)
    g, d = _low(1 / (4xi))
    16xi^4 * g, -(64xi^3 * g - 4xi^2 * d)
end
function _low(x::F) where {F}                                       # f and df/dxi for xi <= 1/2
    p = F(π); f = -x^3 / (2p) * F(ZETA3) + p^2 * x^4 / 45; d = -3x^2 / (2p) * F(ZETA3) + 4p^2 * x^3 / 45
    for l in 1:40
        y = p * l / x; y > 700 && break
        E = 1 / expm1(y); G = E * (1 + E)
        f -= x^3 * E / (p * l^3) + x^2 * G / l^2
        t = 3x^2 * E / (p * l^3) + 3x * G / l^2 + p * G * (1 + 2E) / l; d -= t
        t < eps(F) * abs(d) && break
    end
    f, d
end

"""plate_stress(a; T = 0) -> Stress between perfect plates a distance a apart at temperature T: zero-point part (6-9), blackbody part (12-15) and the
correction (17, 20-24) that joins them. Uniform between the plates."""
function plate_stress(a::Real; T::Real = 0.0)
    a, T = float.(promote(a, T)); c = oftype(a, π)^2 / (720a^4); s0 = Stress(-c, c, -3c); T > 0 || return s0
    b = oftype(a, π)^2 / 45 * T^4; f, s = thermal_functions(T * a); h = 1 / a^4
    s0 + Stress(3b, b, b) + Stress((f + T * a * s) * h, -f * h, (T * a * s + 3f) * h)
end
"Helmholtz free energy per plate area (1/um^3): -d/da at fixed T is the pressure, -d/dT the entropy."
function free_energy(a::Real; T::Real = 0.0)
    a, T = float.(promote(a, T)); p = oftype(a, π)
    -p^2 / (720a^3) - p^2 / 45 * T^4 * a + thermal_functions(T * a)[1] / a^3
end

"""field_squares(a, z; T = 0) -> (E2, B2): vacuum-subtracted <E^2>, <B^2> at height z between the plates; a = Inf is one plate at z = 0. They are rho + S and rho - S.
The mirror images sum over imaginary time to S = 2 Sum_n W''(2|z + na|), W(d) = T coth(pi T d)/(4 pi d) (1/(4 pi^2 d^2) at T = 0)."""
function field_squares(a::Real, z::Real; T::Real = 0.0)
    a, z, T = float.(promote(a, z, T)); F = typeof(a); p = F(π)
    isfinite(a) || return (r = p^2 / 15 * T^4; S = 2_w2(2z, T); (E2 = r + S, B2 = r - S))
    0 < z < a || throw(DomainError(z, "field_squares: z must lie between the plates"))
    rho = plate_stress(a; T).rho
    if T == 0
        q = 1 / sinpi(z / a)^2; S = p^2 / (16a^4) * (3q^2 - 2q)
        return (E2 = rho + S, B2 = rho - S)
    end
    # classical part 4 T/(4 pi d^3) as Hurwitz zeta functions, the rest exponentially small beyond a few thermal lengths
    S = T / (8p * a^3) * (_hurwitz3(z / a) + _hurwitz3(1 - z / a)); n = 0
    while true
        t = _w2x(2(z + n * a), T) + _w2x(2((n + 1) * a - z), T); S += 2t; n += 1
        t <= eps(F) * S && break
    end
    (E2 = rho + S, B2 = rho - S)
end
_w2(d, T) = T == 0 ? 6 / (4 * oftype(d, π)^2 * d^4) : _w2x(d, T) + T / (2 * oftype(d, π) * d^3)
function _w2x(d, T)                                                 # W'' without its classical part T/(2 pi d^3)
    p = oftype(d, π); x = p * T * d; x > 350 && return zero(d)
    e = 1 / expm1(2x); c = 1 + 2e; h = 4e * (1 + e)                 # coth, csch^2
    p^2 * T^4 / 4 * (2h * c / x + 2h / x^2 + 4e / x^3)
end
function _hurwitz3(x::F) where {F}                                  # Sum_{k>=0} 1/(x + k)^3, Euler-Maclaurin after 12 terms
    s = zero(F); for k in 0:11; s += 1 / (x + k)^3; end
    y = x + 12; s + 1 / (2y^2) + 1 / (2y^3) + 1 / (4y^4) - 1 / (12y^6) + 1 / (12y^8)
end

"""dipole_rate(k, a, z; axis = :par, r = 1) -> decay rate of a dipole at z between the plates over its rate in free space, by the retarded fields of its images; axis
:par (along the plates) or :perp. r <= 1 is an amplitude reflectivity the same at every angle: each reflection multiplies an image by r. r = 1 converges only on
average, so it is evaluated as the finite sum over guided modes."""
function dipole_rate(k::Real, a::Real, z::Real; axis::Symbol = :par, r::Real = 1.0)
    axis in (:par, :perp) || throw(ArgumentError("axis must be :par or :perp")); par = axis == :par
    if r == 1
        s = par ? 0.0 : 0.5; q = k * a / π
        for n in 1:floor(Int, q); u = (n / q)^2; s += par ? (1 + u) / 2 * sinpi(n * z / a)^2 : (1 - u) * cospi(n * z / a)^2; end
        return 3π / (k * a) * s
    end
    s = 1.0; sg = par ? -1.0 : 1.0; w = 1.0; n = 0
    while w > 1e-12                                                 # n: pairs of reflections so far; mirror images carry an odd number
        s += w * r * sg * (_dip(2k * (n * a + z), par) + _dip(2k * ((n + 1) * a - z), par))
        n += 1; w *= r^2; s += 2w * _dip(2k * n * a, par)
    end
    s
end
"Radiation of an in-phase copy at distance x/k across (par) or along the dipole axis, over that of the dipole itself."
_dip(x, par) = par ? 1.5 * (sin(x) / x + cos(x) / x^2 - sin(x) / x^3) : 3 * (sin(x) / x^3 - cos(x) / x^2)

"""fabry_perot_1d(k, L, z, r1, r2) -> emission of a sheet source at z in a one-dimensional cavity over its emission without mirrors, from the geometric series of images; k may be
complex (absorption). r1, r2: amplitude reflectivities at z = 0 and L, seen from inside."""
function fabry_perot_1d(k::Number, L::Real, z::Real, r1::Number, r2::Number)
    a = r1 * cis(2k * z); b = r2 * cis(2k * (L - z))
    real((1 + a) * (1 + b) / (1 - a * b))
end
end # module
