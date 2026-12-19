# Nonlinear (SHG) geometric-phase metalens: polycrystalline chi(2) selection rules,
# phase map, and scalar Fresnel focusing simulation.
# Refs: Talts et al., Adv. Mater. 37, 2418957 (2025). DOI:10.1002/adma.202418957

module NonlinearMetalens

using LinearAlgebra, Statistics, Printf, Random

export shg_geometric_phase, c3_selection, polycrystal_deff, lens_phase_shg,
       metalens_phase_map, fresnel_focus_2d, focus_metrics

"Geometric phase for m-th harmonic, Cn meta-atom. Returns phase factor for cross-polarized output."
function shg_geometric_phase(theta::Real, m::Int, n::Int)
    # For Cn rotational symmetry, allowed cross-circular SHG orders satisfy (m ± 1) = q*n.
    # C1 (q gives m+1=2 for m=2) and C3 (2+1=3) allow cross-polarized SHG.
    allowed = ((m + 1) % n == 0) || ((m - 1) % n == 0)
    return allowed, (m + 1) * theta
end

"Selection-rule mask for Cn geometry."
c3_selection(m::Int, n::Int) = ((m + 1) % n == 0) || ((m - 1) % n == 0)

"""
Effective d_eff of randomly oriented polycrystalline LiNbO3 (isotropic average).
d33, d31, d22 are LN tensor components (pm/V). Returns scalar RMS effective coefficient.
"""
function polycrystal_deff(d33::Real, d31::Real, d22::Real; nsamples::Int=200000, seed::Int=1)
    rng = MersenneTwister(seed) # not used; deterministic grid-less Monte Carlo via rand
    Random.seed!(seed)
    acc = 0.0
    for _ in 1:nsamples
        # random rotation (Euler angles, uniform on SO(3))
        a = 2π*rand(); b = acos(2*rand()-1); c = 2π*rand()
        ca,sa = cos(a),sin(a); cb,sb = cos(b),sin(b); cc,sc = cos(c),sin(c)
        R = [ca*cc-sa*cb*sc  -ca*sc-sa*cb*cc  sa*sb;
             sa*cc+ca*cb*sc  -sa*sc+ca*cb*cc -ca*sb;
             sb*sc            sb*cc           cb]
        # project d33 along a random lab direction after rotation: approximate normal-incidence scalar
        # Use vertical (z) lab polarization coupling through rotated tensor: d_eff_lab = e_z · d2 : (R e_z)(R e_z)
        # For LN (3m): nonzero d33,d31=d32,d22=-d21=-d16,d15=d24
        z = R[:,3]
        x = R[:,1]; y = R[:,2]
        # contracted d-matrix contribution for output along z, input zz
        # d_eff = sum_ijk R_{z i} d_{i j k} R_{z j} R_{z k}
        d_eff = 0.0
        # LN 3m components in contracted-like explicit form
        # indices 1=x,2=y,3=z
        # d_15=d_24, d_22, d_31=d_32, d_33
        d15 = d31
        d = zeros(3,3,3)
        d[1,1,1]=0; d[1,2,2]= -d22; d[1,3,3]=0; d[1,2,3]=d15; d[1,3,2]=d15; d[1,1,2]=-d22; d[1,2,1]=-d22; d[1,1,3]=0; d[1,3,1]=0
        d[2,1,1]=-d22; d[2,2,2]=d22; d[2,3,3]=0; d[2,2,3]=0; d[2,3,2]=0; d[2,1,2]=-d22; d[2,2,1]=-d22; d[2,1,3]=d15; d[2,3,1]=d15
        d[3,1,1]=d31; d[3,2,2]=d31; d[3,3,3]=d33; d[3,2,3]=0; d[3,3,2]=0; d[3,1,2]=0; d[3,2,1]=0; d[3,1,3]=0; d[3,3,1]=0
        for i in 1:3, j in 1:3, k in 1:3
            d_eff += z[i]*d[i,j,k]*z[j]*z[k]
        end
        acc += d_eff^2
    end
    return sqrt(acc/nsamples)
end

"SHG metalens phase profile (radians), m=2."
lens_phase_shg(r::Real, f::Real, lambda_shg::Real) = 2π / lambda_shg * (f - sqrt(r^2 + f^2)) # 2π*(m?); for SHG wavefront use lambda_shg and geometric phase gives (m+1)theta term separately

"Full SHG phase at radius r: (m+1)*theta(r) sign handled by rotation map."
function lens_phase_shg_profile(r::Real, f::Real, lambda_pump::Real)
    lam_shg = lambda_pump/2
    # standard geometric-phase SHG lens: phase = 2*pi/lam_shg * (sqrt(r^2+f^2)-f) mapped by rotation theta=(phase/(m+1))
    return 2π/lam_shg * (sqrt(r^2 + f^2) - f)
end

"Rotation angle map for C3 SHG metalens (m=2 => factor 3)."
rotation_map(r::Real, f::Real, lambda_pump::Real; m::Int=2) = lens_phase_shg_profile(r,f,lambda_pump) / (m + 1)

"Build 2D phase/amplitude map on a square grid."
function metalens_phase_map(nx::Int, ny::Int, L::Real, f::Real, lambda_pump::Real; m::Int=2, n_sym::Int=3)
    xs = range(-L/2, L/2, length=nx)
    ys = range(-L/2, L/2, length=ny)
    phase = zeros(Float64, ny, nx)
    amp = zeros(Float64, ny, nx)
    allowed = c3_selection(m, n_sym)
    for (j,y) in enumerate(ys), (i,x) in enumerate(xs)
        r = sqrt(x^2 + y^2)
        if r <= L/2
            phase[j,i] = allowed ? (m+1)*rotation_map(r,f,lambda_pump; m=m) : 0.0
            amp[j,i] = allowed ? 1.0 : 0.0
        end
    end
    return xs, ys, phase, amp
end

"""
Scalar Fresnel propagation of SHG field from metalens plane to focal region.
E_out(x,z) ~ ∫ A(x') exp(i*phi(x')) * exp(i*k*sqrt((x-x')^2+z^2)) / sqrt(r) dx'
2D (cylindrical) approximation for speed.
"""
function fresnel_focus_2d(xs, phase1d, amp1d, z::Real, lambda_shg::Real)
    k = 2π/lambda_shg
    xout = collect(xs)
    E = zeros(ComplexF64, length(xout))
    dx = xs[2]-xs[1]
    @inbounds for (j,x) in enumerate(xout)
        s = 0.0 + 0.0im
        for (i,xp) in enumerate(xs)
            a = amp1d[i]; a == 0 && continue
            r = sqrt((x-xp)^2 + z^2)
            s += a * cis(phase1d[i] + k*r) / sqrt(r)
        end
        E[j] = s * dx
    end
    I = abs2.(E)
    return xout, I
end

function focus_metrics(x, I)
    imax = argmax(I)
    half = maximum(I)/2
    left = findlast(I[1:imax] .<= half)
    right = findfirst(I[imax:end] .<= half)
    fwhm = (left === nothing || right === nothing) ? NaN : x[imax + right - 1] - x[left]
    return (x_peak=x[imax], fwhm=fwhm, enhancement=maximum(I)/max(mean(I),eps()))
end

end # module

