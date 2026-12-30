# CPML profile, moved from julia/MetaFD/src/fdtd2d.jl.
"CPML coefficient vectors (b, a) at integer (`half=false`) or half nodes along an axis."
function cpml_profile(n, npml, h, dt; half::Bool, m = 3, R = 1e-8, amax = 0.05, nref = 1.0)
    d = npml * h
    # The stretch s = 1 + σ/(α + iω) already attenuates in proportion to the local wavenumber n k0,
    # so σmax must NOT be scaled by n (doing so gives R ≈ R0^(n²) with a steeper, more reflective
    # grading). `nref` is accepted for API compatibility and ignored.
    σmax = -(m + 1) * log(R) / (2d)
    bb = ones(n); aa = zeros(n)
    npml == 0 && return bb, aa
    for i in 1:n
        x = (i - 1 + (half ? 0.5 : 0.0)) * h        # coordinate of the node, origin at node 1
        L = (npml - 0.5) * h; Rr = (n - 1 - npml + 0.5) * h
        u = x < L ? (L - x) / d : x > Rr ? (x - Rr) / d : 0.0
        u = clamp(u, 0, 1)
        σ = σmax * u^m; α = amax * (1 - u)
        if σ > 0
            bb[i] = exp(-(σ + α) * dt)
            aa[i] = σ / (σ + α) * (bb[i] - 1)
        end
    end
    bb, aa
end
