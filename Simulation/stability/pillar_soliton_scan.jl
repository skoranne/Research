using LinearAlgebra, Printf, Statistics
const MFD = "/home/skoranne/GITHUB/Research/julia/MetaFD/src/"
include(MFD*"compact.jl"); include(MFD*"materials.jl")
function cpml_profile(n, npml, h, dt; half::Bool, m = 3, R = 1e-8, amax = 0.05, nref = 1.0)
    d = npml * h; σmax = -(m + 1) * log(R) / (2d) * nref
    bb = ones(n); aa = zeros(n); npml == 0 && return bb, aa
    for i in 1:n
        x = (i - 1 + (half ? 0.5 : 0.0)) * h
        L = (npml - 0.5) * h; Rr = (n - 1 - npml + 0.5) * h
        u = x < L ? (L - x) / d : x > Rr ? (x - Rr) / d : 0.0; u = clamp(u, 0, 1)
        σ = σmax * u^m; α = amax * (1 - u)
        if σ > 0; bb[i] = exp(-(σ + α) * dt); aa[i] = σ / (σ + α) * (bb[i] - 1); end
    end
    bb, aa
end
include(MFD*"nlmaxwell1d.jl")

function pillar_metric(; pitch=1.0, radius_frac=0.35, freq=0.94, E0=0.18, N=2400, h=0.02, tsteps=7000)
    # Nano-pillar meta-lens as 1D periodic high-index pillars in air (effective model)
    vac = Material(name="vac")
    # LiNbO3-like dispersive Kerr pillars
    LN = lithium_niobate(:e)
    pil = Material(name="pil", eps_inf=LN.eps_inf, poles=LN.poles, chi2=0.0, chi3=0.25) # Kerr for soliton regime
    z = (0:N-1) .* h
    z1,z2 = 8.0, 40.0
    mat = ones(Int,N)
    for i in 1:N
        if z1 <= z[i] <= z2
            # pillar lattice: period=pitch, pillar width=2*radius_frac*pitch
            localx = mod(z[i]-z1, pitch)
            mat[i] = localx < (2*radius_frac*pitch) ? 2 : 1
        end
    end
    st = NLMaxwell1D(N,h,[vac,pil],mat; scheme=:compact4, npml=80, kerr=:energy)
    ω = 2π*freq; t0=50.0; T0=18.0; js=150
    amp = 2*E0/h
    s(t) = amp*sech((t-t0)/T0)*sin(ω*t)
    snaps = Vector{Float64}[]
    for n in 1:tsteps
        step!(st; src=(js, s(st.t + st.dt/2)))
        n % 1000 == 0 && push!(snaps, copy(st.E))
    end
    # soliton/stability metric: peak retention and width retention in pillar region
    function fwhm(E)
        idx = findall(i -> z1<=z[i]<=z2, eachindex(z)); ee=abs.(E[idx]); zz=z[idx]
        m = maximum(ee); m<1e-10 && return (NaN,0.0,NaN)
        thr=m/2; above=findall(ee.>=thr)
        w = isempty(above) ? NaN : zz[above[end]]-zz[above[1]]
        center = sum(zz .* ee.^2)/max(sum(ee.^2),eps())
        return (w,m,center)
    end
    m1 = fwhm(snaps[2]); m2 = fwhm(snaps[end])
    width_ratio = m2[1]/m1[1]
    peak_ratio = m2[2]/m1[2]
    # stability score: close to 1/1 means soliton-like preserved
    score = -abs(log(max(peak_ratio,1e-6))) - 0.5*abs(log(max(width_ratio,1e-6)))
    return (pitch=pitch, radius_frac=radius_frac, freq=freq, peak_ratio=peak_ratio, width_ratio=width_ratio, score=score)
end

println("pitch radius_frac freq peak_ratio width_ratio score")
results = NamedTuple[]
for pitch in (0.8, 1.0, 1.2)
    for rf in (0.20, 0.35, 0.50)
        for freq in (0.75, 0.94, 1.10)
            r = pillar_metric(pitch=pitch, radius_frac=rf, freq=freq, N=1800, h=0.02, tsteps=5000)
            push!(results, r)
            @printf("%.2f %.2f %.2f % .4f % .4f % .4f\n", r.pitch,r.radius_frac,r.freq,r.peak_ratio,r.width_ratio,r.score)
            flush(stdout)
        end
    end
end
best = sort(results, by=x->-x.score)[1]
println("BEST/STABLE pitch=$(best.pitch) radius_frac=$(best.radius_frac) freq=$(best.freq) peak_ratio=$(best.peak_ratio) width_ratio=$(best.width_ratio) score=$(best.score)")
