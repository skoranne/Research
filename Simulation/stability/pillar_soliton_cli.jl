#!/usr/bin/env julia
ENV["GKSwstype"]="100"
# CLI regression: Kerr-soliton nano-pillar scan + LER manufacturing variability.
# Usage: julia --project=../../julia/MetaFD pillar_soliton_cli.jl [--out outdir] [--ler 0,2,5,10]
using LinearAlgebra, Printf, Statistics, Random
using Plots
const MFD = normpath(joinpath(@__DIR__, "../../julia/MetaFD/src"))
include(joinpath(MFD,"compact.jl")); include(joinpath(MFD,"materials.jl"))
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
include(joinpath(MFD,"nlmaxwell1d.jl"))

function build_pillars(z, z1,z2,pitch,radius_frac; ler_sigma=0.0, seed=1, h=0.02)
    Random.seed!(seed)
    mat = ones(Int,length(z))
    # per-pillar edge perturbation (LER) in same units as z
    nperiods = Int(ceil((z2-z1)/pitch)) + 2
    jit = ler_sigma .* randn(nperiods)
    for i in eachindex(z)
        if z1 <= z[i] <= z2
            pidx = Int(floor((z[i]-z1)/pitch)) + 1
            pidx = clamp(pidx,1,length(jit))
            localx = mod(z[i]-z1, pitch)
            w = 2*radius_frac*pitch + jit[pidx]
            w = clamp(w, 0.1*pitch, 0.9*pitch)
            mat[i] = localx < w ? 2 : 1
        end
    end
    mat
end

function run_case(; pitch=1.0, radius_frac=0.35, freq=1.1, E0=0.18, N=2200, h=0.02, tsteps=6000, ler_sigma=0.0, seed=1)
    vac = Material(name="vac")
    LN = lithium_niobate(:e)
    pil = Material(name="pil", eps_inf=LN.eps_inf, poles=LN.poles, chi2=0.0, chi3=0.25)
    z = (0:N-1) .* h; z1,z2 = 8.0, 40.0
    mat = build_pillars(z,z1,z2,pitch,radius_frac; ler_sigma=ler_sigma, seed=seed, h=h)
    st = NLMaxwell1D(N,h,[vac,pil],mat; scheme=:compact4, npml=80, kerr=:energy)
    ω = 2π*freq; t0=50.0; T0=18.0; js=150
    amp = 2*E0/h
    s(t) = amp*sech((t-t0)/T0)*sin(ω*t)
    # probes: incident (left of pillars), reflected (left), transmitted (right)
    i_inc = round(Int, 6.0/h); i_ref = round(Int, 4.0/h); i_tr = round(Int, 42.0/h)
    inc = Float64[]; refp = Float64[]; trp = Float64[]
    snaps = Dict{Int,Vector{Float64}}()
    for n in 1:tsteps
        step!(st; src=(js, s(st.t + st.dt/2)))
        push!(inc, st.E[i_inc]); push!(refp, st.E[i_ref]); push!(trp, st.E[i_tr])
        (n==1500 || n==3000 || n==4500 || n==tsteps) && (snaps[n]=copy(st.E))
    end
    return (;z,mat,inc,refp,trp,snaps,dt=st.dt,z1,z2,pitch,radius_frac,freq,ler_sigma)
end

function metrics(r)
    z=r.z; z1=r.z1; z2=r.z2
    Eend = r.snaps[maximum(keys(r.snaps))]
    idx = findall(i->z1<=z[i]<=z2, eachindex(z)); ee=abs.(Eend[idx]); zz=z[idx]
    peak = maximum(ee); thr=peak/2; above=findall(ee.>=thr)
    fwhm = isempty(above) ? NaN : zz[above[end]]-zz[above[1]]
    # reflected energy estimate (left probe after incident passed)
    ref_e = sqrt(mean(r.refp[end÷2:end].^2))
    inc_e = sqrt(mean(r.inc[1:end÷2].^2))
    (peak=peak,fwhm=fwhm,reflect_ratio=ref_e/max(inc_e,eps()))
end

function save_plots(r; outdir)
    mkpath(outdir)
    tag = @sprintf("ler%02dnm", round(Int, r.ler_sigma*1000))
    # field snapshots
    p1 = plot(xlabel="z (um)", ylabel="E", title="Field snapshots ($(tag), pitch=$(r.pitch), rf=$(r.radius_frac), f=$(r.freq))")
    for n in sort(collect(keys(r.snaps)))
        plot!(p1, r.z, r.snaps[n], label="n=$(n)")
    end
    vspan!(p1, [r.z1,r.z2], alpha=0.1, label="pillar region")
    savefig(p1, joinpath(outdir, "field_$(tag).png"))
    # incident/reflected/transmitted
    t = (0:length(r.inc)-1).*r.dt
    p2 = plot(t, r.inc, label="incident probe", xlabel="t (norm)", ylabel="E", title="Incident/Reflected/Transmitted ($(tag))")
    plot!(p2, t, r.refp, label="reflected probe")
    plot!(p2, t, r.trp, label="transmitted probe")
    savefig(p2, joinpath(outdir, "probes_$(tag).png"))
end

function main()
    outdir = get(ENV, "OUTDIR", joinpath(@__DIR__, "out_ler"))
    lers = parse.(Float64, split(get(ENV,"LERS","0,0.002,0.005,0.010"), ","))
    # CMOS laser mapping (normalized units used in this model; 1 um length unit)
    # stable normalized point: pitch=1.0 um, radius_frac=0.35 => radius=0.35 um, period=1.0 um
    # for 850nm (common CMOS/VCSEL) use freq_norm ~ c/0.85 = 1.176; for 532nm freq_norm ~1.88
    println("CMOS_LASER_MAPPING (normalized model, length unit=um):")
    println("  850nm (VCSEL/CMOS illumination): pitch=1.0um radius=0.35um pillar_diameter=0.70um freq_norm~1.176")
    println("  532nm (green laser module):      pitch=0.63um radius=0.22um pillar_diameter=0.44um freq_norm~1.88 (scaled)")
    println("  stable design point from scan: pitch=1.0 radius_frac=0.35 freq=1.10")
    rows = []
    for ler in lers
        r = run_case(pitch=1.0, radius_frac=0.35, freq=1.10, ler_sigma=ler, seed=1)
        m = metrics(r)
        save_plots(r; outdir=outdir)
        @printf("LER=%.4f um peak=%.5f fwhm=%.3f reflect_ratio=%.4f\n", ler, m.peak, m.fwhm, m.reflect_ratio)
        push!(rows,(ler=ler,peak=m.peak,fwhm=m.fwhm,reflect_ratio=m.reflect_ratio))
    end
    open(joinpath(outdir,"ler_metrics.tsv"),"w") do io
        println(io,"ler_um\tpeak\tfwhm_um\treflect_ratio")
        for r in rows; @printf(io,"%.6f\t%.6f\t%.6f\t%.6f\n", r.ler, r.peak, r.fwhm, r.reflect_ratio); end
    end
    println("OUTDIR=$(outdir)")
end
main()
