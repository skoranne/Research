# 92_ocs_capstone.jl — OCS capstone: BF16 optical circuit switch + FDTD design optimization.
# Generates OCS JSON/XLS/GDS/OASIS artifacts and runs MetaFD FDTD checks.
#
#   julia --project=. scripts/92_ocs_capstone.jl [section]
# Sections: design | fdtd | shg | sweep | optical | all   (default: cpu/all-on-cpu)
#   "cpu" forces CPU backend. "gpu" allows CUDA if available.
#
# Outputs: results/ocs/  (summary.txt, *.csv, *.png, *.gds, *.oas, *.xls)
#
# Repro: see ocs/OCS_REPRO.txt. JSON specs: ocs/ocs_tpu_attention*.json
ENV["GKSwstype"] = "100"
using Printf, Statistics, LinearAlgebra, DelimitedFiles
using MetaFD
using Plots
using KernelAbstractions
try
    using CUDA
catch
end
include(joinpath(@__DIR__, "..", "src", "ocs_design.jl"))
using .OCSDesign

const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const OUT = joinpath(@__DIR__, "..", "results", "ocs"); mkpath(OUT)
const OCS_DIR = joinpath(ROOT, "ocs"); mkpath(OCS_DIR)

const ARGS0 = isempty(ARGS) ? ["all"] : ARGS
const WANT_GPU = any(==("gpu"), ARGS0)
const FORCE_CPU = any(==("cpu"), ARGS0) || !WANT_GPU
const SECTION = let s = [a for a in ARGS0 if !(a in ("cpu","gpu"))]; isempty(s) ? "all" : s[1] end

backend() = (!FORCE_CPU && @isdefined(CUDA) && CUDA.functional()) ? CUDABackend() : CPU()
be_name() = (!FORCE_CPU && @isdefined(CUDA) && CUDA.functional()) ? "CUDA" : "CPU"

logio = open(joinpath(OUT, "summary.txt"), "w")
say(a...) = (s = string(a...); println(s); println(logio, s); flush(logio))
say("# OCS capstone — MetaFD compact-4 FDTD")
say("date = 2026-12-23  section = $SECTION  backend = $(be_name())")
say("repo = $ROOT")

# ------------------------------ design artifacts
function design_dict(; optical=false)
    base = Dict(
        "name" => optical ? "tpu_attention_ocs_bf16_optical_multiplier" : "tpu_attention_ocs_bf16",
        "schema" => "ocs.design.v1",
        "laser_wavelength_um" => 1.55,
        "laser_power_mW" => 10.0,
        "bf16_bits" => 16,
        "bf16_bias" => 127,
        "wdm_lanes" => 16,
        "wdm_spacing_nm" => 0.8,
        "lane_rate_Gbaud" => 25,
        "ocs_ports" => "2x2",
        "ocs_topology" => "MZI_crossbar",
        "address_bits" => 1,
        "switch_material" => "LiNbO3_Xcut",
        "wg_material" => "SiN",
        "cladding" => "SiO2",
        "n_SiN" => 2.0,
        "n_SiO2" => 1.444,
        "n_LN_e" => 2.138,
        "d33_pm_per_V" => 25.2,
        "arm_length_um" => 250.0,
        "wg_width_um" => 0.6,
        "wg_height_um" => 0.4,
        "mzi_gap_um" => 2.0,
        "matrix_shape" => "4x4",
        "target_Gmac_per_s" => 400,
        "bf16_macs_per_cycle" => 16,
        "ecc" => "Hamming_7_4_extended",
        "temperature_C_nominal" => 25,
    )
    if optical
        base["multiplier"] = "photonic_interference_MZI"
        base["energy_per_mac_fJ"] = 5.0
        base["electrical_reference_energy_per_mac_fJ"] = 200.0
    else
        base["multiplier"] = "electrical_systolic_BF16"
        base["energy_per_mac_fJ"] = 200.0
    end
    base
end

function emit_design_artifacts()
    say("\n== design artifacts ==")
    for optical in (false, true)
        name = optical ? "ocs_tpu_attention_optical_mul" : "ocs_tpu_attention"
        d = design_dict(; optical)
        # XLS/TSV
        xls = joinpath(OUT, name * ".xls")
        write_xls_tsv(xls, d)
        say("wrote $xls")
        # GDSII: simple OCS layout (two buses, two arms, coupler windows) in um
        L = 20.0; w = 0.6; gap = 2.0; cy = 10.0
        y1 = cy + gap/2; y2 = cy - gap/2
        rect(x1,x2,yc,ww) = (1,0,[(x1,yc-ww/2),(x2,yc-ww/2),(x2,yc+ww/2),(x1,yc+ww/2),(x1,yc-ww/2)])
        polys = [
            rect(0.0, L, y1, w),
            rect(0.0, L, y2, w),
            rect(5.0, 15.0, y1, w),  # arm overlay (same layer)
            rect(5.0, 15.0, y2, w),
            # coupler region markers (layer 2)
            (2,0,[(4.0,y2+w/2),(6.0,y2+w/2),(6.0,y1-w/2),(4.0,y1-w/2),(4.0,y2+w/2)]),
            (2,0,[(14.0,y2+w/2),(16.0,y2+w/2),(16.0,y1-w/2),(14.0,y1-w/2),(14.0,y2+w/2)]),
            # label box (layer 10)
            (10,0,[(0.0,0.0),(L,0.0),(L,20.0),(0.0,20.0),(0.0,0.0)]),
        ]
        gds = joinpath(OUT, name * ".gds")
        write_gdsii(gds, name, polys; dbu_um=0.001)
        say("wrote $gds")
        # OASIS stub
        oas = joinpath(OUT, name * ".oas")
        write_oasis_stub(oas, gds, Dict("name"=>name,"schema"=>"ocs.design.v1","laser_um"=>1.55,"multiplier"=>d["multiplier"]))
        say("wrote $oas (stub; GDSII canonical)")
        # trace
        tr = joinpath(OUT, "trace_bf16_photon" * (optical ? "_optical" : "") * ".csv")
        n = emit_trace_csv(tr; λ_um=1.55, power_mW=10.0, addr=0)
        say("wrote $tr ($n rows)")
    end
    say("JSON specs: $(joinpath(OCS_DIR,"ocs_tpu_attention.json")) , $(joinpath(OCS_DIR,"ocs_tpu_attention_optical_mul.json"))")
end

# ------------------------------ FDTD 2D OCS field (amplitude/phase)
function run_ocs_fdtd(; optical=false, tag="")
    say("\n== FDTD 2D OCS amplitude/phase ($(optical ? "optical-mul" : "electrical")) ==")
    λ = 1.55; n_wg = 2.0; n_bg = 1.444
    # small, fast grid (CPU-friendly default)
    h = 0.08; Lx = 16.0; Ly = 16.0
    nx = round(Int, Lx/h); ny = round(Int, Ly/h)
    eps2 = fill(n_bg^2, nx, ny)
    ocs_mask!(eps2, h; wg_w=0.6, arm_len=6.0, gap=1.2, n_wg=n_wg, n_bg=n_bg, corner_r=0.0, ler_nm=0.0)
    eps = reshape(eps2, nx, ny, 1)

    st = FDTD2D(backend(), Float64, eps, h; scheme=:compact4, periodic_x=false, periodic_y=false, npml_x=20, npml_y=20)
    npml = 20
    # source: soft line on left, centered on upper bus
    cy = Ly/2; gap = 1.2; y_top = cy + gap/2
    jsrc = npml + 6
    isrc = npml + round(Int, y_top/h)
    prof = zeros(nx)
    # Gaussian profile localized near left input, injected as line source at row isrc (y index).
    for i in 1:nx
        x = (i-0.5)*h
        prof[i] = exp(-((x - 2.5)/0.6)^2)
    end
    prof_d = todev(st.backend, Float64, prof)
    ω = 2π / λ
    ramp = 20.0
    Ttot = 2ramp + 25.0*λ + 4*λ
    nsteps = ceil(Int, Ttot / st.dt)
    nw = ceil(Int, 2*λ / st.dt)   # accumulate over 2 periods
    Reacc = zeros(Float64, nx, ny); Imacc = zeros(Float64, nx, ny)
    say(@sprintf("grid %dx%d h=%.3f dt=%.4f steps=%d backend=%s", nx,ny,h,st.dt,nsteps,be_name()))
    for k in 1:nsteps
        tt = st.t
        env = 0.5 * (1 + tanh((tt - ramp) / (ramp/4)))
        add_line_source!(st, prof_d, isrc, env * sin(ω * tt))
        step!(st)
        if k > nsteps - nw
            c = cos(ω * st.t); s = sin(ω * st.t)
            Ez = Array(st.Ez)[:,:,1]
            Reacc .+= Ez .* c; Imacc .+= Ez .* s
        end
    end
    KernelAbstractions.synchronize(st.backend)
    phas = (Reacc .- 1im .* Imacc) .* (2 / nw)
    amp = abs.(phas)
    phase = angle.(phas)

    # crop PML for plotting
    ix = (npml+1):(nx-npml); iy = (npml+1):(ny-npml)
    xs = ((ix .- 0.5) .* h) .- npml*h
    ys = ((iy .- 0.5) .* h) .- npml*h
    A = amp[ix,iy]; P = phase[ix,iy]
    Amax = maximum(A) + 1e-30

    p1 = heatmap(xs, ys, permutedims(A ./ Amax); aspect_ratio=1, c=:inferno,
        xlabel="x (um)", ylabel="y (um)", title="|Ez| amplitude (1550 nm)", clims=(0,1))
    p2 = heatmap(xs, ys, permutedims(P); aspect_ratio=1, c=:twilight,
        xlabel="x (um)", ylabel="y (um)", title="arg(Ez) phase (rad)", clims=(-pi,pi))
    # overlay waveguide contours
    epsc = eps2[ix,iy]
    for p in (p1,p2)
        contour!(p, xs, ys, permutedims(epsc); levels=[(n_bg^2+n_wg^2)/2], c=:white, lw=0.8, colorbar=false, label="")
    end
    plot(p1, p2; layout=(1,2), size=(1200,520), margin=5Plots.mm)
    fn = optical ? "amp_phase_optical_mul.png" : "amp_phase.png"
    savefig(joinpath(OUT, fn))
    say("wrote $(joinpath(OUT,fn))")
    # metrics: transmission proxy (power in upper/lower output bus windows)
    outx = nx-npml-10
    ytop = round(Int, y_top/h); ybot = round(Int, (Ly/2 - gap/2)/h)
    win = max(2, round(Int, 0.8/h))
    Pup = sum(abs2, amp[outx, max(1,ytop-win):min(ny,ytop+win)])
    Pdn = sum(abs2, amp[outx, max(1,ybot-win):min(ny,ybot+win)])
    Pin = sum(abs2, amp[npml+10, max(1,ytop-win):min(ny,ytop+win)]) + 1e-30
    say(@sprintf("proxy transmission: upper=%.3f lower=%.3f (norm to input window)", Pup/Pin, Pdn/Pin))
    return (Pup=Pup/Pin, Pdn=Pdn/Pin, Amax=Amax)
end

# ------------------------------ SHG in LiNbO3 (1D compact4 NL Maxwell)
function run_shg_ln()
    say("\n== LiNbO3 SHG (1D NL Maxwell, compact4) ==")
    # 1.55 um fundamental in normalized units (c=eps0=mu0=1, length in um)
    λf = 1.55; ωf = 2π/λf
    n_ln = 2.138  # n_e at 1550
    n_bg = 1.444
    h = 0.02; N = round(Int, 40.0/h)
    i1 = round(Int, 10.0/h); i2 = round(Int, 30.0/h)
    # materials: vacuum/background and LN with chi2 (normalized units)
    vac = Material(name="bg", eps_inf=n_bg^2)
    LN  = Material(name="LN", eps_inf=n_ln^2, chi2=0.05)  # normalized chi2 for visible SHG demo
    mats = [vac, LN]
    mat = fill(1, N); mat[i1:i2] .= 2
    st = NLMaxwell1D(N, h, mats, mat; scheme=:compact4, npml=80)
    isrc = round(Int, 5.0/h)
    Ttot = 120.0; nsteps = ceil(Int, Ttot/st.dt)
    nw = ceil(Int, 4*λf/st.dt)
    iout = min(N-90, round(Int, 35.0/h))
    trace = zeros(Float64, nw)
    say(@sprintf("1D grid N=%d h=%.3f dt=%.4f steps=%d", N,h,st.dt,nsteps))
    for k in 1:nsteps
        tt = st.t + st.dt/2
        env = min(1.0, tt/20.0)
        s = 0.01 * env * sin(ωf * tt)
        MetaFD.step!(st; src=(isrc, s))
        if k > nsteps - nw
            trace[k - (nsteps-nw)] = st.E[iout]
        end
    end
    t = ((nsteps-nw+1):nsteps) .* st.dt
    Ef = sum(trace .* cis.(-ωf .* t)) * 2 / length(trace)
    E2 = sum(trace .* cis.(-2ωf .* t)) * 2 / length(trace)
    say(@sprintf("|E(f)|=%.4e  |E(2f)|=%.4e  SHG ratio |E2f|/|Ef|=%.4e", abs(Ef), abs(E2), abs(E2)/(abs(Ef)+1e-30)))

    Nf = min(length(trace), 800)
    p1 = plot(t[1:Nf], trace[1:Nf]; xlabel="t (norm)", ylabel="E", title="Output field (LN slab)", lw=1, label="E(t)")
    freqs = collect(range(0, 3ωf, length=600))
    spec = [abs(sum(trace .* cis.(-f .* t)) * 2 / length(trace)) for f in freqs]
    p2 = plot(freqs ./ ωf, spec; xlabel="ω/ω0", ylabel="|E(ω)|", title="Spectrum (SHG in LiNbO3)", lw=1.5, label="spectrum", yscale=:log10)
    vline!(p2, [1.0, 2.0]; ls=:dash, c=:gray, label="f, 2f")
    plot(p1, p2; layout=(1,2), size=(1100,420), margin=5Plots.mm)
    savefig(joinpath(OUT, "shg_ln.png"))
    say("wrote $(joinpath(OUT,"shg_ln.png"))")
    (Ef=abs(Ef), E2f=abs(E2), ratio=abs(E2)/(abs(Ef)+1e-30))
end

# ------------------------------ corner / temperature / LER sweep
function run_sweep()
    say("\n== corner / temperature / LER sensitivity sweep ==")
    λ = 1.55; n_wg0 = 2.0; n_bg = 1.444
    h = 0.10; Lx = 16.0; Ly = 16.0
    nx = round(Int, Lx/h); ny = round(Int, Ly/h)
    npml = 12
    ω = 2π/λ

    function metric_for(; corner_r=0.0, ler_nm=0.0, dT=0.0)
        dn_dT = 2.5e-5 # SiN-ish
        n_wg = n_wg0 + dn_dT*dT
        eps2 = fill(n_bg^2, nx, ny)
        ocs_mask!(eps2, h; wg_w=0.6, arm_len=6.0, gap=1.2, n_wg=n_wg, n_bg=n_bg, corner_r=corner_r, ler_nm=ler_nm, seed=42)
        eps = reshape(eps2, nx, ny, 1)
        st = FDTD2D(backend(), Float64, eps, h; scheme=:compact4, periodic_x=false, periodic_y=false, npml_x=npml, npml_y=npml)
        cy = Ly/2; gap=1.2; y_top = cy+gap/2
        isrc = npml + round(Int, y_top/h)
        prof = zeros(nx); for i in 1:nx; x=(i-0.5)*h; prof[i]=exp(-((x-2.5)/0.6)^2); end
        prof_d = todev(st.backend, Float64, prof)
        nsteps = ceil(Int, (35.0*λ)/st.dt); nw = ceil(Int, 2*λ/st.dt)
        Reacc = zeros(Float64,nx,ny); Imacc = zeros(Float64,nx,ny)
        for k in 1:nsteps
            tt = st.t; env = min(1.0, tt/15.0)
            add_line_source!(st, prof_d, isrc, env*sin(ω*tt)); step!(st)
            if k > nsteps-nw
                c=cos(ω*st.t); s=sin(ω*st.t); Ez=Array(st.Ez)[:,:,1]
                Reacc .+= Ez.*c; Imacc .+= Ez.*s
            end
        end
        KernelAbstractions.synchronize(st.backend)
        phas = (Reacc .- 1im .* Imacc) .* (2/nw)
        outx = nx-npml-8
        ytop = round(Int, y_top/h); win=max(2,round(Int,0.8/h))
        ybot = round(Int, (Ly/2-gap/2)/h)
        Pup = sum(abs2, abs.(phas[outx, max(1,ytop-win):min(ny,ytop+win)]))
        Pdn = sum(abs2, abs.(phas[outx, max(1,ybot-win):min(ny,ybot+win)]))
        Pin = sum(abs2, abs.(phas[npml+8, max(1,ytop-win):min(ny,ytop+win)])) + 1e-30
        phase = angle(sum(phas[outx, max(1,ytop-win):min(ny,ytop+win)]))
        (Tup=Pup/Pin, Tdn=Pdn/Pin, phase=phase)
    end

    # corner
    corners = [0.0, 0.05, 0.10, 0.15]
    Tc = [metric_for(corner_r=c).Tup for c in corners]
    # temperature
    temps = [0.0, 25.0, 55.0]
    Tt = [metric_for(dT=dT).Tup for dT in temps]
    Ph_t = [metric_for(dT=dT).phase for dT in temps]
    # LER
    lers = [0.0, 1.0, 2.0, 3.0]
    Tl = [metric_for(ler_nm=l).Tup for l in lers]

    say("corner_um  -> Tup: " * join([@sprintf("%.3f",v) for v in Tc], ", "))
    say("dT_C       -> Tup: " * join([@sprintf("%.3f",v) for v in Tt], ", ") * "  phase_rad: " * join([@sprintf("%.3f",v) for v in Ph_t], ", "))
    say("LER_nm_rms -> Tup: " * join([@sprintf("%.3f",v) for v in Tl], ", "))

    p1 = plot(corners, Tc; marker=:o, xlabel="corner radius (um)", ylabel="T_upper (proxy)", title="Corner sensitivity", legend=false)
    p2 = plot(temps, Tt; marker=:o, xlabel="ΔT (C)", ylabel="T_upper (proxy)", title="Temperature sensitivity", legend=false)
    p3 = plot(lers, Tl; marker=:o, xlabel="LER rms (nm)", ylabel="T_upper (proxy)", title="LER sensitivity", legend=false)
    plot(p1,p2,p3; layout=(1,3), size=(1200,350), margin=5Plots.mm)
    savefig(joinpath(OUT,"corner_temp_ler.png"))
    say("wrote $(joinpath(OUT,"corner_temp_ler.png"))")

    # CSV
    open(joinpath(OUT,"sensitivity.csv"),"w") do io
        println(io,"sweep,param,value,T_upper")
        for (c,v) in zip(corners,Tc); println(io,"corner,corner_um,$c,$v"); end
        for (t,v) in zip(temps,Tt); println(io,"temperature,dT_C,$t,$v"); end
        for (l,v) in zip(lers,Tl); println(io,"ler,ler_nm_rms,$l,$v"); end
    end
    say("wrote $(joinpath(OUT,"sensitivity.csv"))")
end

# ------------------------------ optical multiplier check
function run_optical_multiplier()
    say("\n== optical interference multiplier check ==")
    # Ideal model: two coherent fields interfere in MZI coupler: I_out = I_in * cos^2(phi/2)
    phis = range(0, 2π; length=200)
    Iout = cos.(phis ./ 2).^2
    # "multiplication": weight = cos^2(phi/2) scales input intensity
    a = 0.8; b = 0.6
    prod_opt = a * b * cos.(phis ./ 2).^2
    prod_ref = a*b
    say(@sprintf("ideal interference multiplier: a=%.2f b=%.2f max(a*b*cos^2(phi/2))=%.4f (ref %.4f)", a,b,maximum(prod_opt),prod_ref))

    # Small FDTD sanity: same OCS geometry but phase-bias emulated by index shift in one arm.
    λ = 1.55; n_wg0=2.0; n_bg=1.444
    h=0.10; Lx=16.0; Ly=16.0; nx=round(Int,Lx/h); ny=round(Int,Ly/h); npml=12
    ω=2π/λ
    biases = [0.0, 0.01, 0.02, 0.03]
    Tvals = Float64[]
    for dn in biases
        eps2 = fill(n_bg^2, nx, ny)
        ocs_mask!(eps2, h; wg_w=0.6, arm_len=6.0, gap=1.2, n_wg=n_wg0, n_bg=n_bg)
        # apply bias as index bump in upper arm region
        cy=Ly/2; gap=1.2; y_top=cy+gap/2
        for j in 1:ny, i in 1:nx
            x=(i-0.5)*h; y=(j-0.5)*h
            if abs(y-y_top) <= 0.3 && x > 7.0 && x < 13.0 && eps2[i,j] > (n_bg^2+n_wg0^2)/2
                eps2[i,j] = (n_wg0 + dn)^2
            end
        end
        eps = reshape(eps2,nx,ny,1)
        st = FDTD2D(backend(), Float64, eps, h; scheme=:compact4, periodic_x=false, periodic_y=false, npml_x=npml, npml_y=npml)
        isrc = npml + round(Int, y_top/h)
        prof=zeros(nx); for i in 1:nx; x=(i-0.5)*h; prof[i]=exp(-((x-2.5)/0.6)^2); end
        prof_d = todev(st.backend, Float64, prof)
        nsteps=ceil(Int,(35.0*λ)/st.dt); nw=ceil(Int,2*λ/st.dt)
        Reacc=zeros(nx,ny); Imacc=zeros(nx,ny)
        for k in 1:nsteps
            tt=st.t; env=min(1.0,tt/15.0)
            add_line_source!(st, prof_d, isrc, env*sin(ω*tt)); step!(st)
            if k>nsteps-nw
                c=cos(ω*st.t); s=sin(ω*st.t); Ez=Array(st.Ez)[:,:,1]
                Reacc .+= Ez.*c; Imacc .+= Ez.*s
            end
        end
        KernelAbstractions.synchronize(st.backend)
        phas=(Reacc .- 1im .* Imacc) .* (2/nw)
        outx=nx-npml-8; win=max(2,round(Int,0.8/h))
        Pup=sum(abs2, abs.(phas[outx, max(1,round(Int,y_top/h)-win):min(ny,round(Int,y_top/h)+win)]))
        Pin=sum(abs2, abs.(phas[npml+8, max(1,round(Int,y_top/h)-win):min(ny,round(Int,y_top/h)+win)]))+1e-30
        push!(Tvals, Pup/Pin)
    end
    say("bias_dn -> T_upper: " * join([@sprintf("dn=%.3f:%.3f",b,t) for (b,t) in zip(biases,Tvals)], "  "))

    p1 = plot(phis, Iout; xlabel="phase bias phi (rad)", ylabel="normalized output", title="Interference multiplier (ideal)", label="cos^2(phi/2)", lw=2)
    plot!(p1, phis, prod_opt./prod_ref; ls=:dash, label="scaled product a*b")
    p2 = plot(biases, Tvals; marker=:o, xlabel="arm index bias dn", ylabel="T_upper (FDTD proxy)", title="FDTD phase-bias check", legend=false)
    plot(p1,p2; layout=(1,2), size=(1000,380), margin=5Plots.mm)
    savefig(joinpath(OUT,"amp_phase_optical_mul.png"))
    say("wrote $(joinpath(OUT,"amp_phase_optical_mul.png"))")
    open(joinpath(OUT,"optical_multiplier.csv"),"w") do io
        println(io,"dn_bias,T_upper_proxy"); for (b,t) in zip(biases,Tvals); println(io,"$b,$t"); end
    end
end

# ------------------------------ main
try
    if SECTION in ("design","all"); emit_design_artifacts(); end
    if SECTION in ("fdtd","all"); run_ocs_fdtd(optical=false); end
    if SECTION in ("shg","all"); run_shg_ln(); end
    if SECTION in ("sweep","all"); run_sweep(); end
    if SECTION in ("optical","all")
        run_ocs_fdtd(optical=true)
        run_optical_multiplier()
    end
    say("\n== done ==")
finally
    close(logio)
end
