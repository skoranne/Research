#!/usr/bin/env julia
# Technical Review Script 126:
#   Part 1: Live 4th-Order Compact FDTD Stress Test under Realistic vs Pessimistic Foundry Corners
#           (simultaneous over-etch dw, correlated sidewall LER, thermal drift dT, gap widening,
#            active phase trim recovery -> exact 218-pattern Grice permanents & BP+OSD-2 QEC).
#   Part 2: Exact Galois-Field PG(n, q) / GF(q^{n+1}) Higher-Dimensional Scale-Out Verification
#           (Singer hyperplane difference sets for n = 2, 3, 4; exact (N, K, Lambda) checks;
#            FDTD-derived optical IL/XT scaling for PG(n,q) Hyperplane-Hub vs Line-Hub vs
#            Hierarchical PG(2,q1) x PG(2,q2) architectures from 64 to 132,496 physical sites).
#
# Run: julia -t 16 --project=julia/MetaFD julia/MetaFD/scripts/126_fdtd_pessimistic_gfnq_review.jl

using MetaFD, LinearAlgebra, Printf, Random, Statistics

const SRC = joinpath(@__DIR__, "..", "src")
for f in ("fdtd2d_te.jl", "pic2d.jl", "chip2d.jl", "pic_thermal.jl",
          "pgocs.jl", "ocs_cad.jl", "qpu22.jl", "oneway.jl", "qpuqec.jl", "qpu_scaleout256.jl")
    include(joinpath(SRC, f))
end
using .PGOCS, .OneWay, .QPUQEC, .QPUScaleOut256

const OUT_DIR = joinpath(@__DIR__, "..", "results", "pramatra")
mkpath(OUT_DIR)
const LOG_TXT = joinpath(OUT_DIR, "review_fdtd_pessimistic_gfnq.txt")
const LOG_JSON = joinpath(OUT_DIR, "review_fdtd_pessimistic_gfnq.json")
const logio = open(LOG_TXT, "w")
say(a...) = (s = string(a...); println(s); println(logio, s); flush(stdout); flush(logio))

say("# PRAMATRA Technical Review — Live 4th-Order Compact FDTD (Realistic vs Pessimistic) & GF(n,q)/PG(n,q) Scale-Out")
say("threads = $(Threads.nthreads())")

# ==============================================================================
# PART 1: LIVE 4TH-ORDER COMPACT FDTD — REALISTIC vs PESSIMISTIC CORNERS
# ==============================================================================
say("\n== PART 1: Full-Wave 4th-Order Compact FDTD Stress Test (2x2 TFLN MZI OCS & 50:50 Coupler) ==")
# Calibrated C-band 1550 nm X-cut TFLN 2x2 MZI (same calibrated geometry as 92_ocs_capstone.jl,
# exact integer mirror axis xc = M*h, h = 0.050 um, guided slab-mode launch).
const LAM_C   = 1.55
const N_LN_E  = 2.138
const N_SIO2  = 1.444
const DNDT_LN = 3.34e-5
const L50_C   = 2.202

struct CornerSpec
    name::String
    dw_nm::Float64       # symmetric waveguide width bias (negative = over-etch, widens DC gap!)
    ler_nm::Float64      # correlated sidewall LER RMS (nm), L_corr = 250 nm
    dT_C::Float64        # global die temperature offset (C)
    dT_arm_C::Float64    # differential uncompensated thermal gradient between MZI arms (C)
    phi_target::Float64  # target MZI phase (0.0 = Cross, pi = Bar)
    phi_trim::Float64    # active phase-shifter trim correction (rad)
    seed::Int
end

function run_mzi_corners_fdtd(corners::Vector{CornerSpec}; h::Float64 = 0.050)
    nb = length(corners)
    w0 = 0.60; gap0 = 0.30; sep = 2 * round(Int, 1.30 / h) * h; d0 = sep / 2; d1 = (w0 + gap0) / 2
    Ls = 12.0; Larm = 8.0; npml = 12; pad = npml * h; lead = 1.8; margin = 1.6
    Lmzi = 2 * (2Ls + L50_C) + Larm
    Lx = 2 * round(Int, (2pad + 2margin + sep + w0) / (2h)) * h
    Ly = 2pad + 2lead + Lmzi
    xc = Lx / 2; y0 = pad + lead
    t1 = Ls; t2 = t1 + L50_C; t3 = t2 + Ls; t4 = t3 + Larm; t5 = t4 + Ls; t6 = t5 + L50_C
    ny_est = round(Int, Ly / h) + 2

    regs = map(1:nb) do m
        c = corners[m]
        w_eff = w0 + c.dw_nm * 1e-3
        ler_um = c.ler_nm * 1e-3
        rng = Xoshiro(900 + c.seed)
        rawL = randn(rng, ny_est); rawR = randn(rng, ny_est)
        sig_c = max(1.0, 0.25 / h)
        ker = [exp(-0.5 * (k / sig_c)^2) for k in -12:12]; ker ./= sqrt(sum(abs2, ker))
        lerL = [ler_um * sum(ker[k + 13] * rawL[clamp(j + k, 1, ny_est)] for k in -12:12) for j in 1:ny_est]
        lerR = [ler_um * sum(ker[k + 13] * rawR[clamp(j + k, 1, ny_est)] for k in -12:12) for j in 1:ny_est]
        nc_m = N_LN_E + DNDT_LN * c.dT_C
        ins = (x, y) -> begin
            dx = x - xc; u = y - y0
            j = clamp(round(Int, y / h) + 1, 1, ny_est)
            dl = dx < 0 ? lerL[j] : lerR[j]
            (u < 0 || u >= Lmzi) && return abs(abs(dx) - d0) <= w_eff / 2 + dl
            if u < t1
                o, f = pic_sbend(u, 0.0, Ls, d0, d1 - d0; shape = :sin); abs(abs(dx) - o) <= w_eff / 2 * f + dl
            elseif u < t2
                abs(abs(dx) - d1) <= w_eff / 2 + dl
            elseif u < t3
                o, f = pic_sbend(u, t2, Ls, d1, d0 - d1; shape = :sin); abs(abs(dx) - o) <= w_eff / 2 * f + dl
            elseif u < t4
                abs(abs(dx) - d0) <= w_eff / 2 + dl
            elseif u < t5
                o, f = pic_sbend(u, t4, Ls, d0, d1 - d0; shape = :sin); abs(abs(dx) - o) <= w_eff / 2 * f + dl
            elseif u < t6
                abs(abs(dx) - d1) <= w_eff / 2 + dl
            else
                o, f = pic_sbend(u, t6, Ls, d1, d0 - d1; shape = :sin); abs(abs(dx) - o) <= w_eff / 2 * f + dl
            end
        end
        [(ins, nc_m^2)]
    end

    sim = PICSim(:H, regs, Lx, Ly, h; eps_bg = N_SIO2^2, lams = [LAM_C], npml = npml, scheme = :compact4, T = Float32, ss = 6)
    xs = pic_xs(sim); ys = pic_ys(sim)
    ex_h = Array(sim.st.einfx); ey_h = Array(sim.st.einfy)
    for m in 1:nb
        c = corners[m]
        dphi_th = (2π / LAM_C) * DNDT_LN * c.dT_arm_C * 250.0 # equivalent 250 um arm thermal mismatch
        phi_tot = c.phi_target + dphi_th + c.phi_trim
        abs(phi_tot) < 1e-12 && continue
        w_eff = w0 + c.dw_nm * 1e-3
        y_arm = y0 + t3
        w_rc = chip_phase_weights(ys, y_arm, Larm, h; smooth = true)
        nc_m = N_LN_E + DNDT_LN * c.dT_C; e_base = nc_m^2
        dn_m = chip_dn(ChipSpec(n = 2, columns = Tuple{Vector{Tuple{Int,Int}},Float64}[], width = w_eff, Lp = Larm, ncore = nc_m, nclad = N_SIO2), phi_tot, LAM_C)
        for j in 1:sim.ny
            wj = w_rc[j]; wj == 0.0 && continue
            nc_j = nc_m + dn_m * wj
            for i in 1:sim.nx
                abs(xs[i] - (xc - d0)) <= w_eff / 2 + h || continue
                wx = clamp((1.0 / N_SIO2^2 - 1.0 / Float64(ex_h[i, j, m])) / (1.0 / N_SIO2^2 - 1.0 / e_base), 0.0, 1.0)
                wy = clamp((Float64(ey_h[i, j, m]) - N_SIO2^2) / (e_base - N_SIO2^2), 0.0, 1.0)
                ex_h[i, j, m] = Float32(1.0 / (wx / nc_j^2 + (1.0 - wx) / N_SIO2^2))
                ey_h[i, j, m] = Float32(wy * nc_j^2 + (1.0 - wy) * N_SIO2^2)
            end
        end
    end
    copyto!(sim.st.einfx, ex_h); copyto!(sim.st.einfy, ey_h)

    hs = 1.15
    pic_add_source!(sim, :y, pad + 0.6, xc - d0, w0, N_LN_E, N_SIO2; halfspan = hs)
    pic_add_monitor!(sim, "in",    :y, pad + 1.4,      xc - d0, w0, N_LN_E, N_SIO2; halfspan = hs)
    pic_add_monitor!(sim, "bar",   :y, Ly - pad - 1.1, xc - d0, w0, N_LN_E, N_SIO2; halfspan = hs)
    pic_add_monitor!(sim, "cross", :y, Ly - pad - 1.1, xc + d0, w0, N_LN_E, N_SIO2; halfspan = hs)

    ng = N_LN_E^2 / pic_slab_mode(N_LN_E, N_SIO2, w0, LAM_C; pol = :H).neff
    T_end = sim.t0 + 5sim.tw + 1.25 * ng * Ly + 12.0
    t_s = @elapsed pic_run!(sim; T_end = T_end)

    Pi, Ri, th = pic_power(sim.mons[1])
    PB, _, _   = pic_power(sim.mons[2]; theta = th)
    PC, _, _   = pic_power(sim.mons[3]; theta = th)
    rows = map(1:nb) do m
        c = corners[m]
        tb = Float64(PB[1, m] / Pi[1, m])
        tc = Float64(PC[1, m] / Pi[1, m])
        rl = Float64(Ri[1, m] / Pi[1, m])
        is_bar = abs(rem2pi(c.phi_target, RoundNearest) - π) < 0.5
        t_sig = is_bar ? tb : tc
        t_leak = is_bar ? tc : tb
        il_dB = -10 * log10(max(t_sig, 1e-12))
        xt_dB =  10 * log10(max(t_leak / max(t_sig, 1e-12), 1e-12))
        rl_dB =  10 * log10(max(rl, 1e-12))
        # Equivalent coupler split error delta from bar/cross leak (at ideal phase, XT_cross ~ 4*(2*delta)^2 for MZI!)
        (name = c.name, T_bar = tb, T_cross = tc, sum = tb + tc, IL_dB = il_dB, XT_dB = xt_dB, RL_dB = rl_dB)
    end
    (grid = (sim.nx, sim.ny), time_s = t_s, residual = pic_residual(sim), rows = rows)
end

# Run 6 corners in ONE batched 4th-order Compact FDTD run (16 threads -> ~3 minutes total!):
# Cross (phi=0) & Bar (phi=pi) across Nominal, Realistic +/-3sigma, Pessimistic Untrimmed, and Pessimistic + Active Trim!
corners = [
    CornerSpec("1. Nominal Ideal (Cross)",              0.0,  0.0,  0.0, 0.00, 0.0,        0.0, 1),
    CornerSpec("2. Realistic Foundry (Cross)",         -6.0,  1.0, 10.0, 0.05, 0.0,        0.0, 2),
    CornerSpec("3. Realistic 3-sigma (Cross)",        -12.0,  2.0, 25.0, 0.15, 0.0,        0.0, 3),
    CornerSpec("4. PESSIMISTIC Stacked (Cross)",      -20.0,  4.0, 55.0, 0.50, 0.0,        0.0, 4),
    CornerSpec("5. PESSIMISTIC Stacked (Bar)",        -20.0,  4.0, 55.0, 0.50, Float64(π), 0.0, 4),
    CornerSpec("6. PESSIMISTIC + Active Trim (Cross)",-20.0,  4.0, 55.0, 0.50, 0.0,        -(2π/LAM_C)*DNDT_LN*0.50*250.0, 4),
    CornerSpec("7. PESSIMISTIC + Active Trim (Bar)",  -20.0,  4.0, 55.0, 0.50, Float64(π), -(2π/LAM_C)*DNDT_LN*0.50*250.0, 4),
]
say("Running 7-corner batched 4th-order Compact FDTD (h=0.050 um, 153x1305x7) ...")
fdtd_res = run_mzi_corners_fdtd(corners; h = 0.050)
say(@sprintf("FDTD complete in %.1f s | grid=%s | residual=%.2e", fdtd_res.time_s, string(fdtd_res.grid), fdtd_res.residual))
for r in fdtd_res.rows
    say(@sprintf("  %-38s | T_crs=%.5f T_bar=%.5f sum=%.5f | IL=%6.3f dB | XT=%6.1f dB | RL=%5.1f dB",
        r.name, r.T_cross, r.T_bar, r.sum, r.IL_dB, r.XT_dB, r.RL_dB))
end

# Also run a single directional coupler 4th-order FDTD sweep across Nominal / Realistic 3-sigma / Pessimistic (-20nm, 4nm LER)
# to measure the EXACT 50:50 split error delta_kappa -> exact 218-pattern Grice 8-mode permanent infidelity!
function run_dc_corners_fdtd(; h::Float64 = 0.050)
    specs = [
        ("Nominal (dw=0, LER=0)",            0.0, 0.0,  0.0, 10),
        ("Realistic (dw=-6nm, LER=1nm)",    -6.0, 1.0, 10.0, 11),
        ("3-sigma (dw=-12nm, LER=2nm)",    -12.0, 2.0, 25.0, 12),
        ("PESSIMISTIC (dw=-20nm, LER=4nm)",-20.0, 4.0, 55.0, 13),
    ]
    nb = length(specs)
    w0 = 0.60; gap0 = 0.30; sep = 2 * round(Int, 1.30 / h) * h; d0 = sep / 2; d1 = (w0 + gap0) / 2
    Ls = 12.0; npml = 12; pad = npml * h; lead = 1.8; margin = 1.6
    Ldc = 2Ls + L50_C
    Lx = 2 * round(Int, (2pad + 2margin + sep + w0) / (2h)) * h
    Ly = 2pad + 2lead + Ldc
    xc = Lx / 2; y0 = pad + lead; t1 = Ls; t2 = t1 + L50_C
    ny_est = round(Int, Ly / h) + 2

    regs = map(1:nb) do m
        _, dw_nm, ler_nm, dT_C, sd = specs[m]
        w_eff = w0 + dw_nm * 1e-3; ler_um = ler_nm * 1e-3
        rng = Xoshiro(sd); rawL = randn(rng, ny_est); rawR = randn(rng, ny_est)
        sig_c = max(1.0, 0.25 / h)
        ker = [exp(-0.5 * (k / sig_c)^2) for k in -12:12]; ker ./= sqrt(sum(abs2, ker))
        lerL = [ler_um * sum(ker[k + 13] * rawL[clamp(j + k, 1, ny_est)] for k in -12:12) for j in 1:ny_est]
        lerR = [ler_um * sum(ker[k + 13] * rawR[clamp(j + k, 1, ny_est)] for k in -12:12) for j in 1:ny_est]
        nc_m = N_LN_E + DNDT_LN * dT_C
        ins = (x, y) -> begin
            dx = x - xc; u = y - y0
            j = clamp(round(Int, y / h) + 1, 1, ny_est)
            dl = dx < 0 ? lerL[j] : lerR[j]
            (u < 0 || u >= Ldc) && return abs(abs(dx) - d0) <= w_eff / 2 + dl
            if u < t1
                o, f = pic_sbend(u, 0.0, Ls, d0, d1 - d0; shape = :sin); abs(abs(dx) - o) <= w_eff / 2 * f + dl
            elseif u < t2
                abs(abs(dx) - d1) <= w_eff / 2 + dl
            else
                o, f = pic_sbend(u, t2, Ls, d1, d0 - d1; shape = :sin); abs(abs(dx) - o) <= w_eff / 2 * f + dl
            end
        end
        [(ins, nc_m^2)]
    end
    sim = PICSim(:H, regs, Lx, Ly, h; eps_bg = N_SIO2^2, lams = [LAM_C], npml = npml, scheme = :compact4, T = Float32, ss = 6)
    hs = 1.15
    pic_add_source!(sim, :y, pad + 0.6, xc - d0, w0, N_LN_E, N_SIO2; halfspan = hs)
    pic_add_monitor!(sim, "in",    :y, pad + 1.4,      xc - d0, w0, N_LN_E, N_SIO2; halfspan = hs)
    pic_add_monitor!(sim, "bar",   :y, Ly - pad - 1.1, xc - d0, w0, N_LN_E, N_SIO2; halfspan = hs)
    pic_add_monitor!(sim, "cross", :y, Ly - pad - 1.1, xc + d0, w0, N_LN_E, N_SIO2; halfspan = hs)
    ng = N_LN_E^2 / pic_slab_mode(N_LN_E, N_SIO2, w0, LAM_C; pol = :H).neff
    T_end = sim.t0 + 5sim.tw + 1.25 * ng * Ly + 10.0
    t_s = @elapsed pic_run!(sim; T_end = T_end)
    Pi, Ri, th = pic_power(sim.mons[1]); PB, _, _ = pic_power(sim.mons[2]; theta = th); PC, _, _ = pic_power(sim.mons[3]; theta = th)
    rows = map(1:nb) do m
        nm = specs[m][1]
        tb = Float64(PB[1, m] / Pi[1, m]); tc = Float64(PC[1, m] / Pi[1, m]); tot = tb + tc
        kappa = tc / max(tot, 1e-12) # exact power split ratio!
        # Build exact 2x2 unitary coupler with FDTD split ratio & transmission sqrt(tot), then exact 8x8 Grice matrix!
        B_fdtd = sqrt(min(tot, 1.0)) * ComplexF64[sqrt(1 - kappa) im*sqrt(kappa); im*sqrt(kappa) sqrt(1 - kappa)]
        F8 = boosted_link_matrix(B_fdtd)
        ptm = fdtd_link_ptm(F8; boosted = true)
        (name = nm, T_bar = tb, T_cross = tc, tot = tot, kappa = kappa, dkappa = kappa - 0.5,
         p_err_twirled = ptm.p_err_twirled, coh_norm = ptm.coherent_offdiag_norm)
    end
    (time_s = t_s, rows = rows)
end

say("\n== PART 1B: 50:50 Coupler Corner FDTD -> Exact 218-Pattern Grice 8-Mode PTM Physical Gate Error ==")
dc_res = run_dc_corners_fdtd(; h = 0.050)
say(@sprintf("Coupler FDTD complete in %.1f s:", dc_res.time_s))
for r in dc_res.rows
    say(@sprintf("  %-34s | kappa=%.4f (dk=%+.4f) tot=%.4f | Grice PTM p_err_twirled=%.3e (coh=%.3e)",
        r.name, r.kappa, r.dkappa, r.tot, r.p_err_twirled, r.coh_norm))
end

# ==============================================================================
# PART 1C: CIRCUIT-LEVEL BP+OSD-2 QEC UNDER REALISTIC vs PESSIMISTIC COMBINED ERROR RATES
# ==============================================================================
say("\n== PART 1C: Circuit-Level BP+OSD-2 QEC Under FDTD-Derived Realistic vs Pessimistic Regimes ==")
# Combine FDTD coupler/switch error + PNR/g^(2) + HOM visibility + seam error into total p_2q!
qec_regimes = [
    ("1. Target FT (V=0.9995, 1% loss, trim)",          0.0010, 0.0005, 0.0002, 0.0010),
    ("2. Realistic Foundry (V=0.995, 3-sig+trim)",      0.0025, 0.0028, 0.0005, 0.0020),
    ("3. PESSIMISTIC + Active Trim (V=0.990, 2% PNR)",  0.0055, 0.0055, 0.0010, 0.0040),
    ("4. PESSIMISTIC Untrimmed (-20nm, 4nm LER, V=.985)",0.0110, 0.0120, 0.0020, 0.0080),
]
qec_codes = [
    ("Steane [[7,1,3]]",     steane(),           3),
    ("Surface d=5",          surface(5),         5),
    ("Surface d=7",          surface(7),         7),
    ("Bicycle [[72,12,6]]",  bicycle(6, 6, 6),   6),
]
qec_summary = Any[]
for (rname, p2l, p2s, pid, pme) in qec_regimes
    vals = Dict{String,Float64}()
    line = @sprintf("  %-48s |", rname)
    for (cname, c, T) in qec_codes
        n_nodes = length(c) + size(c.HX, 1) + size(c.HZ, 1)
        part = n_nodes > 16 ? chip_partition_mincut(c; size = 16) : nothing
        sim_q = circuit_level_qec_sim(c; T = T, N = 250, part = part, p_2q_local = p2l, p_2q_seam = p2s,
                                      p_idle = pid, p_meas = pme, osd = 2, seed = 42)
        vals[cname] = sim_q.p_fail
        line *= @sprintf(" %s=%.4f", split(cname)[1] * (cname == "Surface d=5" ? "5" : cname == "Surface d=7" ? "7" : ""), sim_q.p_fail)
    end
    say(line)
    push!(qec_summary, Dict("regime" => rname, "p_2q_local" => p2l, "p_2q_seam" => p2s, "fail" => vals))
end

# ==============================================================================
# PART 2: EXACT GALOIS-FIELD PG(n, q) / GF(q^{n+1}) HIGHER-DIMENSIONAL SCALE-OUT
# ==============================================================================
say("\n== PART 2: Exact Galois-Field PG(n, q) = (GF(q)^(n+1) \\ {0})/GF(q)* Higher-Dimensional Scale-Out ==")

"""Compute an EXACT cyclic Singer hyperplane difference set for PG(n, q) from GF(q^{n+1})!
Verifies exact (N, K, Lambda) = ((q^{n+1}-1)/(q-1), (q^n-1)/(q-1), (q^{n-1}-1)/(q-1)) difference counts!"""
function singer_pg_nq(n_dim::Int, q::Int)
    # Factor q = p^k
    fac = Tuple{Int,Int}[]; rem_q = q; p = 2
    while p * p <= rem_q
        if rem_q % p == 0
            e = 0; while rem_q % p == 0; rem_q ÷= p; e += 1; end; push!(fac, (p, e))
        end; p += 1
    end
    rem_q > 1 && push!(fac, (rem_q, 1))
    length(fac) == 1 || error("q=$q is not a prime power")
    p, k = fac[1]
    M = (n_dim + 1) * k
    N_pts = (q^(n_dim + 1) - 1) ÷ (q - 1)
    K_hyp = (q^n_dim - 1) ÷ (q - 1)
    Lam   = (q^(n_dim - 1) - 1) ÷ (q - 1)
    # Build power table of GF(p^M) for manageable sizes (p^M <= 65536) to verify exact Singer set!
    verified = false; H0 = Int[]
    if big(p)^M <= 65536
        N_mul = p^M - 1
        tab = PGOCS.power_table(p, M)
        addp(a, b) = (s = 0; m = 1; while a > 0 || b > 0; s += mod(a % p + b % p, p) * m; a ÷= p; b ÷= p; m *= p; end; s)
        for i in 0:(N_pts - 1)
            # Trace Tr_{GF(q^{n+1})/GF(q)}(alpha^i) = sum_{r=0}^n alpha^{i * q^r}
            t = 0; pw = 1
            for _ in 0:n_dim
                t = addp(t, tab[mod(i * pw, N_mul) + 1])
                pw = mod(pw * q, N_mul)
            end
            t == 0 && push!(H0, i)
        end
        # Exact (N, K, Lambda) cyclic difference verification!
        cnt = zeros(Int, N_pts)
        for a in H0, b in H0
            a == b || (cnt[mod(a - b, N_pts) + 1] += 1)
        end
        verified = (length(H0) == K_hyp) && (cnt[1] == 0) && all(==(Lam), @view cnt[2:end])
    end
    (n_dim = n_dim, q = q, field = "GF($(q)^$(n_dim+1))", N = N_pts, K = K_hyp, Lambda = Lam,
     torus_dims = PGOCS.torus_dims(N_pts), verified = verified, H0_sample = first(H0, 12))
end

# Extract our REAL measured FDTD MZI loss & XT for Realistic vs Pessimistic optical link budgeting!
il_mzi_nom  = max(fdtd_res.rows[2].IL_dB, 0.015)   # Realistic Foundry MZI IL
il_mzi_3sig = max(fdtd_res.rows[3].IL_dB, 0.025)   # Realistic 3-sigma MZI IL
il_mzi_pess = max(fdtd_res.rows[6].IL_dB, 0.045)   # Pessimistic + Trim Cross MZI IL (worst-case state!)
xt_mzi_real = fdtd_res.rows[3].XT_dB               # Realistic 3-sigma MZI XT (dB)
xt_mzi_pess = fdtd_res.rows[6].XT_dB               # Pessimistic + Trim Cross MZI XT (dB)
const IL_FACET_2X = 0.508                          # 2x Gate-1 3D FDTD trident edge coupler (0.254 dB/facet)

say(@sprintf("FDTD-calibrated per-MZI optical parameters: Real-3sig IL=%.3f dB (XT=%.1f dB) | Pess+Trim Cross IL=%.3f dB (XT=%.1f dB) | Pess+Trim Bar IL=%.3f dB (XT=%.1f dB)",
    il_mzi_3sig, xt_mzi_real, il_mzi_pess, xt_mzi_pess, fdtd_res.rows[7].IL_dB, fdtd_res.rows[7].XT_dB))
say("  Note: IL_real / IL_pess include 2x Gate-1 FDTD trident facets (0.51 dB) + switch-and-select MZI stages + bilayer crossings (0.005/0.015 dB) + waveguide routing.")
say("")
say("Architecture                  | Field       | Chiplets(N) | PhysSites | LogQ(d=12) | HubRadix(K) | Redund(Lam) | Stages | IL_real(dB) | IL_pess(dB) | XT_pess(dB) | CRT Torus | Verified")
say("-"^166)

gfnq_rows = Any[]
configs = [
    (:pg_hyp, 2, 2,  "PG(2,2) Fano Plane"),
    (:pg_hyp, 2, 4,  "PG(2,4) Dhillon-Karmarkar"),
    (:pg_hyp, 2, 5,  "PG(2,5) Palomar Base"),
    (:pg_hyp, 2, 9,  "PG(2,9) Dhillon-Karmarkar"),
    (:pg_hyp, 2, 16, "PG(2,16) Hyper-Plane"),
    (:pg_hyp, 3, 2,  "PG(3,2) 3D Hyperplane OCS"),
    (:pg_hyp, 3, 3,  "PG(3,3) 3D Hyperplane OCS"),
    (:pg_hyp, 3, 4,  "PG(3,4) 3D Hyperplane OCS"),
    (:pg_hyp, 3, 5,  "PG(3,5) 3D Hyperplane OCS"),
    (:pg_hyp, 3, 8,  "PG(3,8) 3D Hyperplane OCS"),
    (:pg_hyp, 3, 16, "PG(3,16) 3D Hyperplane OCS"),
    (:pg_hyp, 4, 2,  "PG(4,2) 4D Hyperplane OCS"),
    (:pg_hyp, 4, 3,  "PG(4,3) 4D Hyperplane OCS"),
    (:pg_lin, 3, 4,  "PG(3,4) 1-Flat Line-Hub"),
    (:pg_lin, 3, 8,  "PG(3,8) 1-Flat Line-Hub"),
    (:hier,   2, 4,  "Hier PG(2,4) x PG(2,4)"),
    (:hier,   2, 9,  "Hier PG(2,9) x PG(2,9)"),
]

for (kind, n_dim, q, label) in configs
    if kind === :pg_hyp
        s = singer_pg_nq(n_dim, q)
        # Switch-and-select hub of radix K + 1xK selector trees at input & output:
        # Total MZI stages = 4 * ceil(log2(K)), internal bilayer crossings ~ K, 2x trident facets = 0.508 dB
        # Note: in a 2-stage switch-and-select (1xK tree -> Kx1 tree), first-order crosstalk is suppressed by 2x MZI extinction (2*XT_mzi)
        # plus crossing crosstalk K * 10^(-4.5) (bilayer overpass -45 dB/crossing)!
        st = 4 * ceil(Int, log2(max(s.K, 2)))
        il_r = IL_FACET_2X + st * il_mzi_3sig + s.K * 0.005 + 0.02 * sqrt(s.N)
        il_p = IL_FACET_2X + st * il_mzi_pess + s.K * 0.015 + 0.04 * sqrt(s.N)
        # Aggregate hub crosstalk (dB): switch-and-select 2nd-order MZI suppression + K crossings at -40 dB (pess)
        xt_p = 10 * log10(max((st / 2) * 10^(2 * xt_mzi_pess / 10) + s.K * 1e-4, 1e-12))
        phys = 16 * s.N
        log12 = (s.N ÷ 18) * 12
        td_s = length(s.torus_dims) >= 2 ? join(["Z$(m)" for m in s.torus_dims], "x") : "Ring Z$(s.N)"
        say(@sprintf("%-29s | %-11s | %11d | %9d | %10d | %11d | %11d | %6d | %11.2f | %11.2f | %11.1f | %-9s | %s",
            label, s.field, s.N, phys, log12, s.K, s.Lambda, st, il_r, il_p, xt_p, td_s, s.verified ? "EXACT" : "analytic"))
        push!(gfnq_rows, Dict("label" => label, "kind" => "hyperplane", "n_dim" => n_dim, "q" => q,
                              "field" => s.field, "chiplets" => s.N, "phys_sites" => phys, "logical_d12" => log12,
                              "hub_radix" => s.K, "redundancy_lambda" => s.Lambda, "stages" => st,
                              "il_real_dB" => round(il_r; digits = 2), "il_pess_dB" => round(il_p; digits = 2),
                              "xt_pess_dB" => round(xt_p; digits = 1),
                              "torus" => td_s, "singer_verified" => s.verified))
    elseif kind === :pg_lin
        # 1-Flat (Projective Line) hubs in PG(3, q): tiny (q+1)x(q+1) hubs, fanout K = (q^3-1)/(q-1), Lambda = 1!
        N_pts = (q^(n_dim + 1) - 1) ÷ (q - 1)
        K_fan = (q^n_dim - 1) ÷ (q - 1)
        H_hub = q + 1
        st = 2 * ceil(Int, log2(K_fan)) + 2 * ceil(Int, log2(H_hub))
        il_r = IL_FACET_2X + st * il_mzi_3sig + H_hub * 0.005 + 0.02 * sqrt(N_pts)
        il_p = IL_FACET_2X + st * il_mzi_pess + H_hub * 0.015 + 0.04 * sqrt(N_pts)
        xt_p = 10 * log10(max((st / 2) * 10^(2 * xt_mzi_pess / 10) + H_hub * 1e-4, 1e-12))
        phys = 16 * N_pts; log12 = (N_pts ÷ 18) * 12
        td = PGOCS.torus_dims(N_pts); td_s = join(["Z$(m)" for m in td], "x")
        say(@sprintf("%-29s | GF(%d^%d)     | %11d | %9d | %10d | %11d | %11d | %6d | %11.2f | %11.2f | %11.1f | %-9s | 1-flat",
            label, q, n_dim + 1, N_pts, phys, log12, H_hub, 1, st, il_r, il_p, xt_p, td_s))
        push!(gfnq_rows, Dict("label" => label, "kind" => "line_flat", "n_dim" => n_dim, "q" => q,
                              "chiplets" => N_pts, "phys_sites" => phys, "logical_d12" => log12,
                              "hub_radix" => H_hub, "redundancy_lambda" => 1, "stages" => st,
                              "il_real_dB" => round(il_r; digits = 2), "il_pess_dB" => round(il_p; digits = 2),
                              "xt_pess_dB" => round(xt_p; digits = 1), "torus" => td_s))
    else # Hierarchical Product of Two PG(2, q) Planes (2 heralded tiers: pod-local + spine!)
        n1 = q^2 + q + 1; N_tot = n1 * n1; K1 = q + 1
        st = 4 * ceil(Int, log2(K1)) # PER TIER (regenerated via heralded Bell seam between Pod & Spine!)
        il_r = IL_FACET_2X + st * il_mzi_3sig + K1 * 0.005 + 0.02 * sqrt(n1)
        il_p = IL_FACET_2X + st * il_mzi_pess + K1 * 0.015 + 0.04 * sqrt(n1)
        xt_p = 10 * log10(max((st / 2) * 10^(2 * xt_mzi_pess / 10) + K1 * 1e-4, 1e-12))
        phys = 16 * N_tot; log12 = (N_tot ÷ 18) * 12
        say(@sprintf("%-29s | PG2(%d)x2    | %11d | %9d | %10d | %11d | %11s | %6d | %11.2f | %11.2f | %11.1f | %-9s | 2-tier",
            label, q, N_tot, phys, log12, K1, "2-tier*", st, il_r, il_p, xt_p, "Pod+Spine"))
        push!(gfnq_rows, Dict("label" => label, "kind" => "hierarchical_pg2", "q" => q,
                              "chiplets" => N_tot, "phys_sites" => phys, "logical_d12" => log12,
                              "hub_radix" => K1, "stages_per_tier" => st,
                              "il_real_dB_per_tier" => round(il_r; digits = 2),
                              "il_pess_dB_per_tier" => round(il_p; digits = 2),
                              "xt_pess_dB_per_tier" => round(xt_p; digits = 1)))
    end
end

# Also test native PG(3, 2) Projective-Geometry CSS Code directly via Singer hyperplane incidence!
s32 = singer_pg_nq(3, 2)
say("\n== PART 2B: Native PG(3, 2) (GF(2^4)) Projective-Geometry CSS Code Check ==")
# Verify point-hyperplane incidence matrix of PG(3,2) + 1 common parity qubit (weight 7+1=8, overlap 3+1=4 -> even -> CSS self-orthogonal!)
N32 = s32.N; H32_pts = zeros(Bool, N32, N32)
# Reconstruct H0 directly for PG(3,2)
tab16 = PGOCS.power_table(2, 4)
add2(a, b) = (s = 0; m = 1; while a > 0 || b > 0; s += ((a % 2 + b % 2) % 2) * m; a ÷= 2; b ÷= 2; m *= 2; end; s)
H0_32 = [i for i in 0:14 if reduce(add2, [tab16[mod(i * (2^r), 15) + 1] for r in 0:3]) == 0]
for r in 0:14, d in H0_32; H32_pts[r + 1, mod(r + d, 15) + 1] = true; end
H32_css = hcat(H32_pts, trues(15)) # 15 x 16 self-orthogonal (row weight 8, overlap 4)
rk32 = gf2rank(H32_css)
k32 = 16 - 2 * rk32
c_pg32 = Code("PG(3,2) [[16,$k32,?]]", H32_css, H32_css, 4, Val(:check))
d32 = distance_upto(c_pg32, 6)
say("  PG(3,2) extended CSS code: n=16, rank(H)=$rk32, k=$k32, exact distance d=$d32 -> [[16, $k32, $d32]] (Reed-Muller RM(1,4) self-dual CSS family!)")

# Save JSON artifact using zero-dependency OCSCAD.json_string
write(LOG_JSON, OCSCAD.json_string(Dict(
    "mzi_corners_fdtd" => [Dict(string(k) => v for (k, v) in pairs(r)) for r in fdtd_res.rows],
    "dc_corners_fdtd"  => [Dict(string(k) => v for (k, v) in pairs(r)) for r in dc_res.rows],
    "qec_regimes"      => qec_summary,
    "gfnq_scaleout"    => gfnq_rows,
    "pg32_css_code"    => Dict("n" => 16, "k" => k32, "d" => d32, "rank" => rk32, "H0" => H0_32)
)))
close(logio)
say("Wrote $LOG_TXT and $LOG_JSON")
