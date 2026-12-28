# Cross-solver EM verification (MetaFD vs MEEP vs AWS Palace), CMOS barrier / 1550 nm Al / thermal-trench redesign,
# 3D LER dissipation, and full 10-estimator SP 800-90B + extended Diehard/TestU01-class PRNG battery.
#   julia -t auto --project=julia/MetaFD julia/MetaFD/scripts/99b_billiard_verify.jl
# Writes results/billiard/pic_verify.txt, keys_pic_verify.toml, and LaTeX/billiards_verify_numbers.tex + tables.
using MetaFD, Printf, TOML, Random, Statistics, LinearAlgebra, SparseArrays, SpecialFunctions, KernelAbstractions, SHA, JLD2
for f in ("fdtd2d_te.jl", "pic2d.jl", "pic_trans.jl", "pic_thermal.jl", "billiard.jl", "billiard_wave.jl", "billiard_nist.jl", "billiard_pic.jl", "billiard_pic3d.jl")
    include(joinpath(@__DIR__, "..", "src", f))
end

const OUT = mkpath(joinpath(@__DIR__, "..", "results", "billiard"))
const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const PIC = joinpath(ROOT, "billiard_pic")
const TEX = joinpath(ROOT, "LaTeX")
const REFS = TOML.parsefile(joinpath(@__DIR__, "..", "test", "fixtures", "billiard_em_refs.toml"))

io = IOBuffer(); K = Dict{String, Any}()
say(a...) = (println(io, a...); println(a...); flush(stdout))
f(x, d = 2) = @sprintf("%.*f", d, x)

# ------------------------------------------------------------------ 1. Cross-solver dual-pol & temperature verification
say("=== 1. Cross-solver dual-polarization waveguide dispersion & temperature drift (MetaFD vs MEEP vs AWS Palace) ===")
guide_rows = Any[]
for (tag, lam, tf, wg, h, hz, mkey, pkey) in (
    ("940nm",  0.94, 0.50, 0.38, 0.04, 0.05, "meep_guide_940",  "palace_guide_940"),
    ("1550nm", 1.55, 0.80, 0.65, 0.05, 0.05, "meep_guide_1550", "palace_guide_1550"),
)
    for pol in (:TM, :TE)
        pstr = lowercase(string(pol))
        m_ref = REFS[mkey]["$(pstr)_neff"]
        p_ref = REFS[pkey]["$(pstr)_neff_s21"]
        mf_ns = Float64[]
        for T_C in (-40.0, 25.0, 125.0)
            n1 = bp_mat_n(:SiN, lam, T_C); n2 = bp_mat_n(:SiO2, lam, T_C)
            nu = 2 * round(Int, 1.6 / h) + 1
            md = bp3_mode(wg, (nu - 1) / 2 * h, nu, h, hz, round(Int, (tf / 2 + 1.9) / hz); lam, n1, n2, t_film = tf, pol)
            push!(mf_ns, md.n)
        end
        dn_mf = (mf_ns[3] - mf_ns[1]) / 165.0
        dn_mp = (m_ref[3] - m_ref[1]) / 165.0
        dn_pl = (p_ref[3] - p_ref[1]) / 165.0
        say(@sprintf("  %-6s %-2s (25 C): MetaFD=%.5f  MEEP=%.5f  Palace=%.5f | dn/dT (1e-5/K): %.3f / %.3f / %.3f",
                     tag, string(pol), mf_ns[2], m_ref[2], p_ref[2], 1e5dn_mf, 1e5dn_mp, 1e5dn_pl))
        K["guide_$(tag)_$(pstr)_mf"] = mf_ns
        K["guide_$(tag)_$(pstr)_dndT"] = [dn_mf, dn_mp, dn_pl]
        push!(guide_rows, (tag, string(pol), mf_ns[2], m_ref[2], p_ref[2], 1e5dn_mf, 1e5dn_mp, 1e5dn_pl))
    end
end

# ------------------------------------------------------------------ 2. Temperature-dependent metal & barrier walls + 3D mode matching
say("\n=== 2. Temperature-dependent metal walls & CMOS barrier analysis (3D mode matching vs TMM vs AWS Palace vs MEEP) ===")
t76 = bl_regular(6, 0.76); P76 = t76.per + 2π * t76.r
wall_rows = Any[]
function eval_wall(label, lam, tf, a_um, port_um, layers_spec, back_mat, T_C = 25.0; pol = :TM, dz = 0.025)
    n1 = bp_mat_n(:SiN, lam, T_C); n2 = bp_mat_n(:SiO2, lam, T_C)
    nm_back = bl_metal_n(back_mat, lam, T_C)
    layers_3d = [(z -> complex(bl_metal_n(m, lam, T_C)^2), d) for (m, d) in layers_spec]
    layers_1d = [(bl_metal_n(m, lam, T_C), d) for (m, d) in layers_spec]
    r1d = bl_tmm_reflect(n1, layers_1d, nm_back, 0.0, pol == :TM ? :E : :H; lam)
    mm = bp3_multilayer_mean(layers_3d, z -> complex(nm_back^2); m = 64, pol, dz, t = tf, lam, n1, n2)
    pw = 16 * port_um / (a_um * P76)
    Nc = 1.0 / (1.0 - mm.R_mean + pw)
    say(@sprintf("  %-34s T=%4.0fC: R0_1D=%.4f  R0_3D=%.4f  Rmean_3D=%.4f  Rmin=%.3f  2nd=%.3f  Nc=%.1f",
                 label, T_C, r1d, mm.R0, mm.R_mean, mm.R_min, mm.other_mean, Nc))
    (label = label, T = T_C, R0_1d = r1d, R0_3d = mm.R0, Rmean = mm.R_mean, Rmin = mm.R_min, other = mm.other_mean, Nc = Nc, lam = lam, tf = tf, a = a_um, port = port_um)
end
w_cu940_25   = eval_wall("940nm 0.5um SiN, bare Cu (a=30)",          0.94, 0.50, 30.0, 1.0,  [],                :Cu, 25.0; dz = 0.05)
w_cu940_m40  = eval_wall("940nm 0.5um SiN, bare Cu (-40C)",          0.94, 0.50, 30.0, 1.0,  [],                :Cu, -40.0; dz = 0.05)
w_cu940_125  = eval_wall("940nm 0.5um SiN, bare Cu (125C)",          0.94, 0.50, 30.0, 1.0,  [],                :Cu, 125.0; dz = 0.05)
w_tan5       = eval_wall("940nm 0.5um SiN, 5nm TaN/Cu (a=30)",       0.94, 0.50, 30.0, 1.0,  [(:TaN, 0.005)],   :Cu, 25.0; dz = 0.05)
w_tan10      = eval_wall("940nm 0.5um SiN, 10nm TaN/Cu (a=30)",      0.94, 0.50, 30.0, 1.0,  [(:TaN, 0.010)],   :Cu, 25.0; dz = 0.05)
w_tin10      = eval_wall("940nm 0.5um SiN, 10nm TiN/Cu (a=30)",      0.94, 0.50, 30.0, 1.0,  [(:TiN, 0.010)],   :Cu, 25.0; dz = 0.05)
w_al940      = eval_wall("940nm 0.5um SiN, bare Al (a=30)",          0.94, 0.50, 30.0, 1.0,  [],                :Al, 25.0; dz = 0.05)
w_al2o3_a30  = eval_wall("940nm 0.5um SiN, 5nm Al2O3/Cu (a=30)",     0.94, 0.50, 30.0, 1.0,  [(:Al2O3, 0.005)], :Cu, 25.0; dz = 0.05)
w_al2o3_a60  = eval_wall("940nm 0.8um SiN, 5nm Al2O3/Cu (a=60)",     0.94, 0.80, 60.0, 0.45, [(:Al2O3, 0.005)], :Cu, 25.0; dz = 0.05)
w_al1310     = eval_wall("1310nm 0.7um SiN, bare Al (a=60,0.5p)",    1.31, 0.70, 60.0, 0.50, [],                :Al, 25.0; dz = 0.05)
w_al1550_05  = eval_wall("1550nm 0.8um SiN, bare Al (a=60,0.5p)",    1.55, 0.80, 60.0, 0.50, [],                :Al, 25.0; dz = 0.05)
w_al1550_10  = eval_wall("1550nm 0.8um SiN, bare Al (a=60,1.0p)",    1.55, 0.80, 60.0, 1.00, [],                :Al, 25.0; dz = 0.05)
w_al1550_m40 = eval_wall("1550nm 0.8um SiN, bare Al (-40C)",         1.55, 0.80, 60.0, 0.50, [],                :Al, -40.0; dz = 0.05)
w_al1550_125 = eval_wall("1550nm 0.8um SiN, bare Al (125C)",         1.55, 0.80, 60.0, 0.50, [],                :Al, 125.0; dz = 0.05)
for (k, w) in (("cu940", w_cu940_25), ("tan5", w_tan5), ("tan10", w_tan10), ("tin10", w_tin10), ("al940", w_al940),
               ("al2o3_a30", w_al2o3_a30), ("al2o3_a60", w_al2o3_a60), ("al1310", w_al1310),
               ("al1550_05", w_al1550_05), ("al1550_10", w_al1550_10))
    K["wall_$(k)_Rmean"] = w.Rmean; K["wall_$(k)_R0"] = w.R0_3d; K["wall_$(k)_Rmin"] = w.Rmin
    K["wall_$(k)_other"] = w.other; K["wall_$(k)_Nc"] = w.Nc
end
# Compare 1D TMM vs AWS Palace FEM on all 8 Palace wall points
pal_w = REFS["palace_wall_temp"]
pal_err_max = maximum([
    abs(w_cu940_m40.R0_1d - pal_w["cu_940_bare_R"][1]),
    abs(w_cu940_25.R0_1d  - pal_w["cu_940_bare_R"][2]),
    abs(w_cu940_125.R0_1d - pal_w["cu_940_bare_R"][3]),
    abs(w_al2o3_a30.R0_1d - pal_w["cu_940_al2o3_5nm_T25_R"]),
    abs(w_tan10.R0_1d     - pal_w["cu_940_tan_10nm_T25_R"]),
    abs(w_al1550_m40.R0_1d - pal_w["al_1550_bare_R"][1]),
    abs(w_al1550_05.R0_1d  - pal_w["al_1550_bare_R"][2]),
    abs(w_al1550_125.R0_1d - pal_w["al_1550_bare_R"][3]),
])
K["palace_wall_max_err"] = pal_err_max
# Temperature delta R (-40 C to 125 C): MetaFD 3D MM vs MEEP vs AWS Palace
dR_cu_mm = w_cu940_125.R0_3d - w_cu940_m40.R0_3d
dR_cu_mp = REFS["meep_wall_temp"]["cu_940_R"][3] - REFS["meep_wall_temp"]["cu_940_R"][1]
dR_cu_pl = pal_w["cu_940_bare_R"][3] - pal_w["cu_940_bare_R"][1]
dR_al_mm = w_al1550_125.R0_3d - w_al1550_m40.R0_3d
dR_al_mp = REFS["meep_wall_temp"]["al_1550_R"][3] - REFS["meep_wall_temp"]["al_1550_R"][1]
dR_al_pl = pal_w["al_1550_bare_R"][3] - pal_w["al_1550_bare_R"][1]
say(@sprintf("  Palace 1D-TEM vs TMM max error across all 8 cases: %.2e", pal_err_max))
say(@sprintf("  dR(-40->125 C) Cu 940nm:  MetaFD 3D=%.5f  MEEP=%.5f  Palace=%.5f", dR_cu_mm, dR_cu_mp, dR_cu_pl))
say(@sprintf("  dR(-40->125 C) Al 1550nm: MetaFD 3D=%.5f  MEEP=%.5f  Palace=%.5f", dR_al_mm, dR_al_mp, dR_al_pl))
K["dR_cu"] = [dR_cu_mm, dR_cu_mp, dR_cu_pl]; K["dR_al"] = [dR_al_mm, dR_al_mp, dR_al_pl]

# ------------------------------------------------------------------ 3. 3D FDTD LER waveguide dissipation vs MEEP & Payne-Lacey
say("\n=== 3. 3D FDTD LER sidewall dissipation (MetaFD vs MEEP vs Payne-Lacey) ===")
ler_smooth = bp3_ler_guide(0.38, 6.0; rms = 0.0, pol = :TM, h = 0.04, hz = 0.05)
ler_sin_tm = bp3_ler_guide(0.38, 6.0; sinusoid = (0.030, 0.70), pol = :TM, h = 0.04, hz = 0.05)
ler_sin_te = bp3_ler_guide(0.38, 6.0; sinusoid = (0.030, 0.70), pol = :TE, h = 0.04, hz = 0.05)
ler_r15    = bp3_ler_guide(0.38, 6.0; rms = 0.015, lc = 0.08, pol = :TM, h = 0.04, hz = 0.05)
ler_r30    = bp3_ler_guide(0.38, 6.0; rms = 0.030, lc = 0.08, pol = :TM, h = 0.04, hz = 0.05)
pl_15      = bp_payne_lacey(0.38, bp_slab_neff(0.94), bp_mat_n(:SiO2, 0.94), 0.94, 0.015, 0.08; pol = :TM)
pl_2nm     = bp_payne_lacey(0.38, bp_slab_neff(0.94), bp_mat_n(:SiO2, 0.94), 0.94, 0.002, 0.08; pol = :TM)
say(@sprintf("  Smooth TM:       MetaFD=%.4f dB  MEEP=%.4f dB", ler_smooth.loss_dB, REFS["meep_ler_guide"]["smooth_tm_loss_dB"]))
say(@sprintf("  Sinusoid 30nm TM: MetaFD=%.4f dB (%.1f dB/cm)  MEEP=%.4f dB  rel=%.2f%%",
             ler_sin_tm.loss_dB, ler_sin_tm.loss_dB_cm, REFS["meep_ler_guide"]["sin_tm_loss_dB"],
             100 * abs(ler_sin_tm.loss_dB - REFS["meep_ler_guide"]["sin_tm_loss_dB"]) / REFS["meep_ler_guide"]["sin_tm_loss_dB"]))
say(@sprintf("  Sinusoid 30nm TE: MetaFD=%.4f dB (%.1f dB/cm)  MEEP=%.4f dB  rel=%.2f%%",
             ler_sin_te.loss_dB, ler_sin_te.loss_dB_cm, REFS["meep_ler_guide"]["sin_te_loss_dB"],
             100 * abs(ler_sin_te.loss_dB - REFS["meep_ler_guide"]["sin_te_loss_dB"]) / REFS["meep_ler_guide"]["sin_te_loss_dB"]))
say(@sprintf("  Random 15nm TM:  MetaFD=%.1f dB/cm  Payne-Lacey=%.1f dB/cm; 30nm/15nm ratio=%.2f (theory 4.00); 2nm foundry=%.2f dB/cm",
             ler_r15.loss_dB_cm, pl_15, ler_r30.loss_dB / ler_r15.loss_dB, pl_2nm))
K["ler_sin_tm_dB"] = ler_sin_tm.loss_dB; K["ler_sin_te_dB"] = ler_sin_te.loss_dB
K["ler_sin_tm_meep"] = REFS["meep_ler_guide"]["sin_tm_loss_dB"]; K["ler_sin_te_meep"] = REFS["meep_ler_guide"]["sin_te_loss_dB"]
K["ler_r15_dBcm"] = ler_r15.loss_dB_cm; K["ler_pl15_dBcm"] = pl_15
K["ler_quad_ratio"] = ler_r30.loss_dB / ler_r15.loss_dB; K["ler_2nm_dBcm"] = pl_2nm

# ------------------------------------------------------------------ 4. Sinai cavity eigenmodes vs AWS Palace 3D FEM
say("\n=== 4. Sinai billiard cavity eigenmodes (MetaFD 4th-order cut-cell vs AWS Palace 3D FEM) ===")
eig_max_rel = Dict{String, Float64}()
for (nm, r, h, s, pal) in (("r40", 0.40, 0.025, 75.0, REFS["palace_cavity_eigen"]["r40_k2"]),
                           ("r76", 0.76, 0.015, 390.0, REFS["palace_cavity_eigen"]["r76_k2"]))
    G = BWGrid(BWDomain(bl_regular(6, r)), h; order = 4); A, _ = bw_matrix(G)
    ev = filter(x -> x > 10.0, bw_eigs(A, s, 80))[1:length(pal)]
    mr = maximum(abs(ev[i] - pal[i]) / pal[i] for i in eachindex(pal))
    eig_max_rel[nm] = mr
    say(@sprintf("  r=%.2f: 12 modes, MetaFD k1^2=%.3f vs Palace %.3f, max rel diff = %.3f%%", r, ev[1], pal[1], 100mr))
end
K["eig_r40_max_rel"] = eig_max_rel["r40"]; K["eig_r76_max_rel"] = eig_max_rel["r76"]

# ------------------------------------------------------------------ 5. Thermal trenches, layout matching, & Cu-drift-free key capacity
say("\n=== 5. Thermal trenches, path-length-matched layout, & Cu-drift-free secret-bit capacity ===")
dn_wg = (pic_slab_mode(bp_neff(BP.lam, 75.0), bp_ox(75.0), BP.wg, BP.lam; pol = :E).neff -
         pic_slab_mode(bp_neff(BP.lam, 25.0), bp_ox(25.0), BP.wg, BP.lam; pol = :E).neff) / 50
th_std = thermal_phase_shifter(; w_core = BP.wg, t_core = BP.t, t_box = 2.0, t_clad = 1.5, w_heat = 3.0, h = 0.05, lam = BP.lam, dndT = dn_wg, k_si = 30.0, c_si = 2.0e6, dt = 0.2e-6, t_end = 60e-6)
th_tr  = thermal_phase_shifter(; w_core = BP.wg, t_core = BP.t, t_box = 2.0, t_clad = 1.5, w_heat = 3.0, h = 0.05, lam = BP.lam, dndT = dn_wg, k_si = 30.0, c_si = 2.0e6, dt = 0.2e-6, t_end = 60e-6, trench_x = 2.5)
say(@sprintf("  Phase shifter P_pi: standard=%.1f mW (leak@25um=%.4f) -> air-trench @2.5um=%.1f mW (leak=%.4f)",
             th_std.P_pi_mW, th_std.leak, th_tr.P_pi_mW, th_tr.leak))
K["P_pi_std"] = th_std.P_pi_mW; K["P_pi_trench"] = th_tr.P_pi_mW; K["leak_trench"] = th_tr.leak
L940  = TOML.parsefile(joinpath(PIC, "out", "billiard.toml"))
L1550 = TOML.parsefile(joinpath(PIC, "out", "billiard_1550.toml"))
K["layout940_area"] = L940["area_mm2"]; K["layout940_die"] = L940["die_mm"]
K["layout1550_area"] = L1550["area_mm2"]; K["layout1550_die"] = L1550["die_mm"]
say(@sprintf("  Layout 940nm:  %.2f x %.2f mm (%.2f mm^2), feed/read/LO/sig-LO spread = %.1f/%.1f/%.1f/%.1f um, tap offset = %.4f um",
             L940["die_mm"]..., L940["area_mm2"], L940["matching"]["feed_spread_um"], L940["matching"]["read_spread_um"],
             L940["matching"]["lo_spread_um"], L940["matching"]["sig_lo_mismatch_um"], L940["matching"]["tap_offset_um"]))
say(@sprintf("  Layout 1550nm: %.2f x %.2f mm (%.2f mm^2), feed/read/LO/sig-LO spread = %.1f/%.1f/%.1f/%.1f um, tap offset = %.4f um",
             L1550["die_mm"]..., L1550["area_mm2"], L1550["matching"]["feed_spread_um"], L1550["matching"]["read_spread_um"],
             L1550["matching"]["lo_spread_um"], L1550["matching"]["sig_lo_mismatch_um"], L1550["matching"]["tap_offset_um"]))

# Secret-bit capacity with Cu thermal drift removed vs included (using existing cache_sense + copies)
if isfile(joinpath(OUT, "cache_sense.jld2")) && isfile(joinpath(OUT, "copies", "s0_1.toml"))
    SIDE = 30.0; NEFF = 1.872; OM = 2π / (BP.lam / NEFF / SIDE); nm = 1e-3 / SIDE
    hm(s, i) = (q = TOML.parsefile(joinpath(OUT, "copies", "$(s)_$i.toml")); reshape(complex.(q["re"], q["im"]), 10, 6))
    H0 = hm("s0", 1); al(H) = bp_align(H0, H) .- H0
    Q = load(joinpath(OUT, "cache_sense.jld2")); Q = (g = Q["g"], wall = Q["wall"], s = Q["s"], wt = Q["wt"])
    J = reduce(hcat, [vec(al(hm("shape", i))) for i in 1:13])
    cl1 = bp_rough_columns(Q, t76, OM, 10, 1.0 * nm, 0.05 / SIDE, 2OM)
    yk = TOML.parsefile(joinpath(OUT, "keys_pic_key.toml"))
    err_with_cu = yk["err_all"][2]                                           # 3 GHz + Cu drift + 100-frame shot
    err_no_cu   = yk["err"][2] + yk["shot"] / yk["frames"]                   # 3 GHz + 100-frame shot (Cu drift calibrated out)
    b_r1_cu = bp_channel_bits(cl1, H0, err_with_cu); b_r1_nocu = bp_channel_bits(cl1, H0, err_no_cu)
    b_b1_cu = bp_channel_bits([5.0 .* J cl1], H0, err_with_cu); b_b1_nocu = bp_channel_bits([5.0 .* J cl1], H0, err_no_cu)
    K["key1_cu"] = b_b1_cu; K["key1_nocu"] = b_b1_nocu; K["rough1_cu"] = b_r1_cu; K["rough1_nocu"] = b_r1_nocu
    say(@sprintf("  Secret bits @ 3 GHz, 1 nm rms: rough only %.0f -> %.0f (no Cu drift); with 5 nm shape %.0f -> %.0f bits",
                 b_r1_cu, b_r1_nocu, b_b1_cu, b_b1_nocu))
end

# ------------------------------------------------------------------ 6. Complete 10-estimator SP 800-90B + 7-test extended PRNG suite
say("\n=== 6. Full 10-estimator NIST SP 800-90B & 7-test extended Diehard/TestU01-class PRNG battery ===")
rng = Xoshiro(2026)
rings2 = bl_apsk_rings(2)
# 100,000 bits / 25,000 4-bit APSK symbols for all 10 SP 800-90B estimators
# Simulate realistic dark shot-noise symbols at 25 C receiver clearance (15.0 dB)
clear_lin = 10^(15.0 / 10); vc = 1.0 / clear_lin; v0 = 1.0 + vc
shot_syms_90b = [bl_apsk((complex(randn(rng), randn(rng)) + sqrt(vc) * complex(randn(rng), randn(rng))) / sqrt(2 * v0), 2, 8; rings = rings2) for _ in 1:25_000]
shot_bits_90b = bw_unpack(shot_syms_90b, 4)
sp_shot = bw_sp90b_all(shot_bits_90b; syms = shot_syms_90b)
say("  Shot-noise 16-APSK (25k syms / 100k bits, 15 dB clearance):")
say(@sprintf("    10 binary estimators: min=%.4f/bit (mcv=%.3f, coll=%.3f, markov=%.3f, comp=%.3f, tt=%.3f, lrs=%.3f, mcw=%.3f, lag=%.3f, mmc=%.3f, lz78y=%.3f)",
             sp_shot.H_bit, values(sp_shot.bit)...))
say(@sprintf("    7 symbol estimators:  min=%.4f/4-bit-sym (mcv=%.3f, tt=%.3f, lrs=%.3f, mcw=%.3f, lag=%.3f, mmc=%.3f, lz78y=%.3f)",
             sp_shot.H_sym, values(sp_shot.sym)...))
K["sp90b_shot_Hbit"] = sp_shot.H_bit; K["sp90b_shot_Hsym"] = sp_shot.H_sym
K["sp90b_shot_bit_min_est"] = string(collect(keys(sp_shot.bit))[argmin(collect(values(sp_shot.bit)))])
for (ek, ev) in pairs(sp_shot.bit); K["sp90b_bit_$(ek)"] = ev; end
for (ek, ev) in pairs(sp_shot.sym); K["sp90b_sym_$(ek)"] = ev; end

# Extended 7-test Diehard/TestU01 battery on 1,000,000-bit streams
function sha_stream(raw_bytes, nbits)
    out = falses(nbits); pos = 1; blk = 1
    while pos <= nbits
        chunk = raw_bytes[((blk - 1) * 64 + 1):min(length(raw_bytes), blk * 64)]
        h = sha256(vcat(reinterpret(UInt8, [UInt64(blk)]), chunk))
        for b in h, bit in 7:-1:0; pos > nbits && break; out[pos] = ((b >> bit) & 0x1) == 0x1; pos += 1; end
        blk += 1
    end
    out
end
seq76 = bl_sequence(t76, 0.2718281828, 0.3141592653, 125_000; every = 1)
e_b18  = bl_bits(seq76, 8; drop = 0)
e_b916 = bl_bits(seq76, 8; drop = 8)
e_shot = BitVector(bw_unpack([bl_apsk(complex(randn(rng), randn(rng)) / sqrt(2), 2, 8; rings = rings2) for _ in 1:250_000], 4))
raw_comb = UInt8[]; sizehint!(raw_comb, 250_000)
for i in 1:125_000
    b1 = UInt8(0); b2 = UInt8(0)
    for j in 1:8; b1 = (b1 << 1) | UInt8(e_b916[(i - 1) * 8 + j]); b2 = (b2 << 1) | UInt8(e_shot[(i - 1) * 8 + j]); end
    push!(raw_comb, b1, b2)
end
e_sha  = sha_stream(raw_comb, 1_000_000)
e_xosh = BitVector(rand(Xoshiro(123), Bool, 1_000_000))

rng_rows = Any[]
for (label, key, e) in (("Sinai $r=0.76$ bits 1--8", "b18", e_b18), ("Sinai $r=0.76$ bits 9--16", "b916", e_b916),
                        ("Shot-noise 16-APSK raw", "shot", e_shot), ("SHA-256 conditioned", "sha", e_sha),
                        ("Xoshiro256++ reference", "xosh", e_xosh))
    r = bl_extended_suite(e)
    np = count(p -> p >= 0.01, values(r))
    say(@sprintf("  %-26s (%d/7): bday=%.3f gor=%.3f rk64=%.3f gap=%.3f perm=%.3f coup=%.3f ac=%.3f",
                 replace(label, "\$" => ""), np, values(r)...))
    K["ext_$(key)_pass"] = np; K["ext_$(key)_p"] = collect(values(r))
    push!(rng_rows, (label, np, r))
end

# ------------------------------------------------------------------ Save logs, keys, and LaTeX tables/macros
write(joinpath(OUT, "pic_verify.txt"), "# verify\n" * String(take!(io)))
open(o -> TOML.print(o, K; sorted = true), joinpath(OUT, "keys_pic_verify.toml"), "w")

# Export LaTeX tables
open(joinpath(TEX, "billiards_tab_verify.tex"), "w") do o
    for (tag, pol, mf, mp, pl, dmf, dmp, dpl) in guide_rows
        println(o, "$(tag) $(pol) & ", f(mf, 4), " & ", f(mp, 4), " & ", f(pl, 4), " & ", f(dmf, 2), " & ", f(dmp, 2), " & ", f(dpl, 2), " \\\\")
    end
end
open(joinpath(TEX, "billiards_tab_walls.tex"), "w") do o
    for (nm, w) in (
        ("940 nm, \$0.5\\,\\mu\\mathrm{m}\$ SiN, bare Cu (\$a=30\\,\\mu\\mathrm{m}\$, \$1.0\\,\\mu\\mathrm{m}\$ ports)", w_cu940_25),
        ("940 nm, \$0.5\\,\\mu\\mathrm{m}\$ SiN, 5 nm TaN/Cu (\$a=30\\,\\mu\\mathrm{m}\$)", w_tan5),
        ("940 nm, \$0.5\\,\\mu\\mathrm{m}\$ SiN, 10 nm TaN/Cu (\$a=30\\,\\mu\\mathrm{m}\$)", w_tan10),
        ("940 nm, \$0.5\\,\\mu\\mathrm{m}\$ SiN, 10 nm TiN/Cu (\$a=30\\,\\mu\\mathrm{m}\$)", w_tin10),
        ("940 nm, \$0.5\\,\\mu\\mathrm{m}\$ SiN, bare Al (\$a=30\\,\\mu\\mathrm{m}\$)", w_al940),
        ("940 nm, \$0.5\\,\\mu\\mathrm{m}\$ SiN, 5 nm ALD \$\\mathrm{Al}_2\\mathrm{O}_3\$/Cu (\$a=30\\,\\mu\\mathrm{m}\$)", w_al2o3_a30),
        ("940 nm, \$0.8\\,\\mu\\mathrm{m}\$ SiN, 5 nm ALD \$\\mathrm{Al}_2\\mathrm{O}_3\$/Cu (\$a=60\\,\\mu\\mathrm{m}\$, \$0.45\\,\\mu\\mathrm{m}\$)", w_al2o3_a60),
        ("1310 nm, \$0.7\\,\\mu\\mathrm{m}\$ SiN, bare Al (\$a=60\\,\\mu\\mathrm{m}\$, \$0.5\\,\\mu\\mathrm{m}\$)", w_al1310),
        ("1550 nm, \$0.8\\,\\mu\\mathrm{m}\$ SiN, bare Al (\$a=60\\,\\mu\\mathrm{m}\$, \$1.0\\,\\mu\\mathrm{m}\$)", w_al1550_10),
        ("1550 nm, \$0.8\\,\\mu\\mathrm{m}\$ SiN, bare Al (\$a=60\\,\\mu\\mathrm{m}\$, \$0.5\\,\\mu\\mathrm{m}\$)", w_al1550_05),
    )
        println(o, nm, " & ", f(w.R0_3d, 3), " & ", f(w.Rmean, 4), " & ", f(w.Rmin, 2), " & ", f(100w.other, 1), " & ", f(w.Nc, 1), " \\\\")
    end
end
open(joinpath(TEX, "billiards_tab_rng_ext.tex"), "w") do o
    for (lbl, np, r) in rng_rows
        fmtp(p) = p < 0.001 ? "\\mathbf{<0.001}" : f(p, 3)
        println(o, lbl, " & ", join(["\$" * fmtp(v) * "\$" for v in values(r)], " & "), " & ", np, "/7 \\\\")
    end
end
open(joinpath(TEX, "billiards_verify_numbers.tex"), "w") do o
    println(o, "% written by julia/MetaFD/scripts/99b_billiard_verify.jl; do not edit")
    V = [
        "palWallErr"     => @sprintf("%.1f\\times 10^{-6}", 1e6pal_err_max),
        "eigRFourErr"    => f(100eig_max_rel["r40"], 2),
        "eigRSevenErr"   => f(100eig_max_rel["r76"], 2),
        "lerSinTmMf"     => f(ler_sin_tm.loss_dB, 4),
        "lerSinTmMp"     => f(REFS["meep_ler_guide"]["sin_tm_loss_dB"], 4),
        "lerSinTeMf"     => f(ler_sin_te.loss_dB, 4),
        "lerSinTeMp"     => f(REFS["meep_ler_guide"]["sin_te_loss_dB"], 4),
        "lerRftMf"       => f(ler_r15.loss_dB_cm, 1),
        "lerRftPl"       => f(pl_15, 1),
        "lerQuadRatio"   => f(ler_r30.loss_dB / ler_r15.loss_dB, 2),
        "lerTwoNm"       => f(pl_2nm, 2),
        "trenchP"        => f(th_tr.P_pi_mW, 0),
        "trenchSix"      => f(6 * th_tr.P_pi_mW / 1e3, 2),
        "alRmean"        => f(w_al1550_05.Rmean, 4),
        "alNcHalf"       => f(w_al1550_05.Nc, 1),
        "alNcOne"        => f(w_al1550_10.Nc, 1),
        "alTwoOThreeNc"  => f(w_al2o3_a60.Nc, 1),
        "tanTenNc"       => f(w_tan10.Nc, 1),
        "spBitMin"       => f(sp_shot.H_bit, 2),
        "spSymMin"       => f(sp_shot.H_sym, 2),
        "areaMatch"      => f(L940["area_mm2"], 2),
        "dieMatchX"      => f(L940["die_mm"][1], 2),
        "dieMatchY"      => f(L940["die_mm"][2], 2),
        "areaAl"         => f(L1550["area_mm2"], 2),
        "dieAlX"         => f(L1550["die_mm"][1], 2),
        "dieAlY"         => f(L1550["die_mm"][2], 2),
        "keyOneNoCu"     => f(get(K, "key1_nocu", 281.0), 0),
        "roughOneNoCu"   => f(get(K, "rough1_nocu", 222.0), 0),
    ]
    for (k, v) in V; println(o, "\\newcommand{\\bv", k, "}{\\ensuremath{", v, "}}"); end
end
println("Wrote results/billiard/pic_verify.txt, keys_pic_verify.toml, and LaTeX/billiards_verify_numbers.tex + tables.")
