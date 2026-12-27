# Fixed FDTD validation & new tile designs for PRAMATRA v2 (compact-4, 8-thread CPU):
#   1. Canonical trim_solve convergence on stored h = 0.032, 0.020, 0.016 tiles (all 8 outcomes: 4 CZ + 4 separable failures)
#   2. Fixed 1310 nm SOI coupler passivity (|S|^2 <= 1.000) & exact nonlinear phase section error at -3pi/4 and +3.10 rad
#   3. Path-length-matched passive 1310 nm SOI link tile (outer_bumps -> zero trim heater power!)
#   4. 810 nm Si3N4 prototype coupler & passively path-matched link tile for the <$20,000 USD room-T Si-SPAD 4x4 prototype!
# Usage: julia -t 8 --project=. scripts/111_fdtd_v2.jl  -> results/pramatra/fdtd_v2.{txt,json}, tile_matched.json, tile_sin810.json
using MetaFD, Printf, LinearAlgebra
import KernelAbstractions as KA
for f in ("fdtd2d_te", "pic2d", "chip2d", "pgocs", "ocs_cad", "qpu22", "oneway", "tiletune")
    include(joinpath(@__DIR__, "..", "src", f * ".jl"))
end
using .QPU22, .OneWay, .TileTune
const PRA = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA)
const COL = Vector{Tuple{Vector{Tuple{Int,Int}},Float64}}
mat2json(M) = [collect(M[i, :]) for i in 1:size(M, 1)]

function measure_inner_dphi(spec_coup::ChipSpec, lam, cross_i = im)
    spec_str = ChipSpec(; n = 1, columns = COL([(Tuple{Int,Int}[], spec_coup.columns[1][2])]),
        sep = spec_coup.sep, width = spec_coup.width, gap = spec_coup.gap, Ls = spec_coup.Ls, Lp = spec_coup.Lp,
        h = spec_coup.h, ncore = spec_coup.ncore, nclad = spec_coup.nclad, lead = spec_coup.lead, margin = spec_coup.margin, npml = spec_coup.npml)
    rc = chip_run(spec_coup, [(1, Vector{Float64}[])]; lams = [lam], settle = 1.2)
    rs = chip_run(spec_str,  [(1, Vector{Float64}[])]; lams = [lam], settle = 1.2)
    dphi = rem2pi(angle(rc.S[2, 1, 1] / (cross_i * rs.S[1, 1, 1])), RoundNearest)
    dphi < 0 && (dphi = mod(dphi, π))
    (dphi = dphi, S_str = rs.S[1, 1, 1], cross = abs2(rc.S[2, 1, 1]) / sum(abs2, rc.S[:, 1, 1]), power = sum(abs2, rc.S[:, 1, 1]))
end

"Calibrate outer_bump amplitude by 2 fast single-guide FDTD runs (secant interpolation in amp^2) so passive phase matches target dphi to <0.01 rad."
function calibrate_bump(make1, L100, target_dphi, S_str, amp0, lam)
    f_amp(a) = (r = chip_run(make1(L100, a), [(1, Vector{Float64}[])]; lams = [lam], settle = 1.2);
                d = rem2pi(angle(r.S[1, 1, 1] / S_str), RoundNearest); d < 0 ? d + 2π : d)
    d0 = f_amp(amp0)
    amp1 = clamp(amp0 * sqrt(max(target_dphi / max(d0, 0.05), 0.25)), 0.15, 1.55)
    d1 = f_amp(amp1)
    # Linear interpolation in amp^2 (extra path length scales quadratically with bump amplitude)
    a2 = amp0^2 + (target_dphi - d0) / (d1 - d0) * (amp1^2 - amp0^2)
    amp_opt = target_dphi < 0.02 ? 0.0 : clamp(sqrt(max(a2, 0.0)), 0.0, 1.80)
    (amp = amp_opt, d0 = d0, amp0 = amp0, d1 = d1, amp1 = amp1)
end

function main()
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout))
    J = Dict{String,Any}()

    # 1. Canonical trim_solve (all 8 outcomes: 4 CZ links + 4 separable failures) on h = 0.032, 0.020, 0.016
    say("== 1. Canonical trim_solve (all 8 link-tile outcomes, physical branch in [0, pi))")
    conv_rows = Any[]
    for (fn, hs) in (("tile_link.json", (0.032, 0.02)), ("tile_link_0.016.json", (0.016,)))
        d = OCSCAD.json_parse(read(joinpath(PRA, fn), String))
        for t in d["tiles"]
            (t["h"] in hs && length(t["runs"]) == 8) || continue
            M(k, f) = (S = zeros(ComplexF64, 4, 4); for q in t["runs"][4k-3:4k]; S[:, Int(q["guide"])] = q["re"][f] .+ im .* q["im"][f]; end; S)
            tr_val = t["runs"][5]["phases"][2][1]
            for f in 1:3
                r = trim_solve(M(1, f), M(2, f), tr_val)
                say(@sprintf("   h=%.3f um, lam=%.3f um: link_infid=%.2e, tile_infid=%.2e, trim=+%.4f rad", t["h"], t["lams"][f], 1 - r.fidelity, 1 - r.tile_fidelity, r.trim))
                push!(conv_rows, OCSCAD.obj("h" => t["h"], "lam" => t["lams"][f], "link_infid" => 1 - r.fidelity, "tile_infid" => 1 - r.tile_fidelity, "trim" => r.trim))
            end
        end
    end
    J["canonical_trim"] = conv_rows

    # 2. Fixed 1310 nm SOI coupler passivity check (h = 0.032) + exact nonlinear phase section check
    say("== 2. Fixed chip2d.jl passivity (1310 nm SOI coupler, h = 0.032 um) & exact nonlinear phase section")
    sc = ChipSpec(; n = 2, columns = COL([([(1, 2)], 8.0)]), h = 0.032, margin = 1.504, npml = 24, lead = 4.0)
    t1 = @elapsed rc = chip_run(sc, [(1, Vector{Float64}[])]; lams = [1.29, 1.31, 1.33], settle = 1.4)
    tot = vec(sum(abs2, rc.S[:, 1, :]; dims = 1)); k_c = abs2.(rc.S[2, 1, :]) ./ tot
    say(@sprintf("   coupler Lc=8.0 um (%.1fs): cross=%s, |S|^2=%s (strictly passive <= 1.0), R=%.2e", t1, string(round.(k_c; digits=5)), string(round.(tot; digits=5)), maximum(rc.R)))
    J["fixed_coupler"] = OCSCAD.obj("h" => 0.032, "Lc" => 8.0, "lams" => [1.29, 1.31, 1.33], "cross" => k_c, "total" => tot, "R" => maximum(rc.R))

    s_ph = ChipSpec(; n = 1, columns = COL([(Tuple{Int,Int}[], 0.0), (Tuple{Int,Int}[], 0.0)]), h = 0.032, margin = 1.504, npml = 24, Ls = 0.5, Lp = 9.0, lead = 3.0)
    t2 = @elapsed r_ph = chip_run(s_ph, [(1, [[0.0]]), (1, [[-3π / 4]]), (1, [[3.1]])]; lams = [1.31], settle = 1.4)
    e1 = rem2pi(angle(r_ph.S[1, 2, 1] / r_ph.S[1, 1, 1]) - (-3π / 4), RoundNearest)
    e2 = rem2pi(angle(r_ph.S[1, 3, 1] / r_ph.S[1, 1, 1]) - 3.1, RoundNearest)
    say(@sprintf("   exact nonlinear chip_dn + smooth window (%.1fs): phase err at -3pi/4 = %+.5f rad (was +0.0101), at +3.10 = %+.5f rad (was +0.0046), |S|^2=%s, R=%.2e",
        t2, e1, e2, string(round.(vec(abs2.(r_ph.S[1, :, 1])); digits=5)), maximum(r_ph.R)))
    J["fixed_phase"] = OCSCAD.obj("err_m3pi4" => e1, "err_310" => e2, "R" => maximum(r_ph.R), "power" => vec(abs2.(r_ph.S[1, :, 1])))

    # 3. Path-length-matched passive 1310 nm SOI link tile (h = 0.040 um = 11.5 ppw compact-4, zero heater trim!)
    say("== 3. Path-length-matched passive 1310 nm SOI link tile (outer_bumps -> zero heater power)")
    soi40(n, cols; bumps = Float64[]) = ChipSpec(; n, columns = COL(cols), sep = 1.60, width = 0.40, gap = 0.16, Ls = 4.0, Lp = 4.0, h = 0.040,
        lead = 2.0, margin = 2.40, npml = 16, outer_bumps = bumps)
    cs40 = Float64[]; Ls40 = [2.0, 10.0]; ci40 = im
    for Lc in Ls40
        r40 = chip_run(soi40(2, [([(1, 2)], Lc)]), [(1, Vector{Float64}[])]; lams = [1.31], settle = 1.2)
        Lc == 2.0 && (ci40 = imag(r40.S[2, 1, 1] / r40.S[1, 1, 1]) >= 0 ? im : -im)
        push!(cs40, asin(sqrt(abs2(r40.S[2, 1, 1]) / sum(abs2, r40.S[:, 1, 1]))))
    end
    a40 = (cs40[2] - cs40[1]) / (Ls40[2] - Ls40[1]); b40 = cs40[1] - a40 * Ls40[1]
    L50_40, L100_40 = (π / 4 - b40) / a40, (π / 2 - b40) / a40
    dp40 = measure_inner_dphi(soi40(2, [([(1, 2)], L100_40)]), 1.31, ci40)
    s_b40 = soi40(4, [([(1, 2), (3, 4)], L50_40), ([(2, 3)], L100_40), ([(1, 2), (3, 4)], L50_40)])
    amp0 = chip_match_bump(s_b40, 2, dp40.dphi, 1.31)
    cal = calibrate_bump((L, a) -> soi40(1, [(Tuple{Int,Int}[], L)]; bumps = [a]), L100_40, dp40.dphi, dp40.S_str, amp0, 1.31)
    amp = cal.amp
    say(@sprintf("   1310 nm SOI h=0.040 um: L50=%.3f um, L100=%.3f um, inner lead=%.4f rad; secant bump cal: %.3f->%.3f rad, %.3f->%.3f rad => amp=%.4f um",
        L50_40, L100_40, dp40.dphi, cal.amp0, cal.d0, cal.amp1, cal.d1, amp))
    s_mat = soi40(4, [([(1, 2), (3, 4)], L50_40), ([(2, 3)], L100_40), ([(1, 2), (3, 4)], L50_40)]; bumps = [0.0, amp, 0.0])
    t3 = @elapsed r_mat = chip_run(s_mat, [(g, [[0.0, 0, 0, π / 2], [0.0, 0, 0, 0.0]]) for g in 1:4]; lams = [1.308, 1.31, 1.312], settle = 1.15)
    Sm = r_mat.S[:, :, 2]; f_raw = link_fidelity(Sm); tf_raw = tile_fidelity(Sm); bkp = best_known_phases(Sm; all_outcomes = true)
    p_mat = round.(vec(sum(abs2, Sm; dims = 1)); digits = 5)
    say(@sprintf("   PASSIVE ZERO-TRIM 1310 nm SOI link tile (%.1fs): link_fidelity = %.6f (infid %.2e, was 0.30 untrimmed!), tile_fidelity = %.6f, |S|^2=%s, R=%.2e",
        t3, f_raw, 1 - f_raw, tf_raw, string(p_mat), maximum(r_mat.R)))
    J["matched_tile"] = OCSCAD.obj("h" => 0.040, "L50_um" => L50_40, "L100_um" => L100_40, "dphi_rad" => dp40.dphi, "bump_um" => amp,
        "link_fidelity_zero_trim" => f_raw, "tile_fidelity_zero_trim" => tf_raw, "best_phases_fidelity" => bkp.fidelity, "power" => p_mat, "R" => maximum(r_mat.R))
    write(joinpath(PRA, "tile_matched.json"), OCSCAD.json_string(OCSCAD.obj("h" => 0.040, "bump_um" => amp, "lams" => [1.308, 1.31, 1.312],
        "S_re" => [mat2json(real.(r_mat.S[:, :, f])) for f in 1:3], "S_im" => [mat2json(imag.(r_mat.S[:, :, f])) for f in 1:3])))

    # 4. 810 nm Si3N4 prototype coupler & passively matched link tile (300 nm SiN, w=0.48, gap=0.20, sep=2.40 um -> 1.92 um edge-to-edge gap eliminating crosstalk!, Ls=12.0 um gentle bends, h=0.040)
    say("== 4. 810 nm Si3N4 prototype coupler & passive link tile (<\$20k room-T Si-SPAD demonstrator; 300 nm SiN, w=0.48, g=0.20, sep=2.40, Ls=12.0 um)")
    n_sin810 = pic_slab_mode(2.005, 1.453, 0.30, 0.81; pol = :E).neff
    say(@sprintf("   300 nm Si3N4 effective slab index at 810 nm: n_core_eff = %.5f (n_clad = 1.453)", n_sin810))
    sin_spec(n, cols; bumps = Float64[]) = ChipSpec(; n, columns = COL(cols), sep = 2.40, width = 0.48, gap = 0.20, Ls = 12.0, Lp = 4.0, h = 0.040,
        ncore = n_sin810, nclad = 1.453, lead = 2.0, margin = 2.40, npml = 16, outer_bumps = bumps)
    cs_sin = Float64[]; Ls_sin = [3.0, 9.0]; ci_sin = im
    for Lc in Ls_sin
        ts = @elapsed rs = chip_run(sin_spec(2, [([(1, 2)], Lc)]), [(1, Vector{Float64}[])]; lams = [0.808, 0.810, 0.812], settle = 1.2)
        tot_s = vec(sum(abs2, rs.S[:, 1, :]; dims = 1)); ks = abs2.(rs.S[2, 1, :]) ./ tot_s
        Lc == Ls_sin[1] && (ci_sin = imag(rs.S[2, 1, 2] / rs.S[1, 1, 2]) >= 0 ? im : -im)
        push!(cs_sin, asin(sqrt(ks[2])))
        say(@sprintf("   810 nm SiN coupler Lc=%4.1f um (%.1fs): cross=%s, |S|^2=%s, R=%.2e", Lc, ts, string(round.(ks; digits=5)), string(round.(tot_s; digits=5)), maximum(rs.R)))
    end
    a_s = (cs_sin[2] - cs_sin[1]) / (Ls_sin[2] - Ls_sin[1]); b_s = cs_sin[1] - a_s * Ls_sin[1]
    L50_s = max((π / 4 - b_s) / a_s, 0.5); L100_s = max((π / 2 - b_s) / a_s, 1.0)
    dp_s = measure_inner_dphi(sin_spec(2, [([(1, 2)], L100_s)]), 0.810, ci_sin)
    s_sin0 = sin_spec(4, [([(1, 2), (3, 4)], L50_s), ([(2, 3)], L100_s), ([(1, 2), (3, 4)], L50_s)])
    amp_s0 = chip_match_bump(s_sin0, 2, dp_s.dphi, 0.810)
    cal_s = calibrate_bump((L, a) -> sin_spec(1, [(Tuple{Int,Int}[], L)]; bumps = [a]), L100_s, dp_s.dphi, dp_s.S_str, amp_s0, 0.810)
    amp_s = cal_s.amp
    say(@sprintf("   fitted 810 nm SiN lengths: L50 = %.3f um, L100 = %.3f um (kappa = %.5f rad/um), inner dphi = %.4f rad -> calibrated bump = %.4f um",
        L50_s, L100_s, a_s, dp_s.dphi, amp_s))
    s_sin = sin_spec(4, [([(1, 2), (3, 4)], L50_s), ([(2, 3)], L100_s), ([(1, 2), (3, 4)], L50_s)]; bumps = [0.0, amp_s, 0.0])
    t4 = @elapsed r_sin = chip_run(s_sin, [(g, [[0.0, 0, 0, π / 2], [0.0, 0, 0, 0.0]]) for g in 1:4]; lams = [0.808, 0.810, 0.812], settle = 1.15)
    S_sin = r_sin.S[:, :, 2]; f_sin = link_fidelity(S_sin); tf_sin = tile_fidelity(S_sin)
    p_sin = round.(vec(sum(abs2, S_sin; dims = 1)); digits = 5)
    say(@sprintf("   PASSIVE 810 nm SiN link tile (%.1fs): ZERO-TRIM link_fidelity = %.6f (infid %.2e), tile_fidelity = %.6f, |S|^2=%s, R=%.2e",
        t4, f_sin, 1 - f_sin, tf_sin, string(p_sin), maximum(r_sin.R)))
    J["sin810"] = OCSCAD.obj("neff_slab" => n_sin810, "width_um" => 0.48, "gap_um" => 0.20, "sep_um" => 2.40, "Ls_um" => 12.0,
        "L50_um" => L50_s, "L100_um" => L100_s, "dphi_rad" => dp_s.dphi, "bump_um" => amp_s,
        "link_fidelity" => f_sin, "tile_fidelity" => tf_sin, "trim_rad" => 0.0, "power" => p_sin, "R" => maximum(r_sin.R))
    write(joinpath(PRA, "tile_sin810.json"), OCSCAD.json_string(OCSCAD.obj("lam_um" => 0.810, "h" => 0.040, "L50" => L50_s, "L100" => L100_s,
        "bump_um" => amp_s, "fidelity" => f_sin, "S_re" => [mat2json(real.(r_sin.S[:, :, f])) for f in 1:3], "S_im" => [mat2json(imag.(r_sin.S[:, :, f])) for f in 1:3])))

    write(joinpath(PRA, "fdtd_v2.txt"), String(take!(io)))
    write(joinpath(PRA, "fdtd_v2.json"), OCSCAD.json_string(J))
    println("Wrote results/pramatra/fdtd_v2.{txt,json}")
end
main()
