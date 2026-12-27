# Figures for LaTeX/photonic_qpu.tex and web/pramatra/index.html:
#   1. results/pramatra/pramatra_fdtd.png:
#      Top: 2D FDTD |Hz| field maps of the link tile (4 inputs) and GHZ + read tiles
#      Bottom left: Canonical link-tile infidelity on 3 grids (all 8 outcomes)
#      Bottom right: Shor-21 readout comparison (Exact vs v1 failed vs v2 boosted+PG-OCS recovering r=3 -> 21=3x7!)
#   2. results/pramatra/pramatra_qec_scaleout.png:
#      (a) Surface code sign-error threshold: v1 (13 merges/link) vs v2 boosted+OCS (1 merge/link, crossing V=0.995!)
#      (b) Multi-chip 4x4 scale-out: direct fibre seams vs heralded PG-OCS vs distilled PG-OCS (incl. [[144,12,12]]!)
#      (c) 4x4 demonstration ladder & loss budget across architectures
#      (d) <$20,000 USD 4x4 PRAMATRA prototype BOM breakdown ($19,100 USD)
# Usage: julia --project=. scripts/109_pramatra_figs.jl
ENV["GKSwstype"] = "100"
using Plots, Printf
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
const PRA = joinpath(@__DIR__, "..", "results", "pramatra")

fieldmap(name) = (io = open(joinpath(PRA, name)); d = read!(io, zeros(Int32, 2)); F = read!(io, zeros(UInt8, d...)) ./ 255; close(io); size(F, 1) > size(F, 2) ? permutedims(F) : F)
gr()
ink = "#3b3a38"; blue = "#1f6ec4"; red = "#c93838"; teal = "#188a78"; amber = "#d97b18"; slate = "#6b7280"
fr = (; titlefontsize = 9, guidefontsize = 8, tickfontsize = 7, legendfontsize = 7, foreground_color_text = ink, foreground_color_guide = ink, titlelocation = :left, gridalpha = 0.2)
cm = cgrad(["#fcfcfb", "#86b6ef", "#256abf", "#0d366b"])

# ---------------- Figure 1: pramatra_fdtd.png ----------------
P = [heatmap(fieldmap("field_link_$g.bin"); c = cm, clims = (0, 1), colorbar = false, yflip = true, ticks = false, title = "link tile, light into guide $g (2D FDTD, |Hz|)", fr...) for g in 1:4]
push!(P, heatmap(fieldmap("field_ghz.bin"); c = cm, clims = (0, 1), colorbar = false, yflip = true, ticks = false, title = "GHZ tile and read couplers, light into one guide (2D FDTD, |Hz|)", fr...))

J = OCSCAD.json_parse(read(joinpath(PRA, "qpu44.json"), String))
hs = [0.032, 0.02, 0.016]
p_conv = plot(hs, [J["link_$(h)_2"][1] for h in hs]; m = :circle, ms = 6, msw = 0, c = blue, lw = 2.2, yscale = :log10, xflip = true,
    label = "1.310 um (link)", xlabel = "grid step h (um)", ylabel = "infidelity (1 - F)", title = "Link tile convergence (canonical 8-outcome trim)", legend = :bottomleft, fr...)
plot!(p_conv, hs, [J["link_$(h)_1"][1] for h in hs]; m = :diamond, ms = 5, msw = 0, c = amber, lw = 2, label = "1.308 um")
plot!(p_conv, hs, [J["link_$(h)_3"][1] for h in hs]; m = :utriangle, ms = 5, msw = 0, c = teal, lw = 1.8, ls = :dash, label = "1.312 um")

S = OCSCAD.json_parse(read(joinpath(PRA, "shor.json"), String))
s21_v1 = first(r for r in S if r["file"] == "shor21.qasm" && occursin("v1 FDTD, loss  1 %, merge 0.0025", r["case"]))
s21_v2 = first(r for r in S if r["file"] == "shor21.qasm" && occursin("v2 boosted+OCS, loss  1 %, m 0.0025", r["case"]))
ex21 = Float64.(s21_v2["exact"])
p_v1 = Float64.(s21_v1["counts"]) ./ max(sum(s21_v1["counts"]), 1)
p_v2 = Float64.(s21_v2["counts"]) ./ max(sum(s21_v2["counts"]), 1)
xs = 0:7
p_shor = plot(xs .- 0.24, ex21; seriestype = :bar, bar_width = 0.24, c = slate, alpha = 0.65, lw = 0, label = "Exact / MINSPM",
    xlabel = "readout y (phase y/8; r=3 peaks at 0, 3, 5)", ylabel = "probability", title = "Shor-21 at 1% loss, V=0.995 (FDTD tiles)", ylims = (0, 0.42), xticks = 0:7, legend = :topright, fr...)
plot!(p_shor, xs, p_v1; seriestype = :bar, bar_width = 0.24, c = red, alpha = 0.85, lw = 0, label = @sprintf("v1 unboosted (TVD %.2f, fails)", s21_v1["tv"]))
plot!(p_shor, xs .+ 0.24, p_v2; seriestype = :bar, bar_width = 0.24, c = teal, alpha = 0.9, lw = 0, label = @sprintf("v2 boosted+OCS (TVD %.2f, 21=3x7)", s21_v2["tv"]))

savefig(plot(P..., p_conv, p_shor; layout = @layout([a b; c d; e{0.28h}; f g]), size = (1320, 1280), dpi = 140, left_margin = 6Plots.mm, bottom_margin = 6Plots.mm), joinpath(PRA, "pramatra_fdtd.png"))
println("wrote pramatra_fdtd.png")

# ---------------- Figure 2: pramatra_qec_scaleout.png ----------------
QEC = OCSCAD.json_parse(read(joinpath(PRA, "qec.json"), String))
SC  = OCSCAD.json_parse(read(joinpath(PRA, "scaleout.json"), String))

# (a) Sign-error threshold: v1 vs v2 boosted+OCS (surface d=3,5,7 at 1% loss)
q_v1 = [r for r in QEC if occursin("v1 sign errors", r["suite"])]
q_v2 = [r for r in QEC if occursin("v2 boosted+OCS sign errors", r["suite"])]
p_qec = plot(; xscale = :log10, yscale = :log10, xlabel = "unseen sign error per merge / fusion", ylabel = "block failure (d rounds)",
    title = "(a) Surface-code sign-error threshold (1% loss, OSD-2)", ylims = (2e-4, 0.6), xlims = (4e-5, 1e-2), legend = :bottomright, fr...)
for (idx, d, col) in ((1, 3, amber), (2, 5, blue), (3, 7, teal))
    plot!(p_qec, [r["merge"] for r in q_v1], [max(r["fail"][idx], 3e-4) for r in q_v1]; c = col, ls = :dash, lw = 1.6, m = :utriangle, ms = 4, msw = 0, label = idx == 1 ? "v1 d=3,5,7 (dashed)" : "")
    plot!(p_qec, [r["merge"] for r in q_v2], [max(r["fail"][idx], 3e-4) for r in q_v2]; c = col, lw = 2.4, m = :circle, ms = 5, msw = 0, label = "v2 d=$d")
end
vline!(p_qec, [0.0025]; c = red, ls = :dot, lw = 1.8, label = "today V=0.995 (2.5e-3)")

# (b) Multi-chip scale-out across 4x4 chiplets (explicit rectangles for crisp log10 bars in GR)
codes = SC["codes"]
pick_codes = [c for c in codes if c["code"] in ("surface d=5", "surface d=7", "surface d=9", "Fano [[42,6,6]]", "Fano [[98,6,<=12]]", "bicycle [[72,12,6]]", "bicycle [[90,8,10]]", "bicycle [[144,12,12]]")]
lbls = [replace(c["code"], "surface " => "surf ", "bicycle " => "BB ", "Fano " => "Fano ") for c in pick_codes]
xi = 1:length(pick_codes); yfloor = 3e-4; bw = 0.25
p_sc = plot(; yscale = :log10, ylims = (yfloor, 1.4), xlims = (0.4, length(pick_codes) + 0.6),
    xticks = (xi, lbls), xrotation = 22, ylabel = "block failure (T = d)", title = "(b) Multi-chip 4x4 scale-out (bitvector BP+OSD-2)", legend = :topleft, fr...)
for (sidx, (key, dx, col, lab)) in enumerate((("fail_direct", -0.26, red, "direct fibre seams"), ("fail_heralded", 0.0, amber, "heralded PG-OCS"), ("fail_distilled", 0.26, teal, "distilled PG-OCS")))
    for (i, c) in enumerate(pick_codes)
        y = max(Float64(c[key]), yfloor * 1.15)
        x0, x1 = i + dx - bw / 2, i + dx + bw / 2
        plot!(p_sc, Shape([x0, x1, x1, x0], [yfloor, yfloor, y, y]); c = col, alpha = 0.88, lw = 0, label = i == 1 ? lab : "")
    end
end

# (c) Single-photon loss budget by architecture (link vs read)
archs = ["grid_today", "pgocs_target", "pgocs_sin"]
albls = ["v1 4x4 grid\n(published)", "v2 PG-OCS\n(fibre loop)", "v2 PG-OCS\n(SiN spiral)"]
ax = 1:3
p_loss = plot(; ylims = (0, 16.5), xlims = (0.4, 3.6), xticks = (ax, albls), ylabel = "single-photon loss (%)",
    title = "(c) 1310 nm photon loss: link vs read", legend = :topright, fr...)
for (dx, key, col, lab) in ((-0.18, "link", blue, "link photon (no EO)"), (0.18, "read", amber, "read photon (+fast EO)"))
    for (i, a) in enumerate(archs)
        y = 100J["arch_$(a)_$(key)"]; x0, x1 = i + dx - 0.16, i + dx + 0.16
        plot!(p_loss, Shape([x0, x1, x1, x0], [0.0, 0.0, y, y]); c = col, alpha = 0.9, lw = 0, label = i == 1 ? lab : "")
        annotate!(p_loss, i + dx, y + 0.45, text(@sprintf("%.1f%%", y), 7, ink, :center))
    end
end

# (d) <$20,000 USD 4x4 PRAMATRA Prototype BOM breakdown (explicit horizontal bars, no GR math-mode $ collisions)
bom = J["bom20k"]
short_map = Dict(
    "4x4 PIC + PG-OCS + Sinai QRNG Die" => "SiN MPW PIC + OCS + QRNG",
    "16-ch Single-Photon Detectors" => "16-ch Si-SPAD (room-T)",
    "Entangled Pair Sources (2x SPDC)" => "2x ppKTP SPDC + optics",
    "Pump Laser (SPDC)" => "405 nm VHG pump laser",
    "Control FPGA + TDC Coincidence" => "Kintex-7 FPGA + 16-ch TDC",
    "Phase-Shifter DAC Drivers" => "32-ch 16-bit DAC drivers",
    "Fast Feed-Forward Modulator" => "Fast LN EOM + driver",
    "Optomechanics & Thermal Control" => "Optomechanics + TEC",
    "Optical Delays & PM Interconnects" => "PM fibre delays + harness",
    "Power, Enclosures & Cables" => "PSUs, enclosure, SMA",
)
bitems = sort(bom["items"]; by = x -> x["total_usd"])
blbls = [get(short_map, x["subsystem"], x["subsystem"]) for x in bitems]
bvals = [x["total_usd"] / 1000.0 for x in bitems]
yi = 1:length(bvals)
p_bom = plot(; xlims = (0, 5.8), ylims = (0.3, length(bvals) + 0.7), yticks = (yi, blbls), legend = false,
    xlabel = "cost (kUSD) — total USD $(bom["total_usd"]) of USD 20,000 budget",
    title = "(d) <20k USD 4x4 PRAMATRA 810 nm SiN BOM", left_margin = 16Plots.mm, fr...)
for (i, v) in enumerate(bvals)
    plot!(p_bom, Shape([0.0, v, v, 0.0], [i - 0.36, i - 0.36, i + 0.36, i + 0.36]); c = teal, alpha = 0.88, lw = 0, label = "")
    annotate!(p_bom, v + 0.08, i, text(@sprintf("USD %.1fk", v), 7, ink, :left))
end

savefig(plot(p_qec, p_sc, p_loss, p_bom; layout = (2, 2), size = (1400, 920), dpi = 150, left_margin = 8Plots.mm, bottom_margin = 10Plots.mm, top_margin = 4Plots.mm), joinpath(PRA, "pramatra_qec_scaleout.png"))
println("wrote pramatra_qec_scaleout.png")

# ---------------- Figure 3: pramatra_bch_noncryo.png ----------------
if isfile(joinpath(PRA, "bch_scaleout.json"))
    BCH = OCSCAD.json_parse(read(joinpath(PRA, "bch_scaleout.json"), String))
    # (a) Plain BCH vs Photonic BCH Variations vs Bicycle at V=0.995 (failure per logical qubit-round)
    brows = BCH["bch_photonic_bench"]
    pick_b = [r for r in brows if r["label"] in ("QBCH m=3 (Steane)", "QBCH m=4 (sparse)", "QBCH m=5 d=5 (sparse)",
                                                  "GB-BCH N=15 (w_c=6)", "GB-BCH N=21 (w_c=6)", "GB-BCH N=31 (w_c=6)",
                                                  "GB-BCH N=45 (w_c=6)", "Bicycle [[72,12,6]]", "Bicycle [[144,12,12]]")]
    blb = [replace(r["label"], " (sparse)" => "", " (w_c=6)" => "", "Bicycle " => "BB ", "QBCH " => "BCH ") for r in pick_b]
    bvals_v = [max(Float64(r["fail_per_log_rnd"]), 8e-6) for r in pick_b]
    bcols = [startswith(r["label"], "QBCH") ? red : startswith(r["label"], "GB-BCH") ? teal : blue for r in pick_b]
    yfl = 5e-6
    p_bch = plot(; yscale = :log10, ylims = (yfl, 3e-2), xlims = (0.4, length(pick_b) + 0.6),
        xticks = (1:length(pick_b), blb), xrotation = 26, ylabel = "failure / logical qubit-round",
        title = "(a) BCH vs Photonic GB-BCH (w_c=6) vs Bicycle (V=0.995)", legend = :topright, fr...)
    seen_leg = Set{String}()
    for (i, (v, col, r)) in enumerate(zip(bvals_v, bcols, pick_b))
        grp = startswith(r["label"], "QBCH") ? "Plain CSS BCH (w_c=4..12)" : startswith(r["label"], "GB-BCH") ? "Sparse GB-BCH (w_c=6)" : "Bivariate Bicycle (w_c=6)"
        lab = (grp in seen_leg) ? "" : (push!(seen_leg, grp); grp)
        plot!(p_bch, Shape([i - 0.34, i + 0.34, i + 0.34, i - 0.34], [yfl, yfl, v, v]); c = col, alpha = 0.88, lw = 0, label = lab)
    end

    # (b) Extended Palomar PG(2,q) Multi-Chip Scale-Out (Chiplets -> Physical Lanes & Logical Qubits)
    tiers = BCH["palomar_tiers"]
    tx = 1:length(tiers)
    tlbls = ["T0\n1 chip\n(16 ln)", "T1\n9 chips\n(144 ln)", "T2\n18 chips\n(288 ln)", "T3\n64 chips\n(1024 ln)", "T4\n128 chips\n(2048 ln)", "T5\n512 chips\n(8192 ln)"]
    p_pal = plot(; yscale = :log10, ylims = (0.7, 12000), xlims = (0.5, 6.5), xticks = (tx, tlbls),
        ylabel = "count (log scale)", title = "(b) Palomar PG(2,q) OCS Scale-Out (1 to 512 Chiplets)", legend = :topleft, fr...)
    plot!(p_pal, tx, [Float64(t["lanes"]) for t in tiers]; m = :square, ms = 5, c = slate, lw = 2.0, ls = :dash, label = "Physical lanes (16/chip)")
    plot!(p_pal, tx, [Float64(t["logical_d3_6"]) for t in tiers]; m = :circle, ms = 5, c = blue, lw = 2.4, label = "Logical qubits (d=3..6)")
    tx12 = [i for (i, t) in enumerate(tiers) if t["logical_d12"] > 0]
    plot!(p_pal, tx12, [Float64(tiers[i]["logical_d12"]) for i in tx12]; m = :diamond, ms = 6, c = teal, lw = 2.6, label = "Logical qubits (d=12, BB-144)")

    # (c) Non-Cryogenic (300 K) PIC vs All-Cryo Loss Budget vs QEC Thresholds
    archs = BCH["non_cryo_pic"]["architectures"]
    albs = ["All-300K\n810nm\nSi-SPAD", "All-300K\n1310nm\nInGaAs", "Split-T 300K\nPIC+2K SNSPD\n(OCS+Spiral)", "Split-T 300K\nPIC+2K SNSPD\n(Direct 0.05dB)", "All-Cryo 4K\nPIC+wg-SNSPD\n(OCS+Spiral)"]
    avals = [100Float64(a["link_loss"]) for a in archs]
    acols = [red, red, teal, teal, blue]
    p_nc = plot(; ylims = (0, 82), xlims = (0.4, 5.6), xticks = (1:5, albs), ylabel = "single-photon link loss (%)",
        title = "(c) Avoiding Cryo Waveguides: 300 K PIC vs QEC Thresholds", legend = :topright, fr...)
    for (i, (v, col)) in enumerate(zip(avals, acols))
        plot!(p_nc, Shape([i - 0.32, i + 0.32, i + 0.32, i - 0.32], [0.0, 0.0, v, v]); c = col, alpha = 0.88, lw = 0, label = "")
        annotate!(p_nc, i, v + 2.2, text(@sprintf("%.1f%%", v), 7.5, ink, :center))
    end
    hline!(p_nc, [10.4]; c = teal, ls = :dash, lw = 1.8, label = "Shor-(2,2) boosted FBQC (10.4%)")
    hline!(p_nc, [3.5]; c = amber, ls = :dot, lw = 1.8, label = "Guarded-leaf QEC (3.5%)")

    # (d) Concatenated Single-Chip Steane [[7,1,3]] x Outer Quantum BCH (zero intra-Steane seams!)
    cc = BCH["concat_bch"]
    cx = 1:length(cc)
    clbs = [replace(r["name"], "Steane x " => "") * "\n($(r["chips"]) chips, d=$(r["d_eff"]))" for r in cc]
    yfl_c = 5e-7
    p_con = plot(; yscale = :log10, ylims = (yfl_c, 0.15), xlims = (0.4, length(cc) + 0.6), xticks = (cx, clbs),
        ylabel = "logical block failure", title = "(d) Concatenated 1-Chip Steane x Outer BCH", legend = :topright, fr...)
    for (i, r) in enumerate(cc)
        v1 = max(Float64(r["fail_v995"]), yfl_c * 1.2)
        v2 = max(Float64(r["fail_tgt"]), yfl_c * 1.2)
        plot!(p_con, Shape([i - 0.30, i - 0.02, i - 0.02, i - 0.30], [yfl_c, yfl_c, v1, v1]); c = amber, alpha = 0.9, lw = 0, label = i == 1 ? "today V=0.995" : "")
        plot!(p_con, Shape([i + 0.02, i + 0.30, i + 0.30, i + 0.02], [yfl_c, yfl_c, v2, v2]); c = teal, alpha = 0.9, lw = 0, label = i == 1 ? "target m=1e-4" : "")
    end

    savefig(plot(p_bch, p_pal, p_nc, p_con; layout = (2, 2), size = (1420, 920), dpi = 150, left_margin = 8Plots.mm, bottom_margin = 11Plots.mm, top_margin = 4Plots.mm), joinpath(PRA, "pramatra_bch_noncryo.png"))
    println("wrote pramatra_bch_noncryo.png")
end

# ---------------- Figure 4: pramatra_fdtd_stats.png ----------------
if isfile(joinpath(PRA, "fdtd_stat_audit.json")) && isfile(joinpath(PRA, "qasm_full_regression.json"))
    ST = OCSCAD.json_parse(read(joinpath(PRA, "fdtd_stat_audit.json"), String))
    QR = OCSCAD.json_parse(read(joinpath(PRA, "qasm_full_regression.json"), String))

    # (a) Shor-21 (1,992 shots): Exact MINSPM bars vs FDTD 16-bit DAC boosted with 95% Wilson error bars
    h21 = ST["histograms"]["shor21_transpiled"]
    xs21 = collect(0:(length(h21) - 1))
    ex21_s = [Float64(b["exact"]) for b in h21]
    fd21_s = [Float64(b["fdtd"]) for b in h21]
    lo21 = [max(0.0, Float64(b["fdtd"]) - Float64(b["lo"])) for b in h21]
    hi21 = [max(0.0, Float64(b["hi"]) - Float64(b["fdtd"])) for b in h21]
    r21 = first(r for r in ST["circuits"] if r["name"] == "shor21_transpiled")
    p_s21 = bar(xs21, ex21_s; bar_width = 0.64, c = slate, alpha = 0.42, lw = 0, label = "Exact MINSPM QCS",
        xlims = (-0.6, 7.6), ylims = (0, 0.42), xticks = (xs21, ["y=$x" for x in xs21]),
        ylabel = "readout probability", xlabel = "Shor-21 phase readout y (r=3 peaks at y=0, 3, 5)",
        title = @sprintf("(a) Shor-21 (N=%d): FDTD 16-bit DAC vs Exact MINSPM (p=%.2f, Fc=%.5f)", r21["N"], r21["pval"], r21["fidelity_c"]),
        legend = :topright, fr...)
    scatter!(p_s21, xs21, fd21_s; yerror = (lo21, hi21), m = :circle, ms = 5.5, msw = 1.2, mc = teal, msc = ink, lc = teal, lw = 1.8, label = "PRAMATRA FDTD (95% Wilson CI)")

    # (b) Shot-count TVD scaling N = 100..4000 vs O(N^-1/2) ideal multinomial null
    sc21 = ST["scaling"]["shor21_transpiled"]
    scq3 = ST["scaling"]["qpe_third"]
    p_scl = plot(; xscale = :log10, yscale = :log10, xlims = (80, 5000), ylims = (0.005, 0.16),
        xlabel = "shot count N (log scale)", ylabel = "Total Variation Distance (TVD)",
        title = "(b) FDTD TVD Convergence vs Ideal O(N^-1/2) Multinomial Null", legend = :bottomleft, fr...)
    plot!(p_scl, [Float64(r["N"]) for r in sc21], [Float64(r["tvd_null"]) for r in sc21]; c = teal, ls = :dash, lw = 1.6, label = "Shor-21 ideal E[TVD_0]")
    plot!(p_scl, [Float64(r["N"]) for r in sc21], [Float64(r["tvd_null_95"]) for r in sc21]; c = teal, ls = :dot, lw = 1.3, label = "Shor-21 null 95% band")
    plot!(p_scl, [Float64(r["N"]) for r in sc21], [Float64(r["tvd"]) for r in sc21]; c = teal, lw = 2.4, m = :circle, ms = 5.5, msw = 0, label = "Shor-21 FDTD 16-bit DAC")
    plot!(p_scl, [Float64(r["N"]) for r in scq3], [Float64(r["tvd_null"]) for r in scq3]; c = red, ls = :dash, lw = 1.6, label = "QPE-1/3 ideal E[TVD_0]")
    plot!(p_scl, [Float64(r["N"]) for r in scq3], [Float64(r["tvd"]) for r in scq3]; c = red, lw = 2.4, m = :diamond, ms = 5.5, msw = 0, label = "QPE-1/3 FDTD 16-bit DAC")

    # (c) Circuit-by-circuit FDTD TVD vs ideal null 95% envelope (N=2000)
    crows = [r for r in ST["circuits"] if r["tvd_null"] > 0.001]
    clbls = [replace(r["name"], "_transpiled" => "", "_iterative" => "_it", "deutsch_jozsa" => "DJ") for r in crows]
    ci = collect(1:length(crows))
    p_bar = bar(ci .- 0.17, [Float64(r["tvd_null"]) for r in crows]; bar_width = 0.32, c = slate, alpha = 0.55, lw = 0, label = "Ideal null E[TVD_0]",
        ylims = (0, 0.052), xlims = (0.4, length(crows) + 0.6), xticks = (ci, clbls), xrotation = 22,
        ylabel = "TVD (N = 2,000 shots)", title = "(c) FDTD 16-bit DAC TVD vs Ideal Null (All p in [0.31, 1.00])", legend = :topleft, fr...)
    bar!(p_bar, ci .+ 0.17, [Float64(r["tvd"]) for r in crows]; bar_width = 0.32, c = teal, alpha = 0.90, lw = 0, label = "PRAMATRA FDTD observed")
    xs_cap = Float64[]; ys_cap = Float64[]
    for (i, r) in enumerate(crows)
        append!(xs_cap, [i - 0.36, i + 0.36, NaN]); append!(ys_cap, [Float64(r["tvd_null_95"]), Float64(r["tvd_null_95"]), NaN])
    end
    plot!(p_bar, xs_cap, ys_cap; c = red, ls = :dash, lw = 1.8, label = "Ideal null 95% quantile")

    # (d) Full 7-Corpus 348-File OpenQASM Regression Breakdown vs Live MINSPM QCS
    bc = QR["by_corpus"]
    rlbls = [c["corpus"] for c in bc]
    ri = collect(1:length(bc))
    ag_v = [Float64(c["agree"]) for c in bc]
    tot_v = [Float64(c["total"]) for c in bc]
    p_reg = bar(ri, tot_v; bar_width = 0.62, c = amber, alpha = 0.55, lw = 0, label = "Skipped (QASM3 / >30k ops / budget)",
        ylims = (0, 218), xlims = (0.4, length(bc) + 0.6), xticks = (ri, rlbls), xrotation = 22,
        ylabel = "QASM files", title = @sprintf("(d) Full 7-Corpus QASM Regression (%d/%d AGREE, 0 DIFFER)", QR["agree"], QR["total_files"]),
        legend = :topright, fr...)
    bar!(p_reg, ri, ag_v; bar_width = 0.62, c = teal, alpha = 0.92, lw = 0, label = "Verified AGREE (0 DIFFER)")
    for (i, c) in enumerate(bc)
        annotate!(p_reg, i, Float64(c["total"]) + 5.5, text("$(c["agree"])/$(c["total"])", 7.5, ink, :center))
    end

    savefig(plot(p_s21, p_scl, p_bar, p_reg; layout = (2, 2), size = (1440, 940), dpi = 150, left_margin = 8Plots.mm, bottom_margin = 10Plots.mm, top_margin = 5Plots.mm), joinpath(PRA, "pramatra_fdtd_stats.png"))
    println("wrote pramatra_fdtd_stats.png")
end
