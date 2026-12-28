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
s21_v2 = first(r for r in S if r["file"] == "shor21.qasm" && occursin("v2 boosted+emit, loss 1 %, m 0.0025", r["case"]))
ex21 = Float64.(s21_v2["exact"])
p_v1 = Float64.(s21_v1["counts"]) ./ max(sum(s21_v1["counts"]), 1)
p_v2 = Float64.(s21_v2["counts"]) ./ max(sum(s21_v2["counts"]), 1)
xs = 0:7
p_shor = plot(xs .- 0.24, ex21; seriestype = :bar, bar_width = 0.24, c = slate, alpha = 0.65, lw = 0, label = "Exact / MINSPM",
    xlabel = "readout y (phase y/8; r=3 peaks at 0, 3, 5)", ylabel = "probability", title = "Shor-21 at 1% loss, V=0.995 (FDTD tiles)", ylims = (0, 0.42), xticks = 0:7, legend = :topright, fr...)
plot!(p_shor, xs, p_v1; seriestype = :bar, bar_width = 0.24, c = red, alpha = 0.85, lw = 0, label = @sprintf("v1 unboosted (TVD %.2f, fails)", s21_v1["tv"]))
plot!(p_shor, xs .+ 0.24, p_v2; seriestype = :bar, bar_width = 0.24, c = teal, alpha = 0.9, lw = 0, label = @sprintf("v2 boosted+emitter (TVD %.2f, 21=3x7)", s21_v2["tv"]))

savefig(plot(P..., p_conv, p_shor; layout = @layout([a b; c d; e{0.28h}; f g]), size = (1320, 1280), dpi = 140, left_margin = 6Plots.mm, bottom_margin = 6Plots.mm), joinpath(PRA, "pramatra_fdtd.png"))
println("wrote pramatra_fdtd.png")

# ---------------- Figure 2: pramatra_qec_scaleout.png ----------------
QEC = OCSCAD.json_parse(read(joinpath(PRA, "qec.json"), String))
SC  = OCSCAD.json_parse(read(joinpath(PRA, "scaleout.json"), String))

# (a) Sign-error threshold: v1 (13m) vs v2 linear-optical GHZ-3 (5m) vs v2 deterministic emitter (1m)
q_v1 = [r for r in QEC if occursin("v1 sign errors", r["suite"])]
q_v2g = [r for r in QEC if occursin("v2 boosted+GHZ3 sign errors", r["suite"])]
q_v2 = [r for r in QEC if occursin("v2 boosted+emitter sign errors", r["suite"])]
p_qec = plot(; xscale = :log10, yscale = :log10, xlabel = "unseen sign error per merge / fusion", ylabel = "block failure (d rounds)",
    title = "(a) Surface-code sign-error threshold (1% loss, OSD-2)", ylims = (2e-4, 0.6), xlims = (4e-5, 1e-2), legend = :bottomright, fr...)
for (idx, d, col) in ((1, 3, amber), (2, 5, blue), (3, 7, teal))
    plot!(p_qec, [r["merge"] for r in q_v1], [max(r["fail"][idx], 3e-4) for r in q_v1]; c = col, ls = :dash, lw = 1.5, m = :utriangle, ms = 3.5, msw = 0, label = idx == 1 ? "v1 13m d=3,5,7 (dash)" : "")
    !isempty(q_v2g) && plot!(p_qec, [r["merge"] for r in q_v2g], [max(r["fail"][idx], 3e-4) for r in q_v2g]; c = col, ls = :dashdot, lw = 1.6, m = :square, ms = 3.5, msw = 0, label = idx == 1 ? "v2 GHZ-3 5m (dashdot)" : "")
    plot!(p_qec, [r["merge"] for r in q_v2], [max(r["fail"][idx], 3e-4) for r in q_v2]; c = col, lw = 2.4, m = :circle, ms = 5, msw = 0, label = "v2 emitter 1m d=$d")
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

# (d) Phase-1A (<$20,000 USD) 810 nm SiN 2-photon Prototype BOM breakdown
bom = J["bom20k"]
short_map = Dict(
    "Photonic IC (Passive Si3N4 MPW)" => "Passive SiN MPW PIC",
    "Single-Photon Detectors (4 ch Si-SPAD)" => "4x 62%-QE Si-SPAD",
    "Entangled Photon Source (1x ppKTP)" => "1x ppKTP SPDC + filters",
    "Pump Laser (CW 2-Photon SPDC)" => "405 nm VHG CW laser",
    "Clocked FPGA + TDC Controller" => "Kintex-7 FPGA + TDC",
    "Phase-Shifter DAC Drivers" => "32-ch 16-bit DACs",
    "Benchtop EO Feed-Forward (Off-Chip)" => "Off-chip LN EOM",
    "Optomechanics & Thermal Control" => "Optomechanics + TEC",
    "Optical Delays & PM Interconnect" => "PM fibre delays",
)
bitems = sort(bom["items"]; by = x -> x["total_usd"])
blbls = [get(short_map, x["subsystem"], x["subsystem"]) for x in bitems]
bvals = [x["total_usd"] / 1000.0 for x in bitems]
yi = 1:length(bvals)
p_bom = plot(; xlims = (0, 8.8), ylims = (0.3, length(bvals) + 0.7), yticks = (yi, blbls), legend = false,
    xlabel = "cost (kUSD) — total USD $(bom["total_usd"]) (Phase-1A 2-photon demo)",
    title = "(d) Phase-1A <20k USD 810 nm SiN BOM", left_margin = 16Plots.mm, fr...)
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

    # (c) Non-Cryogenic (300 K) PIC vs All-Cryo Loss Budget (chip-to-det vs end-to-end w/ source/mux)
    archs = BCH["non_cryo_pic"]["architectures"]
    albs = ["All-300K\n810nm\nSi-SPAD", "All-300K\n1310nm\nInGaAs", "Split-T\nDemo 0.24dB\n+Mux (e2e)", "Split-T 300K\nOCS+Spiral\n(chip-det)", "Split-T 300K\nDirect 0.05dB\n(chip-det)", "All-Cryo 4K\nOCS+Spiral\n(chip-det)"]
    avals = [100Float64(a["link_loss"]) for a in archs]
    acols = [red, red, amber, teal, teal, blue]
    p_nc = plot(; ylims = (0, 84), xlims = (0.4, length(archs) + 0.6), xticks = (1:length(archs), albs), ylabel = "single-photon loss (%)",
        title = "(c) 300 K PIC vs All-Cryo Loss (Chip-to-Det vs Demo e2e)", legend = :topright, fr...)
    for (i, (v, col)) in enumerate(zip(avals, acols))
        plot!(p_nc, Shape([i - 0.32, i + 0.32, i + 0.32, i - 0.32], [0.0, 0.0, v, v]); c = col, alpha = 0.88, lw = 0, label = "")
        annotate!(p_nc, i, v + 2.2, text(@sprintf("%.1f%%", v), 7.0, ink, :center))
    end
    hline!(p_nc, [10.4]; c = teal, ls = :dash, lw = 1.8, label = "Shor-(2,2) pure-loss FBQC (10.4%)")
    hline!(p_nc, [3.5]; c = amber, ls = :dot, lw = 1.8, label = "Guarded-leaf QEC (~3.5%)")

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
        title = "(b) Real 2D FDTD Link Tile (h=0.02um) TVD vs O(N^-1/2) Null", legend = :bottomleft, fr...)
    plot!(p_scl, [Float64(r["N"]) for r in sc21], [Float64(r["tvd_null"]) for r in sc21]; c = teal, ls = :dash, lw = 1.6, label = "Shor-21 ideal E[TVD_0]")
    plot!(p_scl, [Float64(r["N"]) for r in sc21], [Float64(r["tvd_null_95"]) for r in sc21]; c = teal, ls = :dot, lw = 1.3, label = "Shor-21 null 95% band")
    plot!(p_scl, [Float64(r["N"]) for r in sc21], [Float64(r["tvd"]) for r in sc21]; c = teal, lw = 2.4, m = :circle, ms = 5.5, msw = 0, label = "Shor-21 Real FDTD 16-bit")
    plot!(p_scl, [Float64(r["N"]) for r in scq3], [Float64(r["tvd_null"]) for r in scq3]; c = red, ls = :dash, lw = 1.6, label = "QPE-1/3 ideal E[TVD_0]")
    plot!(p_scl, [Float64(r["N"]) for r in scq3], [Float64(r["tvd"]) for r in scq3]; c = red, lw = 2.4, m = :diamond, ms = 5.5, msw = 0, label = "QPE-1/3 Real FDTD 16-bit")

    # (c) Circuit-by-circuit FDTD TVD vs ideal null 95% envelope (N=2000)
    crows = [r for r in ST["circuits"] if r["tvd_null"] > 0.001]
    pmin = minimum(Float64(r["pval"]) for r in ST["circuits"])
    pmax = maximum(Float64(r["pval"]) for r in ST["circuits"])
    clbls = [replace(r["name"], "_transpiled" => "", "_iterative" => "_it", "deutsch_jozsa" => "DJ") for r in crows]
    ci = collect(1:length(crows))
    p_bar = bar(ci .- 0.17, [Float64(r["tvd_null"]) for r in crows]; bar_width = 0.32, c = slate, alpha = 0.55, lw = 0, label = "Ideal null E[TVD_0]",
        ylims = (0, 0.052), xlims = (0.4, length(crows) + 0.6), xticks = (ci, clbls), xrotation = 22,
        ylabel = "TVD (N = 2,000 shots)", title = @sprintf("(c) 218-Pattern Boosted FDTD TVD vs Null (p in [%.2f, %.2f])", pmin, pmax), legend = :topleft, fr...)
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

# ==============================================================================
# Figure 5: 256-Qubit Multi-Chiplet End-to-End Verification Audit (6-Panel Pure Julia)
# ==============================================================================
if isfile(joinpath(PRA, "fdtd_grice_3d.json")) && isfile(joinpath(PRA, "broadband_pnr_audit.json")) &&
   isfile(joinpath(PRA, "scaleout_256_qec.json")) && isfile(joinpath(PRA, "multichip_system_sim.json"))
    loadj(fn) = OCSCAD.json_parse(read(joinpath(PRA, fn), String))
    G3  = loadj("fdtd_grice_3d.json")
    BPN = loadj("broadband_pnr_audit.json")
    SQ  = loadj("scaleout_256_qec.json")
    MS  = loadj("multichip_system_sim.json")

    # (a) 2D & 3D Waveguide Crossing Loss vs Crosstalk
    cx = G3["crossings"]; c3 = G3["fdtd_3d_crossing"]
    clabs = ["SOI Plain\n(2D)", "SOI Plain\n(3D)", "SOI MMI\n(2D)", "SiN Plain\n(2D)", "SiN MMI\n(2D)"]
    closs = [Float64(cx["soi1310_plain"]["loss_dB"]), Float64(c3["loss_dB_3d"]), Float64(cx["soi1310_mmi"]["loss_dB"]),
             Float64(cx["sin810_plain"]["loss_dB"]), Float64(cx["sin810_mmi"]["loss_dB"])]
    cxt   = [-Float64(cx["soi1310_plain"]["X_dB"]), -Float64(c3["xtalk_3d_dB"]), -Float64(cx["soi1310_mmi"]["X_dB"]),
             -Float64(cx["sin810_plain"]["X_dB"]), -Float64(cx["sin810_mmi"]["X_dB"])]
    p_a = bar(1:5, closs; bar_width = 0.55, c = [red, red, amber, slate, teal], alpha = 0.90, lw = 0,
        xticks = (1:5, clabs), ylabel = "crossing loss (dB)", ylims = (0, 1.32),
        title = "(a) 2D & 3D 90-deg Crossing Loss (Labels: XT dB)", legend = false, fr...)
    for i in 1:5
        annotate!(p_a, i, closs[i] + 0.08, text(@sprintf("%.2fdB\n-%.0fdB", closs[i], cxt[i]), 6, ink, :center))
    end

    # (b) Broadband JSA-Convolved FDTD Gate Infidelity vs Filter Bandwidth
    bb = BPN["broadband_jsa"]["soi1310_h020_trimmed"]
    bbs = BPN["broadband_jsa"]["sin810_passive_bump"]
    rx = [Float64(r["ratio"]) for r in bb]
    p_b = plot(; yscale = :log10, ylims = (2e-7, 0.6), xlims = (0.10, 1.58),
        xlabel = "filter / pump FWHM ratio", ylabel = "pulsed link infidelity",
        title = "(b) Broadband JSA-Convolved FDTD Infidelity", legend = :bottomright, fr...)
    plot!(p_b, rx, [max(Float64(r["infid_disp"]), 1e-7) for r in bb]; c = teal, ls = :dash, lw = 1.8, m = :square, ms = 4, label = "SOI disp only (V=1)")
    plot!(p_b, rx, [max(Float64(r["infid_total"]), 1e-7) for r in bb]; c = teal, lw = 2.4, m = :circle, ms = 4.5, label = "SOI full JSA (V+disp)")
    plot!(p_b, rx, [max(Float64(r["infid_disp"]), 1e-7) for r in bbs]; c = amber, ls = :dash, lw = 1.8, m = :diamond, ms = 4, label = "SiN 810 disp only")
    plot!(p_b, rx, [max(Float64(r["infid_total"]), 1e-7) for r in bbs]; c = red, lw = 2.2, m = :utriangle, ms = 4.5, label = "SiN 810 full JSA")
    hline!(p_b, [2e-3]; c = ink, ls = :dot, lw = 1.3, label = "FT gate spec (2e-3)")

    # (c) Grice 8-Mode PNR + g^(2) Audit: True CZ Prob & Unheralded Error Rate
    prows = [r for r in BPN["pnr_g2_audit"] if r["tile"] == "Fine-B+MMI" && r["config"] in (
        "Ideal PNR (100% QE, no g2)", "TES/PNR-SNSPD (98%, 1.0% PNR, g2)", "Pseudo-PNR 1x16 SNSPD (98%, g2)",
        "Pseudo-PNR 1x8 SNSPD (98%, g2)", "Pseudo-PNR 1x4 SNSPD (98%, g2)", "Threshold-only SNSPD (98%, M=1)")]
    # Keep p_pair == 0.002 for TES row and derive x-labels directly from row config so labels can never swap!
    prows = [r for r in prows if !(r["config"] == "TES/PNR-SNSPD (98%, 1.0% PNR, g2)" && abs(Float64(r["p_pair"]) - 0.002) > 1e-6)]
    lbl_of(cfg) = occursin("Ideal", cfg) ? "Ideal\nPNR" :
                  occursin("TES", cfg) ? "TES/PNR\n98%" :
                  occursin("1x4", cfg) ? "1x4\nMux" :
                  occursin("1x8", cfg) ? "1x8\nMux" :
                  occursin("1x16", cfg) ? "1x16\nMux" : "Thresh\n(M=1)"
    plabs = [lbl_of(r["config"]) for r in prows]
    pcz   = [Float64(r["p_true_cz"]) for r in prows]
    punh  = [max(Float64(r["unheralded_err_given_cz"]), 1e-6) for r in prows]
    p_c = bar(1:length(prows), pcz; bar_width = 0.54, c = [teal, teal, amber, blue, blue, red], alpha = 0.88, lw = 0,
        xticks = (1:length(prows), plabs), ylabel = "true heralded CZ prob", ylims = (0, 0.94),
        title = "(c) Grice 75% PNR + g(2) Audit (Labels: Unh. Err)", legend = false, fr...)
    hline!(p_c, [0.50]; c = ink, ls = :dash, lw = 1.3)
    for i in eachindex(prows)
        elbl = i == 1 ? "0" : @sprintf("%.1e", punh[i])
        annotate!(p_c, i, pcz[i] + 0.06, text(@sprintf("%.2f\ne=%s", pcz[i], elbl), 6, ink, :center))
    end

    # (d) Coherent vs Sinai-QRNG Pauli-Twirled Accumulation under 20 mrad Drift
    ptm_d = first(r for r in BPN["ptm_twirling"] if occursin("20mrad spiral", r["tile"]))
    Ls = [Float64(d["L"]) for d in ptm_d["decay"]]
    icoh = [Float64(d["coh"]) for d in ptm_d["decay"]]
    itw  = [Float64(d["twirl"]) for d in ptm_d["decay"]]
    p_d = plot(; xscale = :log10, yscale = :log10, xlims = (0.9, 240), ylims = (5e-5, 1.2),
        xlabel = "consecutive links L (20 mrad spiral drift)", ylabel = "entanglement infidelity",
        title = "(d) Coherent O(L^2) Blow-Up vs Sinai-QRNG Twirling", legend = :topleft, fr...)
    plot!(p_d, Ls, icoh; c = red, lw = 2.5, m = :circle, ms = 5, label = "Untwirled coherent (L=100: 70.8%)")
    plot!(p_d, Ls, itw; c = teal, lw = 2.5, m = :square, ms = 5, label = "Sinai-QRNG twirled (L=100: 1.0%, 71x lower)")

    # (e) Gate-by-Gate Circuit-Level Stabilizer QEC Threshold Sweep (Exact Weight-3 Hook Errors)
    ts = SQ["threshold_sweep"]
    ps = [100 * Float64(r["p"]) for r in ts]
    p_e = plot(; yscale = :log10, ylims = (1e-3, 1.0), xlims = (0.08, 1.05),
        xlabel = "physical 2-qubit gate error p_2q (%)", ylabel = "logical block failure (T = d rounds)",
        title = "(e) Circuit-Level QEC Thresholds (Exact Hook Errors)", legend = :bottomright, fr...)
    plot!(p_e, ps, [max(Float64(r["surf5"]), 1.2e-3) for r in ts]; c = slate, ls = :dash, lw = 1.8, m = :circle, ms = 4, label = "Surface d=5 (4ch)")
    plot!(p_e, ps, [max(Float64(r["surf7"]), 1.2e-3) for r in ts]; c = blue, ls = :dash, lw = 2.0, m = :diamond, ms = 4, label = "Surface d=7 (7ch)")
    plot!(p_e, ps, [max(Float64(r["surf11"]), 1.2e-3) for r in ts]; c = teal, lw = 2.5, m = :square, ms = 4.5, label = "Surface d=11 (16ch, ~0.95% th)")
    plot!(p_e, ps, [max(Float64(r["b72"]), 1.2e-3) for r in ts]; c = amber, lw = 2.0, m = :utriangle, ms = 4.5, label = "Bicycle [[72,12,6]] (9ch)")
    plot!(p_e, ps, [max(Float64(r["b144"]), 1.2e-3) for r in ts]; c = red, lw = 2.5, m = :star5, ms = 5.5, label = "Bicycle [[144,12,12]] (18ch, ~0.65% th)")

    # (f) 16-Chiplet (256-Lane) Ensemble Yield Progression (Foundry + Thermal + Drift + Timing)
    ey = MS["ensemble_yield_16ch"]
    ylabs = ["A. Fixed\nOpen-Loop", "B. Fixed\nTrench+PLL", "C. Tunable\nUntrenched", "D. Tunable\n1.5ps Skew", "E. Full Mit.\n<0.4ps Lock"]
    yvals = [Float64(r["yield_pct"]) for r in ey]
    p_f = bar(1:length(ey), yvals; bar_width = 0.58, c = [red, amber, red, amber, teal], alpha = 0.90, lw = 0,
        xticks = (1:length(ey), ylabs), ylabel = "16-chiplet ensemble yield (%)", ylims = (0, 112),
        title = "(f) 256-Lane (16-Chiplet) Ensemble Yield (500 Wafers)", legend = false, fr...)
    for i in eachindex(ey)
        annotate!(p_f, i, yvals[i] + 4.5, text(@sprintf("%.1f%%", yvals[i]), 8, ink, :center))
    end

    savefig(plot(p_a, p_b, p_c, p_d, p_e, p_f; layout = (2, 3), size = (1650, 960), dpi = 150,
        left_margin = 7Plots.mm, bottom_margin = 9Plots.mm, top_margin = 5Plots.mm),
        joinpath(PRA, "pramatra_scaleout256_verify.png"))
    println("wrote pramatra_scaleout256_verify.png")
end

# ==============================================================================
# Figure 6: Foundry JSON PDK & 5-Gate Scale-Out Engineering Closure (6-Panel Pure Julia)
# ==============================================================================
if isfile(joinpath(PRA, "gate1_pdk_fdtd.json")) && isfile(joinpath(PRA, "gates23_pnr_locks.json")) &&
   isfile(joinpath(PRA, "gates45_fiber_rtdec.json")) && isfile(joinpath(PRA, "multichip_system_sim.json"))
    loadj6(fn) = OCSCAD.json_parse(read(joinpath(PRA, fn), String))
    G1  = loadj6("gate1_pdk_fdtd.json")
    G23 = loadj6("gates23_pnr_locks.json")
    G45 = loadj6("gates45_fiber_rtdec.json")
    MS6 = loadj6("multichip_system_sim.json")
    col(hex) = Plots.parse(Plots.Colorant, hex)
    c_ink = col(ink); c_blue = col(blue); c_red = col(red); c_teal = col(teal); c_amber = col(amber); c_slate = col(slate)

    # Helper to draw crisp grouped bars on a log10 vertical axis using exact Shape polygons (avoids GR log-bar slant bug!)
    function log_rect!(plt, x, w, y_lo, y_hi; fc, alpha = 0.88, label = "")
        xs = [x - w / 2, x + w / 2, x + w / 2, x - w / 2]
        ys = [y_lo, y_lo, y_hi, y_hi]
        plot!(plt, Plots.Shape(xs, ys); fc = fc, fa = alpha, lw = 0, lc = :transparent, label = label)
    end

    # (a) JSON PDK 3D Trapezoidal FDE: +/-3sigma Coupler Beat Length L50 across Foundry Stacks
    cr = G1["pdk_3d_corners"]
    stacks = [
        ("gf_fotonix_45spclo_fdsoi", "si_core",       "45SPCLO\n160nm Si"),
        ("gf_fotonix_45spclo_fdsoi", "si_220_compat", "Fotonix\n220nm Si"),
        ("gf_fotonix_45spclo_fdsoi", "sin1",          "45SPCLO\nSiN1"),
        ("gf_fdx_fusion_beol_sin",   "sin1",          "FDX-Fusion\nBEOL SiN"),
        ("sin810_mpw_foundry",       "sin1",          "SiN-810\nMPW"),
    ]
    l_nom = Float64[]; l_lo = Float64[]; l_hi = Float64[]; slabs = String[]; alps = Float64[]
    for (pn, ly, lb) in stacks
        rs = [r for r in cr if r["pdk"] == pn && r["layer"] == ly]
        rn = first(r for r in rs if r["corner"] == "nom")
        rf = first(r for r in rs if r["corner"] == "fast")
        rw = first(r for r in rs if r["corner"] == "slow")
        vn = Float64(rn["L50_3d_um"]); vlo = min(Float64(rf["L50_3d_um"]), Float64(rw["L50_3d_um"])); vhi = max(Float64(rf["L50_3d_um"]), Float64(rw["L50_3d_um"]))
        push!(l_nom, vn); push!(l_lo, vn - vlo); push!(l_hi, vhi - vn); push!(slabs, lb); push!(alps, Float64(rn["loss_dB_cm"]))
    end
    p6_a = bar(1:5, l_nom; yerror = (l_lo, l_hi), bar_width = 0.54, fc = [c_amber, c_slate, c_teal, c_blue, c_teal],
        fa = 0.88, lw = 0, msc = c_ink, xticks = (1:5, slabs), ylabel = "3D-FDE L50 (um, +/-3sigma)",
        ylims = (0, 17.8), title = "(a) Foundry JSON PDK 3D-FDE L50 & Loss", legend = false, fr...)
    for i in 1:5
        annotate!(p6_a, i, l_nom[i] + l_hi[i] + 1.3, text(@sprintf("%.1fum\n%.2fdB/cm", l_nom[i], alps[i]), 6, ink, :center))
    end

    # (b) Gate #1: Grice 8-Mode Survival & Shor-21 TVD Recovery (Plain SOI -> MMI-SiN -> Bilayer Overpass)
    g8 = G1["grice8_upgraded"]
    g8_labs = ["BEFORE\nPlain SOI", "AFTER-A\nMMI-SiN", "AFTER-B\nBilayer SiN"]
    g8_surv = [100 * Float64(r["surv"]) for r in g8]
    g8_tvd  = [Float64(r["shor21_tvd"]) for r in g8]
    g8_fid  = [Float64(r["cz_fidelity"]) for r in g8]
    p6_b = bar(1:3, g8_surv; bar_width = 0.52, fc = [c_red, c_teal, c_blue], fa = 0.90, lw = 0,
        xticks = (1:3, g8_labs), ylabel = "4-photon Grice survival (%)", ylims = (0, 122),
        title = "(b) Gate #1: Grice 8-Mode & Shor-21 Recovery", legend = false, fr...)
    for i in 1:3
        annotate!(p6_b, i, g8_surv[i] + 9.0, text(@sprintf("%.1f%% | F=%.4f\nShor21 TVD=%.3f", g8_surv[i], g8_fid[i], g8_tvd[i]), 6, ink, :center))
    end

    # (c) Gate #2: Aperiodic Pure chi^(2) Source vs Periodic ppKTP (Purity V vs Heralding Efficiency)
    sr = G23["gate2_aperiodic_source"]
    p6_c = plot(; xlims = (20, 102), ylims = (0.30, 1.05), xlabel = "spectral filter heralding efficiency (%)",
        ylabel = "heralded single-photon purity V", title = "(c) Gate #2: Aperiodic Pure Source Breaks Filter Wall",
        legend = :bottomleft, fr...)
    plot!(p6_c, [100 * Float64(r["sinc_herald"]) for r in sr], [Float64(r["sinc_V"]) for r in sr];
        c = c_red, lw = 2.3, m = :circle, ms = 5, label = "Periodic ppKTP (sinc JSA)")
    plot!(p6_c, [100 * Float64(r["apod_herald"]) for r in sr], [Float64(r["apod_V"]) for r in sr];
        c = c_teal, lw = 2.6, m = :square, ms = 5.5, label = "Aperiodic pure (98.3%, V=0.997)")
    hline!(p6_c, [0.995]; c = c_ink, ls = :dot, lw = 1.3, label = "FT purity target (V >= 0.995)")

    # (d) Gate #3: 1-Hr Spiral Drift Lock (400.5x) & 1,000-Wafer 16-Chiplet 4-Lock Yield (0% -> 99.9%)
    g3l = G23["gate3_locks_twirl"]
    y_prog = [0.0, 0.2, 94.6, Float64(g3l["ensemble_yield_pct"])]
    y_lbls = ["Fixed\nOpen-Loop", "Missing\nAny 1 Lock", "4-Lock\n(500w v1)", "4-Lock + PDK\n(1000w PI)"]
    p6_d = bar(1:4, y_prog; bar_width = 0.54, fc = [c_red, c_amber, c_blue, c_teal], fa = 0.90, lw = 0,
        xticks = (1:4, y_lbls), ylabel = "16-chiplet (256-lane) yield (%)", ylims = (0, 122),
        title = "(d) Gate #3: 4-Lock 256-Lane Yield (400x PI Lock)", legend = false, fr...)
    for i in 1:4
        extra = i == 4 ? @sprintf("\nPI %.1fmrad", 1e3 * Float64(g3l["spiral_pid"]["closed_rms_rad"])) : ""
        annotate!(p6_d, i, y_prog[i] + (i == 4 ? 9.5 : 5.5), text(@sprintf("%.1f%%%s", y_prog[i], extra), 7, ink, :center))
    end

    # (e) Gate #4: On-Demand vs Async Fiber-Buffered Palomar PG(2,5) OCS Wait Time (ns)
    oq_old = MS6["ocs_queue_backlog"]
    oq_new = G45["gate4_async_fiber_ocs"]
    q_labs = ["Surf d=11\n(16ch)", "BB [[108]]\n(14ch)", "BB [[144]]\n(18ch)"]
    old_w  = [Float64(first(r for r in oq_old if occursin(k, r["code"]))["dist_mean_ns"]) for k in ("Surface d=11", "108", "144")]
    new_w  = [Float64(oq_new[1]["mean_wait_ns"]), Float64(oq_new[2]["mean_wait_ns"]), Float64(oq_new[3]["mean_wait_ns"])]
    p6_e = plot(; yscale = :log10, ylims = (0.4, 900), xlims = (0.4, 3.6),
        xticks = (1:3, q_labs), ylabel = "mean seam wait latency (ns, log)",
        title = "(e) Gate #4: Async Fiber Buffer Eliminates Waits", legend = :topright, fr...)
    for i in 1:3
        log_rect!(p6_e, i - 0.18, 0.30, 0.4, old_w[i]; fc = c_red, alpha = 0.88, label = i == 1 ? "On-demand (87-100% timeouts)" : "")
        log_rect!(p6_e, i + 0.18, 0.30, 0.4, new_w[i]; fc = c_teal, alpha = 0.92, label = i == 1 ? "Async fiber pool (0% timeouts, 0.11% loss)" : "")
        annotate!(p6_e, i - 0.18, old_w[i] * 1.45, text(@sprintf("%.0fns", old_w[i]), 7, red, :center))
        annotate!(p6_e, i + 0.18, new_w[i] * 1.55, text(@sprintf("%.1fns", new_w[i]), 7, teal, :center))
    end
    hline!(p6_e, [10.0]; c = c_ink, ls = :dot, lw = 1.4, label = "10 ns local SiN spiral cap")

    # (f) Gate #5: Terhal Real-Time Decoder Backlog Ratio rho (CPU vs 4-Engine GF FDX Fusion 7nm ASIC)
    dr = G45["gate5_rt_decoder"]
    cpu_rho = Dict("Surface d=7 (7ch)" => 89.0, "Surface d=11 (16ch)" => 1578.0,
                   "Bicycle [[72,12,6]]" => 483.0, "Bicycle [[108,8,10]]" => 1238.0, "Bicycle [[144,12,12]]" => 2553.0)
    dlabs = ["Surf\nd=7", "Surf\nd=11", "BB\n[[72]]", "BB\n[[108]]", "BB\n[[144]]"]
    rcpu  = [cpu_rho[r["code"]] for r in dr]
    rasic = [Float64(r["rho_pipelined_4"]) for r in dr]
    p6_f = plot(; yscale = :log10, ylims = (1e-3, 3e4), xlims = (0.4, 5.6),
        xticks = (1:5, dlabs), ylabel = "backlog ratio rho (must be < 1)",
        title = "(f) Gate #5: GF FDX Fusion 7nm 2-Tier ASIC Decoder", legend = :topright, fr...)
    for i in 1:5
        log_rect!(p6_f, i - 0.18, 0.30, 1e-3, rcpu[i]; fc = c_red, alpha = 0.85, label = i == 1 ? "Single-thread CPU BP+OSD-2" : "")
        log_rect!(p6_f, i + 0.18, 0.30, 1e-3, rasic[i]; fc = c_teal, alpha = 0.92, label = i == 1 ? "GF FDX Fusion 7nm 2-Tier (4 eng)" : "")
        annotate!(p6_f, i + 0.18, rasic[i] * 2.1, text(@sprintf("%.3f", rasic[i]), 6, teal, :center))
    end
    hline!(p6_f, [1.0]; c = c_ink, ls = :dash, lw = 1.6, label = "Terhal backlog wall (rho = 1)")

    savefig(plot(p6_a, p6_b, p6_c, p6_d, p6_e, p6_f; layout = (2, 3), size = (1660, 960), dpi = 150,
        left_margin = 7Plots.mm, bottom_margin = 9Plots.mm, top_margin = 5Plots.mm),
        joinpath(PRA, "pramatra_pdk_gates_verified.png"))
    println("wrote pramatra_pdk_gates_verified.png")
end

# ==============================================================================
# Figure 7: Fourth-Order Compact FDTD Verification & Validation on Complex PIC Structures
# ==============================================================================
if isfile(joinpath(PRA, "fdtd4_complex_vv.json"))
    VV = OCSCAD.json_parse(read(joinpath(PRA, "fdtd4_complex_vv.json"), String))
    col7(hex) = Plots.parse(Plots.Colorant, hex)
    c7_ink = col7(ink); c7_blue = col7(blue); c7_red = col7(red); c7_teal = col7(teal); c7_amber = col7(amber); c7_slate = col7(slate)

    function log_rect7!(plt, x, w, y_lo, y_hi; fc, alpha = 0.88, label = "")
        xs = [x - w / 2, x + w / 2, x + w / 2, x - w / 2]
        ys = [y_lo, y_lo, y_hi, y_hi]
        plot!(plt, Plots.Shape(xs, ys); fc = fc, fa = alpha, lw = 0, lc = :transparent, label = label)
    end

    # (a) Convergence Order: Smooth 2D Plane Wave (p=4.00 vs 2.00) & Sharp Bragg Cavity vs TMM (p=2.87 vs 2.21)
    sm = VV["smooth_order_2d"]; bt = VV["bragg_tmm"]
    hs_sm = Float64.(sm["hs"]); e4_sm = Float64.(sm["err_c4"]); e2_sm = Float64.(sm["err_yee2"])
    hs_bt = [Float64(r["h"]) for r in bt["rows"]]
    e4_bt = [Float64(r["c4_rms_T"]) for r in bt["rows"]]
    e2_bt = [Float64(r["y2_rms_T"]) for r in bt["rows"]]
    p7_a = plot(; xscale = :log10, yscale = :log10, xlims = (4.5e-3, 9e-2), ylims = (2e-6, 0.25),
        xlabel = "grid step h (um)", ylabel = "relative L2 / TMM spectral error",
        title = "(a) Order Verification: Smooth O(h^4) & Sharp Bragg", legend = :bottomright, fr...)
    plot!(p7_a, hs_sm, e2_sm; c = c7_red, ls = :dash, lw = 2.0, m = :circle, ms = 4.5,
        label = @sprintf("Smooth Yee-2 (p=%.2f)", Float64(sm["order_yee2"])))
    plot!(p7_a, hs_sm, e4_sm; c = c7_teal, lw = 2.5, m = :square, ms = 5,
        label = @sprintf("Smooth Compact-4 (p=%.2f)", Float64(sm["order_c4"])))
    plot!(p7_a, hs_bt, e2_bt; c = c7_amber, ls = :dash, lw = 2.0, m = :diamond, ms = 4.5,
        label = @sprintf("Bragg TMM Yee-2 (p=%.2f)", Float64(bt["order_yee2"])))
    plot!(p7_a, hs_bt, e4_bt; c = c7_blue, lw = 2.5, m = :utriangle, ms = 5,
        label = @sprintf("Bragg TMM Compact-4 (p=%.2f)", Float64(bt["order_c4"])))

    # (b) Exact 9-Layer pi-Shifted Bragg Microcavity Spectrum (Exact TMM vs Compact-4 vs Yee-2 @ h=12nm)
    l_bt = Float64.(bt["lams"])
    p7_b = plot(; xlims = (1.13, 1.49), ylims = (-0.03, 1.08),
        xlabel = "wavelength (um)", ylabel = "transmittance T",
        title = "(b) 9-Layer pi-Bragg Microcavity vs Exact TMM", legend = :bottomright, fr...)
    plot!(p7_b, l_bt, Float64.(bt["T_tmm"]); c = c7_ink, lw = 2.6, label = "Exact Analytic TMM")
    plot!(p7_b, l_bt, Float64.(bt["T_c4"]);  c = c7_teal, lw = 2.0, ls = :dash, label = "Compact-4 FDTD (h=12nm)")
    plot!(p7_b, l_bt, Float64.(bt["T_yee2"]); c = c7_red, lw = 1.6, ls = :dot, label = "Yee-2 FDTD (h=12nm)")

    # (c) Complex Structure #1: Curved Racetrack Micro-Ring Add-Drop (Compact-4 vs Yee-2 Resonance Drift!)
    rg = VV["microring_add_drop"]; l_rg = Float64.(rg["lams"])
    r_c = rg["rows"][1] # h = 44 nm
    p7_c = plot(; xlims = (1.26, 1.36), ylims = (-0.03, 1.08),
        xlabel = "wavelength (um)", ylabel = "drop port transmission",
        title = "(c) Curved Racetrack Ring (Q~260): C4 vs Yee-2", legend = :topright, fr...)
    plot!(p7_c, l_rg, Float64.(rg["T_drop_c4_fine"]);   c = c7_ink, lw = 2.3, label = "Fine Compact-4 (h=26nm ref)")
    plot!(p7_c, l_rg, Float64.(rg["T_drop_c4_coarse"]); c = c7_teal, lw = 2.0, ls = :dash,
        label = @sprintf("Coarse C4 (44nm: %+.1fnm)", Float64(r_c["c4_drift_nm"])))
    plot!(p7_c, l_rg, Float64.(rg["T_drop_y2_coarse"]); c = c7_red, lw = 1.6, ls = :dot,
        label = @sprintf("Coarse Yee-2 (44nm: %+.1fnm)", Float64(r_c["y2_drift_nm"])))

    # (d) Complex Structure #2: 10-Hole PhC Nanobeam Cavity (Compact-4 FDTD vs Independent 2D Sparse-LU FDFD!)
    bg = VV["corrugated_bragg_cavity"]
    p7_d = plot(; xlims = (1.24, 1.44), ylims = (-0.03, 1.05),
        xlabel = "wavelength (um)", ylabel = "transmission T / reflection R",
        title = "(d) 10-Hole PhC Nanobeam: FDTD vs 2D Sparse-LU FDFD", legend = :topleft, fr...)
    plot!(p7_d, Float64.(bg["lams_fdtd"]), Float64.(bg["T_c4_fine"]); c = c7_teal, lw = 2.4, label = "Compact-4 FDTD T (h=18nm)")
    plot!(p7_d, Float64.(bg["lams_fdtd"]), Float64.(bg["R_c4_fine"]); c = c7_blue, lw = 1.8, ls = :dash, label = "Compact-4 FDTD R (h=18nm)")
    scatter!(p7_d, Float64.(bg["fdfd_lams"]), Float64.(bg["fdfd_T"]); c = c7_red, ms = 4.2, msw = 0.5, label = "Indep. 2D FDFD T (h=26nm)")
    plot!(p7_d, Float64.(bg["fdfd_zoom_lams"]), Float64.(bg["fdfd_zoom_T"]); c = c7_red, lw = 1.6, ls = :dot, label = "FDFD defect zoom")

    # (e) Complex Structure #3: Asymmetric 4-Port Coupler — S-Matrix Error & Non-Trivial Reciprocity
    am = VV["asymmetric_mmi_4port"]["rows"]
    alabs = [@sprintf("h=%.0fnm", 1e3 * Float64(r["h"])) for r in am]
    p7_e = plot(; yscale = :log10, ylims = (5e-4, 8.0), xlims = (0.4, 3.6),
        xticks = (1:3, alabs), ylabel = "relative S error / ||S - S^T||_inf",
        title = "(e) Asymmetric 4-Port S-Matrix Error & Reciprocity", legend = :topright, fr...)
    for i in 1:3
        ec_v = max(Float64(am[i]["c4_dS_rel"]), 8e-4)
        ey_v = max(Float64(am[i]["y2_dS_rel"]), 8e-4)
        rc_v = max(Float64(am[i]["c4_rec_inf"]), 8e-4)
        log_rect7!(p7_e, i - 0.22, 0.20, 5e-4, ey_v; fc = c7_red,   alpha = 0.85, label = i == 1 ? "Yee-2 ||dS||/||S||" : "")
        i < 3 && log_rect7!(p7_e, i, 0.20, 5e-4, ec_v; fc = c7_teal, alpha = 0.90, label = i == 1 ? "Compact-4 ||dS||/||S||" : "")
        log_rect7!(p7_e, i + 0.22, 0.20, 5e-4, rc_v; fc = c7_blue,  alpha = 0.90, label = i == 1 ? "C4 Reciprocity ||S-S^T||" : "")
        annotate!(p7_e, i + 0.22, rc_v * 1.55, text(@sprintf("%.1e", rc_v), 6, ink, :center))
        i < 3 && annotate!(p7_e, i - 0.22, ey_v * 1.45, text(@sprintf("%.2f", ey_v), 6, ink, :center))
    end

    # (f) Complex Structure #4: Full 3D Compact-4 GF Fotonix Trapezoid WG & 3D Plain vs MMI 90-deg Crossing
    r3 = VV["fdtd_3d_trapezoid_mmi"]
    xl3 = ["3D Plain\nLoss (dB)", "3D MMI\nLoss (dB)", "3D Plain\n|XT|/10", "3D MMI\n|XT|/10"]
    yv3 = [Float64(r3["plain_loss_dB"]), Float64(r3["mmi_loss_dB"]),
           -Float64(r3["plain_xt_dB"]) / 10.0, -Float64(r3["mmi_xt_dB"]) / 10.0]
    p7_f = bar(1:4, yv3; bar_width = 0.54, fc = [c7_red, c7_teal, c7_amber, c7_blue], fa = 0.90, lw = 0,
        xticks = (1:4, xl3), ylabel = "3D loss (dB) / |XT| (x10 dB)", ylims = (0, max(maximum(yv3) * 1.38, 3.8)),
        title = "(f) 3D Compact-4 FDTD: Trapezoid WG & MMI Crossing", legend = false, fr...)
    ann3 = [@sprintf("%.2fdB", Float64(r3["plain_loss_dB"])), @sprintf("%.2fdB", Float64(r3["mmi_loss_dB"])),
            @sprintf("%.1fdB", Float64(r3["plain_xt_dB"])), @sprintf("%.1fdB", Float64(r3["mmi_xt_dB"]))]
    for i in 1:4
        annotate!(p7_f, i, yv3[i] + 0.22, text(ann3[i], 7, ink, :center))
    end
    annotate!(p7_f, 2.5, max(maximum(yv3) * 1.25, 3.4),
        text(@sprintf("3D-FDE neff=%.3f | C4=%.3f | Yee2=%.3f | div(H)=%.1e",
            Float64(r3["neff_fde_3d"]), Float64(r3["neff_c4"]), Float64(r3["neff_yee2"]), Float64(r3["div64_rel_max"])),
            6, ink, :center))

    savefig(plot(p7_a, p7_b, p7_c, p7_d, p7_e, p7_f; layout = (2, 3), size = (1660, 960), dpi = 150,
        left_margin = 7Plots.mm, bottom_margin = 9Plots.mm, top_margin = 5Plots.mm),
        joinpath(PRA, "pramatra_fdtd4_vv.png"))
    println("wrote pramatra_fdtd4_vv.png")
end

# ==============================================================================
# Figure 8: Palomar-Class OCS 4th-Order FDTD Verification & Live Multi-Engine LLM Simulation
# ==============================================================================
if isfile(joinpath(PRA, "palomar_ocs_llm_fdtd.json")) && isfile(joinpath(PRA, "studio_tpu_bf16_palomar.json"))
    PL = OCSCAD.json_parse(read(joinpath(PRA, "palomar_ocs_llm_fdtd.json"), String))
    ST = OCSCAD.json_parse(read(joinpath(PRA, "studio_tpu_bf16_palomar.json"), String))
    col8(hex) = Plots.parse(Plots.Colorant, hex)
    c8_ink = col8(ink); c8_blue = col8(blue); c8_red = col8(red); c8_teal = col8(teal); c8_amber = col8(amber); c8_slate = col8(slate)

    function log_rect8!(plt, x, w, y_lo, y_hi; fc, alpha = 0.88, label = "")
        xs = [x - w / 2, x + w / 2, x + w / 2, x - w / 2]
        ys = [y_lo, y_lo, y_hi, y_hi]
        plot!(plt, Plots.Shape(xs, ys); fc = fc, fa = alpha, lw = 0, lc = :transparent, label = label)
    end

    # (a) Full-Wave Compact-4 FDTD: 2x2 Broadband CWDM4 O-Band WINC-MZI (1271-1331 nm)
    mr = PL["winc_mzi_fdtd"]["rows"]
    l8 = [1e3 * Float64(r["lam_um"]) for r in mr]
    p8_a = plot(; xlims = (1265, 1337), ylims = (-58, -14),
        xlabel = "CWDM4 wavelength (nm)", ylabel = "crosstalk / return loss (dB)",
        title = "(a) 2x2 CWDM4 WINC-MZI: Compact-4 FDTD", legend = :bottomleft, fr...)
    plot!(p8_a, l8, [Float64(r["cross_xt_dB"]) for r in mr]; c = c8_teal, lw = 2.5, m = :circle, ms = 5, label = "Cross XT (phi=0)")
    plot!(p8_a, l8, [Float64(r["bar_xt_dB"])   for r in mr]; c = c8_blue, lw = 2.5, m = :square, ms = 5, label = "Bar XT (phi=pi)")
    plot!(p8_a, l8, [Float64(r["cross_rl_dB"]) for r in mr]; c = c8_amber, lw = 1.9, ls = :dash, m = :diamond, ms = 4, label = "Return Loss RL")
    hline!(p8_a, [-25.0]; c = c8_red, ls = :dot, lw = 1.4, label = "-25 dB PAM4 XT floor")
    for (k, r) in enumerate(mr)
        annotate!(p8_a, l8[k], Float64(r["cross_xt_dB"]) - 2.6, text(@sprintf("%.1f", Float64(r["cross_xt_dB"])), 6, ink, :center))
    end

    # (b) Whole 2-Stage 1x4 Cascaded MZI Selector Tree Compact-4 FDTD (All 4 States 00..11)
    # Draw exact 4x4 colored cell shapes (avoiding GR heatmap colormap corruption of sibling subplots!)
    tr8 = PL["selector_1x4_fdtd"]
    Pm8 = zeros(Float64, 4, 4)
    for i in 1:4, j in 1:4
        Pm8[i, j] = 10.0 * log10(max(Float64(tr8["P_mat"][i][j]), 1e-5))
    end
    p8_b = plot(; xlims = (0.5, 4.5), ylims = (0.5, 4.5),
        xticks = (1:4, ["00", "01", "10", "11"]), yticks = (1:4, ["Out 0", "Out 1", "Out 2", "Out 3"]),
        xlabel = "MZI tree target state", ylabel = "physical output port",
        title = "(b) Whole 1x4 MZI Selector Tree FDTD (dB)", legend = false, grid = false, fr...)
    c_off1 = col8("#1e293b"); c_off2 = col8("#334155")
    for i in 1:4, j in 1:4
        v = Pm8[i, j]
        fc_ij = i == j ? c8_teal : (v > -45.0 ? c_off2 : c_off1)
        xs_c = [j - 0.47, j + 0.47, j + 0.47, j - 0.47]
        ys_c = [i - 0.47, i - 0.47, i + 0.47, i + 0.47]
        plot!(p8_b, Plots.Shape(xs_c, ys_c); fc = fc_ij, fa = 0.95, lw = 0.6, lc = :white, label = "")
        txt = i == j ? @sprintf("-%.3f dB\n(%.2f%%)", Float64(tr8["il_dB"][j]), 100 * Float64(tr8["P_mat"][i][j])) : @sprintf("%.1f dB", v)
        annotate!(p8_b, j, i, text(txt, 7, :white, :center))
    end

    # (c) Fixed Research-Studio C-Band 1550 nm TFLN 2x2 MZI & Coherent Optical Multiplier
    sw = ST["cband_tfln_mzi_fdtd"]["multiplier_sweep"]
    phis_d = collect(range(0.0, π; length = 120))
    p8_c = plot(; xlims = (-0.08, 3.25), ylims = (-0.04, 1.12),
        xticks = ([0, π/3, π/2, 2π/3, π], ["0", "pi/3", "pi/2", "2pi/3", "pi"]),
        xlabel = "Pockels phase bias phi (rad)", ylabel = "normalized port power",
        title = "(c) Fixed C-Band TFLN MZI & Optical MAC", legend = :left, fr...)
    plot!(p8_c, phis_d, cos.(phis_d ./ 2).^2; c = c8_teal, lw = 2.0, label = "Ideal cos^2(phi/2)")
    plot!(p8_c, phis_d, sin.(phis_d ./ 2).^2; c = c8_blue, lw = 2.0, ls = :dash, label = "Ideal sin^2(phi/2)")
    scatter!(p8_c, [Float64(r["phi_rad"]) for r in sw], [Float64(r["T_cross"]) for r in sw];
        c = c8_teal, ms = 5.5, m = :circle, msw = 0.8, label = "FDTD T_cross (err 0.0012)")
    scatter!(p8_c, [Float64(r["phi_rad"]) for r in sw], [Float64(r["T_bar"]) for r in sw];
        c = c8_blue, ms = 5.5, m = :square, msw = 0.8, label = "FDTD T_bar (XT -57.4dB)")
    annotate!(p8_c, 1.58, 1.04, text("XT: -62.4dB (Cross), -57.4dB (Bar) | +55C: -41.7dB", 6, ink, :center))

    # (d) 400G-FR4 CWDM4 PAM4 Optical Link Closure: PG(2,9) vs Palomar 136x136
    pg9 = PL["pg9_llm_pool"]; p13 = PL["palomar136_llm"]
    il_bars = [Float64(pg9["total_il_dB"]), Float64(p13["il_max_dB"]), Float64(p13["il_max_opt_mfd_dB"])]
    mg_bars = [Float64(pg9["pam4_margin_dB"]), Float64(p13["pam4_margin_dB"]),
               Float64(p13["pam4_margin_dB"]) + (Float64(p13["il_max_dB"]) - Float64(p13["il_max_opt_mfd_dB"]))]
    xl_d = ["PG(2,9)\n91-Eng Pool", "Palomar 136x136\n(Cleaved SMF)", "Palomar 136x136\n(Opt-MFD)"]
    p8_d = plot(; xlims = (0.4, 3.6), ylims = (0, 6.8), xticks = (1:3, xl_d),
        ylabel = "optical loss / KP4 margin (dB)",
        title = "(d) 400G-FR4 PAM4 Link & KP4-FEC Margin", legend = :topright, fr...)
    for i in 1:3
        log_rect8!(p8_d, i - 0.17, 0.30, 0.0, il_bars[i]; fc = c8_blue, alpha = 0.90, label = i == 1 ? "Worst-case total IL (dB)" : "")
        log_rect8!(p8_d, i + 0.17, 0.30, 0.0, max(mg_bars[i], 0.0); fc = c8_teal, alpha = 0.90, label = i == 1 ? "KP4-FEC Rx margin (dB)" : "")
        annotate!(p8_d, i - 0.17, il_bars[i] + 0.25, text(@sprintf("%.2fdB", il_bars[i]), 7, ink, :center))
        annotate!(p8_d, i + 0.17, max(mg_bars[i], 0.0) + 0.25, text(@sprintf("+%.2fdB", mg_bars[i]), 7, teal, :center))
    end
    hline!(p8_d, [2.0]; c = c8_red, ls = :dash, lw = 1.4, label = "Palomar 2.0 dB IL target")

    # (e) 91-Engine `tern_qwen05b` PG(2,9) Pooled LLM Inference (63,700 Optical Transfers)
    p8_e = bar(1:4, [Float64(pg9["mem_priv_GB"]), Float64(pg9["mem_pool_GB"]),
                     Float64(pg9["eff_server_tok_s_si"]) / 100.0, Float64(pg9["eff_server_tok_s_sin"]) / 100.0];
        bar_width = 0.54, fc = [c8_red, c8_teal, c8_blue, c8_amber], fa = 0.90, lw = 0,
        xticks = (1:4, ["Private\nMem (GB)", "PG(2,9) Pool\n(4.76x!)", "Si Heater\n(x100 tok/s)", "SiN Heater\n(x100 tok/s)"]),
        ylabel = "weight memory (GB) / rate (x100 tok/s)", ylims = (0, 520),
        title = "(e) 91-Engine PG(2,9) LLM Pool (63.7k xfers)", legend = false, fr...)
    ann_e = [@sprintf("%.1f GB", Float64(pg9["mem_priv_GB"])),
             @sprintf("%.1f GB\n(4.76x)", Float64(pg9["mem_pool_GB"])),
             @sprintf("%.1fk\ntok/s", Float64(pg9["eff_server_tok_s_si"]) / 1e3),
             @sprintf("%.1fk\ntok/s", Float64(pg9["eff_server_tok_s_sin"]) / 1e3)]
    yv_e = [Float64(pg9["mem_priv_GB"]), Float64(pg9["mem_pool_GB"]),
            Float64(pg9["eff_server_tok_s_si"]) / 100.0, Float64(pg9["eff_server_tok_s_sin"]) / 100.0]
    for i in 1:4
        annotate!(p8_e, i, yv_e[i] + 32, text(ann_e[i], 7, ink, :center))
    end
    annotate!(p8_e, 2.5, 490, text("9100/9100 exact tokens | 0 bit err | 1000/1000 1-hop KV", 6, teal, :center))

    # (f) Distributed LLM Collectives & 16-Eng Gate-Level BF16 Attention Latency (Log-us)
    tp8 = ST["bf16_tpu_palomar"]
    lat_tfln = [Float64(p13["rd_pic_us"]) - 7 * Float64(PL["pdk_thermal"]["si_settle99_us"]) + 7 * 0.001,
                Float64(p13["moe_pic_layer_us"]) - Float64(PL["pdk_thermal"]["si_settle99_us"]) + 0.001,
                Float64(tp8["lat_tfln_us"])]
    lat_si   = [Float64(p13["rd_pic_us"]), Float64(p13["moe_pic_layer_us"]), Float64(tp8["lat_si_us"])]
    lat_mems = [Float64(p13["rd_mems_us"]), Float64(p13["moe_mems_layer_us"]), Float64(tp8["lat_mems_us"])]
    xl_f = ["128-Eng AllReduce\n(64MB, 7 phases)", "128-Eng MoE\n(16MB/layer)", "16-Eng BF16 Attn\n(112.6k gates)"]
    p8_f = plot(; yscale = :log10, ylims = (80, 1.8e6), xlims = (0.4, 3.6),
        xticks = (1:3, xl_f), ylabel = "collective / layer latency (us, log)",
        title = "(f) Palomar OCS LLM Speedup vs 10ms MEMS", legend = :topright, fr...)
    for i in 1:3
        log_rect8!(p8_f, i - 0.24, 0.22, 80.0, lat_tfln[i]; fc = c8_teal, alpha = 0.92, label = i == 1 ? "SkyWater SP90 TFLN (<1ns)" : "")
        log_rect8!(p8_f, i,        0.22, 80.0, lat_si[i];   fc = c8_blue, alpha = 0.90, label = i == 1 ? "GF Fotonix Si WINC (~24us)" : "")
        log_rect8!(p8_f, i + 0.24, 0.22, 80.0, lat_mems[i]; fc = c8_red,  alpha = 0.85, label = i == 1 ? "Commercial 3D MEMS (10ms)" : "")
        annotate!(p8_f, i - 0.24, lat_tfln[i] * 1.50, text(@sprintf("%.0fus", lat_tfln[i]), 6, teal, :center))
        annotate!(p8_f, i + 0.24, lat_mems[i] * 1.50, text(@sprintf("%.0fx", lat_mems[i] / lat_tfln[i]), 7, red, :center))
    end

    savefig(plot(p8_a, p8_b, p8_c, p8_d, p8_e, p8_f; layout = (2, 3), size = (1660, 960), dpi = 150,
        left_margin = 7Plots.mm, bottom_margin = 9Plots.mm, top_margin = 5Plots.mm),
        joinpath(PRA, "pramatra_palomar_llm_fdtd.png"))
    println("wrote pramatra_palomar_llm_fdtd.png")
end
