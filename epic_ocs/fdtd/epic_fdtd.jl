# FDTD study of the photonic parts. julia epic_fdtd.jl STAGE...   stages: conv cross corner ler guide mzi homodyne shg | all.   On the shared GPU host: ./gpu.sh epic_fdtd.jl all
# Writes out/<stage>.txt (tab separated, header line) and out/*.map (field maps for pictures.jl).
include("parts.jl"); mkpath("out")
if BACKEND isa CPU; else; CUDA.allowscalar(false); end
table(f, name, head) = open("out/$name.txt", "w") do io; println(io, head); f((a...) -> (l = join([x isa AbstractFloat ? @sprintf("%.6g", x) : string(x) for x in a], "\t"); println(io, l); println(name, "  ", l); flush(io))); end
free!() = (GC.gc(); BACKEND isa CPU || CUDA.reclaim())
nrm(r, k, o) = r.P[k][o] / r.P[k]["in1"]
batches(v, n) = [v[i:min(i + n - 1, end)] for i in 1:n:length(v)]
const D = Dict("1x2" => (M12, [0.0]), "2x2" => (M22, [M22.yo]))
const OLD = Dict("1x2" => ((W = 7.0, L = 30.0, yo = 2.5, wt = 1.0), [0.0]), "2x2" => ((W = 8.0, L = 60.0, yo = 2.5, wt = 1.0), [2.5]))
function split_rows(row, tag, name, cases; h = 0.05, extra...)
    for b in batches(cases, 8)
        ps = [coupler(D[name][1]; yin = D[name][2], c...) for c in b]; r = solve([p[1] for p in ps], ps[1][2], ps[1][3]; h = h, passes = 1.5)
        for (k, c) in enumerate(b); u, d = nrm(r, k, "out1"), nrm(r, k, "out2"); g(s, z) = get(c, s, z)
            row(tag, name, g(:dw, 0.0), g(:dt, 0.0), g(:dT, 0.0), g(:lam, 1.31), g(:sigma, 0.0), g(:seed, 0), u, d, angle(r.A[k]["out1"] / r.A[k]["out2"]) * 180 / π, pic_dB(u + d), r.B[k]["in1"] / r.P[k]["in1"], r.settled / sqrt(r.P[k]["in1"]))
        end; free!()
    end
end
const HEAD = "case\tpart\tdw_um\tdt_um\tdT_K\tlambda_um\tsigma_um\tseed\tup\tdown\tphase_deg\tloss_dB\tback\tsettled"
function conv()                                                # drawn couplers, new couplers, three grids
    table("conv", "part\th_um\tup\tdown\tphase_deg\tsum") do row
        for (tag, tb) in (("old", OLD), ("new", D)), n in ("1x2", "2x2"), h in (tag == "old" ? (0.05,) : (0.05, 0.04, 1 / 30))
            p, Lx, Ly = coupler(tb[n][1]; yin = tb[n][2]); r = solve([p], Lx, Ly; h = h, passes = 1.5); u, d = nrm(r, 1, "out1"), nrm(r, 1, "out2")
            row("$tag $n", h, u, d, angle(r.A[1]["out1"] / r.A[1]["out2"]) * 180 / π, u + d); h == 0.05 && save_map("out/$(tag)_$n.map", r.fields[:, :, 1], r.core[:, :, 1], h); free!()
        end end
end
"Crossing whose arms widen parabolically from w to wm over the half length l."
function crossing(wm, l; dw = 0.0, dt = 0.0, dT = 0.0, lam = 1.31, S = 28.0)
    n, c = index(; lam = lam, t = 0.4 + dt, dT = dT); hw(u) = (1.0 + dw + (abs(u) < l ? (wm - 1) * (1 - (u / l)^2) : 0.0)) / 2; c0 = S / 2
    Part(inside = (x, y) -> abs(y - c0) <= hw(x - c0) || abs(x - c0) <= hw(y - c0), ncore = n, nclad = c, lam = lam, src = [(Guide(2.5, c0, 1.0 + dw), 1.0 + 0im)], mon = ["in1" => Guide(4.0, c0, 1.0 + dw), "out" => Guide(S - 3.0, c0, 1.0 + dw)])
end
function cross()                                               # design of the waveguide crossing, then its corners
    S = 28.0; best = (-1.0, 1.0, 1.0); one(row, tag, cs) = for b in batches(cs, 16)
        ps = [crossing(c.wm, c.l; dw = get(c, :dw, 0.0), dt = get(c, :dt, 0.0), dT = get(c, :dT, 0.0), lam = get(c, :lam, 1.31)) for c in b]; r = solve(ps, S, S; passes = 1.8)
        for (k, c) in enumerate(b); t = nrm(r, k, "out"); x = vpower(r, k, ps[k], S / 2, S - 3.0, 1.0 + get(c, :dw, 0.0)) / r.P[k]["in1"]
            row(tag, c.wm, c.l, get(c, :dw, 0.0), get(c, :dt, 0.0), get(c, :dT, 0.0), get(c, :lam, 1.31), t, pic_dB(t), pic_dB(x), pic_dB(r.B[k]["in1"] / r.P[k]["in1"])); tag == "scan" && t > best[1] && (best = (t, c.wm, c.l)); end
        tag == "map" && for k in eachindex(b); save_map("out/cross_$k.map", r.fields[:, :, k], r.core[:, :, k], 0.05); end; free!(); end
    table("cross", "case\tw_mid_um\tl_um\tdw_um\tdt_um\tdT_K\tlambda_um\tthrough\tloss_dB\tcrosstalk_dB\tback_dB") do row
        one(row, "scan", vec([(wm = wm, l = Float64(l)) for wm in 1.4:0.2:2.8, l in 2:9])); w, l = best[2:3]
        one(row, "scan", vec([(wm = w + a, l = l + b) for a in -0.1:0.1:0.1, b in -0.5:0.5:0.5])); w, l = best[2:3]
        one(row, "map", [(wm = 1.0, l = 1.0), (wm = w, l = l)])
        one(row, "corner", [[(wm = w, l = l, dw = a, dt = b, dT = T) for a in (-0.03, 0.03) for b in (-0.02, 0.02) for T in (-67.0, 98.0)]; [(wm = w, l = l, lam = x) for x in (1.271, 1.291, 1.331)]])
    end
end
function corner()                                              # width +-30 nm, thickness +-20 nm, -40 .. 125 C, the four CWDM lines
    cs = [[(;)]; [(dw = s,) for s in (-0.03, 0.03)]; [(dt = s,) for s in (-0.02, 0.02)]; [(dT = T,) for T in (-67.0, 58.0, 98.0)]; [(lam = l,) for l in (1.271, 1.291, 1.331)];
          [(dw = a, dt = b, dT = T) for (a, b, T) in ((-0.03, -0.02, -67.0), (-0.03, -0.02, 98.0), (0.03, 0.02, -67.0), (0.03, 0.02, 98.0), (-0.03, 0.02, 98.0))]]
    table("corner", HEAD) do row; for n in ("1x2", "2x2"); split_rows(row, "corner", n, cs); end; end
end
ler() = table("ler", HEAD) do row; for n in ("1x2", "2x2"); split_rows(row, "ler", n, [(sigma = s, seed = q) for s in (0.001, 0.002, 0.004) for q in 1:8]); end; end
function guide()                                               # straight guide 60 um: scattering loss and phase error of rough edges
    L = 72.0; n, c = index(); cs = [[(0.0, 1)]; [(s, q) for s in (0.004, 0.008) for q in 1:6]]
    table("guide", "sigma_um\tseed\tloss_dB_per_cm\tphase_rad_over_60um\tback") do row; ref = nothing
        for b in batches(cs, 7), _ in 1:1
            b = ref === nothing ? b : [[(0.0, 1)]; b]
            ps = [begin e1, e2 = rough(s, 0.05, 7q), rough(s, 0.05, 7q + 1); Part(inside = (x, y) -> between(y - 5, -0.5 + (x > 5 ? e1(x) : 0.0), 0.5 + (x > 5 ? e2(x) : 0.0)), ncore = n, nclad = c, src = [(Guide(2.5, 5.0, 1.0), 1.0 + 0im)], mon = ["in1" => Guide(4.0, 5.0, 1.0), "o" => Guide(L - 4.0, 5.0, 1.0)]) end for (s, q) in b]
            r = solve(ps, L, 10.0; h = 0.05, passes = 1.6); ref = 1; t0 = nrm(r, 1, "o"); a0 = r.A[1]["o"] / r.A[1]["in1"]
            for (k, (s, q)) in enumerate(b); s > 0 && row(s, q, -pic_dB(nrm(r, k, "o") / t0) / 60e-4, angle(r.A[k]["o"] / r.A[k]["in1"] / a0), r.B[k]["in1"] / r.P[k]["in1"]); end; free!()
        end end
end
const ARMF = 40.0
"Switch cell with short arms: the electro-optic phase of the 1300 um arm is put into 40 um (index change scaled up)."
function cell(phi)
    n, c = index(); yc = 6.0; x1 = 6.0 + LT; x2 = x1 + M12.L; x3 = x2 + LT; x4 = x3 + ARMF + 20; x5 = x4 + LT; x6 = x5 + M22.L; x7 = x6 + LT; Lx = x7 + 6.0; dn = phi * 1.31 / (4π * ARMF)
    hg(x) = x < x1 ? 1 + 1.4 * clamp((x - 6) / LT, 0, 1) : x < x3 ? 2.4 - 1.4 * (x - x2) / LT : x < x4 ? 1.0 : x < x5 ? 1 + (x - x4) / LT : 1 + clamp((x7 - x) / LT, 0, 1)
    yg(x) = x < x3 + 5 ? 1.5 : x > x4 - 5 ? 1.6 : 1.5 + 0.1 * (x - x3 - 5) / (x4 - x3 - 10)
    ins(x, y) = (u = y - yc; x < x1 ? abs(u) <= hg(x) / 2 : x <= x2 ? abs(u) <= M12.W / 2 : x5 <= x <= x6 ? abs(u) <= M22.W / 2 : abs(abs(u) - yg(x)) <= hg(x) / 2)
    Part(inside = ins, ncore = n, nclad = c, dn = (x, y) -> x3 + 10 <= x <= x3 + 10 + ARMF ? (y > yc ? dn : -dn) : 0.0, src = [(Guide(3.0, yc, 1.0), 1.0 + 0im)], mon = ["in1" => Guide(5.0, yc, 1.0), "out1" => Guide(Lx - 3.5, yc + 1.6, 1.0), "out2" => Guide(Lx - 3.5, yc - 1.6, 1.0)]), Lx, 2yc
end
mzi() = table("mzi", "phase_deg\tup\tdown\tup_dB\tdown_dB") do row
    ph = [-90.0, 90.0, 0.0, 45.0]; ps = [cell(deg2rad(p)) for p in ph]; r = solve([p[1] for p in ps], ps[1][2], ps[1][3]; passes = 1.5)
    for k in eachindex(ph); u, d = nrm(r, k, "out1"), nrm(r, k, "out2"); row(ph[k], u, d, pic_dB(u), pic_dB(d)); k <= 3 && save_map("out/mzi_$k.map", r.fields[:, :, k], r.core[:, :, k], 0.05); end; end
"Multiplier cell: a on the upper input, +-i b on the lower one; the two detectors read (a^2 + b^2)/2 +- a b, chopping b takes the rest out."
function homodyne()
    ab = [(15, 15), (15, 7), (15, 1), (7, 7), (3, 9), (1, 1), (0, 9), (12, 5)]; f = LT
    table("homodyne", "a\tb\tP1_plus\tP2_plus\tP1_minus\tP2_minus\tproduct_measured\terror_of_225") do row; res = []
        for sg in (1, -1)
            ps = [coupler(M22; yin = [1.6, -1.6], amp = [a / 15, sg * im * b / 15]) for (a, b) in ab]; r = solve([p[1] for p in ps], ps[1][2], ps[1][3]; passes = 1.5); push!(res, [(r.P[k]["out1"], r.P[k]["out2"]) for k in eachindex(ab)])
            for k in (1, 2, 7); save_map("out/hom_$(ab[k][1])_$(ab[k][2])_$(sg > 0 ? "p" : "m").map", r.fields[:, :, k], r.core[:, :, k], 0.05); end; free!()
        end
        m = [(res[1][k][1] - res[1][k][2] - res[2][k][1] + res[2][k][2]) for k in eachindex(ab)]; g = 225 / m[1]
        for (k, (a, b)) in enumerate(ab); row(a, b, res[1][k]..., res[2][k]..., m[k] * g, m[k] * g - a * b); end end
end
# ---------------------------------------------------------------- second harmonic in lithium niobate: suspended film, 0.6 um, light polarised along the c axis in the film plane
include("shg.jl")
function shg()
    table("shg", "poled\tE1_V_per_nm\tpower_ratio_end\tE2_end\tE2_theory_end\tperiod_um\tneff_w\tneff_2w\tn_seconds") do row; for (E, pol) in ((0.1, true), (0.2, true), (0.2, false))
        s = shg_run(E, pol); th, i2, a = shg_theory(s)
        pr = abs2(s.a2[i2] / a) * s.m2.neff / s.m1.neff * sum(abs2, s.m2.profile.(-1.4:0.01:1.4)) / sum(abs2, s.m1.profile.(-1.4:0.01:1.4))
        row(pol, a, pr, abs(s.a2[i2]), th[i2], s.per, s.m1.neff, s.m2.neff, s.secs); tag = "$(pol ? "poled" : "plain")_$(E)"
        open("out/shg_$tag.curve", "w") do io; for i in s.np+5:4:i2; println(io, (i - 1) * s.h - s.xs, "\t", abs(s.a1[i]), "\t", abs(s.a2[i]), "\t", th[i]); end; end
        E == 0.2 && for q in 1:2; save_map("out/shg_$(tag)_w$q.map", s.F[q], Float32.(s.dom), s.h; st = 1); end; free!()
    end; end
end
const STAGES = (conv = conv, cross = cross, corner = corner, ler = ler, guide = guide, mzi = mzi, homodyne = homodyne, shg = shg)
for s in (ARGS == ["all"] ? keys(STAGES) : Symbol.(ARGS)); t = @elapsed (try; STAGES[s](); catch e; println("STAGE $s FAILED: ", first(sprint(showerror, e, catch_backtrace()), 1500)); end); println("stage $s ", round(t), " s"); free!(); end
