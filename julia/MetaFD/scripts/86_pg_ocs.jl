# Palomar-class optical circuit switch as a photonic IC on a finite projective plane (src/pgocs.jl, src/pic2d.jl).
#   julia -t auto --project=. scripts/86_pg_ocs.jl SECTION
# SECTION:
#   plane       Singer difference sets, plane axioms, route compiler checks, conflict-free buckets, layout search
#   valid       mode source / monitor validation on straight guides (both 2D solvers), h convergence
#   interlayer  side-view FDTD: loss of a waveguide crossing on another layer vs gap (SiN/SiN, SiN/Si, Si/SiN)
#   dc          top-view FDTD: directional coupler vs length -> 3 dB coupler, Mach-Zehnder switch over the O band
#   crossing    top-view FDTD: in-plane 90-degree crossing, plain and tapered (multimode) designs
#   fabric      design space (q, ports per point, hub type), loss budget from the FDTD numbers in components.toml,
#               insertion-loss histogram of the selected 136 x 136 switch, comparison with monolithic fabrics
#   summary     concatenate results/pg_ocs/<section>.txt into summary.txt
#   all         every section in this order
# CPU only (the 2D component grids are small); writes results/pg_ocs/<section>.txt, components.toml and PNGs.
# Papers: Dhillon, Karmarkar, Ramakrishnan, Supercomputing Symposium '91 (projective-geometry architecture);
#         Urata et al., "Mission Apollo", arXiv:2208.10041 (Palomar OCS: 136 x 136, IL < 2 dB typ., RL -46 dB).
ENV["GKSwstype"] = "100"
using MetaFD, KernelAbstractions, LinearAlgebra, Printf, Statistics, Random, TOML, Plots
include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))
include(joinpath(@__DIR__, "..", "src", "pic2d.jl"))
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
using .PGOCS
const OUT = joinpath(@__DIR__, "..", "results", "pg_ocs"); mkpath(OUT)
const SECTION = isempty(ARGS) ? "plane" : ARGS[1]
const COMPF = joinpath(OUT, "components.toml")
const NPORT = 136                                    # Palomar: 136 x 136 after down-selection
logf = Ref{IOStream}()
say(a...) = (s = string(a...); println(s); println(logf[], s); flush(logf[]))
function section(f, name)
    logf[] = open(joinpath(OUT, "$name.txt"), "w")
    say("# ", name, "   CPU ", Threads.nthreads(), " threads   ", Libc.strftime("%Y-%m-%d %H:%M", time()))
    t = @elapsed f()
    say(@sprintf("[%s done in %.1f s]", name, t)); close(logf[])
end
"Merge key => value pairs into components.toml (the hand-over from the FDTD sections to the fabric section)."
function put_components(pairs::Pair...)
    d = isfile(COMPF) ? TOML.parsefile(COMPF) : Dict{String,Any}()
    for (k, v) in pairs; d[String(k)] = v; end
    open(io -> TOML.print(io, d; sorted = true), COMPF, "w")
end
fmt(v; d = 4) = join([@sprintf("%.*f", d, x) for x in v], " ")
dBs(v; d = 4) = join([@sprintf("%.*f", d, -pic_dB(x)) for x in v], " ")

# ---------------------------------------------------------------- plane
function sec_plane()
    say("Singer difference sets D (|D| = q+1, mod n = q^2+q+1); line k = k + D")
    say("   q    n   perfect   D")
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16)
        D = singer_difference_set(q); n = q^2 + q + 1
        say(@sprintf("  %2d  %3d   %-5s    %s", q, n, is_perfect_difference_set(D, n), q <= 9 ? string(D) : string(D[1:6])[1:end-1] * ", ...]"))
    end
    say("\nPG(2,13), one port per point: the any-to-any fabric with 183 ports and 183 hubs of 14 x 14")
    F = Fabric(13); P = F.P; n = P.n
    L = [points_on_line(P, k) for k in 0:n-1]
    say("  every pair of points on exactly one line: ", all(count(l -> i in l && j in l, L) == 1 for i in 0:n-1 for j in i+1:n-1))
    say("  every pair of lines meets in exactly one point: ", all(length(intersect(L[a], L[b])) == 1 for a in 1:n for b in a+1:n))
    rng = MersenneTwister(2208)
    nperm = 200; ok = 0; tc = 0.0; maxload = 0; nb = Int[]; bmax = Int[]
    for _ in 1:nperm
        perm = randperm(rng, F.N)
        tc += @elapsed pr = compile(F, perm)
        ok += verify(F, pr, perm)
        maxload = max(maxload, maximum(count(>=(0), pr.hub; dims = 2)))
        B = buckets(F, perm); push!(nb, length(B)); push!(bmax, maximum(length, values(B)))
    end
    say(@sprintf("  %d random permutations compiled and traced: %d correct; compile time %.1f us per permutation (%.0f ns per connection)",
                 nperm, ok, 1e6tc / nperm, 1e9tc / nperm / F.N))
    say("  largest number of connections on one hub: ", maxload, " of ", F.H, " terminals (mean load 1)")
    say(@sprintf("  conflict-free buckets (d1,d2): %d possible, %.1f used per permutation, largest bucket %d connections",
                 (P.q + 1)^2, mean(nb), maximum(bmax)))
    worst = collect(1:F.N); pr = compile(F, worst)
    say("  identity permutation (all same-point connections): verified ", verify(F, pr, worst))
    ec = element_counts(F)
    say("  elements: ", ec.selectors, " selector 1x2 + ", ec.hubs, " hubs x ", ec.hub_each, " = ", ec.total, " switch elements; ",
        ec.longhaul, " long-haul waveguides")
    say("\nTwo-column layout of the long-haul wiring: crossings per link (port, branch); search over point relabellings t and hub offsets c")
    say("   q   g  ports  links |  label order: max  mean |  min-max layout: t   c    max   mean |  min-sum layout: t   c    max   mean")
    for (q, g) in ((2, 20), (3, 11), (4, 7), (5, 5), (7, 3), (8, 2), (9, 2), (13, 1))
        F0 = Fabric(q; g = g); Fm = optimise_layout(q; g = g, objective = :max); Fs = optimise_layout(q; g = g, objective = :sum)
        say(@sprintf("  %2d  %2d   %4d  %5d |       %5d %7.1f |            %4d %3d  %5d %7.1f |            %4d %3d  %5d %7.1f", q, g, F0.N,
                     length(F0.xlong), maximum(F0.xlong), mean(F0.xlong), Fm.t, Fm.c, maximum(Fm.xlong), mean(Fm.xlong),
                     Fs.t, Fs.c, maximum(Fs.xlong), mean(Fs.xlong)))
        put_components("layout_max_q$(q)" => [Fm.t, Fm.c], "layout_sum_q$(q)" => [Fs.t, Fs.c])
    end
    say("  (a link crosses 30-55 % of all other links whatever the labelling: the incidence graph of a projective plane is an expander)")
end

# ---------------------------------------------------------------- valid
function sec_valid()
    nc = pic_soi_core()
    say(@sprintf("top-view core index (TE0 of a 220 nm Si slab in SiO2 at 1310 nm): %.5f", nc))
    say("straight guide, 10 um between monitors; neff from the three-plane monitor vs the analytic slab mode")
    say("  solver  h      lam    neff_fdtd  neff_slab   error      T-1        R")
    for (pol, n1, name) in ((:E, PIC_N_SIN, "Ez "), (:H, nc, "Hz ")), h in (0.04, 0.02, 0.0133)
        r = pic_straight(pol; n_core = n1, n_clad = PIC_N_SIO2, width = 0.4, L = 10.0, h = h)
        for (f, lam) in enumerate(PIC_OBAND)
            (f == 1 || f == 4) || continue
            say(@sprintf("  %s   %.4f  %.3f  %.5f    %.5f   %+.1e   %+.1e   %.1e", name, h, lam, r.neff_fdtd[f], r.neff_slab[f],
                         r.neff_fdtd[f] - r.neff_slab[f], r.T[f] - 1, r.R[f]))
        end
    end
end

# ---------------------------------------------------------------- interlayer
function sec_interlayer()
    gaps = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2]
    say("side view (Ez solver, TE slab mode of the bus layer), h = 20 nm, loss per crossing in dB at the CWDM4 wavelengths")
    say("the bus layer is a slab (no lateral confinement); the crossing guide of the other layer is seen end-on")
    say("`far` / `near`: output monitor 11 um / 6 um behind the crossing; their difference is the uncertainty of the modal projection")
    cases = (("SiN 0.4 bus under SiN 0.4 x 1.0 guide", "sin_sin", (;)),
             ("SiN 0.4 bus over Si 0.22 x 0.40 guide", "sin_si", (n_bar = PIC_N_SI, t_bar = 0.22, w_bar = 0.4)),
             ("Si 0.22 bus under SiN 0.4 x 1.0 guide", "si_sin", (n_bus = PIC_N_SI, t_bus = 0.22, L = 14.0)))
    for (name, key, kw) in cases
        r = pic_interlayer(gaps; h = 0.02, kw...)
        say("\n", name, @sprintf("   (reference member: T-1 = %+.1e, R = %.1e, residual %.1e)", maximum(abs, r.Tref .- 1),
                                 maximum(r.Rref), r.residual))
        say("  gap um    loss dB, far monitor @ 1271 1291 1311 1331 nm     near monitor                          reflection dB (worst)")
        for (k, g) in enumerate(gaps)
            say(@sprintf("   %.2f     %s     %s      %6.1f", g, dBs(r.T[:, k]; d = 5), dBs(r.Tnear[:, k]; d = 5), pic_dB(maximum(r.R[:, k]))))
        end
        worst(k) = max(maximum(-pic_dB.(r.T[:, k])), maximum(-pic_dB.(r.Tnear[:, k])))
        put_components("x_$(key)_gaps" => gaps, "x_$(key)_dB" => [worst(k) for k in eachindex(gaps)],
                       "x_$(key)_spread_dB" => [maximum(abs.(pic_dB.(r.T[:, k]) .- pic_dB.(r.Tnear[:, k]))) for k in eachindex(gaps)],
                       "x_$(key)_R_dB" => [pic_dB(maximum(r.R[:, k])) for k in eachindex(gaps)])
    end
    say("\ngrid convergence, SiN/SiN at gaps 0.6 and 0.8 um, 1311 nm (far / near monitor)")
    for h in (0.04, 0.03)
        r = pic_interlayer([0.6, 0.8]; h = h, lams = [1.311])
        say(@sprintf("   h = %.3f   loss %.5f / %.5f dB   and   %.5f / %.5f dB", h, -pic_dB(r.T[1, 1]), -pic_dB(r.Tnear[1, 1]),
                     -pic_dB(r.T[1, 2]), -pic_dB(r.Tnear[1, 2])))
    end
    say("   h = 0.020   see the table above (third wavelength column)")
end

# ---------------------------------------------------------------- dc
function sec_dc()
    nc = pic_soi_core()
    say(@sprintf("top view (Hz solver), core index %.4f, guides 0.40 um, gap 0.20 um, cosine S-bends 8 um long, ports 3 um apart, h = 20 nm", nc))
    Lcs = [0.0, 4.0, 8.0, 12.0]
    say("length sweep at h = 30 nm")
    r = pic_dc(Lcs; h = 0.03)
    say("  Lc um   cross @ 1271 1291 1311 1331        excess loss dB (1 - bar - cross)     R dB    iso dB")
    for (k, Lc) in enumerate(Lcs)
        ex = 1 .- (r.bar[:, k] .+ r.cross[:, k])
        say(@sprintf("  %5.1f   %s     %s    %6.1f  %6.1f", Lc, fmt(r.cross[:, k]), join([@sprintf("%+.4f", -pic_dB(1 - e)) for e in ex], " "),
                     pic_dB(maximum(r.R[:, k])), pic_dB(maximum(r.iso[:, k]))))
    end
    # per wavelength: kappa = sin^2(c0 + c1 Lc) (coupled-mode form; c0 is the contribution of the S-bends)
    ph = asin.(sqrt.(clamp.(r.cross, 0, 1)))                       # (nf, nLc); all lengths are below the first maximum
    fit = [[ones(length(Lcs)) Lcs] \ ph[f, :] for f in 1:size(ph, 1)]
    say("\n   lam     cross-over length Lpi um   bend-equivalent length um   3 dB length um")
    for (f, lam) in enumerate(PIC_OBAND)
        c0, c1 = fit[f]
        say(@sprintf("   %.3f        %6.2f                    %5.2f                  %6.2f", lam, π / (2c1), c0 / c1, (π / 4 - c0) / c1))
    end
    # band-balanced design: kappa(1271) + kappa(1331) = 1, i.e. the two phases add up to pi/2
    L3 = (π / 2 - fit[1][1] - fit[end][1]) / (fit[1][2] + fit[end][2])
    say(@sprintf("\n  band-balanced length (kappa(1271) + kappa(1331) = 1): Lc = %.2f um; check at h = 20 nm:", L3))
    r3 = pic_dc([L3]; h = 0.02)
    k = r3.cross[:, 1]; ex = 1 .- (r3.bar[:, 1] .+ r3.cross[:, 1])
    say(@sprintf("  coupler Lc = %.2f um: kappa = %s, excess loss dB = %s, R = %.1f dB, phase(cross/bar) = %s rad", L3, fmt(k),
                 join([@sprintf("%+.4f", -pic_dB(1 - e)) for e in ex], " "), pic_dB(maximum(r3.R)), fmt(r3.phase[:, 1]; d = 3)))
    say("\n  Mach-Zehnder 2x2 switch from two such couplers (arm loss from propagation is added in the fabric budget)")
    say("   lam     kappa    state dphi=0: cross IL dB, bar leak dB     state dphi=pi: bar IL dB, cross leak dB")
    ildc = [max(-pic_dB(1 - e), 0.0) for e in ex]; il0 = Float64[]; ilpi = Float64[]; xt = Float64[]
    for (f, lam) in enumerate(PIC_OBAND)
        m = pic_mzi(k[f]; il_dc = ildc[f])
        say(@sprintf("   %.3f   %.4f        %.4f        %6.1f                    %.4f        %6.1f", lam, k[f], -pic_dB(m.cross0),
                     pic_dB(m.bar0), -pic_dB(m.barpi), pic_dB(max(m.crosspi, 1e-12))))
        push!(il0, -pic_dB(m.cross0)); push!(ilpi, -pic_dB(m.barpi)); push!(xt, pic_dB(m.bar0))
    end
    put_components("dc_L3" => L3, "dc_kappa" => k, "dc_excess_dB" => ildc, "dc_R_dB" => pic_dB(maximum(r3.R)),
                   "mzi_il_cross_dB" => il0, "mzi_il_bar_dB" => ilpi, "mzi_xt_dB" => xt)
    say("\ngrid convergence of this coupler at 1311 nm")
    for h in (0.04, 0.03)
        rc = pic_dc([L3]; h = h, lams = [1.311])
        say(@sprintf("   h = %.3f   kappa %.4f   bar + cross %.5f", h, rc.cross[1, 1], rc.bar[1, 1] + rc.cross[1, 1]))
    end
    say(@sprintf("   h = %.3f   kappa %.4f   bar + cross %.5f", 0.02, k[3], r3.bar[3, 1] + r3.cross[3, 1]))
end

# ---------------------------------------------------------------- crossing
function sec_crossing()
    say("top view (Hz solver), 0.40 um guides, h = 20 nm; arms taper 0.40 -> wm over lt, then wm for lm to the centre")
    designs = [(wm = 0.4, lt = 1.0, lm = 1.0)]
    for wm in (1.2, 1.6), lm in (1.0, 2.0, 3.0); push!(designs, (wm = wm, lt = 3.0, lm = lm)); end
    say("coarse sweep at h = 30 nm (monitors 4.5 um or more from the tapers)")
    r = pic_crossing(designs; h = 0.03, lead = 4.5)
    say("   wm    lt    lm     IL dB @ 1271 1291 1311 1331        crosstalk dB (worst)   R dB (worst)")
    best = (Inf, 0)
    for (k, d) in enumerate(designs)
        il = maximum(-pic_dB.(r.T[:, k]))
        say(@sprintf("  %.2f  %.1f   %.1f    %s        %6.1f              %6.1f", d.wm, d.lt, d.lm, dBs(r.T[:, k]),
                     pic_dB(maximum(r.X[:, k])), pic_dB(maximum(r.R[:, k]))))
        k > 1 && il < best[1] && (best = (il, k))
    end
    d = designs[best[2]]
    say(@sprintf("\n  refinement around wm = %.2f, lm = %.1f", d.wm, d.lm))
    fine = [(wm = d.wm + dw, lt = 3.0, lm = d.lm + dl) for (dw, dl) in ((-0.2, 0.0), (0.2, 0.0), (0.0, -0.5), (0.0, 0.5), (0.0, 0.0))]
    say("at h = 30 nm")
    r2 = pic_crossing(fine; h = 0.03, lead = 4.5)
    b2 = (Inf, 0)
    for (k, dd) in enumerate(fine)
        il = maximum(-pic_dB.(r2.T[:, k]))
        say(@sprintf("  %.2f  %.1f   %.1f    %s        %6.1f              %6.1f", dd.wm, dd.lt, dd.lm, dBs(r2.T[:, k]),
                     pic_dB(maximum(r2.X[:, k])), pic_dB(maximum(r2.R[:, k]))))
        il < b2[1] && (b2 = (il, k))
    end
    rep = maximum(abs.(pic_dB.(r.T[:, best[2]]) .- pic_dB.(r2.T[:, end])))
    say(@sprintf("\n  repeatability: the design wm = %.2f, lm = %.1f was run in both batches (domains of different size): IL differs by up to %.3f dB.",
                 d.wm, d.lm, rep))
    say("  The two runs differ in domain size and in the registration of the crossing centre on the 30 nm grid: read the in-plane values as +- that much.")
    dd = fine[b2[2]]
    r2 = pic_crossing([dd]; h = 0.02, lead = 4.5); b2 = (maximum(-pic_dB.(r2.T[:, 1])), 1)
    say(@sprintf("\n  selected crossing at h = 20 nm: wm = %.2f, lt = %.1f, lm = %.1f (footprint %.1f um): IL = %s dB,", dd.wm, dd.lt, dd.lm,
                 2 * (dd.lt + dd.lm), dBs(r2.T[:, 1])))
    say(@sprintf("     worst over the band: IL %.4f dB, crosstalk %.1f dB, R %.1f dB", b2[1], pic_dB(maximum(r2.X[:, 1])), pic_dB(maximum(r2.R[:, 1]))))
    say(@sprintf("  plain crossing for comparison: IL <= %.3f dB, crosstalk <= %.1f dB", maximum(-pic_dB.(r.T[:, 1])), pic_dB(maximum(r.X[:, 1]))))
    put_components("x_inplane_dB" => b2[1], "x_inplane_xt_dB" => pic_dB(maximum(r2.X[:, b2[2]])),
                   "x_inplane_R_dB" => pic_dB(maximum(r2.R[:, b2[2]])), "x_inplane_design" => [dd.wm, dd.lt, dd.lm],
                   "x_plain_dB" => maximum(-pic_dB.(r.T[:, 1])), "x_inplane_repeat_dB" => rep)
end

# ---------------------------------------------------------------- fabric
"Loss (dB) from stage / crossing counts and `nw` multilayer wiring regions (4 layer transitions each); no propagation."
count_il(B::Budget, st, xd, xl, nw) = 2B.il_fiber + st * B.il_mzi + xd * B.il_x_hub + xl * B.il_x_long + 4nw * B.il_via
const PG_CFGS = [(2, 20), (3, 11), (4, 7), (5, 5), (7, 3), (8, 2), (9, 2), (13, 1)]

"Best of the candidate layouts of one (q, g, hub) under budget B: lowest worst-case loss of the down-selected switch."
function best_fabric(C, B::Budget, q, g, hub)
    cands = unique([(1, 0), Tuple(get(C, "layout_max_q$q", [1, 0])), Tuple(get(C, "layout_sum_q$q", [1, 0]))])
    best = nothing
    for (t, c) in cands
        F = Fabric(q; g = g, hub = hub, t = t, c = c)
        IL = il_matrix(F, B); rows, cols = downselect(IL, NPORT); S = IL[rows, cols]
        (best === nothing || maximum(S) < maximum(best.S)) && (best = (F = F, IL = IL, rows = rows, cols = cols, S = S))
    end
    best
end

"Tables of one technology. Returns (projective-plane results, best reference lines)."
function fabric_tables(C, tname, B::Budget)
    say("\n== ", tname, " ==")
    say(@sprintf("   per stage %.4f dB; crossing %.5f dB; layer transition %.3f dB; propagation %.1f (Si) / %.1f (routing) dB/cm; facet %.1f dB",
                 B.il_mzi, B.il_x_long, B.il_via, B.alpha_dev, B.alpha_long, B.il_fiber))
    say("projective-plane fabrics; `count` = fibre + stages + crossings + transitions, without propagation;")
    say("`", NPORT, "` = the best ", NPORT, " x ", NPORT, " ports with propagation loss included (comparable with `IL` of the reference table)")
    say("   q   g    N   hub    H  stages  x_hub max/mean   x_long max/mean   count: max   mean |  ", NPORT, ": max   mean    min   elements")
    res = Dict{Any,Any}(); nw = B.il_via > 0 ? 1 : 0
    for (q, g) in PG_CFGS, hub in (:sas, :xbar)
        R = best_fabric(C, B, q, g, hub); F = R.F
        M = [path_metrics(F, a, b) for a in 1:F.N, b in 1:F.N]
        cnt = [count_il(B, m[1], m[2], m[3], 0) + B.n_via * B.il_via for m in M]
        say(@sprintf("  %2d  %2d  %3d  %-5s %3d   %3d    %5d %7.1f    %5d %7.1f      %6.2f %6.2f |   %6.2f %6.2f %6.2f   %6d",
                     q, g, F.N, hub, F.H, maximum(m -> m[1], M), maximum(m -> m[2], M), mean(m -> m[2], M),
                     maximum(m -> m[3], M), mean(m -> m[3], M), maximum(cnt), mean(cnt), maximum(R.S), mean(R.S), minimum(R.S),
                     element_counts(F).total))
        res[(q, g, hub)] = (; R..., cnt_max = maximum(cnt), cnt_mean = mean(cnt))
    end
    say("reference fabrics for N = ", NPORT, ": same layout model and block floorplan; `IL` = count loss + propagation (comparable with `", NPORT, "` above)")
    say("   fabric                       strict   stages w/mean    x_dev w/mean      x_long w/mean   wirings  chip mm  route cm w/mean   IL: max    mean   elements")
    refs = Dict{String,Any}()
    prop(L) = (L.dev_worst * B.alpha_dev + L.route_worst * B.alpha_long, L.dev_mean * B.alpha_dev + L.route_mean * B.alpha_long)
    for kind in (:xbar, :sas, :benes)
        m = monolithic_metrics(NPORT, kind); L = monolithic_lengths(NPORT, kind, B)
        w = kind == :xbar ? 0 : kind == :sas ? nw : nw * (m.stages_worst - 1)
        v = (count_il(B, m.stages_worst, m.x_worst, 0, w), count_il(B, m.stages_mean, m.x_mean, 0, w)) .+ prop(L)
        say(@sprintf("   monolithic %-6s            %-5s   %4d %6.1f    %6d %8.1f        0      0.0     %2d     %5.1f   %5.2f %5.2f   %7.2f %7.2f   %7d", kind,
                     m.strict, m.stages_worst, m.stages_mean, m.x_worst, m.x_mean, w, L.side_mm, L.route_worst, L.route_mean, v..., m.switches))
        refs["monolithic $kind"] = v
    end
    for n1 in (4, 8, 12), kind in (:sas, :xbar)
        m = clos_metrics(NPORT, n1; kind = kind); w = nw * (kind == :sas ? 5 : 2); L = clos_lengths(NPORT, n1, B; kind = kind)
        v = (count_il(B, m.stages_worst, m.x_dev_worst, m.x_long_worst, w), count_il(B, m.stages_mean, m.x_dev_mean, m.x_long_mean, w)) .+ prop(L)
        say(@sprintf("   Clos n1=%-2d m=%-2d r=%-2d %-5s   %-5s   %4d %6.1f    %6d %8.1f   %6d %8.1f    %2d     %5.1f   %5.2f %5.2f   %7.2f %7.2f   %7d", n1, m.m, m.r,
                     kind, m.strict, m.stages_worst, m.stages_mean, m.x_dev_worst, m.x_dev_mean, m.x_long_worst, m.x_long_mean, w, L.side_mm,
                     L.route_worst, L.route_mean, v..., m.switches))
        (!haskey(refs, "Clos") || v[1] < refs["Clos"][1]) && (refs["Clos"] = v; refs["Clos name"] = "Clos n1=$n1 $kind")
    end
    res, refs
end

function sec_fabric()
    isfile(COMPF) || error("run the plane, interlayer, dc and crossing sections first ($(COMPF) is missing)")
    C = TOML.parsefile(COMPF)
    gaps = C["x_sin_sin_gaps"]; xg = C["x_sin_sin_dB"]
    fd_mzi = max(maximum(C["mzi_il_cross_dB"]), maximum(C["mzi_il_bar_dB"])); fd_xp = C["x_inplane_dB"]
    as_mzi = 0.15; as_xp = 0.02; floor_x = 1e-4
    say("component numbers from the 2D FDTD of this work (worst CWDM4 wavelength; interlayer.txt, dc.txt, crossing.txt)")
    say(@sprintf("  Mach-Zehnder switch stage (two directional couplers)   %.4f dB    (worst state and wavelength); budget uses max(FDTD, %.2f dB assumed)", fd_mzi, as_mzi))
    say(@sprintf("  in-plane Si crossing (linear-taper design, not optimised) %.3f dB (+- %.2f dB), crosstalk %.1f dB; plain crossing %.2f dB", fd_xp,
                 get(C, "x_inplane_repeat_dB", NaN), C["x_inplane_xt_dB"], C["x_plain_dB"]))
    say(@sprintf("     budget A uses %.2f dB instead (assumed: an optimised crossing of the published kind), i.e. A is given the benefit of the doubt", as_xp))
    say("  SiN-over-SiN interlayer crossing vs gap                " * join([@sprintf("%.1f um: %.5f dB", g, x) for (g, x) in zip(gaps, xg)], ", "))
    say(@sprintf("     budget uses the FDTD value at the gap, not below %.4f dB (its numerical floor)", floor_x))
    say("  The 2D models have no out-of-plane scattering, no roughness and no heater: lower bounds. The assumed stage and in-plane")
    say("  crossing losses are round numbers of the order of published devices, not results of this work.")
    say("assumed, not simulated: fibre coupling 1.0 dB per facet; propagation 1.5 dB/cm (Si strip), 0.2 dB/cm (SiN); layer transition")
    say("  0.075 dB (4 per multilayer wiring region, independent of the gap: optimistic for the larger gaps); 400 um of Si waveguide")
    say("  per switch stage; block floorplan for the routing lengths: 400 um x 25 um per switch element, half of the chip area used by")
    say("  switch elements, a long-haul link runs 0.5 to 1.5 chip sides and a hub mesh link 0.5 to 1.5 hub sides (scale estimates).")
    mz = max(fd_mzi, as_mzi)
    techs = Any[("A: single Si layer, in-plane crossings", Budget(il_fiber = 1.0, il_mzi = mz, il_x_hub = as_xp, il_x_long = as_xp,
                                                                   alpha_dev = 1.5, alpha_long = 1.5))]
    for g in (0.6, 0.8, 1.0, 1.2)
        x = max(xg[findfirst(v -> abs(v - g) < 1e-9, gaps)], floor_x)
        push!(techs, (@sprintf("B%02d: Si switches + two SiN routing layers %.1f um apart", round(Int, 10g), g),
                      Budget(il_fiber = 1.0, il_mzi = mz, il_x_hub = x, il_x_long = x, il_via = 0.075, n_via = 12, alpha_dev = 1.5, alpha_long = 0.2)))
    end
    all = Dict{String,Any}()
    for (tn, B) in techs; all[tn] = fabric_tables(C, tn, B); end
    say("\n== which fabric wins (fibre-to-fibre loss with propagation, dB: worst / mean path; ", NPORT, " x ", NPORT, ") ==")
    say("   technology                                              best projective plane             best Clos               Benes (rearrangeable)   monolithic S&S")
    for (tn, B) in techs
        res, refs = all[tn]
        k = argmin(k -> maximum(res[k].S), collect(keys(res)))
        say(@sprintf("   %-52s  PG(2,%d) g=%d %-5s %5.2f / %5.2f   %-14s %5.2f / %5.2f    %6.2f / %6.2f      %7.2f / %7.2f", tn, k[1], k[2], k[3],
                     maximum(res[k].S), mean(res[k].S), refs["Clos name"], refs["Clos"]..., refs["monolithic benes"]..., refs["monolithic sas"]...))
    end
    say("   (the projective plane keeps its best ", NPORT, " of the ports it builds; the references have exactly ", NPORT, " ports)")
    # selected design: lowest worst-case loss of the 136 x 136 switch over the multilayer technologies
    tn, B = techs[end]; res, refs = all[tn]
    best = argmin(k -> maximum(res[k].S), collect(keys(res)))
    R = res[best]; F = R.F; S = R.S
    say(@sprintf("\n== selected design: PG(2,%d), %d port(s) per point, %s hubs; %s (layout t = %d, c = %d) ==", best[1], best[2], best[3], tn, F.t, F.c))
    ec = element_counts(F)
    say(@sprintf("  %d points, %d hubs of %d x %d, %d ports built, %d x %d used (%d spare ports per side)", F.P.n, F.P.n, F.H, F.H, F.N,
                 NPORT, NPORT, F.N - NPORT))
    say(@sprintf("  %d switch elements (%d in the port selectors, %d per hub), %d long-haul waveguides", ec.total, ec.selectors, ec.hub_each, ec.longhaul))
    say(@sprintf("  insertion loss over the %d connections: min %.2f, median %.2f, mean %.2f, 95 %% %.2f, max %.2f dB", length(S), minimum(S),
                 median(vec(S)), mean(S), quantile(vec(S), 0.95), maximum(S)))
    typ = mean(vcat(C["mzi_il_cross_dB"], C["mzi_il_bar_dB"]))
    Bf = Budget(il_fiber = B.il_fiber, il_mzi = typ, il_x_hub = B.il_x_hub, il_x_long = B.il_x_long, il_via = B.il_via, n_via = B.n_via,
                alpha_dev = B.alpha_dev, alpha_long = B.alpha_long)
    Sf = il_matrix(F, Bf)[R.rows, R.cols]
    say(@sprintf("  (stage loss %.3f dB = worst state at the worst wavelength; with the FDTD mean over both states and the four wavelengths,", B.il_mzi))
    say(@sprintf("   %.3f dB per stage, the same switch has min %.2f, mean %.2f, max %.2f dB)", typ, minimum(Sf), mean(Sf), maximum(Sf)))
    a, b = Tuple(argmax(S)); a = R.rows[a]; b = R.cols[b]; m = path_metrics(F, a, b)
    ld, ll = PGOCS.path_lengths(F, B, m)
    say(@sprintf("  worst connection %d -> %d: %d switch stages %.2f dB; %d hub + %d long-haul crossings %.2f dB; %d layer transitions %.2f dB;", a, b,
                 m[1], m[1] * B.il_mzi, m[2], m[3], m[2] * B.il_x_hub + m[3] * B.il_x_long, B.n_via, B.n_via * B.il_via))
    say(@sprintf("     %.2f cm of Si in the switch stages %.2f dB; %.2f cm of SiN routing %.2f dB; two facets %.2f dB", ld, ld * B.alpha_dev, ll,
                 ll * B.alpha_long, 2B.il_fiber))
    say(@sprintf("  Palomar (free-space MEMS, arXiv:2208.10041): insertion loss typically < 2 dB for all %d connections, return loss -46 dB", NPORT^2))
    say(@sprintf("  this PIC: %.1f dB (best path) to %.1f dB (worst path) above that 2 dB figure", minimum(S) - 2, maximum(S) - 2))
    ig = findfirst(v -> abs(v - 1.2) < 1e-9, gaps)
    fp = footprint(F, B)
    say(@sprintf("  floorplan: %.0f mm^2 (%.1f mm square) at fill %.2f, hub blocks %.1f mm square; one 26 x 33 mm reticle is 858 mm^2: %s", fp.area_mm2,
                 fp.side_mm, B.fill, fp.hub_side_mm, fp.area_mm2 <= 858 ? "fits" : "does NOT fit one reticle"))
    nc = 2 * m[1]; Rc = C["dc_R_dB"]
    say(@sprintf("  return loss: a path holds %d directional couplers reflecting %.1f dB each (2D FDTD at 20 nm; -40 to -43 dB at 30 nm, so the", nc, Rc))
    say(@sprintf("  value is still falling with the grid and is an upper bound). Their sum is %.1f dB if incoherent and %.1f dB in the coherent", Rc + 10log10(nc),
                 Rc + 20log10(nc)))
    say("  worst case, at the chip input and before the round-trip loss of the stages in front of each coupler. Palomar: worst case -38 dB.")
    say(@sprintf("  The interlayer crossings (%.1f dB each) do not matter; the fibre facets are not modelled. Return loss is NOT shown to meet -38 dB.",
                 C["x_sin_sin_R_dB"][ig]))
    histogram(vec(S); bins = 60, xlabel = "insertion loss (dB)", ylabel = "connections", legend = false,
              title = @sprintf("PG(2,%d) x %d OCS, %d x %d", best[1], best[2], NPORT, NPORT))
    savefig(joinpath(OUT, "il_histogram.png"))
    open(joinpath(OUT, "il_histogram.dat"), "w") do io
        println(io, "# insertion loss (dB) of the $(length(S)) connections of the selected design, sorted")
        for v in sort(vec(S)); @printf(io, "%.4f\n", v); end
    end
    rng = MersenneTwister(136); perm = zeros(Int, F.N); perm[R.rows] .= R.cols[randperm(rng, NPORT)]
    pr = compile(F, perm)
    say("  a random ", NPORT, " x ", NPORT, " permutation of the used ports compiles and traces correctly: ", verify(F, pr, perm),
        "; hubs carrying traffic: ", count(k -> any(>=(0), pr.hub[k, :]), 1:F.P.n), " of ", F.P.n)
    put_components("selected" => [best[1], best[2]], "selected_hub" => String(best[3]), "il_max" => maximum(S), "il_mean" => mean(S),
                   "il_min" => minimum(S))
end

function sec_summary()
    open(joinpath(OUT, "summary.txt"), "w") do io
        for s in ("plane", "valid", "interlayer", "dc", "crossing", "fabric")
            f = joinpath(OUT, "$s.txt")
            isfile(f) ? (write(io, read(f, String)); println(io)) : println(io, "# $s: not run\n")
        end
    end
    println("wrote ", joinpath(OUT, "summary.txt"))
end

const SECS = Dict("plane" => sec_plane, "valid" => sec_valid, "interlayer" => sec_interlayer, "dc" => sec_dc,
                  "crossing" => sec_crossing, "fabric" => sec_fabric)
if SECTION == "summary"
    sec_summary()
elseif SECTION == "all"
    for s in ("plane", "valid", "interlayer", "dc", "crossing", "fabric"); section(SECS[s], s); end
    sec_summary()
elseif haskey(SECS, SECTION)
    section(SECS[SECTION], SECTION)
else
    error("unknown section $(SECTION); see the header of this script")
end
