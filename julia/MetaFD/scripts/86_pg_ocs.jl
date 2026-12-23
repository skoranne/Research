# Palomar-class optical circuit switch as a photonic IC on a finite projective plane (src/pgocs.jl, src/pic2d.jl).
#   julia -t auto --project=. scripts/86_pg_ocs.jl SECTION
# SECTION:
#   plane       Singer difference sets, plane axioms, route compiler checks, conflict-free buckets, layout search
#   valid       mode source / monitor validation on straight guides (both 2D solvers), h convergence
#   interlayer  side-view FDTD: loss of a waveguide crossing on another layer vs gap (SiN/SiN, SiN/Si, Si/SiN)
#   designed    layer transitions (eigenmode expansion, checked by FDTD) and the fibre facet (mode overlap) designed instead of
#               assumed, and the loss budget with them
#   match2      two-tip fibre facet, element length from its parts, and the budget against Palomar's 2 dB with its
#               sensitivity to the waveguide losses
#   gapext      the SiN/SiN crossing at layer gaps of 1.4 and 1.6 um, and the target budget of `beyond` at these gaps
#   dc          top-view FDTD: directional coupler vs length -> 3 dB coupler, Mach-Zehnder switch over the O band
#   crossing    top-view FDTD: in-plane 90-degree crossing, plain and tapered (multimode) designs
#   fabric      design space (q, ports per point, hub type), loss budget from the FDTD numbers in components.toml,
#               insertion-loss histogram of the selected 136 x 136 switch, comparison with monolithic fabrics
#   couplers    top-view FDTD: directional couplers for quasi-TE and quasi-TM at three gaps (fits used by pbs and winc)
#   pbs         polarisation beam splitter from those fits, checked at 20 nm for both polarisations
#   winc        wavelength-insensitive coupler: circuit design from the fits, FDTD sweep and check
#   xtalk       fabric-level crosstalk of the selected switch: element leaks followed through every waveguide
#   polar       polarisation diversity: loss, PDL and wrong-fabric light with the splitter numbers
#   beyond      what it takes to match Palomar: FDTD-backed ladder, targets for the rest, fabric of whole switches
#   summary     concatenate results/pg_ocs/<section>.txt into summary.txt
#   all         plane to fabric, in this order (the later sections are run by name)
# CPU only (the 2D component grids are small); writes results/pg_ocs/<section>.txt, components.toml and PNGs.
# Papers: Dhillon, Karmarkar, Ramakrishnan, Supercomputing Symposium '91 (projective-geometry architecture);
#         Urata et al., "Mission Apollo", arXiv:2208.10041 (Palomar OCS: 136 x 136, IL < 2 dB typ., RL -46 dB).
ENV["GKSwstype"] = "100"
using MetaFD, KernelAbstractions, LinearAlgebra, Printf, Statistics, Random, TOML, Plots
include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))
include(joinpath(@__DIR__, "..", "src", "pic2d.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_trans.jl"))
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

# ---------------------------------------------------------------- gapext
"Crossing loss in dB at a layer gap: the interlayer table, then the extension of section gapext; never below the floor."
function crossing_loss(C, gap; floor = 1e-4)
    for key in ("x_sin_sin", "x_sin_sin_ext")
        haskey(C, key * "_gaps") || continue
        i = findfirst(v -> abs(v - gap) < 1e-9, C[key*"_gaps"])
        i === nothing || return max(C[key*"_dB"][i], floor)
    end
    error("no interlayer crossing result at a gap of $(gap) um")
end

function sec_gapext()
    gaps = [1.4, 1.6]
    say("SiN 0.4 bus under SiN 0.4 x 1.0 guide at larger layer gaps (side view, h = 20 nm), then the target budget of beyond.txt at these gaps")
    r = pic_interlayer(gaps; h = 0.02)
    say(@sprintf("  reference member: T-1 = %+.1e, R = %.1e, residual %.1e", maximum(abs, r.Tref .- 1), maximum(r.Rref), r.residual))
    say("  gap um    loss dB, far monitor @ 1271 1291 1311 1331 nm     near monitor                          reflection dB (worst)")
    for (k, g) in enumerate(gaps)
        say(@sprintf("   %.2f     %s     %s      %6.1f", g, dBs(r.T[:, k]; d = 6), dBs(r.Tnear[:, k]; d = 6), pic_dB(maximum(r.R[:, k]))))
    end
    worst(k) = max(maximum(-pic_dB.(r.T[:, k])), maximum(-pic_dB.(r.Tnear[:, k])))
    spread = [maximum(abs.(pic_dB.(r.T[:, k]) .- pic_dB.(r.Tnear[:, k]))) for k in eachindex(gaps)]
    put_components("x_sin_sin_ext_gaps" => gaps, "x_sin_sin_ext_dB" => [worst(k) for k in eachindex(gaps)], "x_sin_sin_ext_spread_dB" => spread,
                   "x_sin_sin_ext_R_dB" => [pic_dB(maximum(r.R[:, k])) for k in eachindex(gaps)])
    C = TOML.parsefile(COMPF); Ew = elements_of(C, "winc"); pol = max(C["pol_il_te_dB"], C["pol_il_tm_dB"])
    say("  The two monitors differ by up to ", @sprintf("%.1e", maximum(spread)), " dB, so a crossing is never counted below 1.0e-4 dB.")
    say("
  target budget of beyond.txt (facet 0.30 dB, transition 0.020 dB, Si 0.5 dB/cm, SiN 0.02 dB/cm, element 300 x 20 um, fill 0.6),")
    say("  wavelength-insensitive coupler, best 136 x 136 ports, against the layer gap:")
    say("   gap um   crossing dB (counted)   best design   IL min   mean    max     crossings on the worst path   with polarisation diversity, max")
    rows = Vector{Float64}[]
    for gap in (1.2, 1.4, 1.6)
        x = crossing_loss(C, gap)
        Bt = tech_budget(C, 1.2; il_fiber = 0.3, il_via = 0.02, alpha_dev = 0.5, alpha_long = 0.02, l_stage = 300.0, w_cell = 20.0, fill = 0.6,
                         il_x_hub = x, il_x_long = x)
        best = nothing
        for (qq, gg) in PG_CFGS
            Rt = best_fabric(C, Bt, qq, gg, :sas; Es = Ew)
            (best === nothing || maximum(Rt.S) < maximum(best[1].S)) && (best = (Rt, qq, gg))
        end
        Rt, qq, gg = best; St = Rt.S; a, b = Tuple(argmax(St)); m = path_metrics(Rt.F, Rt.rows[a], Rt.cols[b])
        say(@sprintf("    %.1f        %.5f            PG(2,%d) x %d   %5.2f   %5.2f   %5.2f           %5d                        %5.2f", gap, x, qq, gg, minimum(St), mean(St),
                     maximum(St), m[2] + m[3], maximum(St) + pol))
        push!(rows, Float64[gap, x, qq, gg, minimum(St), mean(St), maximum(St), m[2] + m[3], maximum(St) + pol])
    end
    put_components("beyond_gap_rows" => rows)
    b = rows[argmin([r[7] for r in rows])]
    say(@sprintf("\n  best: gap %.1f um, PG(2,%d) with %d ports per point: worst case %.2f dB for one polarisation, %s Palomar's 2 dB.", b[1], b[3], b[4], b[7],
                 b[7] < 2 ? @sprintf("%.2f dB below", 2 - b[7]) : @sprintf("%.2f dB above", b[7] - 2)))
    say("  This holds only if the fibre facets, the layer transitions and the waveguide losses reach the targets above; none of them is")
    say("  designed here, and a transition across a larger gap is harder. With polarisation diversity the switch stays above 2 dB.")
end

# ---------------------------------------------------------------- designed
"Linear width taper in K sections of 1 um, as side-view core indices of layer thickness t."
taper_index(w0, w1, K, t, n, lam) = [pic_equiv_index(w0 + (w1 - w0) * (k - 0.5) / K; t = t, n_core = n, n_clad = PIC_N_SIO2, lam = lam) for k in 1:K]
"Layer A alone before the sections and layer B alone after them: the structure the FDTD check simulates."
with_leads(nA, nB) = ([nA[1]; nA; 0.0], [0.0; nB; nB[end]])
eme_loss(nA, nB, lam; kw...) = -pic_dB(pic_transition_eme(with_leads(nA, nB)...; lam = lam, nmodes = 8, kw...).T)

function sec_designed()
    f4(v) = join((@sprintf("%.4f", x) for x in v), " ")
    say("The two parts that beyond.txt and gapext.txt only set targets for: layer transitions and fibre facets (src/pic_trans.jl).")
    say("Side-view models: a width taper is a core index falling from the wide-guide value to the tip value (effective-index method).")
    say("\n1. Why two wiring layers 1.4 um apart need a middle layer: length for full transfer between two SiN 0.4 x 1.0 guides (1271 .. 1331 nm)")
    nh = [pic_equiv_index(1.0; t = 0.4, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = l) for l in PIC_OBAND]
    for g in (0.3, 0.5, 0.7, 1.0, 1.4)
        Lc = [(m = pic_stack_modes([(0.0, 0.4, nh[i]), (0.4 + g, 0.4, nh[i])], PIC_N_SIO2, l; dx = 0.005, window = (-4.0, 4.8 + g)); l / (2 * (m.neff[1] - m.neff[2])))
              for (i, l) in enumerate(PIC_OBAND)]
        say(@sprintf("   gap %.1f um: %s um", g, join((@sprintf("%7.1f", x) for x in Lc), " ")))
        g == 1.4 && put_components("trans_direct_Lc_um" => Lc)
    end
    say("   At 1.4 um a coupler is over a millimetre long and its length changes by a third across the band. A patch of SiN 0.4 um thick in the")
    say("   middle of the gap, present only at a transition, makes it two hops across 0.5 um (0.4 + 0.5 + 0.4 + 0.5 + 0.4 um).")
    say("\n2. Check of the eigenmode expansion against the 2D FDTD on two short tapers (1 um sections, index profile of 1301 nm, leads included)")
    nA = taper_index(1.0, 0.3, 100, 0.4, PIC_N_SIN, 1.301); nB = reverse(nA)
    e1 = [eme_loss(nA, nB, l; gap = 0.45) for l in PIC_OBAND]; t1 = @elapsed r1 = pic_transition([nA], [nB]; gap = 0.45, h = 0.04, settle = 2.0)
    say("   SiN -> SiN, gap 0.45 um, tip 0.30 um, 100 um: expansion ", f4(e1), " dB;  FDTD (h = 40 nm) ", f4(-pic_dB.(r1.T[:, 1])), @sprintf(" dB;  R %.1f dB, residual %.0e, %.0f s",
        pic_dB(maximum(r1.R)), r1.residual, t1))
    nA = taper_index(0.4, 0.10, 40, 0.22, PIC_N_SI, 1.301); nB = fill(pic_equiv_index(1.0; t = 0.4, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = 1.301), 40)
    e2 = [eme_loss(nA, nB, l; tA = 0.22, gap = 0.2) for l in PIC_OBAND]; t2 = @elapsed r2 = pic_transition([nA], [nB]; tA = 0.22, gap = 0.2, h = 0.02, settle = 1.3)
    say("   Si -> SiN,  gap 0.20 um, tip 0.10 um,  40 um: expansion ", f4(e2), " dB;  FDTD (h = 20 nm) ", f4(-pic_dB.(r2.T[:, 1])), @sprintf(" dB;  R %.1f dB, residual %.0e, %.0f s",
        pic_dB(maximum(r2.R)), r2.residual, t2))
    d1 = maximum(abs.(e1 .+ pic_dB.(r1.T[:, 1]))); d2 = maximum(abs.(e2 .+ pic_dB.(r2.T[:, 1])))
    say(@sprintf("   largest difference %.3f dB and %.3f dB. The reflection is that of the 1 um index steps, not of a smooth taper.", d1, d2))
    put_components("trans_check_eme_dB" => [e1, e2], "trans_check_fdtd_dB" => [-pic_dB.(r1.T[:, 1]), -pic_dB.(r2.T[:, 1])], "trans_check_diff_dB" => [d1, d2],
                   "trans_check_R_dB" => [pic_dB(maximum(r1.R)), pic_dB(maximum(r2.R))])
    say("\n3. Designs by the expansion (index profile of each wavelength; loss in dB at 1271 1291 1311 1331 nm)")
    best = Dict{String,Any}()
    for (name, key, cands) in (("SiN -> SiN hop, gap 0.5 um, tips", "sin", [(wt, L) for wt in (0.3, 0.2) for L in (200, 300, 400)]),
                               ("Si -> SiN, gap 0.2 um, tips", "si", [(wt, L) for wt in (0.10, 0.08) for L in (60, 120, 200)]))
        for (wt, L) in cands
            v = key == "sin" ? [(a = taper_index(1.0, wt, L, 0.4, PIC_N_SIN, l); eme_loss(a, reverse(a), l; gap = 0.5)) for l in PIC_OBAND] :
                               [eme_loss(taper_index(0.4, wt, L, 0.22, PIC_N_SI, l), fill(pic_equiv_index(1.0; t = 0.4, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = l), L), l;
                                         tA = 0.22, gap = 0.2) for l in PIC_OBAND]
            say(@sprintf("   %s %.2f um, %3d um long: %s", name, wt, L, f4(v)))
            (!haskey(best, key) || maximum(v) < best[key][1]) && (best[key] = (maximum(v), wt, L))
        end
    end
    hop = best["sin"]; up = best["si"]; t12 = 2 * hop[1]
    say(@sprintf("   chosen: Si <-> first SiN layer %.3f dB (tip %.2f um, %d um); first <-> second SiN layer 2 x %.3f = %.3f dB (tips %.2f um, 2 x %d um)", up[1], up[2], up[3],
                 hop[1], t12, hop[2], hop[3]))
    say("\n4. Fibre facet: overlap of the quasi-TE tip mode (semi-vectorial cross-section solver) with a Gaussian fibre mode; worse of 1271 and")
    say("   1331 nm. (A scalar solver, used here at first, confines a narrow tip far too well: results/ocs_sp90/modes.txt.)")
    mfds = 2.0:0.25:5.0; fac = (Inf, 0.0, 0.0)
    for w in (0.16, 0.19, 0.22, 0.25, 0.28)
        worst = zeros(length(mfds)); bound = true
        for l in (1.271, 1.331)
            m = pic_tip_mode(w, 0.4; n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = l, h = 0.05, half = 10.0, pol = :te)
            bound &= m.nodeless                                   # a tip that hardly guides has no isolated mode in the window
            worst .= max.(worst, [-pic_dB(pic_gauss_overlap(m, d)) for d in mfds])
        end
        bound || (say(@sprintf("   SiN tip %.2f x 0.40 um: the quasi-TE mode is not bound within the 20 um window: left out", w)); continue)
        i = argmin(worst); say(@sprintf("   SiN tip %.2f x 0.40 um: best fibre mode-field diameter %.2f um, overlap loss %.3f dB", w, mfds[i], worst[i]))
        worst[i] < fac[1] && (fac = (worst[i], w, mfds[i]))
    end
    thin = (Inf, 0.0, 0.0)
    for w in (2.0, 2.5, 3.0)
        worst = zeros(length(mfds))
        for l in (1.271, 1.331)
            m = pic_tip_mode(w, 0.05; n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = l, h = 0.05, half = 10.0, pol = :te)
            worst .= max.(worst, [-pic_dB(pic_gauss_overlap(m, d)) for d in mfds])
        end
        i = argmin(worst); say(@sprintf("   thin SiN film %.1f x 0.05 um: best diameter %.2f um, overlap loss %.3f dB", w, mfds[i], worst[i]))
        worst[i] < thin[1] && (thin = (worst[i], w, mfds[i]))
    end
    th = maximum(eme_loss(taper_index(1.0, 0.10, 400, 0.4, PIC_N_SIN, l), fill(pic_equiv_index(thin[2]; t = 0.05, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = l), 400), l;
                          tA = 0.4, tB = 0.05, gap = 0.2, margin = 5.0) for l in PIC_OBAND)
    say(@sprintf("   The thin film couples better (%.3f dB), but the hop into it from the 0.4 um layer costs %.3f dB (tip 0.10 um, 400 um): %.3f dB in all.", thin[1], th, thin[1] + th))
    say(@sprintf("   chosen: the tip of the 0.4 um layer itself, %.2f um wide, to a %.2f um fibre mode: %.3f dB per facet.", fac[2], fac[3], fac[1]))
    say("   Not in this number: the loss of the taper that makes the tip, the minor field components, misalignment, and the lens or splice between")
    say("   a fibre of this mode size and standard fibre. A cleaved standard fibre (9.2 um) would lose several dB on this tip.")
    say("\n5. The budget of gapext.txt with these parts in place of the targets (layer gap 1.4 um, wavelength-insensitive coupler)")
    C = TOML.parsefile(COMPF); Ew = elements_of(C, "winc"); pol = max(C["pol_il_te_dB"], C["pol_il_tm_dB"]); x = crossing_loss(C, 1.4)
    via = (6 * up[1] + 6 * t12) / 12                                # four transitions per wiring region: two of each kind
    Bt = tech_budget(C, 1.2; il_fiber = fac[1], il_via = via, alpha_dev = 0.5, alpha_long = 0.02, l_stage = 300.0, w_cell = 20.0, fill = 0.6, il_x_hub = x, il_x_long = x)
    bestf = nothing
    for (qq, gg) in PG_CFGS
        Rt = best_fabric(C, Bt, qq, gg, :sas; Es = Ew)
        (bestf === nothing || maximum(Rt.S) < maximum(bestf[1].S)) && (bestf = (Rt, qq, gg))
    end
    Rt, qq, gg = bestf; St = Rt.S; a, b = Tuple(argmax(St)); a = Rt.rows[a]; b = Rt.cols[b]; m = path_metrics(Rt.F, a, b); ld, ll = PGOCS.path_lengths(Rt.F, Bt, m)
    el = maximum(element_il(Rt.F, E, a, b) for E in Ew)
    terms = [2fac[1], el, m[2] * Bt.il_x_hub + m[3] * Bt.il_x_long, 12 * via, ld * Bt.alpha_dev + ll * Bt.alpha_long]
    say(@sprintf("   PG(2,%d) with %d ports per point, best 136 x 136: %s", qq, gg, stats(St)))
    say(@sprintf("   worst path: facets %.2f + elements %.2f + crossings %.2f + transitions %.2f + propagation %.2f = %.2f dB (one polarisation)", terms..., maximum(St)))
    say(@sprintf("   with polarisation diversity %.2f dB. Computed here: facets (overlap only), elements, crossings, transitions. Assumed: 0.5 dB/cm in Si,", maximum(St) + pol))
    say("   0.02 dB/cm in SiN, elements of 300 x 20 um.")
    say(maximum(St) < 2 ? @sprintf("   This is %.2f dB below Palomar's 2 dB for one polarisation.", 2 - maximum(St)) :
                          @sprintf("   This is %.2f dB above Palomar's 2 dB: with a designed facet the any-to-any chip does not reach it, even for one polarisation.", maximum(St) - 2))
    put_components("designed_facet_dB" => fac[1], "designed_facet_tip_um" => fac[2], "designed_facet_mfd_um" => fac[3], "designed_thin_facet_dB" => thin[1],
                   "designed_thin_hop_dB" => th, "designed_si_sin_dB" => up[1], "designed_si_sin_design" => [up[2], up[3]], "designed_sin_hop_dB" => hop[1],
                   "designed_sin_hop_design" => [hop[2], hop[3]], "designed_sin_sin_dB" => t12, "designed_terms" => terms, "designed_il" => [minimum(St), mean(St), maximum(St)],
                   "designed_il_pol_max" => maximum(St) + pol, "designed_fabric" => [qq, gg])
end

# ---------------------------------------------------------------- match2
"Worst overlap loss over the band edges and the best fibre mode size for a facet coupler made of `strips` in the 0.4 um layer (quasi-TE, semi-vectorial)."
function facet_scan(strips; mfds = 2.0:0.25:5.0)
    worst = zeros(length(mfds))
    for l in (1.271, 1.331)
        m = pic_tip_mode(strips, 0.4; n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = l, h = 0.05, half = 10.0, pol = :te)
        m.nodeless || error("facet mode of $(strips) is not the fundamental mode")
        worst .= max.(worst, [-pic_dB(pic_gauss_overlap(m, d)) for d in mfds])
    end
    i = argmin(worst); (worst[i], mfds[i])
end

function sec_match2()
    C = TOML.parsefile(COMPF); haskey(C, "designed_si_sin_dB") || error("run the section `designed` first")
    Ew = elements_of(C, "winc"); pol = max(C["pol_il_te_dB"], C["pol_il_tm_dB"]); x = crossing_loss(C, 1.4)
    say("Can the any-to-any switch match Palomar's 2 dB with every on-chip part designed? Continues designed.txt.")
    say("\n1. Fibre facet with two tips side by side in the 0.4 um SiN layer (the fundamental mode of the pair is rounder than that of one tip);")
    say("   quasi-TE mode of the semi-vectorial cross-section solver")
    say("   tip width um   spacing um   best fibre mode-field diameter um   overlap loss dB (worse of 1271 and 1331 nm)")
    best = (C["designed_facet_dB"], C["designed_facet_tip_um"], 0.0, C["designed_facet_mfd_um"]); rows = Vector{Float64}[]
    for w in (0.14, 0.15, 0.16, 0.17, 0.18, 0.19, 0.20, 0.21, 0.22), sp in (0.6, 0.7, 0.8)
        l, d = facet_scan([(-sp / 2, w), (sp / 2, w)]); push!(rows, Float64[w, sp, d, l])
        say(@sprintf("      %.2f          %.1f                  %.2f                           %.3f", w, sp, d, l))
        l < best[1] && (best = (l, w, sp, d))
    end
    tol = maximum(r[4] for r in rows if abs(r[1] - best[2]) <= 0.0101 && abs(r[2] - best[3]) <= 0.101)
    say(@sprintf("   chosen: two tips of %.2f um, %.1f um apart, fibre mode %.2f um: %.3f dB per facet (one tip: %.3f dB). Within 10 nm of width and", best[2], best[3], best[4],
                 best[1], C["designed_facet_dB"]))
    say(@sprintf("   0.1 um of spacing the loss stays below %.3f dB; that value is used. Not modelled: the fork that feeds the two tips, the tapers,", tol))
    say("   the minor field components, misalignment, and the lens or splice to standard fibre.")
    facet = tol
    say("\n2. Length of a switch element from its parts")
    d = C["winc_design"]; lc = 2 * 8.0 + d[1] + d[2] + 14.0; lh = 60.0; dT = C["thermal_P_pi_mW"] * 1e-3 * C["thermal_R_KmW"] / (lh * 1e-6)
    lel = 10.0 * ceil((2lc + lh + 10.0) / 10)
    say(@sprintf("   wavelength-insensitive coupler %.1f um (two bends of 8 um, couplers %.1f and %.1f um, delay section 14 um); two of them and a heated arm", lc, d[1], d[2]))
    say(@sprintf("   of %.0f um (pi at %.1f mW needs a rise of %.0f K over that length, 2D heat model): %.0f um per element, against 300 um in beyond.txt.", lh,
                 C["thermal_P_pi_mW"], dT, lel))
    via = (6 * C["designed_si_sin_dB"] + 6 * C["designed_sin_sin_dB"]) / 12
    budget(aSi, aSiN) = tech_budget(C, 1.2; il_fiber = facet, il_via = via, alpha_dev = aSi, alpha_long = aSiN, l_stage = lel, w_cell = 20.0, fill = 0.6, il_x_hub = x, il_x_long = x)
    function design(B)
        bf = nothing
        for (qq, gg) in PG_CFGS
            Rt = best_fabric(C, B, qq, gg, :sas; Es = Ew)
            (bf === nothing || maximum(Rt.S) < maximum(bf[1].S)) && (bf = (Rt, qq, gg))
        end
        bf
    end
    say("\n3. Budget (layer gap 1.4 um, wavelength-insensitive coupler, transitions of designed.txt, element 20 um wide, fill 0.6)")
    Bt = budget(0.5, 0.02); Rt, qq, gg = design(Bt); St = Rt.S; a, b = Tuple(argmax(St)); a = Rt.rows[a]; b = Rt.cols[b]
    m = path_metrics(Rt.F, a, b); ld, ll = PGOCS.path_lengths(Rt.F, Bt, m); el = maximum(element_il(Rt.F, E, a, b) for E in Ew); fp = footprint(Rt.F, Bt)
    terms = [2facet, el, m[2] * x + m[3] * x, 12 * via, ld * Bt.alpha_dev + ll * Bt.alpha_long]
    say(@sprintf("   PG(2,%d) with %d ports per point, best 136 x 136 of %d: %s; %.0f mm^2", qq, gg, Rt.F.N, stats(St), fp.area_mm2))
    say(@sprintf("   worst path: facets %.2f + elements %.2f + crossings %.2f + transitions %.2f + propagation %.2f = %.2f dB (one polarisation)", terms..., maximum(St)))
    say(@sprintf("   (%d stages, %d crossings, 12 transitions, %.2f cm of Si at 0.5 dB/cm and %.2f cm of SiN at 0.02 dB/cm)", m[1], m[2] + m[3], ld, ll))
    say(maximum(St) <= 2 ? @sprintf("   This is %.2f dB below Palomar's worst case of 2 dB, for one polarisation.", 2 - maximum(St)) :
                           @sprintf("   This is %.2f dB above Palomar's worst case of 2 dB.", maximum(St) - 2))
    say("\n4. What the result rests on: worst-case loss in dB against the waveguide losses, which are process numbers and not computed here")
    say("   Si dB/cm \\ SiN dB/cm      0.02     0.05     0.10     0.20")
    sens = Vector{Float64}[]
    for aSi in (0.5, 1.0, 1.5, 2.0)
        v = [maximum(design(budget(aSi, aN))[1].S) for aN in (0.02, 0.05, 0.10, 0.20)]; push!(sens, Float64[aSi; v])
        say(@sprintf("        %.1f               %s", aSi, join((@sprintf("%6.2f%s", y, y <= 2 ? " " : "*") for y in v), "  ")))
    end
    say("   (* above 2 dB.) With polarisation diversity add ", @sprintf("%.2f", pol), " dB: above 2 dB everywhere. Palomar is polarisation-insensitive; this switch")
    say("   matches 2 dB only on polarisation-maintaining links with one polarisation, and only inside the unstarred part of this table.")
    put_components("match_facet_dB" => facet, "match_facet_best_dB" => best[1], "match_facet_design" => [best[2], best[3], best[4]], "match_facet_rows" => rows,
                   "match_element_um" => lel, "match_coupler_um" => lc, "match_heater_um" => lh, "match_heater_dT_K" => dT, "match_via_dB" => via,
                   "match_terms" => terms, "match_il" => [minimum(St), mean(St), maximum(St)], "match_fabric" => [qq, gg, Rt.F.N], "match_area_mm2" => fp.area_mm2,
                   "match_counts" => [m[1], m[2] + m[3], ld, ll], "match_sens" => sens, "match_il_pol_max" => maximum(St) + pol)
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

# ---------------------------------------------------------------- couplers (both polarisations), pbs, winc
const NTM = pic_soi_core_tm()
"Per-wavelength fit kappa = sin^2(c0 + c1 Lc) of a length sweep (all lengths below the first maximum are used)."
function dc_fit(Lcs, cross)
    c0 = Float64[]; c1 = Float64[]
    for f in 1:size(cross, 1)
        ph = asin.(sqrt.(clamp.(cross[f, :], 0, 1)))
        for k in 2:length(ph)                                    # unwrap past the first maximum: phase keeps growing
            ph[k] < ph[k-1] - 1e-9 && (ph[k:end] .= π .- ph[k:end]; break)
        end
        a, b = [ones(length(Lcs)) Lcs] \ ph; push!(c0, a); push!(c1, b)
    end
    c0, c1
end

function sec_couplers()
    say(@sprintf("directional couplers for both polarisations, top view, 0.40 um guides, h = 30 nm; core index %.4f (quasi-TE, Hz solver)", pic_soi_core()))
    say(@sprintf("and %.4f (quasi-TM, Ez solver: TM0 of the 220 nm slab). kappa = sin^2(c0 + c1 Lc) per wavelength.", NTM))
    for (pol, nc, name, Lcs) in ((:H, pic_soi_core(), "te", [0.0, 4.0, 8.0, 12.0]), (:E, NTM, "tm", [0.0, 2.0, 4.0, 6.0])), gap in (0.2, 0.3, 0.4)
        r = pic_dc(Lcs; pol = pol, n_core = nc, gap = gap, h = 0.03)
        c0, c1 = dc_fit(Lcs, r.cross)
        say(@sprintf("\n%s, gap %.2f um", uppercase(name), gap))
        say("  Lc um   cross @ 1271 1291 1311 1331        1 - bar - cross (worst)   R dB")
        for (k, Lc) in enumerate(Lcs)
            say(@sprintf("  %5.1f   %s        %+.4f             %6.1f", Lc, fmt(r.cross[:, k]), maximum(1 .- r.bar[:, k] .- r.cross[:, k]), pic_dB(maximum(r.R[:, k]))))
        end
        say("  cross-over length Lpi um: ", fmt(π ./ (2 .* c1); d = 2), "    bend-equivalent length um: ", fmt(c0 ./ c1; d = 2))
        key = @sprintf("fit_%s_g%02d", name, round(Int, 10gap))
        put_components(key * "_c0" => c0, key * "_c1" => c1)
    end
end

function sec_pbs()
    C = TOML.parsefile(COMPF)
    say("polarisation beam splitter: a directional coupler long enough to cross the quasi-TM mode completely while the quasi-TE")
    say("mode, which couples far more weakly, stays in the bar guide. Design from the fits of the couplers section (h = 30 nm):")
    say("   gap um   length um   TM cross @ 1271..1331        TE cross (leak) @ 1271..1331")
    cand = Any[]
    for gap in (0.2, 0.3, 0.4)
        k = @sprintf("g%02d", round(Int, 10gap))
        c0m, c1m, c0e, c1e = C["fit_tm_$(k)_c0"], C["fit_tm_$(k)_c1"], C["fit_te_$(k)_c0"], C["fit_te_$(k)_c1"]
        L = (π - c0m[1] - c0m[end]) / (c1m[1] + c1m[end])             # TM phases of the band edges symmetric about pi/2
        tm = [sin(c0m[f] + c1m[f] * L)^2 for f in 1:4]; te = [sin(c0e[f] + c1e[f] * L)^2 for f in 1:4]
        say(@sprintf("   %.2f      %6.2f     %s        %s", gap, L, fmt(tm), fmt(te)))
        push!(cand, (maximum(te) + maximum(1 .- tm), gap, L))
    end
    _, gap, L = minimum(cand)
    say(@sprintf("\nselected gap %.2f um, length %.2f um; verification at h = 20 nm:", gap, L))
    rm = pic_dc([L]; pol = :E, n_core = NTM, gap = gap, h = 0.02); re = pic_dc([L]; pol = :H, gap = gap, h = 0.02)
    say("            cross @ 1271 1291 1311 1331        bar @ 1271 1291 1311 1331          R dB")
    say(@sprintf("   TM      %s        %s       %6.1f", fmt(rm.cross[:, 1]), fmt(rm.bar[:, 1]), pic_dB(maximum(rm.R))))
    say(@sprintf("   TE      %s        %s       %6.1f", fmt(re.cross[:, 1]), fmt(re.bar[:, 1]), pic_dB(maximum(re.R))))
    il_tm = maximum(-pic_dB.(rm.cross[:, 1])); il_te = maximum(-pic_dB.(re.bar[:, 1]))
    er_tm = maximum(pic_dB.(rm.bar[:, 1])); er_te = maximum(pic_dB.(re.cross[:, 1]))
    say(@sprintf("   one splitter, worst CWDM4 wavelength: TM to cross port %.3f dB loss, TM left in bar port %.1f dB;", il_tm, er_tm))
    say(@sprintf("                                         TE to bar port   %.3f dB loss, TE leaked to cross port %.1f dB", il_te, er_te))
    say("   A second splitter on each output (two in cascade) squares the leak and doubles the loss.")
    put_components("pbs_gap" => gap, "pbs_L" => L, "pbs_il_tm_dB" => il_tm, "pbs_il_te_dB" => il_te, "pbs_leak_tm_dB" => er_tm,
                   "pbs_leak_te_dB" => er_te, "pbs_R_dB" => pic_dB(max(maximum(rm.R), maximum(re.R))))
end

function sec_winc()
    C = TOML.parsefile(COMPF); c0, c1 = C["fit_te_g02_c0"], C["fit_te_g02_c1"]
    r0 = pic_straight(:H; n_core = pic_soi_core(), n_clad = PIC_N_SIO2, width = 0.4, L = 8.0, h = 0.03)
    ne = r0.neff_fdtd
    say("wavelength-insensitive coupler: two directional couplers (gap 0.20 um) of lengths La, Lb with a path difference dL between")
    say("them. Circuit model from the TE fit of the couplers section and the measured mode index ", fmt(ne), " (h = 30 nm):")
    e, La, Lb, dL = pic_winc_design(c0, c1, ne, PIC_OBAND)
    say(@sprintf("  best: La = %.1f um, Lb = %.1f um, dL = %.3f um: kappa = %s (flat to +-%.4f)", La, Lb, dL,
                 fmt(pic_winc_model(c0, c1, ne, PIC_OBAND, La, Lb, dL)), e))
    say("  sensitivity: dL +- 10 nm moves kappa to ", fmt(pic_winc_model(c0, c1, ne, PIC_OBAND, La, Lb, dL + 0.01)), " / ",
        fmt(pic_winc_model(c0, c1, ne, PIC_OBAND, La, Lb, dL - 0.01)))
    say("  The level depends on the delay phase to about 0.045 per 10 nm of path, so a real device needs a static trim of that phase;")
    say("  the flatness across the band does not depend on it.")
    Lm = 14.0; dm = 0.9; A0 = pic_bump_amp(Lm, dm, dL)
    say(@sprintf("\n  FDTD, h = 30 nm: arm section %.0f um, both arms bulge %.1f um, the left arm %.3f um more (path difference %.3f um);", Lm, dm, A0, dL))
    say("  sweep of the extra bulge A (the transitions of the bulge couple differently from the S-bends of the fit):")
    As = A0 .+ [-0.10, -0.05, 0.0, 0.05, 0.10]
    r = pic_winc([(La = La, Lb = Lb, A = a) for a in As]; h = 0.03, Lm = Lm, dm = dm)
    say("     A um    dL um    cross @ 1271 1291 1311 1331        spread    1-bar-cross (worst)   R dB")
    for (k, a) in enumerate(As)
        say(@sprintf("   %.3f   %.3f    %s       %.4f       %+.4f            %6.1f", a, pic_bump_extra(Lm, dm + a) - pic_bump_extra(Lm, dm), fmt(r.cross[:, k]),
                     maximum(r.cross[:, k]) - minimum(r.cross[:, k]), maximum(1 .- r.bar[:, k] .- r.cross[:, k]), pic_dB(maximum(r.R[:, k]))))
    end
    # interpolate A for a mean cross power of 1/2 (the mean is monotone in A over this range)
    m = vec(sum(r.cross; dims = 1)) ./ 4; j = findfirst(k -> (m[k] - 0.5) * (m[k+1] - 0.5) <= 0, 1:length(As)-1)
    As1 = j === nothing ? As[argmin(abs.(m .- 0.5))] : As[j] + (0.5 - m[j]) / (m[j+1] - m[j]) * (As[j+1] - As[j])
    say(@sprintf("\n  mean kappa = 1/2 at A = %.3f um (interpolated). Check at h = 25 nm, A and A +- 0.02 um:", As1))
    A2 = As1 .+ [-0.02, 0.0, 0.02]
    r2 = pic_winc([(La = La, Lb = Lb, A = a) for a in A2]; h = 0.025, Lm = Lm, dm = dm)
    for (k, a) in enumerate(A2)
        say(@sprintf("   %.3f            %s       %.4f       %+.4f            %6.1f", a, fmt(r2.cross[:, k]), maximum(r2.cross[:, k]) - minimum(r2.cross[:, k]),
                     maximum(1 .- r2.bar[:, k] .- r2.cross[:, k]), pic_dB(maximum(r2.R[:, k]))))
    end
    kb = argmin([maximum(abs.(r2.cross[:, k] .- 0.5)) for k in 1:3]); kap = r2.cross[:, kb]
    ex = [max(-pic_dB(r2.bar[f, kb] + r2.cross[f, kb]), 0.0) for f in 1:4]
    say(@sprintf("\n  selected A = %.3f um: kappa = %s, excess loss dB = %s, R = %.1f dB", A2[kb], fmt(kap), fmt(ex), pic_dB(maximum(r2.R[:, kb]))))
    say("  Mach-Zehnder stage from two such couplers:")
    say("   lam     kappa    cross state: IL dB, leak to bar dB     bar state: IL dB")
    il0 = Float64[]; ilpi = Float64[]; xt = Float64[]
    for (f, lam) in enumerate(PIC_OBAND)
        mz = pic_mzi(kap[f]; il_dc = ex[f])
        say(@sprintf("   %.3f   %.4f        %.4f     %6.1f                  %.4f", lam, kap[f], -pic_dB(mz.cross0), pic_dB(max(mz.bar0, 1e-12)), -pic_dB(mz.barpi)))
        push!(il0, -pic_dB(mz.cross0)); push!(ilpi, -pic_dB(mz.barpi)); push!(xt, pic_dB(max(mz.bar0, 1e-12)))
    end
    put_components("winc_design" => [La, Lb, dL, A2[kb]], "winc_kappa" => kap, "winc_excess_dB" => ex, "winc_R_dB" => pic_dB(maximum(r2.R[:, kb])),
                   "winc_mzi_il_cross_dB" => il0, "winc_mzi_il_bar_dB" => ilpi, "winc_mzi_xt_dB" => xt,
                   "winc_spread" => maximum(kap) - minimum(kap))
end

# ---------------------------------------------------------------- fabric
"Loss (dB) from stage / crossing counts and `nw` multilayer wiring regions (4 layer transitions each); no propagation."
count_il(B::Budget, st, xd, xl, nw) = 2B.il_fiber + st * B.il_mzi + xd * B.il_x_hub + xl * B.il_x_long + 4nw * B.il_via
const PG_CFGS = [(2, 20), (3, 11), (4, 7), (5, 5), (7, 3), (8, 2), (9, 2), (13, 1)]

"Loss matrix with state-dependent element loss, worst of the wavelengths (one ElementModel per wavelength)."
il_worst(F, B::Budget, Es) = reduce((x, y) -> max.(x, y), [il_matrix(F, B, E) for E in Es])

"Best of the candidate layouts of one (q, g, hub) under budget B: lowest worst-case loss of the down-selected switch."
function best_fabric(C, B::Budget, q, g, hub; Es = nothing)
    cands = unique([(1, 0), Tuple(get(C, "layout_max_q$q", [1, 0])), Tuple(get(C, "layout_sum_q$q", [1, 0]))])
    best = nothing
    for (t, c) in cands
        F = Fabric(q; g = g, hub = hub, t = t, c = c)
        IL = Es === nothing ? il_matrix(F, B) : il_worst(F, B, Es); rows, cols = downselect(IL, NPORT); S = IL[rows, cols]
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

# ---------------------------------------------------------------- crosstalk, polarisation, what it takes to match Palomar
const FLOOR_DB = -35.0              # assumed extinction floor of a switch element (mismatch of its two couplers)
const IL_ROT = 0.3                  # assumed loss of a polarisation rotator (a 3D device: not in reach of the 2D solvers)

"Budget of the three-layer technology with routing layers `gap` um apart, from components.toml (as in the fabric section)."
function tech_budget(C, gap; kw...)
    x = max(C["x_sin_sin_dB"][findfirst(v -> abs(v - gap) < 1e-9, C["x_sin_sin_gaps"])], 1e-4)
    mz = max(maximum(C["mzi_il_cross_dB"]), maximum(C["mzi_il_bar_dB"]), 0.15)
    Budget(; il_fiber = 1.0, il_mzi = mz, il_x_hub = x, il_x_long = x, il_via = 0.075, n_via = 12, alpha_dev = 1.5, alpha_long = 0.2, kw...)
end
"One element model per CWDM4 wavelength from the coupler numbers stored under `key` (dc or winc)."
elements_of(C, key) = [ElementModel(k; il_dc_dB = e, floor_dB = FLOOR_DB) for (k, e) in zip(C["$(key)_kappa"], C["$(key)_excess_dB"])]
stats(S) = @sprintf("min %.2f, mean %.2f, max %.2f dB", minimum(S), mean(S), maximum(S))
function used_perm(F, rows, cols, rng)
    p = zeros(Int, F.N); p[rows] .= cols[randperm(rng, length(cols))]; p
end

function sec_xtalk()
    C = TOML.parsefile(COMPF); B = tech_budget(C, 1.2); q, g = C["selected"]
    R = best_fabric(C, B, q, g, Symbol(C["selected_hub"])); F = R.F
    say(@sprintf("fabric-level crosstalk of the selected switch, PG(2,%d) with %d ports per point, %d x %d used", q, g, NPORT, NPORT))
    say("model: every 1x2 / 2x1 element passes its input to the selected side and leaks into the other: (1-2 kappa)^2 in the cross state,")
    say(@sprintf("the extinction floor %.0f dB (assumed: coupler mismatch) in the bar state; idle elements rest in the bar state. The power of every", FLOOR_DB))
    say("input is followed through every waveguide of the fabric (selector tree, hub demultiplexer, mesh, hub multiplexer, selector tree)")
    say("and summed at every output, as powers and, for the worst case, as amplitudes in phase. Crossings are treated separately below.")
    rng = MersenneTwister(1331)
    for (name, key) in (("band-balanced directional coupler (dc.txt)", "dc"), ("wavelength-insensitive coupler (winc.txt)", "winc"))
        haskey(C, "$(key)_kappa") || (say("\n", name, ": not available, run that section first"); continue)
        say("\n", name)
        say("   lam    kappa   element leak dB   crosstalk dB: worst of 50 random   mean   in-phase worst   worst found by search | element loss of a path dB: min mean max")
        wx = Float64[]; wc = Float64[]; ilmax = Float64[]
        for (lam, E, k) in zip(PIC_OBAND, elements_of(C, key), C["$(key)_kappa"])
            w = Float64[]; c = Float64[]; il = Float64[]
            for _ in 1:50
                r = crosstalk(F, used_perm(F, R.rows, R.cols, rng), E); push!(w, r.worst_dB); push!(c, r.worst_coherent_dB); append!(il, r.il_dB)
            end
            _, ws = worst_crosstalk(F, E, R.rows, R.cols; restarts = 3, sweeps = 2, seed = 7)
            say(@sprintf("  %.3f  %.4f      %6.1f                  %6.1f               %6.1f       %6.1f              %6.1f           |       %.2f %.2f %.2f",
                         lam, k, 10log10(E.leak[2]), maximum(w), mean(w), maximum(c), ws, minimum(il), mean(il), maximum(il)))
            push!(wx, max(maximum(w), ws)); push!(wc, maximum(c)); push!(ilmax, maximum(il))
        end
        say(@sprintf("   worst over the band: %.1f dB (powers), %.1f dB (amplitudes in phase)", maximum(wx), maximum(wc)))
        put_components("xt_$(key)_dB" => maximum(wx), "xt_$(key)_coherent_dB" => maximum(wc), "elil_$(key)_max_dB" => maximum(ilmax),
                       "xt_$(key)_lam_dB" => wx, "xt_$(key)_coherent_lam_dB" => wc, "elil_$(key)_lam_dB" => ilmax,
                       "leak_$(key)_lam_dB" => [10log10(E.leak[2]) for E in elements_of(C, key)])
    end
    say("\nThe crosstalk is second order in the element leak (an aggressor must leak in a tree of its own and again in a tree of the victim),")
    say(@sprintf("and the largest terms come from the other connections of the same hub, at most H - 1 = %d of them.", F.H - 1))
    a, b = Tuple(argmax(R.S)); m = path_metrics(F, R.rows[a], R.cols[b])
    act = m[3] * NPORT / (F.N * (F.P.q + 1)) + m[2] * F.H / F.H^2
    say("\nwaveguide crossings: the side-view FDTD gives the loss of a crossing, not the part of it that is captured by the crossed guide.")
    say(@sprintf("On the worst path %d + %d crossings meet about %.0f guides that carry another signal (one long-haul link in %d and one mesh link in %d", m[2],
                 m[3], act, F.P.q + 1, F.H))
    say(@sprintf("is lit), so crossing crosstalk stays below -40 dB if one crossing couples less than %.1f dB into the crossed guide. The total scattered", -40 - 10log10(act)))
    say(@sprintf("power of one crossing is %.1f dB at the 1.2 um gap, an upper bound that is not tight enough to show this; it needs a 3D calculation.",
                 10log10(1 - 10^(-C["x_sin_sin_dB"][end] / 10))))
    put_components("xt_crossing_required_dB" => -40 - 10log10(act), "xt_crossing_lit" => act, "xt_floor_dB" => FLOOR_DB)
end

function sec_polar()
    C = TOML.parsefile(COMPF)
    haskey(C, "pbs_il_te_dB") || error("run the pbs section first")
    say("polarisation diversity: a splitter at every port sends the quasi-TE part to one fabric and the quasi-TM part, through a rotator,")
    say("to a second identical fabric; the outputs are recombined by the mirror image. Splitter numbers from pbs.txt (2D FDTD, worst")
    say(@sprintf("CWDM4 wavelength); the rotator is a 3D device and its loss, %.1f dB, is assumed.", IL_ROT))
    say(@sprintf("One splitter: TE stays in the bar port with %.3f dB of loss and leaks %.1f dB into the TM port; TM crosses with %.3f dB of loss and leaves %.1f dB behind.",
                 C["pbs_il_te_dB"], C["pbs_leak_te_dB"], C["pbs_il_tm_dB"], C["pbs_leak_tm_dB"]))
    say("Each arm can pass further splitters in series (same port again): the unwanted polarisation is suppressed once more, the wanted one loses once more.")
    say("   splitters on the TM arm / TE arm   added loss TE dB   added loss TM dB   PDL dB   wrong-fabric light: TE dB   TM dB")
    pd(c, ce) = polarisation_diversity(0.0; il_pbs_te = C["pbs_il_te_dB"], il_pbs_tm = C["pbs_il_tm_dB"], leak_te_dB = C["pbs_leak_te_dB"],
                                       leak_tm_dB = C["pbs_leak_tm_dB"], il_rot = IL_ROT, cascade = c, cascade_te = ce)
    for (c, ce) in ((1, 1), (2, 1), (2, 2), (3, 2), (3, 3))
        p = pd(c, ce)
        say(@sprintf("              %d / %d                     %.3f              %.3f          %.3f            %7.1f         %7.1f", c, ce, p.il_te, p.il_tm, p.pdl,
                     p.wrong_path_te_dB, p.wrong_path_tm_dB))
    end
    c = something(findfirst(k -> 2k * C["pbs_leak_te_dB"] <= -38, 1:6), 6); ce = something(findfirst(k -> 2k * C["pbs_leak_tm_dB"] <= -38, 1:6), 6)
    p = pd(c, ce)
    say(@sprintf("\nselected: %d on the TM arm and %d on the TE arm (the fewest that keep the wrong-fabric light below -38 dB): the switch gains", c, ce))
    say(@sprintf("%.2f dB (TE) and %.2f dB (TM) of loss, %.2f dB of polarisation-dependent loss, and needs twice the switch elements and chip area.", p.il_te, p.il_tm, p.pdl))
    say("This symmetric-coupler splitter is weak (the TM mode couples only about five times more strongly than the TE mode); a better one")
    say("would be a three-dimensional design, outside the reach of the 2D solvers.")
    put_components("pol_cascade" => c, "pol_cascade_te" => ce, "pol_il_te_dB" => p.il_te, "pol_il_tm_dB" => p.il_tm, "pol_pdl_dB" => p.pdl,
                   "pol_wrong_dB" => max(p.wrong_path_te_dB, p.wrong_path_tm_dB))
end

function sec_beyond()
    C = TOML.parsefile(COMPF); B = tech_budget(C, 1.2); q, g = C["selected"]
    R = best_fabric(C, B, q, g, Symbol(C["selected_hub"])); F = R.F
    Ed = elements_of(C, "dc"); Ew = elements_of(C, "winc"); pol = max(C["pol_il_te_dB"], C["pol_il_tm_dB"])
    say("How close can the projective-plane switch come to Palomar (136 x 136, worst case 2 dB, return loss -38 dB)?")
    say("\n1. What this work computes (2D FDTD component numbers; the other numbers as in fabric.txt)")
    S1 = il_worst(F, B, Ed)[R.rows, R.cols]; S2 = il_worst(F, B, Ew)[R.rows, R.cols]
    tri(S) = [minimum(S), mean(S), maximum(S)]
    put_components("ladder_a" => tri(R.S), "ladder_b" => tri(S1), "ladder_c" => tri(S2), "ladder_d" => tri(S2 .+ pol))
    say("   a. fabric.txt (every stage at its worst state)                       ", stats(R.S))
    say("   b. element loss by state, band-balanced coupler, worst wavelength     ", stats(S1))
    say("   c. the same with the wavelength-insensitive coupler                   ", stats(S2))
    say("   d. c + polarisation diversity (two fabrics, worse polarisation)       ", stats(S2 .+ pol))
    say(@sprintf("   crosstalk (element leaks, worst wavelength): %.1f dB with the band-balanced coupler, %.1f dB with the wavelength-insensitive one",
                 C["xt_dc_dB"], C["xt_winc_dB"]))
    ncd = 2 * 16; ncw = 2 * 16                      # couplers per path; a wavelength-insensitive coupler is counted as one unit
    say(@sprintf("   return loss, on-chip couplers only: %d x %.1f dB -> %.1f dB incoherent (band-balanced, 20 nm grid); %d x %.1f dB -> %.1f dB",
                 ncd, C["dc_R_dB"], C["dc_R_dB"] + 10log10(ncd), ncw, C["winc_R_dB"], C["winc_R_dB"] + 10log10(ncw)))
    say("   (wavelength-insensitive, 25 nm grid). The coupler reflectance falls with the grid step (-40 dB at 30 nm, -48 dB at 20 nm for the simple")
    say("   coupler), so these sums are upper bounds set by the staircase of the bends, not by the device.")
    say("\n2. Targets for what the 2D solvers cannot give. These are requirements, not results of this work:")
    T = (il_fiber = 0.3, il_via = 0.02, alpha_dev = 0.5, alpha_long = 0.02, l_stage = 300.0, w_cell = 20.0, fill = 0.6)
    say(@sprintf("   fibre facet %.2f dB (was 1.0); layer transition %.3f dB (was 0.075); Si %.1f dB/cm (was 1.5); SiN %.2f dB/cm (was 0.2);", T.il_fiber, T.il_via,
                 T.alpha_dev, T.alpha_long))
    say(@sprintf("   switch element %.0f x %.0f um (was 400 x 25); fill %.1f (was 0.5); rotator %.1f dB as before.", T.l_stage, T.w_cell, T.fill, IL_ROT))
    Bt = tech_budget(C, 1.2; il_fiber = T.il_fiber, il_via = T.il_via, alpha_dev = T.alpha_dev, alpha_long = T.alpha_long, l_stage = T.l_stage,
                     w_cell = T.w_cell, fill = T.fill)
    say("   design space with these targets and the wavelength-insensitive coupler (switch-and-select hubs):")
    say("      q   g    N    IL of the best 136 x 136: min   mean    max      chip mm^2")
    best = nothing; trows = Vector{Float64}[]
    for (qq, gg) in PG_CFGS
        Rt = best_fabric(C, Bt, qq, gg, :sas; Es = Ew); fp = footprint(Rt.F, Bt)
        push!(trows, [qq, gg, Rt.F.N, minimum(Rt.S), mean(Rt.S), maximum(Rt.S), fp.area_mm2])
        say(@sprintf("     %2d  %2d  %3d                             %5.2f  %5.2f  %5.2f       %6.0f", qq, gg, Rt.F.N, minimum(Rt.S), mean(Rt.S), maximum(Rt.S), fp.area_mm2))
        (best === nothing || maximum(Rt.S) < maximum(best[1].S)) && (best = (Rt, qq, gg, fp))
    end
    Rt, qq, gg, fp = best; St = Rt.S
    say(@sprintf("   best: PG(2,%d) with %d port(s) per point: %s; with polarisation diversity: %s", qq, gg, stats(St), stats(St .+ pol)))
    a, b = Tuple(argmax(St)); a = Rt.rows[a]; b = Rt.cols[b]; m = path_metrics(Rt.F, a, b); ld, ll = PGOCS.path_lengths(Rt.F, Bt, m)
    el = maximum(element_il(Rt.F, E, a, b) for E in Ew)
    say(@sprintf("   worst path: facets %.2f + elements %.2f + crossings %.2f + transitions %.2f + propagation %.2f = %.2f dB (single polarisation)", 2Bt.il_fiber,
                 el, m[2] * Bt.il_x_hub + m[3] * Bt.il_x_long, Bt.n_via * Bt.il_via, ld * Bt.alpha_dev + ll * Bt.alpha_long, maximum(St)))
    say(@sprintf("   floorplan %.0f mm^2 per fabric (%.0f mm^2 with polarisation diversity); one reticle is 858 mm^2", fp.area_mm2, 2fp.area_mm2))
    gap2 = maximum(St) - 2.0
    say(gap2 <= 0 ? @sprintf("   This is %.2f dB below Palomar's 2 dB worst case for one polarisation.", -gap2) :
                    @sprintf("   This is still %.2f dB above Palomar's 2 dB worst case for one polarisation, and %.2f dB above with polarisation diversity.", gap2, gap2 + pol))
    say(@sprintf("   The facets and the switch elements alone are %.2f dB; 2 dB would need the two facets together below %.2f dB with everything else as targeted.",
                 2Bt.il_fiber + el, max(2Bt.il_fiber - gap2, 0.0)))
    put_components("target_rows" => trows, "target_values" => [T.il_fiber, T.il_via, T.alpha_dev, T.alpha_long, T.l_stage, T.w_cell, T.fill, IL_ROT],
                   "target_worst_terms" => [2Bt.il_fiber, el, m[2] * Bt.il_x_hub + m[3] * Bt.il_x_long, Bt.n_via * Bt.il_via, ld * Bt.alpha_dev + ll * Bt.alpha_long],
                   "ret_dc_incoh_dB" => C["dc_R_dB"] + 10log10(ncd), "ret_winc_incoh_dB" => C["winc_R_dB"] + 10log10(ncw))
    put_components("beyond_fdtd_il_max" => maximum(S2), "beyond_fdtd_pol_il_max" => maximum(S2 .+ pol), "beyond_target_il_max" => maximum(St),
                   "beyond_target_il_mean" => mean(St), "beyond_target_pol_il_max" => maximum(St .+ pol), "beyond_target_design" => [qq, gg],
                   "beyond_target_area_mm2" => fp.area_mm2)
    say("\n3. Where the projective plane goes beyond Palomar: more ports from whole switches")
    say("   Each hub is a complete 136 x 136 switch (a line), each point holds g = floor(136 / (q+1)) fibre ports, and each port reaches")
    say("   its q+1 hubs through a 1 x (q+1) selector. One hub on every path, strict-sense non-blocking (the same theorem). Loss = 2 dB (the")
    say("   hub, Palomar's worst case) + 2 s, with s the loss of a selector. A strict-sense Clos network of the same switches has three hubs on")
    say("   every path: 6 dB.")
    say("      q   selector   ports   hubs   ports per hub   loss with s = 0.5 dB   loss with s = 1.0 dB")
    for qq in (3, 4, 5, 7, 8, 9, 11, 13, 16)
        m5 = modular_metrics(qq, NPORT; il_hub = 2.0, il_selector = 0.5); m1 = modular_metrics(qq, NPORT; il_hub = 2.0, il_selector = 1.0)
        say(@sprintf("     %2d    1 x %-2d    %5d   %4d      %5.1f              %.1f dB                 %.1f dB", qq, qq + 1, m5.ports, m5.hubs, m5.ports_per_hub, m5.il, m1.il))
    end
    c = clos_of_modules(NPORT; il_hub = 2.0)
    say(@sprintf("   Clos of the same switches: %d ports from %d hubs (%.1f ports per hub), %.1f dB.", c.ports, c.hubs, c.ports_per_hub, c.il))
    say("   So the plane gives 3 to 16 times Palomar's port count at 3 to 4 dB instead of the 6 dB of a Clos cascade, as long as a selector")
    say("   loses less than 2 dB; it uses 0.7 (q = 3) to 2.8 (q = 16) times as many hubs per port as Clos. The selector loss is an assumption: no selector is")
    say("   designed here, and one built from the Mach-Zehnder trees above would pay two extra fibre facets.")
    say("\n4. Scorecard against Palomar")
    say("   port count 136 x 136            matched by one chip (155 built); exceeded only by the fabric of whole switches (item 3)")
    say(@sprintf("   insertion loss 2 dB worst       NOT met: %.1f dB computed here; %.1f dB if every target of item 2 is reached (single polarisation)", maximum(S2), maximum(St)))
    say(@sprintf("   return loss -38 dB worst        not shown: on-chip couplers alone sum to %.1f dB", C["winc_R_dB"] + 10log10(ncw)))
    say(@sprintf("   crosstalk (no Palomar figure)   %.1f dB from element leaks with the wavelength-insensitive coupler; crossings not computed", C["xt_winc_dB"]))
    say(@sprintf("   polarisation independence       reached only with two fabrics: +%.2f dB, PDL %.2f dB, twice the chip", pol, C["pol_pdl_dB"]))
    say("   switching time, power           not modelled")
end

function sec_summary()
    open(joinpath(OUT, "summary.txt"), "w") do io
        for s in ("plane", "valid", "interlayer", "dc", "crossing", "fabric", "couplers", "pbs", "winc", "xtalk", "polar", "beyond", "gapext", "designed", "match2")
            f = joinpath(OUT, "$s.txt")
            isfile(f) ? (write(io, read(f, String)); println(io)) : println(io, "# $s: not run\n")
        end
    end
    println("wrote ", joinpath(OUT, "summary.txt"))
end

const SECS = Dict("plane" => sec_plane, "valid" => sec_valid, "interlayer" => sec_interlayer, "dc" => sec_dc, "gapext" => sec_gapext, "designed" => sec_designed, "match2" => sec_match2,
                  "crossing" => sec_crossing, "fabric" => sec_fabric, "couplers" => sec_couplers, "pbs" => sec_pbs, "winc" => sec_winc,
                  "xtalk" => sec_xtalk, "polar" => sec_polar, "beyond" => sec_beyond)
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
