# The projective-plane optical circuit switch of scripts/86_pg_ocs.jl redesigned for a silicon-nitride-only process of the
# SkyWater SP90 class: no silicon layer, so the switch elements, the wiring and the facets are all nitride.
#   julia -t auto --project=. scripts/86b_ocs_sp90.jl SECTION [te|tm]
# SECTION:
#   modes       the assumed stack, strip modes of both polarisations, cross-checks against results/skywater_tfln (branch studio)
#   couplers    top-view FDTD: directional coupler against length, quasi-TE or quasi-TM (second argument; default both)
#   wincdesign  wavelength-insensitive coupler: one geometry for both polarisations from the circuit model
#   winc        FDTD sweep of that coupler over the delay (te|tm|both)
#   wincfit     circuit model fitted to the two sweeps, and the coupler redesigned with it
#   winccheck   FDTD of the redesigned coupler (te|tm|both)
#   wincconv    the same coupler at 30 and 25 nm grids: convergence of the splitting and of the reflection (te|tm|both)
#   wincsym     the 30 nm run with the coupler axis on a grid line (the two guides mirror images on the grid) (te|tm|both)
#   wincsettle  the 40 nm run for twice the transit time: the reflection against what is left in the domain (te|tm|both)
#   crossing    side-view FDTD: a guide of the other wiring layer crossing above, both polarisations, against the layer gap
#   tmcheck     the TM mode solver and expansion against the 2D FDTD on two overlapping layers
#   transition  hop between the wiring layers by eigenmode expansion for both polarisations, against the layer gap
#   facet       fibre facet of the nitride layer (scalar mode overlap)
#   thermal     nitride thermo-optic phase shifter: 2D heat model, power for pi, time constants, with and without trenches
#   budget      fabric design, loss of both polarisations, crosstalk with idle elements unpowered, electrical power, area
#   summary     concatenate results/ocs_sp90/<section>.txt into summary.txt
# CPU only. Writes results/ocs_sp90/<section>.txt and keys_<section>.toml (each section its own file, so that the FDTD
# sections of the two polarisations can run at the same time).
#
# What is public about SP90 and what is assumed is stated in the `modes` section; see also results/skywater_tfln/summary.txt.
ENV["GKSwstype"] = "100"
using MetaFD, KernelAbstractions, LinearAlgebra, Printf, Statistics, Random, TOML
include(joinpath(@__DIR__, "..", "src", "fdtd2d_te.jl"))
include(joinpath(@__DIR__, "..", "src", "pic2d.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_trans.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_thermal.jl"))
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
using .PGOCS
include(joinpath(@__DIR__, "..", "src", "ocs_sp90.jl"))
const OUT = joinpath(@__DIR__, "..", "results", "ocs_sp90"); mkpath(OUT)
const SECTION = isempty(ARGS) ? "modes" : ARGS[1]
const POLARG = length(ARGS) >= 2 ? ARGS[2] : "both"
const NPORT = 136
const S = SP90                                      # the assumed stack (src/ocs_sp90.jl)
logf = Ref{IOStream}()
say(a...) = (s = string(a...); println(s); println(logf[], s); flush(logf[]))
function section(f, name)
    logf[] = open(joinpath(OUT, "$name.txt"), "w")
    say("# ", name, "   CPU ", Threads.nthreads(), " threads   ", Libc.strftime("%Y-%m-%d %H:%M", time()))
    t = @elapsed f()
    say(@sprintf("[%s done in %.1f s]", name, t)); close(logf[])
end
"Write the keys of one section (results/ocs_sp90/keys_<name>.toml)."
put_keys(name, pairs::Pair...) = open(io -> TOML.print(io, Dict{String,Any}(String(k) => v for (k, v) in pairs); sorted = true), joinpath(OUT, "keys_$name.toml"), "w")
"All keys written so far, merged."
function all_keys()
    d = Dict{String,Any}()
    for f in sort!(filter(f -> startswith(f, "keys_") && endswith(f, ".toml"), readdir(OUT))); merge!(d, TOML.parsefile(joinpath(OUT, f))); end
    d
end
fmt(v; d = 4) = join([@sprintf("%.*f", d, x) for x in v], " ")
dBs(v; d = 4) = join([@sprintf("%.*f", d, -pic_dB(x)) for x in v], " ")
pols() = POLARG == "both" ? ("te", "tm") : (POLARG,)
"Top-view solver and core index of a polarisation: quasi-TE strips are the Hz solver with the TE slab index, quasi-TM the Ez solver with the TM slab index."
topview(p) = p == "te" ? (:H, sp90_slab_index(:te)) : (:E, sp90_slab_index(:tm))

# ---------------------------------------------------------------- couplers
"""
Per-wavelength fit kappa = sin^2(c0 + c1 Lc) of a length sweep. Only lengths with kappa below `maxcross` are used: near
complete transfer the phase is a poor function of kappa and its branch (before or past the maximum) is not known.
"""
function dc_fit(Lcs, cross; maxcross = 0.92)
    c0 = Float64[]; c1 = Float64[]
    for f in 1:size(cross, 1)
        use = [k for k in eachindex(Lcs) if cross[f, k] < maxcross]; length(use) >= 2 || error("dc_fit: fewer than two usable lengths")
        ph = asin.(sqrt.(clamp.(cross[f, use], 0, 1)))
        a, b = [ones(length(use)) Lcs[use]] \ ph; push!(c0, a); push!(c1, b)
    end
    c0, c1
end

function sec_couplers(p)
    pol, nc = topview(p); Lcs = [0.0, 8.0, 16.0, 24.0]
    say(@sprintf("directional coupler, quasi-%s, top view (%s solver, core index %.4f), guides %.2f um, gap %.2f um, cosine S-bends %.0f um long,", uppercase(p),
                 pol == :H ? "Hz" : "Ez", nc, S.w, S.gap, S.Ls))
    say(@sprintf("ports %.1f um apart, h = 40 nm. kappa = sin^2(c0 + c1 Lc) per wavelength.", S.sep))
    r = pic_dc(Lcs; pol = pol, n_core = nc, width = S.w, gap = S.gap, Ls = S.Ls, sep = S.sep, h = 0.04)
    c0, c1 = dc_fit(Lcs, r.cross)
    say("  Lc um   cross @ 1271 1291 1311 1331        1 - bar - cross @ 1271 .. 1331           R dB    residual")
    for (k, Lc) in enumerate(Lcs)
        say(@sprintf("  %5.1f   %s        %s       %6.1f   %.0e", Lc, fmt(r.cross[:, k]), join((@sprintf("%+.4f", x) for x in 1 .- r.bar[:, k] .- r.cross[:, k]), " "),
                     pic_dB(maximum(r.R[:, k])), r.residual))
    end
    say("  cross-over length Lpi um: ", fmt(π ./ (2 .* c1); d = 2), "    bend-equivalent length um: ", fmt(c0 ./ c1; d = 2))
    lp = [sp90_coupling_length(p, l) for l in PIC_OBAND]
    say("  supermodes of the two straight guides (finite differences, no bends): Lpi um: ", fmt(lp; d = 2))
    say(@sprintf("  FDTD / supermodes: %s", fmt((π ./ (2 .* c1)) ./ lp; d = 3)))
    put_keys("couplers_$p", "fit_$(p)_c0" => c0, "fit_$(p)_c1" => c1, "dc_$(p)_Lcs" => Lcs, "dc_$(p)_cross" => [r.cross[:, k] for k in eachindex(Lcs)],
             "dc_$(p)_loss" => [1 .- r.bar[:, k] .- r.cross[:, k] for k in eachindex(Lcs)], "dc_$(p)_R_dB" => pic_dB(maximum(r.R)), "dc_$(p)_Lpi_modes" => lp)
end

# ---------------------------------------------------------------- wavelength-insensitive coupler for both polarisations
const WINC = (Ls = 24.0, Lm = 40.0, dm = 0.6, margin = 2.2, bend = :sin)   # S-bends and delay section: no step of curvature at any junction
"Strip index of the top-view model at each wavelength (the core index is that of 1310 nm at all wavelengths, as in the FDTD)."
topview_neff(p) = (v = topview(p); [pic_slab_mode(v[2], PIC_N_SIO2, S.w, l; pol = v[1]).neff for l in PIC_OBAND])
"""
Circuit-model fit (c0, c1) of the coupler of `WINC` for a polarisation and a bulge A of the delay arm. c1 is the fit of
the FDTD length sweep. The bend term is a quadrature of the coupling along the S-bends and along the two ends of the
bulges (`sp90_path_phase`), multiplied by the ratio of the FDTD bend term of the sweep to the same quadrature for the
bends of the sweep. Each of the two couplers has one S-bend end and one bulge end.
"""
function winc_fit(K, p, A)
    cross = reduce(hcat, K["dc_$(p)_cross"]); c0, c1 = dc_fit(Float64.(K["dc_$(p)_Lcs"]), cross)
    dx = S.sep / 2 - (S.w + S.gap) / 2; out = Float64[]; cal = Float64[]
    for (f, lam) in enumerate(PIC_OBAND)
        ell = sp90_decay_length(p, lam)
        ref = 2 * sp90_path_phase(c1[f], ell, y -> 2 * (dx - pic_sbend(y, 0.0, S.Ls, 0.0, dx)[1]), S.Ls)                       # the bends of the sweep
        cb = 2 * sp90_path_phase(c1[f], ell, y -> 2 * (dx - pic_sbend(y, 0.0, WINC.Ls, 0.0, dx; shape = WINC.bend)[1]), WINC.Ls)
        cm = sp90_path_phase(c1[f], ell, y -> pic_bump(y, 0.0, WINC.Lm, 2WINC.dm + A; shape = WINC.bend)[1], WINC.Lm)
        push!(cal, c0[f] / ref); push!(out, cal[end] * (cb + cm) / 2)
    end
    out, c1, cal
end

function sec_wincdesign()
    K = all_keys(); (haskey(K, "dc_te_cross") && haskey(K, "dc_tm_cross")) || error("run `couplers te` and `couplers tm` first")
    say("One wavelength-insensitive coupler for both polarisations: two directional couplers (gap ", S.gap, " um) of lengths La and Lb with a path")
    say("difference dL between them, made by bulging one arm more than the other over ", WINC.Lm, " um. S-bends (", WINC.Ls, " um) and bulges are of the shape")
    say("s - sin(2 pi s) / (2 pi): no junction has a step of curvature. Circuit model: phase per length from the FDTD length sweeps (lengths")
    say("with kappa < 0.92); bend and bulge terms by quadrature of the coupling, scaled by the FDTD bend term of the sweep over the same quadrature.")
    nes = [topview_neff(p) for p in ("te", "tm")]; A = 1.4; e = La = Lb = dL = 0.0; fits = Any[]
    for it in 1:3                                                   # the bulge enters its own coupling term weakly: iterate
        fits = [winc_fit(K, p, A)[1:2] for p in ("te", "tm")]
        e, La, Lb, dL = sp90_winc_design(fits, nes, PIC_OBAND); A = pic_bump_amp(WINC.Lm, WINC.dm, dL; shape = WINC.bend)
    end
    for (p, (c0, c1)) in zip(("te", "tm"), fits)
        say(@sprintf("  %s: cross-over length %s um, bend-equivalent length %s um (FDTD / quadrature on the sweep %s)", uppercase(p), fmt(π ./ (2 .* c1); d = 2), fmt(c0 ./ c1; d = 2),
                     fmt(winc_fit(K, p, A)[3]; d = 3)))
    end
    say(@sprintf("  best for both: La = %.1f um, Lb = %.1f um, dL = %.3f um; largest |kappa - 1/2| = %.4f", La, Lb, dL, e))
    for (p, (c0, c1), ne) in zip(("te", "tm"), fits, nes)
        say(@sprintf("     %s kappa @ 1271 .. 1331: %s", uppercase(p), fmt(pic_winc_model(c0, c1, ne, PIC_OBAND, La, Lb, dL))))
    end
    for (p, (c0, c1), ne) in zip(("te", "tm"), fits, nes)
        e1, a1, b1, d1 = pic_winc_design(c0, c1, ne, PIC_OBAND; total = 45.0)
        say(@sprintf("  best for %s alone: La = %.1f, Lb = %.1f, dL = %.3f: |kappa - 1/2| <= %.4f", uppercase(p), a1, b1, d1, e1))
    end
    say("  tolerance of the common design (largest |kappa - 1/2| over both polarisations and the band):")
    tol(f) = maximum(maximum(abs.(f(c0, c1, ne) .- 0.5)) for ((c0, c1), ne) in zip(fits, nes))
    tols = [tol((c0, c1, ne) -> pic_winc_model(1.05 .* c0, 1.05 .* c1, ne, PIC_OBAND, La, Lb, dL)), tol((c0, c1, ne) -> pic_winc_model(0.95 .* c0, 0.95 .* c1, ne, PIC_OBAND, La, Lb, dL)),
            tol((c0, c1, ne) -> pic_winc_model(c0, c1, ne, PIC_OBAND, La, Lb, dL + 0.01)), tol((c0, c1, ne) -> pic_winc_model(c0, c1, ne, PIC_OBAND, La, Lb, dL - 0.01))]
    say(@sprintf("     coupling 5 %% stronger / weaker: %.4f / %.4f;   dL +- 10 nm: %.4f / %.4f", tols...))
    tmx = maximum(abs.(pic_winc_model(1.06 .* fits[2][1], 1.06 .* fits[2][2], nes[2], PIC_OBAND, La, Lb, dL) .- 0.5))
    say(@sprintf("     quasi-TM coupling 6 %% stronger than modelled, as the semi-vectorial solver of the modes section indicates: TM |kappa - 1/2| <= %.4f", tmx))
    amp = WINC.dm + A; rmin = WINC.Lm^2 / (8π * amp)
    say(@sprintf("  delay section: both arms bulge %.1f um, one arm %.3f um more (smallest bend radius %.0f um). Coupler length %.1f um.", WINC.dm, A, rmin,
                 2WINC.Ls + La + Lb + WINC.Lm))
    put_keys("wincdesign", "winc_La" => La, "winc_Lb" => Lb, "winc_dL" => dL, "winc_A0" => A, "winc_model_err" => e, "winc_length_um" => 2WINC.Ls + La + Lb + WINC.Lm,
             "winc_tol" => tols, "winc_rmin_um" => rmin, "winc_tm_sv_err" => tmx)
end

"FDTD of the coupler of `wincdesign` with the extra bulges `As`, one polarisation."
function winc_run(p, As, h)
    K = all_keys(); pol, nc = topview(p)
    pic_winc([(La = K["winc_La"], Lb = K["winc_Lb"], A = a) for a in As]; pol = pol, n_core = nc, width = S.w, gap = S.gap, sep = S.sep, Ls = WINC.Ls, Lm = WINC.Lm, dm = WINC.dm,
             h = h, margin = WINC.margin, bend = WINC.bend)
end
function winc_table(As, r)
    say("     A um    dL um    cross @ 1271 1291 1311 1331        spread    1 - bar - cross @ 1271 .. 1331          R dB")
    for (k, a) in enumerate(As)
        say(@sprintf("   %.3f   %.3f    %s       %.4f    %s      %6.1f", a, pic_bump_extra(WINC.Lm, WINC.dm + a; shape = WINC.bend) - pic_bump_extra(WINC.Lm, WINC.dm; shape = WINC.bend), fmt(r.cross[:, k]),
                     maximum(r.cross[:, k]) - minimum(r.cross[:, k]), join((@sprintf("%+.4f", x) for x in 1 .- r.bar[:, k] .- r.cross[:, k]), " "), pic_dB(maximum(r.R[:, k]))))
    end
end

function sec_winc(p)
    K = all_keys(); haskey(K, "winc_A0") || error("run `wincdesign` first")
    As = K["winc_A0"] .+ [-0.10, -0.05, 0.0, 0.05, 0.10]
    say(@sprintf("wavelength-insensitive coupler, quasi-%s, FDTD at h = 40 nm: La = %.1f, Lb = %.1f um, sweep of the extra bulge A of the delay arm", uppercase(p), K["winc_La"], K["winc_Lb"]))
    r = winc_run(p, As, 0.04); winc_table(As, r); say(@sprintf("   residual %.0e", r.residual))
    put_keys("winc_$p", "wincs_$(p)_A" => As, "wincs_$(p)_cross" => [r.cross[:, k] for k in eachindex(As)], "wincs_$(p)_bar" => [r.bar[:, k] for k in eachindex(As)],
             "wincs_$(p)_R_dB" => pic_dB(maximum(r.R)))
end

"Path difference of the delay section for a bulge A."
winc_dL(A) = pic_bump_extra(WINC.Lm, WINC.dm + A; shape = WINC.bend) - pic_bump_extra(WINC.Lm, WINC.dm; shape = WINC.bend)

"""
The circuit model fitted to the FDTD sweep of a polarisation: one factor on the bend and bulge term and one on the
phase per length, by least squares over all bulges and wavelengths. Returns (rms, bend factor, length factor).
"""
function winc_calibrate(K, p)
    As = K["wincs_$(p)_A"]; X = reduce(hcat, K["wincs_$(p)_cross"]); ne = topview_neff(p); La = K["winc_La"]; Lb = K["winc_Lb"]
    fits = [winc_fit(K, p, A) for A in As]; best = (Inf, 1.0, 1.0)
    for f in 0.70:0.005:1.50, g in 0.94:0.005:1.08
        e = sqrt(sum(sum(abs2, pic_winc_model(f .* fits[k][1], g .* fits[k][2], ne, PIC_OBAND, La, Lb, winc_dL(As[k])) .- X[:, k]) for k in eachindex(As)) / (4 * length(As)))
        e < best[1] && (best = (e, f, g))
    end
    best
end

function sec_wincfit()
    K = all_keys(); (haskey(K, "wincs_te_A") && haskey(K, "wincs_tm_A")) || error("run `winc te` and `winc tm` first")
    say("The first coupler is flat over the band and sits near 0.54 instead of 1/2 in both polarisations (winc_te.txt, winc_tm.txt): the circuit")
    say("model had the bend and bulge terms wrong. It is fitted to the two FDTD sweeps (one factor on that term, one on the phase per length):")
    cal = Dict(p => winc_calibrate(K, p) for p in ("te", "tm"))
    for p in ("te", "tm"); say(@sprintf("  %s: bend term x %.3f, phase per length x %.3f; the model then differs from the FDTD by %.4f rms in kappa", uppercase(p), cal[p][2], cal[p][3], cal[p][1])); end
    nes = [topview_neff(p) for p in ("te", "tm")]; A = K["winc_A0"]; e = La = Lb = dL = 0.0; fits = Any[]
    for it in 1:3
        fits = [(c = winc_fit(K, p, A); (cal[p][2] .* c[1], cal[p][3] .* c[2])) for p in ("te", "tm")]
        e, La, Lb, dL = sp90_winc_design(fits, nes, PIC_OBAND); A = pic_bump_amp(WINC.Lm, WINC.dm, dL; shape = WINC.bend)
    end
    say(@sprintf("  redesign with the fitted model: La = %.1f um, Lb = %.1f um, dL = %.3f um (bulge A = %.3f um); largest |kappa - 1/2| = %.4f", La, Lb, dL, A, e))
    for (p, (c0, c1), ne) in zip(("te", "tm"), fits, nes); say(@sprintf("     %s kappa @ 1271 .. 1331: %s", uppercase(p), fmt(pic_winc_model(c0, c1, ne, PIC_OBAND, La, Lb, dL)))); end
    tmx = maximum(abs.(pic_winc_model(1.06 .* fits[2][1], 1.06 .* fits[2][2], nes[2], PIC_OBAND, La, Lb, dL) .- 0.5))
    say(@sprintf("  with quasi-TM coupling 6 %% stronger than in this model (semi-vectorial solver, modes.txt): TM |kappa - 1/2| <= %.4f; a common design for", tmx))
    f6 = [fits[1], (1.06 .* fits[2][1], 1.06 .* fits[2][2])]; e6 = sp90_winc_design(f6, nes, PIC_OBAND)
    say(@sprintf("  that case exists too: La = %.1f, Lb = %.1f, dL = %.3f with |kappa - 1/2| <= %.4f (circuit model only).", e6[2], e6[3], e6[4], e6[1]))
    say(@sprintf("  Coupler length %.1f um.", 2WINC.Ls + La + Lb + WINC.Lm))
    put_keys("wincfit", "winc2_La" => La, "winc2_Lb" => Lb, "winc2_dL" => dL, "winc2_A0" => A, "winc2_model_err" => e, "winc2_length_um" => 2WINC.Ls + La + Lb + WINC.Lm,
             "winc2_cal_te" => collect(cal["te"]), "winc2_cal_tm" => collect(cal["tm"]), "winc2_tm_sv_err" => tmx, "winc2_sv_design" => collect(e6))
end

const CHECK_DA = [-0.04, 0.0, 0.04]
function sec_winccheck(p)
    K = all_keys(); haskey(K, "winc2_A0") || error("run `wincfit` first")
    pol, nc = topview(p); As = K["winc2_A0"] .+ CHECK_DA
    say(@sprintf("redesigned coupler, quasi-%s, FDTD at h = 40 nm (%.0f cells per wavelength in the film, as 25 nm is for silicon): La = %.1f, Lb = %.1f um", uppercase(p),
                 1.301 / sp90_slab_index(:te) / 0.04, K["winc2_La"], K["winc2_Lb"]))
    r = pic_winc([(La = K["winc2_La"], Lb = K["winc2_Lb"], A = a) for a in As]; pol = pol, n_core = nc, width = S.w, gap = S.gap, sep = S.sep, Ls = WINC.Ls, Lm = WINC.Lm, dm = WINC.dm,
                 h = 0.04, margin = WINC.margin, bend = WINC.bend)
    winc_table(As, r); say(@sprintf("   residual %.0e", r.residual))
    put_keys("winccheck_$p", "wincc_$(p)_A" => collect(As), "wincc_$(p)_cross" => [r.cross[:, k] for k in eachindex(As)], "wincc_$(p)_bar" => [r.bar[:, k] for k in eachindex(As)],
             "wincc_$(p)_R_dB" => [pic_dB(maximum(r.R[:, k])) for k in eachindex(As)])
end

"The bulge of the check runs that suits both polarisations best, and its index among the members."
check_member(K) = argmin([maximum(maximum(abs.(K["wincc_$(p)_cross"][k] .- 0.5)) for p in ("te", "tm")) for k in eachindex(K["wincc_te_A"])])

function sec_wincconv(p)
    K = all_keys(); (haskey(K, "wincc_te_A") && haskey(K, "wincc_tm_A")) || error("run `winccheck te` and `winccheck tm` first")
    k0 = check_member(K); A = K["wincc_te_A"][k0]; pol, nc = topview(p)
    say(@sprintf("grid convergence of the redesigned coupler, quasi-%s, bulge %.3f um: the same structure at finer grids", uppercase(p), A))
    say("   h nm    cross @ 1271 1291 1311 1331        1 - bar - cross @ 1271 .. 1331          R dB    residual")
    line(h, c, b, R, res) = say(@sprintf("   %4.0f    %s        %s      %6.1f   %s", 1000h, fmt(c), join((@sprintf("%+.4f", 1 - x - y) for (x, y) in zip(b, c)), " "), R, res))
    line(0.04, K["wincc_$(p)_cross"][k0], K["wincc_$(p)_bar"][k0], K["wincc_$(p)_R_dB"][k0], "(winccheck)")
    hs = Float64[0.04]; cs = [Float64.(K["wincc_$(p)_cross"][k0])]; bs = [Float64.(K["wincc_$(p)_bar"][k0])]; Rs = Float64[K["wincc_$(p)_R_dB"][k0]]
    for h in (0.03, 0.025)
        r = pic_winc([(La = K["winc2_La"], Lb = K["winc2_Lb"], A = A)]; pol = pol, n_core = nc, width = S.w, gap = S.gap, sep = S.sep, Ls = WINC.Ls, Lm = WINC.Lm, dm = WINC.dm,
                     h = h, margin = WINC.margin, bend = WINC.bend)
        push!(hs, h); push!(cs, r.cross[:, 1]); push!(bs, r.bar[:, 1]); push!(Rs, pic_dB(maximum(r.R[:, 1])))
        line(h, cs[end], bs[end], Rs[end], @sprintf("%.0e", r.residual))
        put_keys("wincconv_$p", "conv_$(p)_h" => hs, "conv_$(p)_cross" => cs, "conv_$(p)_bar" => bs, "conv_$(p)_R_dB" => Rs, "conv_A" => A)
    end
    say(@sprintf("   kappa moves by at most %.4f from 40 nm to the finest grid; the reflection goes from %.1f to %.1f dB.", maximum(abs.(cs[end] .- cs[1])), Rs[1], Rs[end]))
end

"Position of the coupler axis on the grid in cells (domain of `pic_two_guide`): the two guides are mirror images on the grid only if this is a whole or half number."
axis_cells(h, margin) = (2 * 40 * h + 2margin + S.sep + S.w) / 2 / h

function sec_wincsym(p)
    K = all_keys(); haskey(K, "wincc_te_A") || error("run `winccheck` first")
    k0 = check_member(K); A = K["wincc_te_A"][k0]; pol, nc = topview(p); m2 = 2.22
    say(@sprintf("the redesigned coupler, quasi-%s, at h = 30 nm with its axis on a grid line (margin %.2f um instead of %.2f um)", uppercase(p), m2, WINC.margin))
    say(@sprintf("   axis position in cells: h = 40 nm %.2f, 30 nm %.2f, 25 nm %.2f with the margin of the other runs; %.2f here.", axis_cells(0.04, WINC.margin), axis_cells(0.03, WINC.margin),
                 axis_cells(0.025, WINC.margin), axis_cells(0.03, m2)))
    say("   Off a grid line the two guides are rasterised differently: the coupler is then one of two slightly unequal guides.")
    r = pic_winc([(La = K["winc2_La"], Lb = K["winc2_Lb"], A = A)]; pol = pol, n_core = nc, width = S.w, gap = S.gap, sep = S.sep, Ls = WINC.Ls, Lm = WINC.Lm, dm = WINC.dm,
                 h = 0.03, margin = m2, bend = WINC.bend)
    say("   cross @ 1271 1291 1311 1331        1 - bar - cross @ 1271 .. 1331          R dB    residual")
    say(@sprintf("   %s        %s      %6.1f   %.0e", fmt(r.cross[:, 1]), join((@sprintf("%+.4f", 1 - x - y) for (x, y) in zip(r.bar[:, 1], r.cross[:, 1])), " "), pic_dB(maximum(r.R[:, 1])), r.residual))
    put_keys("wincsym_$p", "sym_$(p)_cross" => r.cross[:, 1], "sym_$(p)_bar" => r.bar[:, 1], "sym_$(p)_R_dB" => pic_dB(maximum(r.R[:, 1])), "sym_margin" => m2)
end

function sec_wincsettle(p)
    K = all_keys(); haskey(K, "wincc_te_A") || error("run `winccheck` first")
    k0 = check_member(K); A = K["wincc_te_A"][k0]; pol, nc = topview(p)
    say(@sprintf("the redesigned coupler, quasi-%s, h = 40 nm, run for twice the transit time: is its reflection real or what is left in the domain at the end?", uppercase(p)))
    r = pic_winc([(La = K["winc2_La"], Lb = K["winc2_Lb"], A = A)]; pol = pol, n_core = nc, width = S.w, gap = S.gap, sep = S.sep, Ls = WINC.Ls, Lm = WINC.Lm, dm = WINC.dm,
                 h = 0.04, margin = WINC.margin, bend = WINC.bend, settle = 2.0)
    say("   run        cross @ 1271 1291 1311 1331        R dB @ 1271 .. 1331               residual")
    say(@sprintf("   winccheck  %s        %6.1f (worst)                    (see winccheck_%s.txt)", fmt(K["wincc_$(p)_cross"][k0]), K["wincc_$(p)_R_dB"][k0], p))
    say(@sprintf("   twice      %s        %s       %.0e", fmt(r.cross[:, 1]), join((@sprintf("%6.1f", pic_dB(x)) for x in r.R[:, 1]), " "), r.residual))
    put_keys("wincsettle_$p", "settle_$(p)_cross" => r.cross[:, 1], "settle_$(p)_bar" => r.bar[:, 1], "settle_$(p)_R_dB" => pic_dB(maximum(r.R[:, 1])), "settle_$(p)_residual" => r.residual)
end

# ---------------------------------------------------------------- modes
"Stoichiometric Si3N4, Luke et al., Opt. Lett. 40, 4823 (2015), and fused silica, Malitson, JOSA 55, 1205 (1965): used only for the 1550 nm cross-check."
n_sin_luke(λ) = sqrt(1 + 3.0249λ^2 / (λ^2 - 0.1353406^2) + 40314λ^2 / (λ^2 - 1239.842^2))
n_sio2_malitson(λ) = sqrt(1 + 0.6961663λ^2 / (λ^2 - 0.0684043^2) + 0.4079426λ^2 / (λ^2 - 0.1162414^2) + 0.8974794λ^2 / (λ^2 - 9.896161^2))
"Keys of the SkyWater TFLN study (scripts/88_skywater_tfln.jl): from this tree once the branch studio is merged, else read from that branch; empty when neither has them."
function studio_keys()
    d = Dict{String,Any}(); dir = joinpath(@__DIR__, "..", "results", "skywater_tfln")
    for sec in ("fiber", "transition", "eo", "thermal", "rf")
        f = joinpath(dir, "keys_$sec.toml")
        txt = isfile(f) ? read(f, String) : try read(pipeline(`git -C $(@__DIR__) show studio:julia/MetaFD/results/skywater_tfln/keys_$sec.toml`; stderr = devnull), String) catch; "" end
        isempty(txt) || merge!(d, TOML.parse(txt))
    end
    d
end

function sec_modes()
    say("Assumed all-nitride stack (SkyWater publishes no SP90 thicknesses, indices, losses or rules; see src/ocs_sp90.jl):")
    say(@sprintf("  Si3N4 core %.2f x %.2f um (index %.3f) in SiO2 (%.4f) at 1310 nm; coupler gap %.2f um; two wiring layers of the same film with a patch", S.w, S.t, PIC_N_SIN,
                 PIC_N_SIO2, S.gap))
    say(@sprintf("  layer between them at a transition (layer gap %s um, chosen in the budget); wiring guides %.1f um wide; %.0f um oxide below, %.0f um", join((@sprintf("%.1f", sp90_layer_gap(g)) for g in S.hop_gaps), " / "),
                 S.w_route, S.t_box))
    say(@sprintf("  between core and heater.", ))
    say("\n1. Strip modes (effective-index method: slab mode of the film, then the lateral slab), 1271 .. 1331 nm")
    for p in (:te, :tm)
        ns = sp90_slab_index(p); lat = p == :te ? :H : :E
        n2 = pic_slab_mode(ns, PIC_N_SIO2, S.w, 1.271; pol = lat, m = 1).neff                       # second lateral mode at the short edge of the band
        nv = pic_slab_mode(PIC_N_SIN, PIC_N_SIO2, S.t, 1.271; pol = p == :te ? :E : :H, m = 1).neff  # second mode of the film
        say(@sprintf("  quasi-%s: film index %.4f, strip index %s; second lateral mode %s, second film mode %s", uppercase(string(p)), ns,
                     fmt([sp90_strip_index(p; lam = l) for l in PIC_OBAND]), isnan(n2) ? "cut off" : @sprintf("%.4f", n2), isnan(nv) ? "cut off" : @sprintf("%.4f", nv)))
    end
    sv = Dict(p => pic_tip_mode(S.w, S.t; n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = 1.311, h = 0.025, half = 4.0, pol = p).neff for p in (:te, :tm))
    say(@sprintf("  semi-vectorial cross-section solver at 1311 nm: quasi-TE %.4f, quasi-TM %.4f. The effective-index method is %.3f and %.3f too high.", sv[:te], sv[:tm],
                 sp90_strip_index(:te; lam = 1.311) - sv[:te], sp90_strip_index(:tm; lam = 1.311) - sv[:tm]))
    say("\n2. Why this core: cross-over length of two parallel strips, quasi-TM over quasi-TE, at a 0.5 um gap and 1271 / 1331 nm")
    say("   (a) supermodes of the top-view model that the FDTD below solves (effective-index method)")
    rows = Vector{Float64}[]
    for (t, w) in ((0.4, 1.0), (0.4, 0.7), (0.5, 0.8), (0.5, 0.6), (0.6, 0.6))
        r = [sp90_coupling_length(:tm, l; w = w, t = t) / sp90_coupling_length(:te, l; w = w, t = t) for l in (1.271, 1.331)]
        say(@sprintf("   core %.1f x %.1f um: %.3f / %.3f%s", w, t, r..., (t, w) == (S.t, S.w) ? "   <- chosen" : (t, w) == (0.4, 1.0) ? "   (the 0.4 um film assumed elsewhere)" : ""))
        push!(rows, Float64[w, t, r...])
    end
    say("   (b) the chosen core in the semi-vectorial cross-section solver (even and odd supermode of the two strips)")
    function lpi_sv(lam, p)
        st = [(-(S.w + S.gap) / 2, S.w), ((S.w + S.gap) / 2, S.w)]; kw = (n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam, h = 0.025, half = 4.0, pol = p)
        lam / (2 * (pic_tip_mode(st, S.t; kw...).neff - pic_tip_mode(st, S.t; kw..., odd = true).neff))
    end
    lsv = [lpi_sv(l, p) for l in (1.271, 1.331), p in (:te, :tm)]; lei = [sp90_coupling_length(p, l) for l in (1.271, 1.331), p in (:te, :tm)]
    say(@sprintf("   cross-over length um: quasi-TE %.1f / %.1f, quasi-TM %.1f / %.1f; ratio %.3f / %.3f; the top-view model has %.1f / %.1f and %.1f / %.1f", lsv[1, 1], lsv[2, 1], lsv[1, 2],
                 lsv[2, 2], lsv[1, 2] / lsv[1, 1], lsv[2, 2] / lsv[2, 1], lei[1, 1], lei[2, 1], lei[1, 2], lei[2, 2]))
    say(@sprintf("  In the top-view model a coupler of this core splits the two polarisations alike; in the semi-vectorial model TM couples %.0f %% more", 100 * (1 - (lsv[1, 2] / lsv[1, 1] + lsv[2, 2] / lsv[2, 1]) / 2)))
    say(@sprintf("  strongly, and both couple %.0f %% more weakly than in the top-view model. The FDTD below therefore shows that one element can serve both", 100 * (mean(lsv) / mean(lei) - 1)))
    say("  polarisations; the lengths to fabricate must come from a vector 3D calculation.")
    say("\n3. Thermo-optic coefficient of the strip mode (dn/dT: Si3N4 2.45e-5, SiO2 0.95e-5 /K, core and cladding at one temperature)")
    dte = sp90_dneff_dT(:te); dtm = sp90_dneff_dT(:tm)
    say(@sprintf("  quasi-TE %.3e /K, quasi-TM %.3e /K (ratio %.4f): a heater set for pi in one polarisation is off by %.3f rad in the other.", dte.dneff_dT, dtm.dneff_dT,
                 dtm.dneff_dT / dte.dneff_dT, π * abs(1 - dtm.dneff_dT / dte.dneff_dT)))
    say("\n4. Mode source and monitor on a straight strip, 10 um between monitors (the accuracy of every transmission below)")
    val = Dict{String,Float64}()
    for p in ("te", "tm"), h in (0.04, 0.03)
        pol, nc = topview(p); r = pic_straight(pol; n_core = nc, n_clad = PIC_N_SIO2, width = S.w, L = 10.0, h = h, margin = 1.8)
        say(@sprintf("  quasi-%s, h = %.0f nm: index error %.1e, |T - 1| <= %.1e, R <= %.1e", uppercase(p), 1000h, maximum(abs, r.neff_fdtd .- r.neff_slab), maximum(abs, r.T .- 1), maximum(r.R)))
        val["valid_$(p)_h$(round(Int, 1000h))"] = maximum(abs, r.T .- 1)
    end
    say("\n5. Cross-check against the SkyWater study of the branch studio (results/skywater_tfln, 1550 nm, SiN 0.4 um): its 0.33 um tip")
    Ks = studio_keys(); kw = (n_core = n_sin_luke(1.55), n_clad = n_sio2_malitson(1.55), lam = 1.55, h = 0.05, half = 10.0)
    mt = pic_tip_mode(0.33, 0.4; kw..., pol = :te); ms = pic_tip_mode(0.33, 0.4; kw...); lt = -pic_dB(pic_gauss_overlap(mt, 3.0)); ls = -pic_dB(pic_gauss_overlap(ms, 3.0))
    say(@sprintf("  semi-vectorial solver of src/pic_trans.jl: index %.5f, loss to a 3.0 um fibre mode %.3f dB; that study: index 1.46294, loss %s dB.", mt.neff, lt,
                 haskey(Ks, "loss_tf_best") ? @sprintf("%.3f", Ks["loss_tf_best"]) : "(not available here)"))
    say(@sprintf("  The scalar solver that results/pg_ocs used for its facets gives %.5f and %.3f dB for this tip: it confines a narrow tip far too well.", ms.neff, ls))
    put_keys("modes", "neff_te" => [sp90_strip_index(:te; lam = l) for l in PIC_OBAND], "neff_tm" => [sp90_strip_index(:tm; lam = l) for l in PIC_OBAND], "neff_sv_te" => sv[:te],
             "neff_sv_tm" => sv[:tm], "lpi_sv" => [lsv[1, 1], lsv[2, 1], lsv[1, 2], lsv[2, 2]], "studio_tip_neff_scalar" => ms.neff, "studio_tip_loss_scalar_dB" => ls,
             "lpi_ratio_rows" => rows, "dneff_dT_te" => dte.dneff_dT, "dneff_dT_tm" => dtm.dneff_dT, "studio_tip_neff" => mt.neff, "studio_tip_loss_dB" => lt,
             "studio_tip_loss_ref_dB" => get(Ks, "loss_tf_best", NaN), (k => v for (k, v) in val)...)
end

# ---------------------------------------------------------------- crossing
function sec_crossing(p)
    pol = p == "te" ? :E : :H; gaps = [1.0, 1.1, 1.2, 1.4, 1.6]
    say(@sprintf("side view (%s solver, %s slab mode of the bus layer), h = 25 nm: a %.1f x %.1f um guide of the other wiring layer crosses above a %.1f um film", pol == :E ? "Ez" : "Hz",
                 uppercase(p), S.w_route, S.t, S.t))
    r = pic_interlayer(gaps; pol = pol, t_bus = S.t, t_bar = S.t, w_bar = S.w_route, h = 0.025)
    say(@sprintf("  reference member: T-1 = %+.1e, R = %.1e, residual %.1e", maximum(abs, r.Tref .- 1), maximum(r.Rref), r.residual))
    say("  gap um    loss dB, far monitor @ 1271 1291 1311 1331     near monitor                          reflection dB (worst)")
    for (k, g) in enumerate(gaps)
        say(@sprintf("   %.2f     %s     %s      %6.1f", g, dBs(r.T[:, k]; d = 6), dBs(r.Tnear[:, k]; d = 6), pic_dB(maximum(r.R[:, k]))))
    end
    worst(k) = max(maximum(-pic_dB.(r.T[:, k])), maximum(-pic_dB.(r.Tnear[:, k])))
    spread = [maximum(abs.(pic_dB.(r.T[:, k]) .- pic_dB.(r.Tnear[:, k]))) for k in eachindex(gaps)]
    say(@sprintf("  the two monitors differ by up to %.1e dB: that is the resolution of these numbers.", maximum(spread)))
    put_keys("crossing_$p", "x_$(p)_gaps" => gaps, "x_$(p)_dB" => [worst(k) for k in eachindex(gaps)], "x_$(p)_spread_dB" => spread,
             "x_$(p)_R_dB" => [pic_dB(maximum(r.R[:, k])) for k in eachindex(gaps)])
end

# ---------------------------------------------------------------- transition
polsym(p) = p == "te" ? :E : :H
"Linear width taper in K sections of 1 um, as side-view core indices of the film for a polarisation."
taper_index(w0, w1, K, lam, p) = [pic_equiv_index(w0 + (w1 - w0) * (k - 0.5) / K; t = S.t, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam, pol = polsym(p)) for k in 1:K]
with_leads(nA, nB) = ([nA[1]; nA; 0.0], [0.0; nB; nB[end]])
eme_loss(nA, nB, lam, p; kw...) = -pic_dB(pic_transition_eme(with_leads(nA, nB)...; lam = lam, nmodes = 8, tA = S.t, tB = S.t, pol = polsym(p), kw...).T)

function sec_tmcheck()
    f4(v) = join((@sprintf("%.4f", x) for x in v), " "); gap = 0.45
    say("The TM mode solver and its eigenmode expansion against the 2D FDTD (Hz solver): two uniform layers of the film, 0.45 um apart, that overlap")
    say("over a length; light launched in the lower one, power in the upper one at the exit.")
    nu = pic_equiv_index(S.w_route; t = S.t, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = 1.301, pol = :H); K = 40
    ovs = (10, 20); nAs = [[k <= 15 + o ? nu : 0.0 for k in 1:K] for o in ovs]; nBs = [[k > 15 ? nu : 0.0 for k in 1:K] for o in ovs]
    nAs = [[nu; a[1:end-1]; 0.0] for a in nAs]; nBs = [[0.0; b[2:end]; nu] for b in nBs]      # the first section carries A alone and the last B alone, as the FDTD ports need
    el = @elapsed r = pic_transition(nAs, nBs; tA = S.t, tB = S.t, gap = gap, h = 0.03, settle = 1.5, pol = :H)
    dmax = 0.0
    for (k, o) in enumerate(ovs)
        e = [pic_transition_eme(nAs[k], nBs[k]; tA = S.t, tB = S.t, gap = gap, lam = l, nmodes = 8, pol = :H).T for l in PIC_OBAND]
        say(@sprintf("   overlap %2d um: expansion %s;  FDTD (h = 30 nm) %s", o, f4(e), f4(r.T[:, k]))); dmax = max(dmax, maximum(abs.(e .- r.T[:, k])))
    end
    say(@sprintf("   largest difference %.3f of the launched power (R %.1f dB, residual %.0e, %.0f s). The abrupt ends of the layers scatter; the expansion", dmax, pic_dB(maximum(r.R)), r.residual, el))
    say("   carries forward waves only. A taper of the index cannot be run in the TM solver (one core material), so the TM designs of the transition")
    say("   section rest on the expansion alone; the TE expansion was checked against FDTD on tapers in results/pg_ocs/designed.txt.")
    put_keys("tmcheck", "hop_check_diff" => dmax, "hop_check_fdtd" => [r.T[:, k] for k in eachindex(ovs)], "hop_check_R_dB" => pic_dB(maximum(r.R)))
end

function sec_transition()
    f4(v) = join((@sprintf("%.4f", x) for x in v), " ")
    say("Transition between the wiring layers: two hops through a patch of the same film that is present only there. Each hop: the lower guide")
    say("tapers from the wiring width to a tip while the upper one widens from a tip (side-view eigenmode expansion, 1 um sections, index of each")
    say("width by the effective-index method in the polarisation concerned; tmcheck.txt checks the TM solver). Loss of one hop in dB at")
    say("1271 1291 1311 1331 nm against the oxide on each side of the patch:")
    rows = Vector{Float64}[]; chosen = Vector{Float64}[]
    for hg in S.hop_gaps
        best = nothing
        for (wt, L) in ((0.20, 400), (0.15, 400), (0.20, 600))
            v = Dict(p => [(a = taper_index(S.w_route, wt, L, l, p); eme_loss(a, reverse(a), l, p; gap = hg)) for l in PIC_OBAND] for p in ("te", "tm"))
            say(@sprintf("   oxide %.2f um (layers %.1f um apart), tips %.2f um, %3d um long: TE %s   TM %s", hg, sp90_layer_gap(hg), wt, L, f4(v["te"]), f4(v["tm"])))
            row = Float64[hg, wt, L, maximum(v["te"]), maximum(v["tm"])]; push!(rows, row)
            (best === nothing || max(row[4], row[5]) < max(best[4], best[5])) && (best = row)
        end
        push!(chosen, best)
    end
    say("   best per layer gap (the budget chooses the gap together with the crossing loss):")
    for c in chosen; say(@sprintf("     layers %.1f um apart: tips %.2f um, %.0f um per hop: %.4f dB (TE), %.4f dB (TM) per hop", sp90_layer_gap(c[1]), c[2], c[3], c[4], c[5])); end
    say("   The loss is not monotone in the length: what is left in the other supermode beats. Not in these numbers: the real three-dimensional")
    say("   taper and misalignment between the layers. A 0.15 um tip in a 0.5 um film is a demanding etch.")
    put_keys("transition", "hop_rows" => rows, "hop_chosen" => chosen)
end

# ---------------------------------------------------------------- facet
const MFDS = 2.0:0.25:5.0
"Overlap loss (dB) of a facet coupler made of `strips` in a film of thickness t with every fibre mode size of MFDS, semi-vectorial mode of a polarisation."
facet_losses(strips, lam, p; t = S.t) = (m = pic_tip_mode(strips, t; n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam, h = 0.05, half = 10.0, pol = p);
                                        m.nodeless || error("facet mode of $(strips) is not the fundamental mode"); (loss = [-pic_dB(pic_gauss_overlap(m, d)) for d in MFDS], neff = m.neff))

function sec_facet()
    say(@sprintf("Fibre facet in the %.1f um film: overlap of the tip mode with a Gaussian fibre mode. Semi-vectorial cross-section solver, one mode per", S.t))
    say("polarisation (the scalar solver of results/pg_ocs is not used: see the cross-check of the modes section).")
    say("\n1. Scan at 1301 nm: loss in dB to the fibre mode that suits both polarisations best")
    say("   tips   width um   spacing um   fibre mode um   TE dB    TM dB    TE - TM dB   index TE / TM")
    rows = Vector{Float64}[]; best = nothing
    cands = vcat([[(0.0, w)] for w in (0.15, 0.20, 0.25, 0.30)], [[(-sp / 2, w), (sp / 2, w)] for (w, sp) in ((0.15, 0.7), (0.15, 0.9), (0.18, 0.8), (0.20, 0.7), (0.20, 0.8), (0.25, 0.8))])
    for st in cands
        a = facet_losses(st, 1.301, :te); b = facet_losses(st, 1.301, :tm); i = argmin(max.(a.loss, b.loss))
        say(@sprintf("    %d      %.2f        %s             %.2f         %.3f    %.3f     %+.3f      %.4f / %.4f", length(st), st[1][2], length(st) == 1 ? " - " : @sprintf("%.1f", 2st[end][1]), MFDS[i],
                     a.loss[i], b.loss[i], a.loss[i] - b.loss[i], a.neff, b.neff))
        push!(rows, Float64[length(st), st[1][2], length(st) == 1 ? 0.0 : 2st[end][1], MFDS[i], a.loss[i], b.loss[i]])
        w = max(a.loss[i], b.loss[i]); (best === nothing || w < best[1]) && (best = (w, st, i))
    end
    st = best[2]; i = best[3]
    say(@sprintf("\n2. Chosen: %d tip%s of %.2f um%s, fibre mode %.2f um. Over the band:", length(st), length(st) == 1 ? "" : "s", st[1][2], length(st) == 1 ? "" : @sprintf(", %.1f um apart", 2st[end][1]), MFDS[i]))
    edge = Dict((l, p) => facet_losses(st, l, p).loss[i] for l in (1.271, 1.331), p in (:te, :tm))
    for l in (1.271, 1.331); say(@sprintf("   %.0f nm: TE %.3f dB, TM %.3f dB", 1000l, edge[(l, :te)], edge[(l, :tm)])); end
    fte = max(edge[(1.271, :te)], edge[(1.331, :te)]); ftm = max(edge[(1.271, :tm)], edge[(1.331, :tm)])
    say(@sprintf("   used in the budget: TE %.3f dB, TM %.3f dB per facet (polarisation-dependent loss of a facet %.3f dB).", fte, ftm, abs(fte - ftm)))
    say("   Not modelled: the tapers, misalignment, the lens or splice to standard fibre, reflection. SkyWater states less than 0.5 dB for its")
    say("   tapered-fibre packaging without wavelength or structure; the budget is given for both.")
    say("\n3. The facet of results/pg_ocs/match2.txt (two tips of 0.14 um, 0.7 um apart, 0.4 um film; 0.256 dB to a 2.0 um mode by the scalar solver)")
    old = [(-0.35, 0.14), (0.35, 0.14)]; o = [facet_losses(old, l, :te; t = 0.4) for l in (1.271, 1.331)]; ow = max.(o[1].loss, o[2].loss); j = argmin(ow); j2 = findfirst(==(2.0), MFDS)
    say(@sprintf("   quasi-TE, semi-vectorial: index %.4f (cladding %.4f); %.3f dB to the 2.0 um mode; best %.3f dB, to a %.2f um mode.", o[1].neff, PIC_N_SIO2, ow[j2], ow[j], MFDS[j]))
    say("   The 1.83 dB budget of that file counted 0.317 dB per facet.")
    put_keys("facet", "facet_te_dB" => fte, "facet_tm_dB" => ftm, "facet_mfd_um" => MFDS[i], "facet_strips" => [[c, w] for (c, w) in st], "facet_rows" => rows, "facet_public_dB" => 0.5,
             "facet_old_te_2um_dB" => ow[j2], "facet_old_te_best_dB" => ow[j], "facet_old_te_best_mfd_um" => MFDS[j], "facet_old_neff" => o[1].neff)
end

# ---------------------------------------------------------------- thermal
const HEAT = (k_sin = 20.0, c_sin = 2.2e6, w_heat = 3.0, arm_sep = 8.0, cell = 20.0)      # film conductivity W/(m K) and heat capacity J/(m^3 K): assumed
function sec_thermal()
    K = all_keys(); dn = haskey(K, "dneff_dT_te") ? (K["dneff_dT_te"] + K["dneff_dT_tm"]) / 2 : (sp90_dneff_dT(:te).dneff_dT + sp90_dneff_dT(:tm).dneff_dT) / 2
    say(@sprintf("Thermo-optic phase shifter of the nitride strip: 2D heat conduction in the cross-section (src/pic_thermal.jl), heater %.0f um wide, %.0f um", HEAT.w_heat, S.t_clad))
    say(@sprintf("of oxide above the core, mode coefficient %.3e /K (mean of the polarisations), film %.0f W/(m K). The other arm of the element is %.0f um", dn, HEAT.k_sin, HEAT.arm_sep))
    say(@sprintf("away and the next element %.0f um: `arm` and `next` are their temperatures relative to the heated core. The phase that switches is the", HEAT.cell))
    say("difference between the arms, so the power for pi is P_pi / (1 - arm).")
    say("   oxide below um   trenches (inner edge um)   P_pi mW   arm     next    P_pi between the arms mW   rise 10-90 % us   settle to 99 % us")
    run(tb, tr; kw...) = thermal_phase_shifter(; w_core = S.w, t_core = S.t, t_box = tb, t_clad = S.t_clad, w_heat = HEAT.w_heat, dndT = dn, k_si = HEAT.k_sin, c_si = HEAT.c_sin, h = 0.1,
                                               width = 60.0, trench_at = tr, kw...)
    rows = Vector{Float64}[]
    for (tb, tr) in ((S.t_box, nothing), (S.t_box, 4.0), (6.0, nothing), (6.0, 3.0))
        u = run(tb, tr; dt = 0.5e-6, t_end = 600e-6, x_probe = HEAT.arm_sep); v = run(tb, tr; dt = 0.5e-6, t_end = 2e-6, x_probe = HEAT.cell)
        pe = u.P_pi_mW / (1 - u.leak)
        say(@sprintf("       %.0f               %-8s               %6.1f    %.3f   %.3f          %6.1f                 %6.1f             %6.1f", tb, tr === nothing ? "none" : @sprintf("%.0f", tr),
                     u.P_pi_mW, u.leak, v.leak, pe, u.t_rise_us, u.settle99_us))
        push!(rows, Float64[tb, tr === nothing ? 0.0 : tr, u.P_pi_mW, u.leak, v.leak, pe, u.t_rise_us, u.settle99_us, u.R])
    end
    say("   Silicon for comparison (results/pg_ocs): 13.5 mW and 20 us. Nitride moves its index nine times less per kelvin.")
    say("   Trenches are an assumption beyond what SkyWater lists (heaters); without them the element needs the first or the third row.")
    lam = 1.301
    say("\n   heater length um   temperature rise between the arms for pi K")
    for L in (150.0, 210.0, 300.0, 400.0); say(@sprintf("        %4.0f                     %5.0f", L, lam / (2 * dn * L))); end
    put_keys("thermal", "heat_rows" => rows, "heat_dndT" => dn, "heat_P_pi_plain_mW" => rows[1][6], "heat_P_pi_trench_mW" => rows[4][6], "heat_settle_plain_us" => rows[1][8],
             "heat_settle_trench_us" => rows[4][8], "heat_next_plain" => rows[1][5])
end

# ---------------------------------------------------------------- budget
const PG_CFGS = [(2, 20), (3, 11), (4, 7), (5, 5), (7, 3), (8, 2), (9, 2), (13, 1)]
const FLOOR_DB = -35.0              # assumed extinction floor of a heated element (mismatch of its two couplers and of the heater phase between the polarisations)
const X_FLOOR = 1e-4                # a crossing is never counted below the resolution of its FDTD
stats(M) = @sprintf("min %.2f, mean %.2f, max %.2f dB", minimum(M), mean(M), maximum(M))
const UNEQUAL = Ref(false)           # include the run in which the two guides of the coupler are rasterised unequally (30 nm, axis off the grid)
"Are the two guides of the coupler mirror images on a grid of spacing h (domain of the winccheck / wincconv runs)?"
mirror_grid(h) = (c = 2 * axis_cells(h, WINC.margin); abs(c - round(c)) < 1e-6)
"""
Coupler numbers of a polarisation for the budget, per wavelength: the power coupling furthest from 1/2 and the largest
excess loss over the grids on which the coupler was run (winccheck at 40 nm, wincconv at 30 and 25 nm, wincsym at 30 nm
with the axis on a grid line), and the largest reflection over them. A grid on which the two guides are not mirror
images is left out unless `UNEQUAL[]` is set: that run is a coupler of two unequal guides, a tolerance case.
The loss is never counted below the accuracy of the monitors.
"""
function coupler_numbers(K, p)
    k = check_member(K); cs = [Float64.(K["wincc_$(p)_cross"][k])]; bs = [Float64.(K["wincc_$(p)_bar"][k])]; Rs = Float64[K["wincc_$(p)_R_dB"][k]]
    if haskey(K, "conv_$(p)_cross")
        for j in 2:length(K["conv_$(p)_h"])
            (mirror_grid(K["conv_$(p)_h"][j]) || UNEQUAL[]) || continue
            push!(cs, Float64.(K["conv_$(p)_cross"][j])); push!(bs, Float64.(K["conv_$(p)_bar"][j])); push!(Rs, K["conv_$(p)_R_dB"][j])
        end
    end
    haskey(K, "sym_$(p)_cross") && (push!(cs, Float64.(K["sym_$(p)_cross"])); push!(bs, Float64.(K["sym_$(p)_bar"])); push!(Rs, K["sym_$(p)_R_dB"]))
    fl = -pic_dB(1 - K["valid_$(p)_h40"]); nf = length(cs[1])
    kap = [(v = [c[f] for c in cs]; v[argmax(abs.(v .- 0.5))]) for f in 1:nf]
    ex = [max(maximum(-pic_dB(b[f] + c[f]) for (b, c) in zip(bs, cs)), fl) for f in 1:nf]
    kap, ex, maximum(Rs), length(cs)
end
"Element models of a polarisation, one per wavelength, idle elements unheated."
elements_of(K, p) = (kx = coupler_numbers(K, p); [sp90_idle_unpowered(ElementModel(k; il_dc_dB = e, floor_dB = FLOOR_DB)) for (k, e) in zip(kx[1], kx[2])])
const HOP = Ref{Vector{Float64}}()   # the transition in use: a row of `hop_chosen` (oxide per side, tip, length, loss per hop TE, TM)
layer_gap() = sp90_layer_gap(HOP[][1])
xraw(K, p) = K["x_$(p)_dB"][findfirst(g -> abs(g - layer_gap()) < 1e-9, K["x_$(p)_gaps"])]
xloss(K, p) = max(xraw(K, p), X_FLOOR)
via(p) = 2 * HOP[][p == "te" ? 4 : 5]
"""
Budget of a polarisation. Six transitions: in each of the three wiring regions a path may have to go to the upper layer
and back. A transition is counted with the propagation loss of its two tapers, which the path lengths do not contain.
"""
budget_of(K, p; facet, alpha, lel) = Budget(; il_fiber = facet === nothing ? K["facet_$(p)_dB"] : facet, il_mzi = 0.0, il_x_hub = xloss(K, p), il_x_long = xloss(K, p),
                                            il_via = via(p) + alpha * 2 * HOP[][3] * 1e-4, n_via = 6, alpha_dev = alpha,
                                            alpha_long = alpha, l_stage = lel, w_cell = HEAT.cell, fill = 0.6)
il_pol(F, B, Es) = reduce((x, y) -> max.(x, y), [il_matrix(F, B, E) for E in Es])
"Best fabric for both polarisations: lowest worst-case loss of the down-selected switch, the worse polarisation counted on every path."
function design(K, C; kw...)
    best = nothing
    for (q, g) in PG_CFGS, (t, c) in unique([(1, 0), Tuple(get(C, "layout_max_q$q", [1, 0])), Tuple(get(C, "layout_sum_q$q", [1, 0]))])
        F = Fabric(q; g = g, hub = :sas, t = t, c = c)
        ILs = Dict(p => il_pol(F, budget_of(K, p; kw...), elements_of(K, p)) for p in ("te", "tm")); IL = max.(ILs["te"], ILs["tm"])
        rows, cols = downselect(IL, NPORT); M = IL[rows, cols]
        (best === nothing || maximum(M) < maximum(best.M)) && (best = (F = F, q = q, g = g, IL = IL, ILs = ILs, rows = rows, cols = cols, M = M))
    end
    best
end
function used_perm(F, rows, cols, rng)
    p = zeros(Int, F.N); p[rows] .= cols[randperm(rng, length(cols))]; p
end

function sec_budget()
    K = all_keys(); C = TOML.parsefile(joinpath(@__DIR__, "..", "results", "pg_ocs", "components.toml")); Ks = studio_keys()
    for k in ("wincc_te_cross", "wincc_tm_cross", "x_te_dB", "x_tm_dB", "hop_chosen", "facet_te_dB", "heat_rows", "valid_te_h40"); haskey(K, k) || error("key $k is missing: run the earlier sections first"); end
    say("All-nitride projective-plane switch against Palomar (136 x 136, 2 dB worst case, both polarisations, -38 dB return loss, 108 W).")
    ng = coupler_numbers(K, "te")[4]; lc = K["winc2_length_um"]
    say(@sprintf("\n1. Switch element: Mach-Zehnder of two wavelength-insensitive couplers (redesigned coupler, bulge %.3f um), the same for both polarisations.", K["wincc_te_A"][check_member(K)]))
    say(@sprintf("   Coupler numbers: per wavelength the value furthest from 1/2, the largest loss and the largest reflection over the %d grid%s on which the", ng, ng == 1 ? "" : "s"))
    say(ng == 1 ? "   coupler was run (40 nm only: no grid convergence yet)." : "   two guides are mirror images (40 and 25 nm, and 30 nm with the axis on a grid line when run: wincconv_*.txt, wincsym_*.txt).")
    say("   pol   kappa @ 1271 1291 1311 1331        coupler loss dB                 leak of an idle element dB        coupler reflection dB")
    for p in ("te", "tm")
        kap, ex, Rp, _ = coupler_numbers(K, p)
        say(@sprintf("   %s    %s        %s        %s        %6.1f", uppercase(p), fmt(kap), fmt(ex), join((@sprintf("%6.1f", 10log10(max((1 - 2k)^2, 1e-12))) for k in kap), " "), Rp))
    end
    if haskey(K, "conv_te_cross")
        UNEQUAL[] = true
        say("   On the 30 nm grid with the axis off a grid line the two guides are rasterised unequally. That run is kept as a tolerance case:")
        for p in ("te", "tm")
            kap, ex, Rp, _ = coupler_numbers(K, p)
            say(@sprintf("   %s    %s        %s        %s        %6.1f", uppercase(p), fmt(kap), fmt(ex), join((@sprintf("%6.1f", 10log10(max((1 - 2k)^2, 1e-12))) for k in kap), " "), Rp))
        end
        UNEQUAL[] = false
        dphi = 2π * sp90_strip_index(:te) * 0.010 / 1.301; dndw = (sp90_strip_index(:te; w = S.w + 0.01) - sp90_strip_index(:te; w = S.w - 0.01)) / 0.02
        say(@sprintf("   The splitting stays flat over the band; its level depends on the phase of the delay section: 10 nm of path difference puts kappa up to"))
        say(@sprintf("   %.3f from 1/2 (wincdesign.txt), and a width difference of %.1f nm between the two arms over that section is the same phase. A fabricated coupler", maximum(K["winc_tol"][3:4]),
                     1000 * dphi * 1.301 / (2π * WINC.Lm * dndw)))
        say("   therefore needs its level verified on test structures or trimmed; the budget below is the nominal case, and section 5 gives both.")
    end
    say(@sprintf("   A loss below %.4f / %.4f dB (TE / TM) is not resolved by the monitors and is counted as that. Idle elements rest unheated, so they leak", -pic_dB(1 - K["valid_te_h40"]),
                 -pic_dB(1 - K["valid_tm_h40"])))
    say(@sprintf("   (1 - 2 kappa)^2; a heated element leaks the assumed floor of %.0f dB.", FLOOR_DB))
    lh = 200.0; dT = 1.301 / (2 * K["heat_dndT"] * lh); lel = 10.0 * ceil((2lc + lh + 10.0) / 10)
    say(@sprintf("   length: two couplers of %.1f um and a heated arm of %.0f um (%.0f K between the arms for pi): %.0f um per element, %.0f um wide.", lc, lh, dT, lel, HEAT.cell))
    say("\n2. Layer gap: crossings want the wiring layers far apart, transitions want them close (worst loss of both polarisations with the computed")
    say("   facet and 0.05 dB/cm; a crossing is never counted below 1e-4 dB, the resolution of its FDTD)")
    say("   layers apart um   crossing dB TE / TM      transition (two hops) dB TE / TM    worst path dB")
    gapsel = nothing; gaprows = Vector{Float64}[]
    for c in K["hop_chosen"]
        HOP[] = Float64.(c); Dg = design(K, C; facet = nothing, alpha = 0.05, lel = lel)
        say(@sprintf("       %.1f           %.5f / %.5f            %.4f / %.4f                  %.3f", layer_gap(), xraw(K, "te"), xraw(K, "tm"), via("te"), via("tm"), maximum(Dg.M)))
        push!(gaprows, Float64[layer_gap(), xraw(K, "te"), xraw(K, "tm"), via("te"), via("tm"), maximum(Dg.M)])
        (gapsel === nothing || maximum(Dg.M) < gapsel[1]) && (gapsel = (maximum(Dg.M), Float64.(c)))
    end
    HOP[] = gapsel[2]
    say(@sprintf("   chosen: layers %.1f um apart (oxide %.2f um on each side of the patch, tips %.2f um, %.0f um per hop).", layer_gap(), HOP[][1], HOP[][2], HOP[][3]))
    say(@sprintf("   facet (computed overlap): TE %.3f, TM %.3f dB.", K["facet_te_dB"], K["facet_tm_dB"]))
    say("\n3. Fabric chosen for both polarisations (computed facet, waveguide loss 0.05 dB/cm: an assumption, SkyWater states none)")
    D = design(K, C; facet = nothing, alpha = 0.05, lel = lel); F = D.F; Mte = D.ILs["te"][D.rows, D.cols]; Mtm = D.ILs["tm"][D.rows, D.cols]
    fp = footprint(F, budget_of(K, "te"; facet = nothing, alpha = 0.05, lel = lel)); pdl = maximum(abs.(Mte .- Mtm))
    say(@sprintf("   PG(2,%d) with %d ports per point, best 136 x 136 of %d: TE %s; TM %s", D.q, D.g, F.N, stats(Mte), stats(Mtm)))
    i, j = Tuple(argmax(D.M)); a = D.rows[i]; b = D.cols[j]; pw = Mte[i, j] >= Mtm[i, j] ? "te" : "tm"; B = budget_of(K, pw; facet = nothing, alpha = 0.05, lel = lel)
    m = path_metrics(F, a, b); ld, ll = PGOCS.path_lengths(F, B, m); el = maximum(element_il(F, E, a, b) for E in elements_of(K, pw))
    terms = [2B.il_fiber, el, (m[2] + m[3]) * B.il_x_hub, B.n_via * B.il_via, (ld + ll) * B.alpha_dev]
    say(@sprintf("   worst path (%s): facets %.2f + elements %.2f + crossings %.2f + transitions %.2f + propagation %.2f = %.2f dB", uppercase(pw), terms..., maximum(D.M)))
    say(@sprintf("   (%d stages, %d crossings, %d transitions with %.2f cm of tapers counted in them, %.2f cm of other waveguide); polarisation-dependent loss of a path, facets included, at most %.3f dB; chip %.0f mm^2 (%.1f x %.1f mm)", m[1],
                 m[2] + m[3], B.n_via, B.n_via * 2 * HOP[][3] * 1e-4, ld + ll, pdl, fp.area_mm2, fp.side_mm, fp.side_mm))
    say(fp.area_mm2 <= 858 ? "   The chip fits one 26 x 33 mm exposure field (858 mm^2), with nothing to spare." :
                             @sprintf("   The chip is %.2f exposure fields of 26 x 33 mm: it needs stitched fields or two dies.", fp.area_mm2 / 858))
    say("   The heated arm sets the size: heater length um / rise between the arms K / element um / chip mm^2")
    harea = Vector{Float64}[]
    for L in (150.0, 200.0, 250.0, 300.0)
        le = 10.0 * ceil((2lc + L + 10.0) / 10); ar = fp.area_mm2 * le / lel; push!(harea, Float64[L, 1.301 / (2 * K["heat_dndT"] * L), le, ar])
        say(@sprintf("      %.0f / %.0f / %.0f / %.0f%s", harea[end]..., ar <= 858 ? "" : "  (more than one field)"))
    end
    say("\n4. Worst-case loss of both polarisations (dB) against what is not known about the process")
    say("   facet dB \\ waveguide loss dB/cm      0.02     0.05     0.10     0.20     0.50")
    sens = Vector{Float64}[]; alphas = (0.02, 0.05, 0.10, 0.20, 0.50)
    for (fc, name) in ((nothing, @sprintf("%.3f / %.3f (computed)", K["facet_te_dB"], K["facet_tm_dB"])), (K["facet_public_dB"], @sprintf("%.3f (SkyWater's bound) ", K["facet_public_dB"])))
        v = [maximum(design(K, C; facet = fc, alpha = al, lel = lel).M) for al in alphas]; push!(sens, Float64[fc === nothing ? max(K["facet_te_dB"], K["facet_tm_dB"]) : fc; v])
        say(@sprintf("   %s        %s", name, join((@sprintf("%6.2f%s", y, y <= 2 ? " " : "*") for y in v), "  ")))
    end
    say("   (* above Palomar's 2 dB.) Both polarisations are in every entry: there is no polarisation-diversity term to add.")
    say("\n5. Crosstalk from element leaks, idle elements unheated (every waveguide followed; worst of the wavelengths; random settings and a search)")
    rng = MersenneTwister(1331); xt = Dict{String,Float64}(); xtu = Dict{String,Float64}()
    for uneq in (false, true)
        (uneq && !haskey(K, "conv_te_cross")) && continue
        UNEQUAL[] = uneq; uneq && say("   with the two guides of every coupler unequal as on the off-axis 30 nm grid:")
        for p in ("te", "tm")
            Es = elements_of(K, p); f = argmax([E.leak[1] for E in Es]); E = Es[f]
            w = maximum(crosstalk(F, used_perm(F, D.rows, D.cols, rng), E).worst_dB for _ in 1:20); _, ws = worst_crosstalk(F, E, D.rows, D.cols; restarts = 2, sweeps = 1, seed = 7)
            Eh = ElementModel(coupler_numbers(K, p)[1][f]; il_dc_dB = coupler_numbers(K, p)[2][f], floor_dB = FLOOR_DB)        # idle elements heated, as in results/pg_ocs/xtalk.txt
            wh = maximum(crosstalk(F, used_perm(F, D.rows, D.cols, rng), Eh).worst_dB for _ in 1:20)
            say(@sprintf("   %s: idle leak %.1f dB at %.0f nm: worst of 20 random %.1f dB, worst found by search %.1f dB (with idle elements heated: %.1f dB)", uppercase(p), 10log10(E.leak[1]),
                         1000PIC_OBAND[f], w, ws, wh))
            (uneq ? xtu : xt)[p] = max(w, ws)
        end
    end
    UNEQUAL[] = false
    say("   Crossings are not in this number (the side-view FDTD gives their loss, not what the crossed guide captures).")
    say("\n6. Heater power of 136 connections (only the elements on a path whose state needs the heater are powered)")
    pw_ = [sp90_power(F, used_perm(F, D.rows, D.cols, rng), 1.0) for _ in 1:200]; nd = [x.driven for x in pw_]; npath = mean(x.mean_per_path for x in pw_)
    worstn = sum(sort!([maximum(sp90_driven(F, a, b) for b in D.cols) for a in D.rows]; rev = true)[1:NPORT])
    say(@sprintf("   heated elements: %.1f per path on average, %.0f in all (mean of 200 random settings), at most %d; bound %d if every path took its worst", npath, mean(nd), maximum(nd), worstn))
    prow = Vector{Float64}[]
    for (name, key, st) in (("no trenches", "heat_P_pi_plain_mW", "heat_settle_plain_us"), ("with trenches", "heat_P_pi_trench_mW", "heat_settle_trench_us"))
        P = K[key]; say(@sprintf("   %-14s P_pi %.0f mW: %.0f W mean, %.0f W largest of the random settings, %.0f W bound; settles in %.0f us", name, P, mean(nd) * P * 1e-3, maximum(nd) * P * 1e-3,
                                 worstn * P * 1e-3, K[st]))
        push!(prow, Float64[P, mean(nd) * P * 1e-3, maximum(nd) * P * 1e-3, worstn * P * 1e-3, K[st]])
    end
    say("   Palomar: 108 W for the whole system. The silicon design of results/pg_ocs would take 13.5 mW per heated element.")
    say("\n7. Return loss from the couplers alone (incoherent sum over the two couplers of each stage; facets and transitions not included)")
    # every run of the final coupler: (label, TE dB, TM dB)
    runs = Any[("40 nm", K["wincc_te_R_dB"][check_member(K)], K["wincc_tm_R_dB"][check_member(K)])]
    if haskey(K, "conv_te_R_dB") && haskey(K, "conv_tm_R_dB")
        for j in 2:length(K["conv_te_h"]); push!(runs, (@sprintf("%.0f nm%s", 1000K["conv_te_h"][j], mirror_grid(K["conv_te_h"][j]) ? "" : " off axis"), K["conv_te_R_dB"][j], K["conv_tm_R_dB"][j])); end
    end
    haskey(K, "sym_te_R_dB") && push!(runs, ("30 nm on axis", K["sym_te_R_dB"], get(K, "sym_tm_R_dB", NaN)))
    haskey(K, "settle_te_R_dB") && push!(runs, ("40 nm, twice as long", K["settle_te_R_dB"], get(K, "settle_tm_R_dB", NaN)))
    vals = filter(!isnan, vcat([r[2] for r in runs], [r[3] for r in runs])); Rc = maximum(vals); Rb = minimum(vals); rl = Rc + 10log10(2 * m[1]); rlb = Rb + 10log10(2 * m[1])
    for r in runs; say(@sprintf("   %-22s TE %6.1f dB   TM %s", r[1], r[2], isnan(r[3]) ? "  -" : @sprintf("%6.1f dB", r[3]))); end
    say(@sprintf("   The reflection of one coupler lies between %.1f and %.1f dB from run to run: %.1f to %.1f dB for the %d couplers of a path as an incoherent sum,", Rb, Rc, rlb, rl, 2 * m[1]))
    say(@sprintf("   %.1f dB if the largest value held and all reflected in phase. Palomar: -38 dB. %s", Rc + 20log10(2 * m[1]),
                 rl <= -38 ? "Met as an incoherent sum on every run." : rlb <= -38 ? "The range straddles it: not shown either way." : "Not met."))
    if haskey(K, "settle_tm_residual")
        say(@sprintf("   The run of twice the length leaves %.0e of the peak field in the domain and gives the same reflection: it is a property of the structure as", K["settle_tm_residual"]))
        say("   the grid draws it, not of the run length. It changes with the grid, so the 2D model does not fix its value; it needs a measurement.")
    end
    rlu = rl
    if haskey(Ks, "vpil_pp_g5_resolve")
        say("\n8. Electro-optic alternative with the thin-film lithium niobate numbers of results/skywater_tfln (1550 nm, assumed geometry)")
        vl = Ks["vpil_pp_g5_resolve"]; Le = 1e4 * vl / 10.0; le2 = 10.0 * ceil((2lc + Le + 2 * 40 + 10) / 10); tl = get(Ks, "loss_db_L40", NaN)
        say(@sprintf("   V_pi L %.2f V cm (push-pull, 5 um electrode gap): %.0f um of electrode for pi at 10 V; two nitride-to-niobate tapers of 40 um (%.4f dB each) per arm.", vl, Le, tl))
        say(@sprintf("   Element %.0f um long: the chosen fabric would be %.0f mm^2 (%.1f exposure fields), and a circuit switch holds its state, where lithium niobate", le2,
                     fp.area_mm2 * le2 / lel, fp.area_mm2 * le2 / lel / 858))
        say("   drifts under a constant voltage (results/skywater_tfln/thermal.txt). No heater power, nanosecond switching, but not for this fabric at this size.")
    end
    say("\n9. Against Palomar")
    v005 = sens[1][3]; vpub = sens[2][3]
    say(@sprintf("   insertion loss, both polarisations: %.2f dB with the computed facet and 0.05 dB/cm (%s 2 dB); %.2f dB with 0.5 dB facets.", v005, v005 <= 2 ? "below" : "above", vpub))
    say(@sprintf("   polarisation: one fabric for both, path PDL <= %.3f dB (effective-index model for the chip, semi-vectorial facets). The silicon design needed two fabrics and 4.10 dB.", pdl))
    xw = max(xt["te"], xt["tm"]); xwu = isempty(xtu) ? xw : max(xtu["te"], xtu["tm"])
    say(@sprintf("   crosstalk %.1f dB (%.1f dB with unequal coupler guides); return loss term %.1f to %.1f dB; heater power %.0f to %.0f W (Palomar 108 W);", xw, xwu, rlb, rl, prow[2][2],
                 prow[1][2]))
    say(@sprintf("   settling %.0f to %.0f us (Palomar: milliseconds).", prow[1][5], prow[2][5]))
    say("   Open: every dimension is assumed, not SkyWater's. The element, the crossing and the transitions are 2D models (effective index): the")
    say(@sprintf("   semi-vectorial solver puts the TM coupling about 5 %% above the TE coupling and both about 20 %% below this model (modes.txt), which moves the TM"))
    say(@sprintf("   coupler to |kappa - 1/2| <= %.3f unless the lengths are re-centred (wincfit.txt), so the lengths to fabricate need a vector 3D", K["winc2_tm_sv_err"]))
    say("   calculation. The facet is a mode overlap without tapers or misalignment. Waveguide loss, heater trenches, the film thickness and the")
    say("   number of nitride layers are process questions. Nothing here is a fabricated or measured device.")
    put_keys("budget", "fabric" => [D.q, D.g, F.N], "il_te" => [minimum(Mte), mean(Mte), maximum(Mte)], "il_tm" => [minimum(Mtm), mean(Mtm), maximum(Mtm)], "il_max" => maximum(D.M),
             "pdl_dB" => pdl, "terms" => terms, "counts" => [m[1], m[2] + m[3], B.n_via, ld + ll], "area_mm2" => fp.area_mm2, "heater_area_rows" => harea, "element_um" => lel, "heater_um" => lh, "heater_dT_K" => dT,
             "sens" => sens, "sens_alphas" => collect(alphas), "xt_te_dB" => xt["te"], "xt_tm_dB" => xt["tm"], "driven_mean" => mean(nd), "driven_max" => maximum(nd), "driven_bound" => worstn,
             "power_rows" => prow, "return_dB" => rl, "return_best_dB" => rlb, "xt_unequal_dB" => xwu, "coupler_R_dB" => Rc, "kappa_te" => coupler_numbers(K, "te")[1], "kappa_tm" => coupler_numbers(K, "tm")[1], "coupler_grids" => coupler_numbers(K, "te")[4],
             "excess_te_dB" => coupler_numbers(K, "te")[2], "excess_tm_dB" => coupler_numbers(K, "tm")[2], "x_te_counted_dB" => xloss(K, "te"), "x_tm_counted_dB" => xloss(K, "tm"),
             "via_te_dB" => via("te") + 0.05 * 2 * HOP[][3] * 1e-4, "via_tm_dB" => via("tm") + 0.05 * 2 * HOP[][3] * 1e-4, "layer_gap_um" => layer_gap(), "hop" => HOP[], "gap_rows" => gaprows)
end

function sec_summary()
    open(joinpath(OUT, "summary.txt"), "w") do io
        for name in ("modes", "couplers_te", "couplers_tm", "wincdesign", "winc_te", "winc_tm", "wincfit", "winccheck_te", "winccheck_tm", "wincconv_te", "wincconv_tm", "wincsym_te", "wincsettle_te", "wincsettle_tm", "crossing_te", "crossing_tm", "tmcheck", "transition", "facet", "thermal", "budget")
            f = joinpath(OUT, "$name.txt"); isfile(f) && (write(io, read(f, String)); println(io))
        end
    end
    println("wrote ", joinpath(OUT, "summary.txt"))
end

# ---------------------------------------------------------------- driver
const SECS = Dict{String,Any}("modes" => sec_modes, "tmcheck" => sec_tmcheck, "transition" => sec_transition, "facet" => sec_facet, "thermal" => sec_thermal, "budget" => sec_budget)
if SECTION == "couplers"
    for p in pols(); section(() -> sec_couplers(p), "couplers_$p"); end
elseif SECTION == "wincdesign"
    section(sec_wincdesign, "wincdesign")
elseif SECTION == "winc"
    for p in pols(); section(() -> sec_winc(p), "winc_$p"); end
elseif SECTION == "wincfit"
    section(sec_wincfit, "wincfit")
elseif SECTION == "winccheck"
    for p in pols(); section(() -> sec_winccheck(p), "winccheck_$p"); end
elseif SECTION == "wincconv"
    for p in pols(); section(() -> sec_wincconv(p), "wincconv_$p"); end
elseif SECTION == "wincsym"
    for p in pols(); section(() -> sec_wincsym(p), "wincsym_$p"); end
elseif SECTION == "wincsettle"
    for p in pols(); section(() -> sec_wincsettle(p), "wincsettle_$p"); end
elseif SECTION == "crossing"
    for p in pols(); section(() -> sec_crossing(p), "crossing_$p"); end
elseif SECTION == "none"                              # define everything, run nothing (for use from the REPL)
elseif SECTION == "summary"
    sec_summary()
elseif haskey(SECS, SECTION)
    section(SECS[SECTION], SECTION)
else
    error("unknown section $(SECTION); see the header of this script")
end
