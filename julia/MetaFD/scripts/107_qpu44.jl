# PRAMATRA 4x4: loss budget, programs routed onto the grid of 16 sites, and the demonstration ladder with errors off, at a target and at today's numbers.
#   julia -t 4 --project=. scripts/107_qpu44.jl [shots]      -> results/pramatra/qpu44.txt, qpu44.json
# A demonstration counts only if it also fails when its errors are switched on (the lesson of Shor for 15, scripts/105_shor.jl).
include(joinpath(@__DIR__, "105_shor.jl")); include(joinpath(@__DIR__, "..", "src", "qpu44.jl"))      # 105 brings 99_qpuclock, qpuopt and tiletune
const LAD = joinpath(EX, "ladder"); const G = Grid(4, 4)
lad(f) = read(joinpath(LAD, f), String)
"Readout counts of `shots` runs of a QASM file on the 4x4 grid (mode = :greedy, :lookahead, or :pgocs) with clock `c`. Set `cancel = false` for identity-chain benchmarks (`bench_src`) so `cz; cz` pairs are not optimized away."
function on_grid(src, t, z, shots; seed0 = 0, mode::Symbol = :greedy, c = guarded(spare = 10, leaf = 4), cancel::Bool = true)
    if mode === :pgocs
        pl = qasm_plan(src); info = (swaps = 0, two_qubit = count(o -> o.kind === :cz, pl.ops))
    else
        r = mode === :lookahead ? route_qasm_opt(src, G; cancel) : route_qasm(src, G)
        pl = qasm_plan(r.qasm); isempty(grid_violations(pl, G)) || error("routing left a controlled sign between sites that are not neighbours"); info = r.info
    end
    h = Dict{Vector{Int},Int}(); kept = 0
    for s in 1:shots; x = run_clocked(pl, t; clock = c, noise = z, seed = seed0 + s, cut = CUT); x.stats.ok || continue; kept += 1; h[x.cbits] = get(h, x.cbits, 0) + 1; end
    (h = h, kept = kept, info = info)
end
E(h) = (n = sum(values(h); init = 0); n == 0 ? NaN : sum((k[1] == k[2] ? 1 : -1) * v for (k, v) in h) / n)
function bench_src(n); s = "OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[2];\ncreg c[2];\nh q[0];\nh q[1];\n" * "cz q[0],q[1];\n"^(2n) * "h q[0];\nh q[1];\nmeasure q[0] -> c[0];\nmeasure q[1] -> c[1];\n"; s; end
function main44(N)
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout)); J = Dict{String,Any}()
    say("== loss of one photon, by architecture and role (link vs read photon)")
    for arch in (:grid_today, :pgocs_target, :pgocs_sin, :proto_810nm), role in (:link, :read)
        b = loss_budget_arch(arch; role); say(@sprintf("   %-13s %-4s photon: %5.2f %%  (%s)", arch, role, 100b.total, join([@sprintf("%s %.2f %%", k, 100v) for (k, v) in b.parts if v > 1e-4], ", ")))
        J["arch_$(arch)_$(role)"] = b.total
    end
    say("== legacy single-photon loss budget (published parts; 40 ns fibre delay)")
    for inner_ in (false, true), d in (1, 3)
        b = loss_budget(; inner_site = inner_, delays = d); say(@sprintf("   %s site, %d delay loop%s: %.1f %%  (%s)", inner_ ? "inner" : "edge ", d, d > 1 ? "s" : " ", 100b.total, join([@sprintf("%s %.2f %%", k, 100v) for (k, v) in b.parts if v > 1e-4], ", "))); J["loss_$(inner_)_$d"] = b.total
    end
    say("== link tile on three grids, lengths fitted on each grid, canonical trim solved (all 8 outcomes)")
    for h in (0.032, 0.02, 0.016), f in 1:3
        r = fine_link(; f, h); say(@sprintf("   h = %.3f um, %.3f um: link infid %.1e, tile infid %.1e, trim +%.3f rad", h, (1.308, 1.31, 1.312)[f], 1 - r.fidelity, 1 - r.tile_fidelity, r.trim)); J["link_$(h)_$f"] = [1 - r.fidelity, r.trim, 1 - r.tile_fidelity]
    end
    L = fine_link(); B = read_coupler(); g = ghz_analysis(tile_matrix("ghz"); last = B)
    T = tiles_from(L.F, B; g, vis = 0.995); T1 = tiles_from(L.F, B; g, vis = 1.0)
    TB_v995 = boosted_tiles(; B, g, vis = 0.995); TB_tgt = boosted_tiles(; B, g, vis = 1 - 6e-4)
    cases = [
        ("no errors (FDTD tiles, V = 1)", T1, Noise(), :greedy, guarded(spare = 10, leaf = 4)),
        ("v1 grid target: loss 2 %, merge 3e-4", tiles_from(L.F, B; g, vis = 1 - 6e-4), Noise(loss = 0.02, storage = 1e-5, merge = 3e-4), :greedy, guarded(spare = 10, leaf = 4)),
        ("v2 grid lookahead + boosted+emit: loss 2 %, m 0.0025", TB_v995, Noise(loss = 0.02, storage = 1e-5, merge = 0.0025), :lookahead, boosted_guarded(spare = 5, leaf = 3, merges = 1)),
        ("v2 PG-OCS + boosted+GHZ3 (5m): loss 2 %, m 0.0025", TB_v995, Noise(loss = 0.02, storage = 1e-5, merge = 0.0025), :pgocs, boosted_guarded(spare = 5, leaf = 3, merges = 5)),
        ("v2 PG-OCS + boosted+emit (1m): loss 2 %, m 0.0025", TB_v995, Noise(loss = 0.02, storage = 1e-5, merge = 0.0025), :pgocs, boosted_guarded(spare = 5, leaf = 3, merges = 1)),
        ("v2 PG-OCS + boosted+emit (1m): loss 2 %, m 3e-4", TB_tgt, Noise(loss = 0.02, storage = 1e-5, merge = 3e-4), :pgocs, boosted_guarded(spare = 5, leaf = 3, merges = 1)),
        ("today: loss 10 %, merge 0.0078", T, Noise(loss = 0.10, storage = 1e-5, merge = 0.0078), :greedy, guarded(spare = 10, leaf = 4)),
        ("errors on: loss 2 %, merge 0.05", T, Noise(loss = 0.02, storage = 1e-5, merge = 0.05), :greedy, guarded(spare = 10, leaf = 4)),
    ]
    for (name, t, z, mode, ck) in cases
        say("== $name"); R = Dict{String,Any}()
        ch = [on_grid(lad("chsh_$a$b.qasm"), t, z, N; mode, c = ck) for (a, b) in ((0, 0), (0, 1), (1, 0), (1, 1))]; S = E(ch[1].h) + E(ch[2].h) + E(ch[3].h) - E(ch[4].h); k = minimum(x.kept for x in ch)
        se = 2 * sqrt(sum(1 - E(x.h)^2 for x in ch) / max(k, 1)); say(@sprintf("   CHSH                %.3f +- %.3f (bound 2, ideal 2.828), %d runs kept of %d per setting", S, se, k, N)); R["chsh"] = [S, se, k]
        src = lad("qpe_third.qasm"); P = Dict(sum(b[i] << (i - 1) for i in 1:4) => p for (b, p) in exact(src)); q = on_grid(src, t, z, N; mode, c = ck); y(b) = sum(b[i] << (i - 1) for i in 1:4); ny = q.kept
        tv = ny == 0 ? 1.0 : sum(abs(sum((y(b) == v ? c : 0) for (b, c) in q.h; init = 0) / ny - get(P, v, 0.0)) for v in 0:15) / 2; good = ny == 0 ? 0.0 : sum((y(b) in (5, 6) ? c : 0) for (b, c) in q.h; init = 0) / ny
        say(@sprintf("   phase 1/3, 4 bits   distance %.3f to exact, readout 5 or 6 in %.1f %% (exact %.1f %%), %d swaps, %d runs kept", tv, 100good, 100(P[5] + P[6]), q.info.swaps, ny)); R["qpe"] = [tv, good, ny, q.info.swaps]
        c4 = on_grid(lad("code422.qasm"), t, z, N; mode, c = ck); ok_(b) = b[5] == 0 && b[6] == 0 && iseven(sum(b[1:4])); n4 = sum(values(c4.h); init = 0); kk = sum((ok_(b) ? v : 0) for (b, v) in c4.h; init = 0)
        bad = sum((ok_(b) && (b[1] != b[2] || b[1] != b[3]) ? v : 0) for (b, v) in c4.h; init = 0)
        say(@sprintf("   [[4,2,2]]           checks pass in %.1f %% of %d runs; logical error among them %.4f (%d swaps)", n4 == 0 ? 0 : 100kk / n4, n4, kk == 0 ? NaN : bad / kk, c4.info.swaps)); R["code"] = [kk / max(n4, 1), bad / max(kk, 1), n4, c4.info.swaps]
        sv = [(b = on_grid(bench_src(n), t, z, N; mode, c = ck, cancel = false); m = sum(values(b.h); init = 0); m == 0 ? NaN : get(b.h, [0, 0], 0) / m) for n in (1, 2, 4, 8)]
        say("   link benchmark      survival after 2, 4, 8, 16 controlled signs: " * join([@sprintf("%.4f", s) for s in sv], ", ")); R["bench"] = sv
        J[name] = R
    end
    s21_src = qasm_optimize(read(joinpath(EX, "shor21.qasm"), String)).qasm
    s21_g = route_qasm(s21_src, G); s21_o = route_qasm_opt(s21_src, G)
    say("== Shor for 21 routing onto 4x4: greedy $(s21_g.info.swaps) swaps ($(s21_g.info.two_qubit) 2q) -> lookahead $(s21_o.info.swaps) swaps ($(s21_o.info.two_qubit) 2q) -> PG-OCS 0 swaps (20 2q)")
    J["shor21_routing"] = OCSCAD.obj("greedy_swaps" => s21_g.info.swaps, "greedy_2q" => s21_g.info.two_qubit, "lookahead_swaps" => s21_o.info.swaps, "lookahead_2q" => s21_o.info.two_qubit, "pgocs_swaps" => 0, "pgocs_2q" => 20)
    b20 = bom_20k(); b4p = bom_4photon_upgrade(); sq = sinai_qrng_spec()
    J["bom20k"] = OCSCAD.obj("total_usd" => b20.total_usd, "budget_usd" => b20.budget_usd, "margin_usd" => b20.margin_usd, "wavelength_nm" => b20.wavelength_nm,
        "scope" => b20.scope, "eta" => b20.system_transmission, "two_fold_Hz" => b20.two_fold_Hz, "four_fold_pulsed_Hz" => b20.four_fold_pulsed_Hz,
        "items" => [OCSCAD.obj("subsystem" => x.subsystem, "part" => x.part, "vendor" => x.vendor, "qty" => x.qty, "unit_usd" => x.unit_usd, "total_usd" => x.total_usd) for x in b20.items])
    J["bom_4photon_upgrade"] = OCSCAD.obj("upgrade_usd" => b4p.upgrade_usd, "cumulative_usd" => b4p.cumulative_usd, "note" => b4p.note,
        "items" => [OCSCAD.obj("subsystem" => x.subsystem, "part" => x.part, "vendor" => x.vendor, "qty" => x.qty, "unit_usd" => x.unit_usd, "total_usd" => x.total_usd) for x in b4p.items])
    J["sinai_qrng"] = OCSCAD.obj("geometry" => sq.geometry, "platform" => sq.platform, "min_entropy" => sq.min_entropy_bits_per_symbol, "rate_gbps" => sq.rate_gbps, "energy_pj_per_bit" => sq.energy_pj_per_bit)
    say("== Phase-1A (<20k USD) 810 nm SiN 2-photon prototype BOM: \$$(b20.total_usd) USD (margin \$$(b20.margin_usd)), 4x 62%-QE Si-SPAD, eta=$(round(b20.system_transmission; digits=3)), 2-fold=$(round(Int, b20.two_fold_Hz)) Hz; Phase-1B 4-photon sub-ps upgrade: +\$$(b4p.upgrade_usd) USD (cumulative \$$(b4p.cumulative_usd) USD)")
    write(joinpath(PRA, "qpu44.txt"), String(take!(io))); write(joinpath(PRA, "qpu44.json"), OCSCAD.json_string(J))
end
main44(something(tryparse(Int, ARGS99[1]), 1500))
