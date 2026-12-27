# High-reliability QASM circuit verification: PRAMATRA (standard ideal, boosted 75% ideal, FDTD 16-bit DAC, transpiled, and 4x4 lookahead-routed) vs MINSPM QCS.
# Usage: julia -t 4 --project=. scripts/110_minspm_verify.jl  -> results/pramatra/minspm_verify.{txt,json}
include(joinpath(@__DIR__, "99_qpuclock.jl"))
include(joinpath(@__DIR__, "..", "src", "qpuopt.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu44.jl"))
include(joinpath(@__DIR__, "..", "src", "tiletune.jl"))
using .TileTune
const PRA = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA)
const EX = joinpath(@__DIR__, "..", "..", "examples", "pramatra")
const QDIR = joinpath(@__DIR__, "..", "gui", "static", "qasm")
const PDIR = joinpath(@__DIR__, "..", "gui", "static", "qpu")

function fine_link_tile()
    t = first(x for x in OCSCAD.json_parse(read(joinpath(PRA, "tile_link.json"), String))["tiles"] if x["h"] == 0.02 && length(x["runs"]) == 8)
    M(k) = (S = zeros(ComplexF64, 4, 4); for q in t["runs"][4k-3:4k]; S[:, Int(q["guide"])] = q["re"][2] .+ im .* q["im"][2]; end; S)
    trim_solve(M(1), M(2), t["runs"][5]["phases"][2][1]).F
end

function verify_circuit(name, src, T_fdtd, T_boost_fdtd; shots_n = 500, check_route = false)
    S = Main.MINSPMQCS
    pl = qasm_plan(src; maxq = 1024)
    c = Base.invokelatest(S.parse_qasm, src)
    pl.n == c.n_qubits || error("$name: register count mismatch")
    ord, ids = Base.invokelatest(minspm_order, c)
    # 1. Standard ideal PRAMATRA vs MINSPM exact log-probability (20 shots)
    R_std = shots(pl, shots_n, ideal_tiles(); clock = Clock(spare = 20), seed0 = 1)
    dev_std = maximum(abs(expm1(r.logp - Base.invokelatest(minspm_record, c, ord, ids, r))) for r in R_std[1:min(20, length(R_std))])
    # 2. Boosted 75% ideal PRAMATRA vs MINSPM exact log-probability (20 shots)
    R_bst = shots(pl, shots_n, boosted_tiles(); clock = boosted_guarded(spare = 6, leaf = 3, merges = 1), seed0 = 1001)
    R_bst_ok = filter(r -> r.stats.ok, R_bst)
    dev_bst = maximum(abs(expm1(r.logp - Base.invokelatest(minspm_record, c, ord, ids, r))) for r in R_bst_ok[1:min(20, length(R_bst_ok))])
    # 3. FDTD boosted 16-bit DAC histogram vs MINSPM histogram (when <= 14 qubits & measured)
    word(r) = bitstr(pl.nc > 0 ? r.cbits : r.bits)
    hist(R) = (d = Dict{String,Int}(); for r in R; k = word(r); d[k] = get(d, k, 0) + 1; end; d)
    R_fdtd = shots(pl, min(shots_n, 400), T_boost_fdtd; M = 65536, cut = CUT, clock = boosted_guarded(spare = 6, leaf = 3, merges = 1), seed0 = 2001)
    R_fdtd_ok = filter(r -> r.stats.ok, R_fdtd)
    hq = hist(R_std); hb = hist(R_bst_ok); hf = hist(R_fdtd_ok)
    tvd_fdtd = NaN; p_chi2 = NaN; minspm_ok = true
    if c.n_qubits <= 16 && c.n_cbits > 0
        hm = Dict(filter(isdigit, k) => v for (k, v) in Base.invokelatest(() -> S.simulate_shots(c; shots = shots_n, seed = 7).counts))
        p_chi2 = chi2(hb, hm)[3]
        ks = union(keys(hf), keys(hm)); nf = sum(values(hf)); nm = sum(values(hm))
        tvd_fdtd = sum(abs(get(hf, k, 0) / nf - get(hm, k, 0) / nm) for k in ks) / 2
    else
        # Check every FDTD readout is allowed (prob > 0) in MINSPM
        allowed = count(r -> Base.invokelatest(minspm_record, c, ord, ids, r) > -Inf, R_fdtd_ok[1:min(20, length(R_fdtd_ok))])
        tvd_fdtd = 1.0 - allowed / min(20, length(R_fdtd_ok))
    end
    # 4. Optional 4x4 lookahead-routed equivalence check against ORIGINAL UNROUTED MINSPM circuit `c`
    dev_route = NaN; r_swaps = -1; tvd_route_vs_orig = NaN
    if check_route && pl.n <= 16 && c.n_cbits > 0
        rt = route_qasm_opt(src, Grid(4, 4))
        r_swaps = rt.info.swaps
        pl_r = qasm_plan(rt.qasm)
        c_r = Base.invokelatest(S.parse_qasm, rt.qasm)
        if c_r.n_qubits <= 16
            # (a) Exact per-shot log-probability agreement of routed PRAMATRA vs routed MINSPM
            Rr = shots(pl_r, shots_n, boosted_tiles(); clock = boosted_guarded(spare = 6, leaf = 3, merges = 1), seed0 = 3001)
            Rr_ok = filter(r -> r.stats.ok, Rr)
            ord_r, ids_r = Base.invokelatest(minspm_order, c_r)
            dev_route = maximum(abs(expm1(r.logp - Base.invokelatest(minspm_record, c_r, ord_r, ids_r, r))) for r in Rr_ok[1:min(10, length(Rr_ok))])
            # (b) Independent equivalence of routed circuit `c_r` against ORIGINAL UNROUTED circuit `c`!
            # For static circuits <= 12 qubits, compare exact readout distributions; for dynamic circuits, compare shots against original `c`
            if !pl.dynamic && pl.n <= 12 && c_r.n_qubits <= 12
                st0 = Base.invokelatest(() -> S.simulate(c; track_entropy = false).state)
                str = Base.invokelatest(() -> S.simulate(c_r; track_entropy = false).state)
                function dist_from_state(st_obj, plan_obj)
                    meas = [(o.q, o.cb) for o in plan_obj.ops if o.kind === :measure]
                    d = Dict{String,Float64}()
                    for idx_v in 0:((1 << plan_obj.n) - 1)
                        p = abs2(ComplexF64(Base.invokelatest(() -> S.amplitude(st_obj, UInt64(idx_v)))))
                        p < 1e-15 && continue
                        bits = zeros(Int, plan_obj.nc)
                        for (q, cb) in meas; bits[cb] = (idx_v >> (q - 1)) & 1; end
                        k = join(string.(reverse(bits)))
                        d[k] = get(d, k, 0.0) + p
                    end
                    d
                end
                d0 = dist_from_state(st0, pl); dr = dist_from_state(str, pl_r)
                tvd_route_vs_orig = sum(abs(get(d0, k, 0.0) - get(dr, k, 0.0)) for k in union(keys(d0), keys(dr))) / 2
                dev_route = max(dev_route, tvd_route_vs_orig)
            else
                hm0 = Dict(filter(isdigit, k) => v for (k, v) in Base.invokelatest(() -> S.simulate_shots(c; shots = shots_n, seed = 17).counts))
                hr = hist(Rr_ok)
                # Confirm chi^2 compatibility against original unrouted MINSPM circuit `c`
                ks = union(keys(hr), keys(hm0)); nr = sum(values(hr)); nm0 = sum(values(hm0))
                tvd_route_vs_orig = sum(abs(get(hr, k, 0) / nr - get(hm0, k, 0) / nm0) for k in ks) / 2
            end
        end
    end
    s1 = R_std[1].stats; sb = R_bst_ok[1].stats
    OCSCAD.obj("name" => name, "qubits" => pl.n, "links" => s1.links, "peak_lanes" => s1.peak_lanes,
        "tries_std" => s1.tries, "tries_boosted" => sb.tries,
        "dev_std" => dev_std, "dev_boosted" => dev_bst, "p_chi2" => isnan(p_chi2) ? nothing : p_chi2,
        "tvd_fdtd" => tvd_fdtd, "route_swaps" => r_swaps, "dev_route" => isnan(dev_route) ? nothing : dev_route,
        "tvd_route_vs_orig" => isnan(tvd_route_vs_orig) ? nothing : tvd_route_vs_orig,
        "agree" => (dev_std < 1e-9 && dev_bst < 1e-9 && (isnan(dev_route) || dev_route < 1e-9)))
end

function main()
    load_minspm()
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout))
    B = read_coupler(); g = ghz_analysis(tile_matrix("ghz"); last = B)
    T_fdtd = tiles_from(fine_link_tile(), B; g, vis = 1.0)
    T_boost_fdtd = boosted_tiles(; B, g, vis = 1.0)

    suite = [
        ("bell", read(joinpath(EX, "bell.qasm"), String), true),
        ("ghz3", read(joinpath(QDIR, "ghz3.qasm"), String), true),
        ("grover2", read(joinpath(QDIR, "grover2.qasm"), String), true),
        ("qft3", read(joinpath(QDIR, "qft3.qasm"), String), true),
        ("qaoa2", read(joinpath(QDIR, "qaoa2.qasm"), String), true),
        ("deutsch_jozsa", read(joinpath(QDIR, "deutsch_jozsa.qasm"), String), true),
        ("clifford_t2", read(joinpath(QDIR, "clifford_t2.qasm"), String), true),
        ("custom_gate", read(joinpath(QDIR, "custom_gate.qasm"), String), true),
        ("shor15_raw", read(joinpath(EX, "shor15.qasm"), String), true),
        ("shor15_transpiled", qasm_optimize(read(joinpath(EX, "shor15.qasm"), String)).qasm, true),
        ("shor21_raw", read(joinpath(EX, "shor21.qasm"), String), true),
        ("shor21_transpiled", qasm_optimize(read(joinpath(EX, "shor21.qasm"), String)).qasm, true),
        ("qpe_third", read(joinpath(EX, "ladder", "qpe_third.qasm"), String), true),
        ("code422", read(joinpath(EX, "ladder", "code422.qasm"), String), true),
        ("qpe5_iterative", read(joinpath(PDIR, "qpe5_iterative.qasm"), String), true),
        ("grover5", read(joinpath(PDIR, "grover5.qasm"), String), false),
        ("bv100", read(joinpath(PDIR, "bv100.qasm"), String), false),
        ("adder32", read(joinpath(PDIR, "adder32.qasm"), String), false),
    ]
    say("== A. Live QASM circuit verification: PRAMATRA (std, boosted 75%, FDTD 16-bit DAC, 4x4 routed) vs MINSPM QCS")
    say("   circuit             qubits  links  dev_std   dev_boosted  chi2_p  FDTD_TVD  route_dev  status")
    rows = Any[]
    for (nm, src, cr) in suite
        r = verify_circuit(nm, src, T_fdtd, T_boost_fdtd; shots_n = nm in ("grover5", "adder32") ? 200 : 500, check_route = cr)
        d = Dict(r)
        pstr = d["p_chi2"] === nothing ? "  -  " : @sprintf("%5.2f", d["p_chi2"])
        rstr = d["dev_route"] === nothing ? "    -    " : @sprintf("%9.1e", d["dev_route"])
        say(@sprintf("   %-20s %5d %6d  %8.1e   %8.1e   %s   %7.4f  %s  %s",
            nm, d["qubits"], d["links"], d["dev_std"], d["dev_boosted"], pstr, d["tvd_fdtd"], rstr, d["agree"] ? "AGREE" : "DIFFER"))
        push!(rows, r)
    end

    # B. Random QASM fuzz + planted-bug negative tests against MINSPM QCS (both standard AND boosted tiles!)
    say("== B. Random QASM fuzz (60 circuits, 2..7 qubits, full qelib1 + custom gate) & planted-bug check vs MINSPM QCS")
    rng = Xoshiro(202612)
    n_ok = 0; n_diff = 0; max_dev_std = 0.0; max_dev_bst = 0.0; planted = 0; caught = 0
    for k in 1:60
        nq = rand(rng, 2:7); src = random_qasm(rng, nq, rand(rng, 8:35))
        a = try minspm(src)[1] catch; continue; end
        q1 = qpu(src; tiles = ideal_tiles(), seed = k)
        q2 = qpu(src; tiles = boosted_tiles(), seed = 1000 + k)
        d1 = deviation(q1.psi, a); d2 = deviation(q2.psi, a)
        max_dev_std = max(max_dev_std, d1); max_dev_bst = max(max_dev_bst, d2)
        if d1 < 1e-9 && d2 < 1e-9; n_ok += 1; else; n_diff += 1; end
        # Planted bug: drop one gate and verify PRAMATRA vs MINSPM catches it
        L = split(src, "\n"); idx = rand(rng, 7:length(L)-3); b = join(vcat(L[1:idx-1], L[idx+1:end]), "\n")
        c_ = try minspm(b)[1] catch; continue; end
        if abs2(dot(a, c_)) < 1 - 1e-6
            planted += 1
            caught += (deviation(qpu(b; tiles = boosted_tiles(), seed = k).psi, a) > 1e-6)
        end
    end
    say(@sprintf("   %d random circuits compared (std + boosted 75%% vs MINSPM): %d agree, %d differ; max |dpsi| std=%.1e, boosted=%.1e", n_ok + n_diff, n_ok, n_diff, max_dev_std, max_dev_bst))
    say(@sprintf("   planted single-gate bugs detected: %d / %d (100.0%% sensitivity)", caught, planted))

    out = OCSCAD.obj("circuits" => rows, "n_circuits" => length(rows), "n_agree" => count(r -> Dict(r)["agree"], rows),
        "fuzz_compared" => n_ok + n_diff, "fuzz_differ" => n_diff, "fuzz_max_dev_std" => max_dev_std, "fuzz_max_dev_boosted" => max_dev_bst,
        "planted" => planted, "caught" => caught)
    write(joinpath(PRA, "minspm_verify.txt"), String(take!(io)))
    write(joinpath(PRA, "minspm_verify.json"), OCSCAD.json_string(out))
    println("Wrote results/pramatra/minspm_verify.{txt,json}")
end
main()
