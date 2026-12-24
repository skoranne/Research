# Erbium ions in lithium niobate cavities, linked by photons through the projective-plane switch, protected by a [[22,2,6]] code on 32 qubits (src/{images,nanobeam,pgcode,tlsqpu}.jl).
#
#   julia -t auto --project=. scripts/96_tls_qpu.jl SPEC.json OUT.json   the design tool: specification in, design out (seconds; keys: TLSQPU.default_tls_spec())
#   julia -t auto --project=. scripts/96_tls_qpu.jl SECTION [gpu]        images | code | stats | design | figure (CPU), cavity | svcheck | sv [qubits rounds p seed] (GPU host)
# Each section writes results/tls_qpu/SECTION.txt (sv: sv_QUBITS.txt). On the GPU host:
#   flock /tmp/metafd_gpu.lock ./scripts/guard.sh 25 julia -t 8 --project=. scripts/96_tls_qpu.jl sv gpu 32 2 2.5e-3 1
ENV["GKSwstype"] = "100"
using MetaFD, Printf, LinearAlgebra, Random
import KernelAbstractions as KA
const SRC96 = joinpath(@__DIR__, "..", "src"); const RES = joinpath(@__DIR__, "..", "results", "tls_qpu")
for f in ("images", "pgocs", "ocs_cad", "pgcode", "tlsqpu", "fdtd3d", "nanobeam"); include(joinpath(SRC96, f * ".jl")); end
using .PGCode, .TLSQPU
const SECTION = isempty(ARGS) ? "design" : ARGS[1]; const GPU = "gpu" in ARGS
GPU && @eval using CUDA
backend() = GPU ? Base.invokelatest(() -> CUDA.CUDABackend()) : KA.CPU()
readj(f) = OCSCAD.json_parse(read(f, String)); writej(f, d) = (mkpath(dirname(abspath(f))); write(f, OCSCAD.json_string(d), "\n"))
function report(body, name)
    mkpath(RES); open(joinpath(RES, name * ".txt"), "w") do io; body((a...) -> (println(a...); println(io, a...); flush(io); flush(stdout))); end
end

images_(say) = begin
    say("Vacuum between perfect plates by images (Brown and Maclay 1969); a = 1 um, z = 0.3 um, SI units"); say("T (K)   energy density J/m^3   pressure Pa   <E^2> V^2/m^2   tangential null energy J/m^3 (never negative)")
    for T in (0.0, 4.0, 77.0, 300.0, 1000.0); k = Images.kelvin(T); s = Images.plate_stress(1.0; T = k); q = Images.field_squares(1.0, 0.3; T = k)
        say(@sprintf("%6.0f  %+.6e          %+.6e  %+.6e   %.3e", T, s.rho * Images.HBARC, s.P * Images.HBARC, q.E2 * Images.HBARC / 8.8541878128e-12, max(Images.null_margin(s), 0.0) * Images.HBARC)); end
    f(n) = (x = 0.0; for i in 1:n; s = Images.plate_stress(1.0 + 1e-7i; T = 0.4); x += s.P + Images.field_squares(1.0, 0.3 + 1e-8i; T = 0.4).E2; end; x); f(10); t = @elapsed f(10^6); say(@sprintf("stress tensor and field squares at T > 0: %.0f ns per point, no allocation", 1e3t))
end

"Beam used for the design; lengths in um before scaling to 1.532 um."
const BEAM = (a = 0.52, w = 1.2, t = 0.40, f0 = 0.2, f1 = 0.1, ntaper = 22, nmirror = 8)
function cavity_(say)
    B = backend(); T = Float32; say("Nanobeam cavity, 3D FDTD (yee2, lossless index 2.211): ", BEAM); rows = Any[]
    for (h, nr) in ((0.045, 8), (0.0375, 8), (0.045, 2), (0.045, 0))
        e, L = nanobeam(; BEAM..., nright = nr); t = @elapsed r = cavity_mode(B, T, e, (L + 0.3, BEAM.w / 2 + 0.8, BEAM.t / 2 + 0.8), h; f0 = 1 / 1.645, bw = 0.01, periods = 40, settle = 60, scheme = :yee2); s = 1.532 / r.lambda
        say(@sprintf("h %.4f, %d mirror holes on the output side: lambda %.4f um, Q %.3e, V %.3f um3 = %.2f (lambda/n)^3, V from the work of the source %.3f um3; scaled to 1.532 um: V %.3f um3; grid %s, %d steps, %.0f s", h, nr, r.lambda, r.Q, r.V, r.V / (r.lambda / 2.211)^3, r.V_ldos, r.V * s^3, r.n, r.steps, t))
        push!(rows, OCSCAD.obj("h_um" => h, "output_mirror_holes" => nr, "lambda_um" => r.lambda, "Q" => r.Q, "V_um3_at_1532" => r.V * s^3, "V_source_um3_at_1532" => r.V_ldos * s^3, "scale" => s))
    end
    writej(joinpath(RES, "cavity.json"), OCSCAD.obj("beam_um" => OCSCAD.obj((String(k) => v for (k, v) in pairs(BEAM))...), "runs" => rows))
end

function code_(say)
    for q in (2, 4); c = pg_code(q); s, l = weight_enumerator(c); one = memory_circuit(c, 1); T = fault_table(one); n = uniform_noise(1e-3)
        say("PG(2,$q): [[$(c.n),$(c.k),$(code_distance(c))]], checks ", [PGCode.support(h) for h in c.H]); say("  stabiliser weights ", sort(collect(s)), ", logical weights ", sort(collect(l)))
        say("  ", c.n + one.na, " qubits, ", length(best_schedule(c)), " CNOT layers per half round; smallest number of faults that makes an undetected logical error: ", [min_faults(mechanisms(one, T, n, b)) for b in (:x, :z)]); end
end

"Logical error per round of both logical qubits against the gate error, one noise model: p on CNOT, H, reset, readout, p/10 per layer on waiting qubits."
function stats_(say)
    say("code\trounds\tp\tshots\tfailures\tper_round\tlow\thigh\tsecond_order\tbare_two_qubits_same_time")
    for (q, R) in ((4, 1), (4, 3), (2, 1)); c = pg_code(q); C = memory_circuit(c, R); T = fault_table(C); L = 2length(best_schedule(c))
        for p in (2e-4, 3e-4, 5e-4, 1e-3, 1.5e-3, 2e-3, 3e-3, 5e-3, 7e-3, 1e-2); n = Noise(p2 = p, p1 = p, pp = p, pm = p, pi = p / 10); D = [mechanisms(C, T, n, b) for b in (:x, :z)]; d = TableDecoder.(D; order = 3)
            shots = p <= 5e-4 ? 10_000_000 : p <= 2e-3 ? 1_000_000 : p < 5e-3 || R == 1 ? 100_000 : 10_000; r = sample_memory(C, T, n, d...; shots, seed = 11); per(x) = 1 - (1 - x)^(1 / R); lo, hi = wilson(r.failures, r.shots)
            say(join((q == 4 ? "[[22,2,6]]" : "[[7,1,3]]", R, p, r.shots, r.failures, @sprintf("%.3e", per(r.failures / r.shots)), @sprintf("%.3e", per(lo)), @sprintf("%.3e", per(hi)), q == 4 ? @sprintf("%.3e", sum(failure_pairs.(D)) / R) : "-", @sprintf("%.3e", 1 - (1 - p / 10)^(c.k * L))), '\t')); end; end
end

function sv_(say, nq, R, p, seed)
    c = pg_code(4); na = nq - 22; 1 <= na <= 10 || error("23 to 32 qubits"); C = memory_circuit(c, R; na); T = fault_table(C); n = Noise(p2 = p, p1 = p, pp = p, pm = p, pi = p / 10); dx, dz = (TableDecoder(mechanisms(C, T, n, b); order = 2) for b in (:x, :z))
    B = backend(); t0 = time(); s = State(B, nq); KA.synchronize(B); ang = [(1.1, 0.4), (2.0, -0.9)]; chi = 0.7
    say(@sprintf("%d qubits, state vector of 2^%d amplitudes ComplexF32 = %.2f GB, on %s; code [[22,2,6]], %d ancillas, %d noisy rounds, gate error %.1e, waiting error %.1e, seed %d", nq, nq, 8 * 2.0^nq / 1e9, nameof(typeof(B)), na, R, p, p / 10, seed))
    say("logical input: Bloch angles $(ang), then a controlled phase of $chi between the two logical qubits (entangled, not a stabiliser state)")
    r = run_protocol(s, C, T, n, dx, dz; ang, chi, rng = Xoshiro(seed), log = m -> say(@sprintf("  %7.1f s  %s", time() - t0, m))); t = time() - t0
    for (i, k) in r.faults; o = C.ops[i]; x, z, m = PGCode.choices(o)[k]; say("  fault after operation $i ($(o.kind) on $(o.a)$(o.kind === :C ? ", $(o.b)" : "")): ", m ? "wrong readout" : "X on $(PGCode.support(x)), Z on $(PGCode.support(z))"); end
    say(@sprintf("faults drawn: %d; detectors equal to those of the Pauli-frame tables: %s; decoder expected to succeed: %s", length(r.faults), r.matches, r.success_frame))
    say("logical amplitudes read out: ", round.(r.amplitudes; digits = 5)); say("wanted:                      ", round.(r.target; digits = 5))
    say(@sprintf("fidelity with the wanted logical state %.7f; %d gates and readouts, %.1f s in all", r.fidelity, r.gates, t)); GPU && say(@sprintf("GPU memory held by the state: %.2f GB", sizeof(s.v) / 1e9))
end

"State vector against Pauli frames on 24 qubits at an error rate where the code often fails."
function svcheck_(say)
    c = pg_code(4); C = memory_circuit(c, 1; na = 2); T = fault_table(C); n = uniform_noise(3e-2); dx, dz = (TableDecoder(mechanisms(C, T, n, b)) for b in (:x, :z)); s = State(backend(), 24); a = ok = 0
    for seed in 1:40; r = run_protocol(s, C, T, n, dx, dz; ang = [(1.1, 0.4), (2.0, -0.9)], chi = 0.7, rng = Xoshiro(seed)); a += (r.fidelity > 0.9999) == r.success_frame && r.matches; ok += r.success_frame; end
    say("24 qubits, 1 round, gate error 3e-2, 40 seeds: same detectors and same outcome in $a of 40; corrected $ok, logical error $(40 - ok)")
end

const PROGRESS = Dict{String,Any}("spectral_diffusion" => 3e3, "homogeneous_linewidth" => 50.0, "memory_coherence" => 60.0, "emission_efficiency" => 0.2, "readout_error" => 2e-4, "local_gate_error" => 1e-4)
function design_(say)
    cav = Dict{String,Any}(); f = joinpath(RES, "cavity.json")
    if isfile(f); r = readj(f)["runs"]; Q0 = min(r[1]["Q"], r[2]["Q"])                      # radiation limit: the lower of the two grids (it still rises with resolution); volume from the finer grid
        cav = Dict{String,Any}("Q_rad" => Q0, "V_um3" => r[2]["V_um3_at_1532"], "guide_Q" => [Any[x["output_mirror_holes"], 1 / (1 / x["Q"] - 1 / r[1]["Q"])] for x in (r[4], r[3])], "source" => "3D FDTD, results/tls_qpu/cavity.txt"); end
    sw = Dict{String,Any}("layout" => "auto", SWITCH...)
    for (nm, em, dk) in (("today", Dict{String,Any}(), 10.0), ("target", PROGRESS, 1.0))
        spec = Dict{String,Any}("cavity" => cav, "switch" => sw, "emitter" => em, "shots" => 1_000_000, "detector" => Dict{String,Any}("dark_per_s" => dk)); writej(joinpath(RES, "spec_$nm.json"), OCSCAD.obj((k => spec[k] isa Dict ? OCSCAD.obj(sort!(collect(spec[k]); by = first)...) : spec[k] for k in sort!(collect(keys(spec))))...))
        d = tls_design(readj(joinpath(RES, "spec_$nm.json"))); writej(joinpath(RES, "design_$nm.json"), d); d = OCSCAD.json_parse(OCSCAD.json_string(d)); say("== $nm: ", nm == "today" ? "sourced numbers, assumptions where none was found" : "emitter numbers that would be needed, not measured")
        for k in ("cavity", "switch", "link", "noise", "logical"); say(k, ": ", join(("$a $(b)" for (a, b) in sort(collect(d[k]); by = first) if a != "compared"), ", ")); end
        for x in d["switch"]["compared"]; say("  switch: ", x["layout"], ", ", x["worst_loss_dB"], " dB, ", x["cells"], " cells"); end
        for x in d["requirements"]; say("alone needed (second-order model, optimistic): ", x["quantity"], " ", x["now"], " -> ", something(x["needed_if_changed_alone_optimistic"], "no value is enough"), " ", x["unit"]); end; say("verdict: ", d["verdict"], "\n")
    end
end
const SWITCH = ("cell_dB" => 0.08, "crossing_dB" => 0.059, "guide_dB_per_cm" => 0.1, "coupling_dB" => 1.0,
    "source" => "2D FDTD at 1.532 um (results/tls_qpu/switch_1532.txt): couplers with their length times 0.855, two per cell; crossing optimised again (the 1.31 um crossing would lose 0.098 dB); guide loss and 1 dB per coupling assumed")

function figure_(_)
    @eval using Plots; Base.invokelatest() do
        L = [split(l, '\t') for l in readlines(joinpath(RES, "stats.txt"))[2:end]]; q(c, R) = [parse.(Float64, l[[3, 6, 7, 8, 10]]) for l in L if l[1] == c && l[2] == R && parse(Int, l[5]) > 0]; blue, orange, aqua, ink = "#2a78d6", "#eb6834", "#1baf7a", "#52514e"
        pl = plot(; xscale = :log10, yscale = :log10, xlabel = "gate error p (waiting error p/10 per layer)", ylabel = "logical error per round", size = (760, 520), legend = :bottomright, background_color = "#fcfcfb", foreground_color_text = ink, foreground_color_guide = ink, gridalpha = 0.12, left_margin = 4Plots.mm, bottom_margin = 4Plots.mm, dpi = 200, ylims = (1e-6, 1))
        for (c, R, col, m, lab) in (("[[22,2,6]]", "1", blue, :circle, "[[22,2,6]], 1 round"), ("[[22,2,6]]", "3", orange, :rect, "[[22,2,6]], 3 rounds"), ("[[7,1,3]]", "1", aqua, :diamond, "[[7,1,3]], 1 round")); d = q(c, R)
            plot!(pl, getindex.(d, 1), getindex.(d, 2); yerror = (max.(getindex.(d, 2) .- getindex.(d, 3), 0) .* 0.999, getindex.(d, 4) .- getindex.(d, 2)), color = col, markerstrokecolor = col, marker = m, ms = 4.5, lw = 2, label = lab); end
        d = q("[[22,2,6]]", "1"); plot!(pl, getindex.(d, 1), getindex.(d, 1); color = ink, ls = :dash, lw = 1.2, label = "logical = gate error"); plot!(pl, getindex.(d, 1), getindex.(d, 5); color = ink, ls = :dot, lw = 1.5, label = "two bare qubits, same time"); savefig(pl, joinpath(RES, "logical_error.png")); end
end

if endswith(SECTION, ".json"); d = tls_design(readj(SECTION)); writej(ARGS[2], d); println(Dict(d)["verdict"])
elseif SECTION == "sv"; a = filter(!=("gpu"), ARGS)[2:end]; g(i, x) = length(a) >= i ? parse(typeof(x), a[i]) : x; nq = g(1, 23); report(say -> sv_(say, nq, g(2, 1), g(3, 2.5e-3), g(4, 1)), "sv_$nq")
elseif SECTION == "figure"; figure_(nothing)
else; report(Dict("images" => images_, "cavity" => cavity_, "code" => code_, "stats" => stats_, "design" => design_, "svcheck" => svcheck_)[SECTION], SECTION); end
