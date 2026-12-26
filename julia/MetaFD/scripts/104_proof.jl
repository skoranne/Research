# Is the light entangled? Entanglement tests on the states that follow from the field solutions (src/qpuproof.jl explains why a classical field solver is enough, and what it cannot show).
#   julia -t 8 --project=. scripts/104_proof.jl source     nonlinear FDTD of a poled LiNbO3 guide: |U|^2 - |V|^2 = 1, PPT test with loss       -> results/pramatra/source.json   (about 5 min)
#   julia -t 8 --project=. scripts/104_proof.jl jsa        joint spectrum of the pairs from a pulsed pump: purity against filter               -> results/pramatra/jsa.json      (about 5 min)
#   julia -t 4 --project=. scripts/104_proof.jl bell       Mermin and CHSH on the FDTD tiles, with control                                     -> results/pramatra/proof.json, proof.txt
include(joinpath(@__DIR__, "98_oneway.jl"))
for f in ("chi2pairs", "qpuproof"); include(joinpath(@__DIR__, "..", "src", f * ".jl")); end
using .QPUProof
const PRA = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA)
out(f, o) = write(joinpath(PRA, f), OCSCAD.json_string(o)); back(f) = OCSCAD.json_parse(read(joinpath(PRA, f), String))
function source_()
    R = Any[]; for (x, L, ppw) in ((0.003, 60.0, 20), (0.01, 60.0, 14), (0.01, 60.0, 20), (0.01, 60.0, 28)); r = chi2_bogoliubov(; x, L, ppw); push!(R, OCSCAD.obj("pump" => x, "L" => L, "ppw" => ppw, "U2" => r.U2, "V2" => r.V2, "theory" => r.theory, "idler" => r.idler)); println(r); flush(stdout); out("source.json", OCSCAD.obj("runs" => R)); end
end
function jsa_()
    j = chi2_jsa(; L = 100.0, fwhm = 30.0, ns = 25, span = 3.0); n = length(j.fs); w(b) = [exp(-log(2) * ((k - (n + 1) / 2) / ((n - 1) / 2) * 3.0 / b)^2 * 2) for k in 1:n]
    F = map((0.15, 0.25, 0.4, 0.6, 1.0, 100.0)) do b; g = w(b); K = j.J .* sqrt.(g) .* sqrt.(g)'; Ki = j.J .* sqrt.(g); OCSCAD.obj("fwhm" => b, "purity" => schmidt_purity(K), "herald" => sum(abs2, K) / sum(abs2, Ki), "edge" => maximum(abs, j.J[[1, end], :]) / maximum(abs, j.J)); end
    out("jsa.json", OCSCAD.obj("fs" => collect(j.fs), "fi" => collect(j.fi), "period" => j.period, "pump_fwhm" => j.bandwidth, "abs" => [abs.(j.J[a, :]) ./ maximum(abs, j.J) for a in 1:n], "filters" => collect(F))); foreach(println, F)
end
# The PPT eigenvalue below assumes the two-mode squeezed vacuum that a linear Bogoliubov map makes from vacuum; for that state any |V|^2 > 0 is entangled. FDTD supplies the number |V|^2 and the check |U|^2 - |V|^2 = 1, not the form of the state.
"Detector amplitudes [guide, input 1..12] of a combined run (GHZ tile and three read tiles in one field solution)."
function combined(t); S = zeros(ComplexF64, 12, 12); for q in t["runs"]; S[:, Int(q["guide"])] = q["re"][1] .+ im .* q["im"][1]; end; S; end
"Correlation <s1 s2 s3> for each herald from one combined run; the outer coupler of the announcing pair 12, 1 lies outside the plane and is applied by hand."
function combined_corr(S; last, vis)
    P = ghz_clicks(S, (0.0, 0.0, 0.0); last, reads = _ -> Matrix{ComplexF64}(I, 2, 2), vis); [sum((-1)^(a + b + c) * P[h, a+1, b+1, c+1] for a in 0:1, b in 0:1, c in 0:1) / sum(P[h, :, :, :]) for h in 1:8], [sum(P[h, :, :, :]) for h in 1:8]
end
function bell_()
    S = tile_matrix("ghz"); K = read_coupler(); rd = OneWay.reader(K); io = IOBuffer(); say2(x) = (println(x); println(io, x)); V = [1.0, 0.995, 0.99, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.0]
    rows = map(V) do v; m = mermin(S; last = K, reads = rd, vis = v); c = chsh(S; last = K, reads = rd, vis = v); say2(@sprintf("visibility %.3f: Mermin %.4f (each herald %.4f to %.4f; bounds 2 and 2.828), CHSH %.4f (bound 2)", v, m.M, extrema(m.each)..., c)); (v, m.M, c); end
    say2(@sprintf("announced with probability %.5f (ideal 1/32)", mermin(S; last = K, reads = rd).p)); M = rows[2][2]; C = rows[2][3]
    nM, nC = sigma_runs(M, 2sqrt(2), 4), sigma_runs(C, 2, 4); pa = mermin(S; last = K, reads = rd).p; eta = 0.934^6                                           # median detector efficiency (arXiv 2404.17570), six photons
    say2(@sprintf("visibility 0.995: 5 standard deviations above 2 sqrt 2 (Mermin) need %d announced states per setting, %d in all; with announcement %.4f and six detectors of 93.4 %% that is %.0f six-photon inputs (from three pair sources, each pair heralded)", nM, 4nM, pa, 4nM / (pa * eta)))
    say2(@sprintf("CHSH: %d announced states per setting, %.0f six-photon inputs. Announced events only: the detection loophole stays open.", nC, 4nC / (pa * eta))); one = Any[]
    f = joinpath(PRA, "tile_ghzread.json")
    if isfile(f); T = Dict(t["tile"] => combined(t) for t in back("tile_ghzread.json")["tiles"])
        if all(k -> haskey(T, k), ("XXX", "YYY", "YXX", "XYX", "XXY")); for v in (1.0, 0.995, 0.0)
            E = Dict(k => combined_corr(S; last = K, vis = v) for (k, S) in T); w = E["YYY"][2]; A = [abs(E["YYY"][1][h] - E["YXX"][1][h] - E["XYX"][1][h] - E["XXY"][1][h]) for h in 1:8]; M1 = sum(A .* w) / sum(w)
            say2(@sprintf("one field solution, GHZ and read tiles together, visibility %.3f: Mermin %.4f (each herald %.4f to %.4f), largest |<XXX>| %.4f", v, M1, extrema(A)..., maximum(abs, E["XXX"][1]))); push!(one, OCSCAD.obj("vis" => v, "M" => M1, "each" => A, "corr" => Dict(k => x[1] for (k, x) in E))); end; end; end
    src = isfile(joinpath(PRA, "source.json")) ? back("source.json")["runs"] : []; ppt = Any[]
    for r in src; n = r["V2"]; e = [symplectic_ppt(source_state(n; eta)) for eta in (1.0, 0.9, 0.5)]; push!(ppt, OCSCAD.obj("V2" => n, "comm" => r["U2"] - n - 1, "ppt" => e)); say2(@sprintf("source, pump %.3f, %d points per wavelength: |U|^2 = %.5f, |V|^2 = %.5f, |U|^2 - |V|^2 - 1 = %.1e (commutator; at the larger pump the deviation is pump depletion, not a grid error); PPT eigenvalue %.4f, %.4f at 10 %% loss, %.4f at 50 %% loss (entangled below 1)", r["pump"], Int(r["ppw"]), r["U2"], n, r["U2"] - n - 1, e...)); end
    out("proof.json", OCSCAD.obj("scan" => [OCSCAD.obj("vis" => a, "mermin" => b, "chsh" => c) for (a, b, c) in rows], "p" => mermin(S; last = K, reads = rd).p, "one_field" => one, "source" => ppt)); write(joinpath(PRA, "proof.txt"), String(take!(io)))
end
let s = get(ARGS, 1, ""); s == "source" ? source_() : s == "jsa" ? jsa_() : s == "bell" ? bell_() : nothing; end
