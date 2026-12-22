# Gallery & comparison page: integrity of the study data, the exact Bragg result, the statistics of the solver
# spectra, and the route. The spectra and rate files live outside gui/ and are checked when present.
const GAL_STATUS = ("ran", "can", "partial", "no")

@testset "study list is the gallery" begin
    d = gal_data()
    ids = [t["id"] for t in d["tools"]]
    @test ids == ["kronos", "metafd", "nesl", "meep", "khronos", "palace"]
    @test length(d["studies"]) == 39 && count(s -> s["em"], d["studies"]) == 9
    @test allunique(s["name"] for s in d["studies"])
    @test all(s -> ("Electromagnetics" in s["domains"]) == s["em"], d["studies"])
    for s in d["studies"]
        @test !isempty(s["needs"]) && !isempty(s["domains"])
        @test s["status"]["kronos"] == "ran"                                  # every gallery study was run by Kronos
        for (t, st) in s["status"]
            @test t in ids && st in GAL_STATUS
            # a claim that a solver covers a study must say on what ground
            t == "kronos" || st == "no" || @test length(get(s["notes"], t, "")) > 10
        end
        # nothing but an electromagnetic solver is compared here: non-EM studies are out of reach for all of them
        s["em"] || @test all(t -> get(s["status"], t, "no") == "no", ids[2:end])
    end
    bragg = only(filter(s -> s["name"] == "Bragg Mirror Reflectance", d["studies"]))
    @test bragg["status"]["metafd"] == "ran" && bragg["status"]["meep"] == "ran" && bragg["status"]["nesl"] == "no"
    @test all(s -> get(s["status"], "nesl", "no") == "no", d["studies"])     # the periodic kernel covers no gallery study
end

@testset "counts add up" begin
    d = gal_data(); c = gal_counts(d)
    @test c["n_all"] == 39 && c["n_em"] == 9
    for t in d["tools"], k in ("all", "em")
        @test sum(values(c[k][t["id"]])) == (k == "all" ? 39 : 9)
    end
    @test c["all"]["kronos"]["ran"] == 39 && c["all"]["nesl"]["no"] == 39
    @test c["all"]["metafd"]["ran"] == count(s -> get(s["status"], "metafd", "no") == "ran", d["studies"]) >= 1
end

@testset "feature, ease and GUI tables are complete" begin
    d = gal_data(); ids = [t["id"] for t in d["tools"]]
    for g in d["features"], r in g["rows"]
        for t in ids
            v = r[t]
            @test v isa AbstractVector && length(v) == 2 && (v[1] === nothing || v[1] in ("yes", "no", "partial"))
        end
        @test r["nesl"][1] !== nothing && r["metafd"][1] !== nothing       # no unknowns about our own code
    end
    for key in ("ease", "gui"), r in d[key]["rows"]
        @test all(t -> length(get(r, t, "")) > 2, ids)
    end
    placeholder = occursin("PALACE_", read(GAL_FILE, String))
    @test !placeholder                                                     # no unfilled entry in the data file
end

@testset "exact Bragg mirror" begin
    R, T = gal_bragg_exact(0.55)
    Y = 1.5 * (2.32 / 1.38)^10
    @test R ≈ ((Y - 1) / (Y + 1))^2 rtol = 1e-12                           # admittance formula at the design wavelength
    @test 100R ≈ 98.5322 atol = 1e-4                                       # Kronos publishes 98.53
    @test all(sum(gal_bragg_exact(x)) ≈ 1 for x in 0.40:0.01:0.75)         # lossless
    @test gal_bragg_exact(0.40)[1] ≈ 0.14042745577027069 rtol = 1e-9       # value of meep/bragg_meep.py `exact`
    D = gal_bragg_design()
    @test D["dH_nm"] ≈ 59.27 atol = 0.005
    @test D["dL_nm"] ≈ 99.64 atol = 0.005
    @test D["total_nm"] ≈ 794.5 atol = 0.05
    @test D["R0"] ≈ R
end

@testset "spectrum statistics" begin
    f = tempname() * ".csv"
    λ = collect(0.40:0.005:0.75)
    open(f, "w") do io
        println(io, "lambda,R,T,R_exact,T_exact")
        for x in λ
            R, T = gal_bragg_exact(x)
            println(io, x, ",", R + (x ≈ 0.6 ? 0.01 : 0.0), ",", T, ",", R, ",", T)
        end
    end
    s = gal_bragg_stats(f)
    @test s["points"] == 71 && s["ratio"] ≈ 1 && s["R550"] ≈ gal_bragg_exact(0.55)[1]
    @test s["max_dR"] ≈ 0.01 && s["max_RT1"] ≈ 0.01 && s["file_exact_dev"] < 1e-12
    write(f, "lambda,R,T,R_exact,T_exact\n"); @test gal_bragg_stats(f) === nothing
end

@testset "route" begin
    g = GET("/api/gallery")
    @test g["counts"]["n_all"] == 39 && length(g["bragg"]["exact"]["lambda"]) == length(g["bragg"]["exact"]["R"])
    @test maximum(g["bragg"]["exact"]["R"]) ≈ 0.985322 atol = 1e-5
    @test g["perf"]["kronos"]["cards"][2]["metalens"] == 29.4
    @test any(s -> s["name"] == "gallery_bragg", GET("/api/solvers")["solvers"])
    if isdir(joinpath(METAFD_ROOT, "meep"))
        runs = g["bragg"]["runs"]
        @test any(r -> r["tool"] == "meep", runs)
        for r in runs           # every stored spectrum is a converged run of the right problem
            @test r["points"] == 71 && abs(r["ratio"] - 1) < 2e-3 && r["max_RT1"] < 5e-2
            r["file_exact_dev"] === nothing || @test r["file_exact_dev"] < 1e-6
        end
        fine = only(filter(r -> r["tool"] == "meep" && r["run"] == "res1000", runs))
        @test fine["max_dR"] < 1e-3
    end
    if isdir(joinpath(REPO_ROOT, "nesl", "results"))
        rows = g["perf"]["rows"]
        @test any(r -> r["label"] == "NESL/VCODE (GPU)", rows) && g["perf"]["common_cells"] !== nothing
    end
end

@testset "throughput table" begin
    rows = [Dict{String,Any}("label" => l, "prec" => p, "cells" => c, "rate_gcs" => r, "valid" => v) for (l, p, c, r, v) in
            (("A", "fp32", 100, 1.0, true), ("A", "fp32", 1000, 0.5, true), ("A", "fp32", 1000, 0.7, true), ("A", "fp64", 1000, 0.4, true),
             ("B", "fp32", 100, 3.0, true), ("B", "fp32", 1000, 9.0, false))]
    p = gal_perf(rows)
    @test p["common_cells"] == 100
    a = only(filter(r -> r["label"] == "A", p["rows"])); b = only(filter(r -> r["label"] == "B", p["rows"]))
    @test a["largest_cells"] == 1000 && a["fp32_largest"] == 0.7 && a["fp64_largest"] == 0.4 && a["fp32_common"] == 1.0
    @test b["largest_cells"] == 100 && b["fp32_largest"] == 3.0 && b["fp64_largest"] === nothing      # the invalid row is not used
    @test gal_perf(Dict{String,Any}[])["rows"] == []
    # from 128^3 up the reference grid is the one most codes ran, not the cache-resident one all of them ran
    big = [Dict{String,Any}("label" => l, "prec" => "fp32", "cells" => c, "rate_gcs" => 1.0, "valid" => true) for (l, c) in
           (("A", 64^3), ("B", 64^3), ("C", 64^3), ("A", 128^3), ("B", 128^3), ("A", 256^3))]
    @test gal_perf(big)["common_cells"] == 128^3
end

if tier_on(:full)
    @testset "Bragg mirror FDTD job (local)" begin
        r = POST("/api/jobs", Dict("solver" => "gallery_bragg", "node" => "local", "structure" => Dict(), "params" => Dict("h_nm" => 4.0)))
        id = r["jobs"][1]["id"]; res = nothing
        for _ in 1:600
            res = GET("/api/job"; id = id)
            res["status"]["state"] in ("done", "failed", "cancelled", "interrupted") && break
            sleep(1)
        end
        @test res["status"]["state"] == "done"
        m = res["result"]["metrics"]
        @test abs(m["ratio"] - 1) < 5e-4 && m["max_dR"] < 5e-3 && m["max_RT1"] < 1e-5
        @test length(res["result"]["spectra"]["series"]["R"]) == 71
    end
end
