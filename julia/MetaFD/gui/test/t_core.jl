# Core server: JSON sanitising, parameter validation, static files, auth, routing, error mapping.
using HTTP

@testset "sanitize: NaN/Inf become null, complex and matrices serialise" begin
    x = wire(Dict("a" => NaN, "b" => [1.0, Inf, -Inf, 2.0], "c" => 1 + 2im, "m" => [1 2; 3 4], "s" => :sym, "t" => (1, 2.5)))
    @test x["a"] === nothing
    @test x["b"] == [1.0, nothing, nothing, 2.0]
    @test x["c"] == Dict("re" => 1, "im" => 2)
    @test x["m"] == [[1, 2], [3, 4]]
    @test x["s"] == "sym" && x["t"] == [1, 2.5]
end

@testset "getnum / getint / getstr validation" begin
    d = Dict{String,Any}("x" => 2.5, "s" => "3.5", "bad" => "zz", "i" => 3.6)
    @test getnum(d, "x", 0.0) == 2.5
    @test getnum(d, "s", 0.0) == 3.5
    @test getnum(d, "missing", 7.0) == 7.0
    @test getnum(d, "bad", 1.0) == 1.0                       # unparseable -> default
    @test getnum(nothing, "x", 4.0) == 4.0
    @test getint(d, "i", 0) == 4
    @test status_of(() -> getnum(d, "x", 0.0; lo = 0, hi = 1)) == 400
    @test getstr(d, "s", "") == "3.5" && getstr(d, "nope", "dflt") == "dflt"
end

req(method, target; token = TOKEN[], body = UInt8[]) =
    HTTP.Request(method, target, token === nothing ? Pair{String,String}[] : ["X-MS-Token" => token], body)

@testset "auth, routing and error mapping (in-process handler)" begin
    TOKEN[] = "testtoken"
    r = handle(req("GET", "/api/info"))
    @test r.status == 200
    info = JSON.parse(String(r.body))
    @test info["app"] == "MetaFD Studio"
    @test handle(req("GET", "/api/info"; token = nothing)).status == 403
    @test handle(req("GET", "/api/info"; token = "wrong")).status == 403
    @test handle(req("GET", "/api/does-not-exist")).status == 404
    @test handle(req("PUT", "/api/info")).status == 404
    # malformed JSON body -> 500 is acceptable only as a JSON error document, never a crash
    r = handle(req("POST", "/api/jobs"; body = Vector{UInt8}("{not json")))
    @test r.status in (400, 500) && haskey(JSON.parse(String(r.body)), "error")
    # every response carries no-store and nosniff
    @test HTTP.header(r, "X-Content-Type-Options") == "nosniff"
end

@testset "static files: index has the token, no path traversal" begin
    TOKEN[] = "abc123"
    r = handle(req("GET", "/"; token = nothing))
    @test r.status == 200 && occursin("content=\"abc123\"", String(r.body))
    @test occursin("Content-Security-Policy", join(first.(r.headers), " "))
    @test handle(req("GET", "/static/app.js"; token = nothing)).status == 200
    for bad in ("/../serve.jl", "/static/../serve.jl", "/static/%2e%2e/serve.jl", "/static/../../src/spdc.jl", "/..%2fserve.jl")
        @test handle(req("GET", bad; token = nothing)).status == 404
    end
    @test handle(req("POST", "/"; token = nothing)).status == 405
end

@testset "every view in the rail has a module, and every module is in the rail" begin
    app = read(joinpath(GUI_ROOT, "static", "app.js"), String)
    ids = [m[1] for m in eachmatch(r"\{ id: '(\w+)'", app)]
    @test !isempty(ids)
    for id in ids
        @test isfile(joinpath(GUI_ROOT, "static", "views", id * ".js"))
    end
    for f in readdir(joinpath(GUI_ROOT, "static", "views"))
        endswith(f, ".js") && @test splitext(f)[1] in ids
    end
end

@testset "structure store: default, save, list, load, bad names" begin
    d = GET("/api/structure/default")["structure"]
    @test d["schema"] == "metafd-structure/1"
    s = deepcopy(d); s["name"] = "unit test structure"
    @test POST("/api/structure/save", Dict("structure" => s))["saved"] == "unit test structure"
    @test "unit test structure" in GET("/api/structure/list")["names"]
    @test GET("/api/structure/load"; name = "unit test structure")["structure"]["name"] == "unit test structure"
    @test status_of(() -> GET("/api/structure/load"; name = "../../etc/passwd")) == 400
    @test status_of(() -> GET("/api/structure/load"; name = "nope-does-not-exist")) == 404
    @test status_of(() -> POST("/api/structure/save", Dict())) == 400
end
