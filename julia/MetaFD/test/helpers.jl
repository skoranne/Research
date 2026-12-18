# Shared helpers of the MetaFD core regression suite (see TESTING.md next to this file).
using Test, TOML, Printf

const TIERS = (:fast, :full, :gpu)
"fast (CPU, every change, target < 10 min) ⊂ full (CPU, larger grids / convergence orders, < 60 min) ⊂ gpu (CUDA on spark)."
const TIER = Symbol(get(ENV, "MF_TEST_TIER", "fast"))
TIER in TIERS || error("MF_TEST_TIER must be one of $(TIERS)")
tier_on(t::Symbol) = findfirst(==(t), TIERS) <= findfirst(==(TIER), TIERS)

const TEST_ROOT = @__DIR__
const MF_ROOT = normpath(joinpath(TEST_ROOT, ".."))
const SRC = joinpath(MF_ROOT, "src")
const GOLDEN_DIR = joinpath(TEST_ROOT, "golden")
const UPDATE_GOLDEN = get(ENV, "MF_UPDATE_GOLDEN", "") == "1"

"""Include an add-on source file (not part of the MetaFD module) once per test process, as the scripts do.
`addon("rcwa.jl")`. Returns nothing; the file's module / functions are then visible in Main."""
const _ADDONS = Set{String}()
function addon(f::AbstractString)
    f in _ADDONS && return nothing
    Base.include(Main, joinpath(SRC, f)); push!(_ADDONS, f); nothing
end

"""Golden numbers: `golden("compact", "d1_err_N64" => 1.2e-7, ...; rtol)` compares each named scalar against
test/golden/<file>.toml. With MF_UPDATE_GOLDEN=1 the values are (re)written instead: review `git diff` and explain
any change in the commit message. A missing file or key is a failure (a test cannot pass by having no reference)."""
function golden(file::AbstractString, pairs::Pair...; rtol = 1e-8, atol = 0.0)
    path = joinpath(GOLDEN_DIR, file * ".toml")
    ref = isfile(path) ? TOML.parsefile(path) : Dict{String,Any}()
    if UPDATE_GOLDEN
        for (k, v) in pairs
            ref[String(k)] = v isa Integer || v isa Bool || v isa AbstractString ? v : Float64(v)
        end
        mkpath(GOLDEN_DIR); open(io -> TOML.print(io, ref; sorted = true), path, "w")
        @test true
        return
    end
    for (k, v) in pairs
        k = String(k)
        @test haskey(ref, k)
        haskey(ref, k) || (@info "golden $(file).$(k) missing (run with MF_UPDATE_GOLDEN=1)"; continue)
        r = ref[k]
        ok = v isa Number && r isa Number ? isapprox(v, r; rtol, atol) : v == r
        ok || @info @sprintf("golden %s.%s: got %s, golden %s", file, k, repr(v), repr(r))
        @test ok
    end
end

"Observed convergence order from errors e on step sizes h (least-squares slope of log e vs log h)."
function conv_order(h, e)
    x = log.(h); y = log.(e); xm = sum(x) / length(x); ym = sum(y) / length(y)
    sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2)
end

"Time a block and log it, so slow tests are visible."
macro timed_testset(name, body)
    quote
        local t0 = time()
        @testset $(esc(name)) begin
            $(esc(body))
        end
        @info @sprintf("%-60s %6.1f s", $(esc(name)), time() - t0)
    end
end
