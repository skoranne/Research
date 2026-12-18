# Mutation smoke test: does the suite catch real bugs?
#
#   cd julia/MetaFD && julia --project=gui gui/test/mutation.jl [name ...]
#
# For each mutation, copies julia/MetaFD (src, gui, scripts; no results) to a scratch directory, applies one small,
# known-bad edit, and runs the named test files of the fast tier there. A mutation is KILLED if the tests fail (good)
# and SURVIVES if they pass (the suite missed a bug: add a test). Exit code 1 if any mutation survives.
# Each mutation must match its file exactly once, so a refactor that removes the target line is reported, not ignored.

const MF = normpath(joinpath(@__DIR__, "..", ".."))

# (name, file relative to julia/MetaFD, old text, new text, test prefixes to run)
const MUTATIONS = [
    ("sanitize keeps NaN", "gui/server/core.jl", "sanitize(x::AbstractFloat) = isfinite(x) ? x : nothing",
     "sanitize(x::AbstractFloat) = x", ["core"]),
    ("token check disabled", "gui/server/core.jl", "HTTP.header(req, \"X-MS-Token\") == TOKEN[] ||",
     "true ||", ["core"]),
    ("static traversal allowed", "gui/server/core.jl", "(startswith(full, root * \"/\") && isfile(full))",
     "isfile(full)", ["core"]),
    ("vacuum energy density halved", "src/vacuumqed.jl", "ρ = (tr(EE) + tr(BB)) / 2", "ρ = (tr(EE) + tr(BB)) / 4", ["vacuum"]),
    ("χ2 d33 sign flipped", "src/spdc.jl", "function chi2_ln_lab(; d33 = 25.2", "function chi2_ln_lab(; d33 = -25.2", ["spdc", "design", "wave"]),
]
# More mutations are appended by the module owners in test/mutations_*.jl (each defines `push!(MUTATIONS, ...)`).
for f in sort(readdir(@__DIR__))
    startswith(f, "mutations_") && endswith(f, ".jl") && include(joinpath(@__DIR__, f))
end

function copy_tree(dst)
    for d in ("src", "gui", "scripts")
        cp(joinpath(MF, d), joinpath(dst, d); force = true)
    end
    rm(joinpath(dst, "gui", "runs"); recursive = true, force = true)
    for f in ("Project.toml", "Manifest.toml")
        isfile(joinpath(MF, f)) && cp(joinpath(MF, f), joinpath(dst, f))
    end
end

function run_mutation(m)
    name, file, old, new, prefixes = m
    dst = mktempdir()
    copy_tree(dst)
    p = joinpath(dst, file)
    src = read(p, String)
    n = count(old, src)
    n == 1 || return (name, "STALE (target found $(n) times in $(file))")
    write(p, replace(src, old => new))
    files = [f for f in readdir(joinpath(dst, "gui", "test")) if any(x -> startswith(f, "t_" * x), prefixes)]
    isempty(files) && return (name, "NO TESTS (no t_$(join(prefixes, "|t_")) files)")
    cmd = Cmd(`$(Base.julia_cmd()) -t auto --project=$(joinpath(dst, "gui")) $(joinpath(dst, "gui", "test", "runtests.jl")) $(prefixes)`;
              dir = dst, ignorestatus = true)
    out = tempname()
    pr = run(pipeline(cmd; stdout = out, stderr = out))
    rm(dst; recursive = true, force = true)
    (name, pr.exitcode == 0 ? "SURVIVED" : "killed")
end

sel = isempty(ARGS) ? MUTATIONS : filter(m -> any(a -> occursin(a, m[1]), ARGS), MUTATIONS)
results = [run_mutation(m) for m in sel]
println("\nmutation results:")
for (n, r) in results
    println("  ", rpad(r, 44), n)
end
bad = count(r -> r[2] != "killed", results)
println(bad == 0 ? "all $(length(results)) mutations killed" : "$(bad) of $(length(results)) mutations not killed")
exit(bad == 0 ? 0 : 1)
