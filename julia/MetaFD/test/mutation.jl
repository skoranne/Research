# Mutation smoke test of the CORE suite (test/): does it catch real bugs in src/?
#
#   cd julia/MetaFD && julia --project=. test/mutation.jl [name ...]
#
# For each mutation, copies julia/MetaFD (src, gui, scripts; of the results only the simulated billiard chips) and billiard_pic/{asic,rtl,sim,tool} to a scratch directory, applies one small,
# known-bad edit, and runs the named core test files of the fast tier there. A mutation is KILLED if the tests fail (good)
# and SURVIVES if they pass (the suite missed a bug: add a test). Exit code 1 if any mutation survives.
# Each mutation must match its file exactly once, so a refactor that removes the target line is reported, not ignored.

const MF = normpath(joinpath(@__DIR__, ".."))     # julia/MetaFD

# (name, file relative to julia/MetaFD, old text, new text, test prefixes to run)
const MUTATIONS = Tuple{String,String,String,String,Vector{String}}[]
# Mutations live in test/mutations_<area>.jl: `push!(MUTATIONS, (name, file, old, new, [test prefixes]))`.
for f in sort(readdir(@__DIR__))
    startswith(f, "mutations_") && endswith(f, ".jl") && include(joinpath(@__DIR__, f))
end

function copy_tree(dst)
    for d in ("src", "test", "scripts", "designs")
        isdir(joinpath(MF, d)) && cp(joinpath(MF, d), joinpath(dst, d); force = true)
    end
    qasm = joinpath(MF, "gui", "server", "qc_qasm.jl")
    isfile(qasm) && (mkpath(joinpath(dst, "gui", "server")); cp(qasm, joinpath(dst, "gui", "server", "qc_qasm.jl"); force = true))   # QASM reader, used by t_oneway.jl
    o = joinpath("results", "billiard", "copies")
    if isdir(joinpath(MF, o))
        mkpath(joinpath(dst, o))
        for f in readdir(joinpath(MF, o))
            startswith(f, r"lock_|shape_|s5_12") && cp(joinpath(MF, o, f), joinpath(dst, o, f); force = true)
        end
    end
    root = normpath(joinpath(dst, "..", ".."))
    for d in ("asic", "rtl", "sim", "tool", "bk_sim.jl")
        s = joinpath(MF, "..", "..", "billiard_pic", d)
        ispath(s) && (mkpath(joinpath(root, "billiard_pic")); cp(s, joinpath(root, "billiard_pic", d); force = true))
    end
    for f in ("billiard_key_regs.tex", "billiards_tab_regs.tex")
        s = joinpath(MF, "..", "..", "LaTeX", f)
        isfile(s) && (mkpath(joinpath(root, "LaTeX")); cp(s, joinpath(root, "LaTeX", f); force = true))
    end
    for f in ("Project.toml", "Manifest.toml")
        isfile(joinpath(MF, f)) && cp(joinpath(MF, f), joinpath(dst, f))
    end
end

function run_mutation(m)
    name, file, old, new, prefixes = m
    top = mktempdir(); dst = mkpath(joinpath(top, "julia", "MetaFD"))              # as in the repository, so that ../../billiard_pic is found
    copy_tree(dst)
    p = joinpath(dst, file)
    src = read(p, String)
    n = count(old, src)
    n == 1 || return (name, "STALE (target found $(n) times in $(file))")
    write(p, replace(src, old => new))
    files = [f for f in readdir(joinpath(dst, "test")) if any(x -> startswith(f, "t_" * x), prefixes)]
    isempty(files) && return (name, "NO TESTS (no t_$(join(prefixes, "|t_")) files)")
    cmd = Cmd(`$(Base.julia_cmd()) -t auto --project=$(dst) $(joinpath(dst, "test", "runtests.jl")) $(prefixes)`;
              dir = dst, ignorestatus = true)
    out = tempname()
    pr = run(pipeline(cmd; stdout = out, stderr = out))
    rm(top; recursive = true, force = true)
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
