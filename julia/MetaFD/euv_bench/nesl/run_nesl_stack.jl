# NESL/VCODE vs Julia (CPU threads, KernelAbstractions on CUDA) for the per-order stack admittance.
#   julia -t 8 --project=../.. run_nesl_stack.jl [gpu]       (on spark; the GPU parts take the shared lock)
# Problem: orders of pl128 R15 (961) x pupil32 (32 incidences) = 30752 recursions over 81 layers.
using LinearAlgebra, Printf, CUDA, KernelAbstractions
const SRC = joinpath(@__DIR__, "..", "..", "src")
include(joinpath(SRC, "rcwa.jl")); include(joinpath(SRC, "rcwa_spec.jl")); include(joinpath(SRC, "rcwa_gpu.jl"))
using .RCWA, .RCWASpec, .RCWAGPU
const DAT = "/scratch1/skoranne/rcwa_scratch/nesl_data"; mkpath(DAT)
const VC = joinpath(@__DIR__, "vc", "prog_00001.vc")
const VXCPP = joinpath(homedir(), "nesl-mtp", "build", "aarch64", "vx-cpp")
const GUARD = joinpath(@__DIR__, "..", "..", "scripts", "guard.sh")
const LOG = open(joinpath(@__DIR__, "..", "timing", "backend_nesl.txt"), "w")
say(s) = (print(s); print(LOG, s); flush(LOG))
spec = load_spec(joinpath(@__DIR__, "..", "spec.json")); st = spec_stack(spec); ω = spec_omega(spec)
cell = spec_cell(spec, "pl128"); o = spec_orders(cell, "R15"); _, incs = spec_incidences(spec, "pupil32")
kr2 = [ (inc.kx0 + 2π*o.G[i,1]/cell.Lx)^2 + (inc.ky0 + 2π*o.G[i,2]/cell.Ly)^2 for inc in incs for i in 1:length(o)]
n = length(kr2)
wv(p, v) = open(p, "w") do io; print(io, "( "); for x in v; x isa Integer ? print(io, x, " ") : @printf(io, "%.17g ", x); end; println(io, ")"); end
wv(joinpath(DAT, "stack_i.txt"), [length(st.eps), 1])
wv(joinpath(DAT, "stack_f.txt"), vcat(ω, real(st.eps_sub), imag(st.eps_sub), reduce(vcat, [[real(e), imag(e), d] for (e, d) in zip(st.eps, st.d)])))
wv(joinpath(DAT, "stack_k.txt"), kr2)
# Julia reference (serial) and threaded timing
ref = [stack_admittance_sp(st, ω, k) for k in kr2]
t_ser = minimum(@elapsed([stack_admittance_sp(st, ω, k) for k in kr2]) for _ in 1:3)
Ys = zeros(ComplexF64, n); Yp = similar(Ys)
le = st.eps; ld = st.d
stack_admittance_dev!(Ys, Yp, kr2, le, ld, st.eps_sub, ω)
t_kacpu = minimum(@elapsed(stack_admittance_dev!(Ys, Yp, kr2, le, ld, st.eps_sub, ω)) for _ in 1:3)
err_kacpu = maximum(abs.(Ys .- first.(ref)))
sums = (sum(real, first.(ref)), sum(imag, first.(ref)), sum(real, last.(ref)), sum(imag, last.(ref)))
say(@sprintf("problem: %d order recursions x %d layers\n", n, length(st.eps)))
say(@sprintf("julia serial          %8.3f ms\n", 1e3t_ser))
say(@sprintf("julia KA CPU (%2d thr)  %8.3f ms   max|dY| %.1e\n", Threads.nthreads(), 1e3t_kacpu, err_kacpu))
function vx(args...; gpu = false)
    c = `$VXCPP $args $VC`
    s = read((gpu && get(ENV, "RCWA_LOCK_HELD", "0") != "1") ? `flock /tmp/metafd_gpu.lock $GUARD 25 timeout 600 $(c.exec)` : `$GUARD 25 timeout 600 $(c.exec)`, String)
    a = findlast('[', s) === nothing ? findlast('(', s) : findlast('[', s)
    v = [parse(Float64, t) for t in split(strip(s[findlast('(', s)+1:findlast(')', s)-1]))]
    v
end
for (lab, args, gpu) in (("vx-cpp cpu 1 thr", ("--backend=cpu", "--threads=1"), false),
                         ("vx-cpp cpu 8 thr", ("--backend=cpu", "--threads=8"), false),
                         ("vx-cpp gpu", ("--backend=gpu",), true))
    gpu && !("gpu" in ARGS) && continue
    v = try vx(args...; gpu) catch e; println("$lab failed: ", sprint(showerror, e)[1:min(end, 300)]); continue end
    dsum = maximum(abs.(collect(v[4:7]) .- collect(sums)) ./ max.(abs.(collect(sums)), 1))
    say(@sprintf("%-20s  warm-up %8.3f ms  run %8.3f ms   rel. checksum diff %.1e\n", lab, 1e3v[1], 1e3v[2], dsum))
end
if "gpu" in ARGS && CUDA.functional()
    dk = CuArray(kr2); dYs = CUDA.zeros(ComplexF64, n); dYp = similar(dYs); dle = CuArray(le); dld = CuArray(ld)
    stack_admittance_dev!(dYs, dYp, dk, dle, dld, st.eps_sub, ω)
    t = minimum(CUDA.@elapsed(stack_admittance_dev!(dYs, dYp, dk, dle, dld, st.eps_sub, ω)) for _ in 1:5)
    say(@sprintf("julia KA CUDA          %8.3f ms   max|dY| %.1e\n", 1e3t, maximum(abs.(Array(dYs) .- first.(ref)))))
end

close(LOG)
