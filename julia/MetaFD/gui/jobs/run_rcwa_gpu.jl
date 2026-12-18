# Runner for solver `rcwa_gpu`: the GPU RCWA backend (src/rcwa_gpu.jl: cuSOLVER eig + ZGEMM) for the reflection spectrum.
#   julia --project=julia/MetaFD gui/jobs/run_rcwa_gpu.jl job.json result.json
# The backend solves ONE patterned layer (isotropic scalar ε per region) under a vacuum superstrate over a laterally
# uniform stack, reflection only.  It is exact for this structure family when the FF is y-polarised at normal incidence on
# an x-periodic grating: the field is TE (E ∥ y) and only ε_yy of every material enters, so the anisotropic LN is
# represented exactly by ε_yy.  Other cases are rejected with a reason.  Falls back to the identical CPU algorithm
# (RCWA.solve_reflection) when CUDA is not functional, and says so.
# params: M, eig (gpu | host), lambda_min, lambda_max, points
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
job, out = load_job()
using CUDA, KernelAbstractions
include(joinpath(@__DIR__, "..", "..", "src", "rcwa.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "rcwa_gpu.jl"))
using .RCWA, .RCWAGPU
include(joinpath(@__DIR__, "lib", "structure_rcwa.jl"))
using .StructureRCWA

run_job(job, out) do R
    s = job["structure"]
    m = rcwa_model(s; M = 0)
    S = m.S
    S.dim == 1 || error("rcwa_gpu runner: x-periodic (1D) gratings only")
    abs(m.θ) < 1e-12 || error("rcwa_gpu runner: normal incidence only (the TE reduction ε -> ε_yy needs it)")
    string(get(s["source"], "pol", "y")) in ("y", "p") || error("rcwa_gpu runner: y-polarised FF only (TE: only ε_yy enters)")
    m.side === :top || error("rcwa_gpu runner: incidence from the superstrate only")
    abs(S.sup(m.λ)[2] - 1) < 1e-12 || error("rcwa_gpu runner: the backend has a vacuum superstrate")
    pat = findall(L -> !isempty(L.blocks), S.layers)
    length(pat) == 1 || error("rcwa_gpu runner: exactly one patterned layer needed (found $(length(pat)))")
    ip = pat[1]
    any(L -> !isempty(L.blocks), S.layers[1:ip-1]) && error("rcwa_gpu: layers above the patterned one are not supported")
    ip == 1 || error("rcwa_gpu runner: the patterned layer must be the top layer (vacuum superstrate directly above)")
    Mo = param(job, "M", 15)
    o = RCWA.orders_1d(Mo)
    use_gpu = CUDA.functional()
    use_gpu || warn!(R, "CUDA not functional on $(gethostname()): running the identical CPU algorithm RCWA.solve_reflection")
    eigmode = Symbol(param(job, "eig", "gpu"))
    λ0 = m.λ
    a = param(job, "lambda_min", λ0 - 0.01); b = param(job, "lambda_max", λ0 + 0.01); np_ = param(job, "points", 41)
    λs = collect(range(a, b, length = np_))
    PL = S.layers[ip]
    function reflect(λ)
        ω = 2π / λ
        cell = RCWA.MaskCell(S.Lx, 1.0, PL.bg(λ)[2], [RCWA.Rect(bl.x1, bl.x2, 0.0, 1.0, bl.mat(λ)[2]) for bl in PL.blocks], 1)
        st = RCWA.UniformStack(ComplexF64[L.bg(λ)[2] for L in S.layers[ip+1:end]], Float64[L.d for L in S.layers[ip+1:end]], S.sub(λ)[2])
        Lm = RCWA.layer_matrices(cell, o; form = :li)
        inc = RCWA.Incidence(0.0, 0.0)
        b0 = use_gpu ? RCWAGPU.solve_reflection_gpu(RCWAGPU.GPULayer(Lm), o, cell, st, PL.d, ω, inc; eig = eigmode) :
                       RCWA.solve_reflection(Lm, o, cell, st, PL.d, ω, inc)
        up, rs, rp, kz = RCWA.reflected_fields(b0, o, cell, inc, ω)
        # column 1 = s-polarised incidence = E ∥ y at normal incidence
        sum((abs(imag(kz[i])) < 1e-9 * abs(kz[i]) && real(kz[i]) > 0 ? sum(abs2, up[1, i, :]) * real(kz[i]) / ω : 0.0) for i in 1:length(o))
    end
    t1 = time(); R0 = reflect(λ0)
    progress(@sprintf("rcwa_gpu: %s, %d orders, R(λ0) = %.5f (first call incl. compile %.1f s)", use_gpu ? "CUDA $(CUDA.name(CUDA.device()))" : "CPU", length(o), R0, time() - t1))
    t1 = time()
    Rs = Float64[]
    for (k, λ) in enumerate(λs)
        push!(Rs, reflect(λ))
        k % 10 == 0 && progress(@sprintf("  %d / %d", k, length(λs)))
    end
    tsolve = time() - t1
    R["spectra"] = Dict("x" => λs, "xlabel" => "λ (µm)", "series" => Dict("R" => Rs))
    M_ = R["metrics"]; M_["R"] = R0; M_["orders"] = length(o); M_["solve_s_per_point"] = tsolve / length(λs)
    base = (Rs[1] + Rs[end]) / 2; i = argmax(abs.(Rs .- base))
    1 < i < length(λs) && (M_["lambda_res_um"] = λs[i])
    note!(R, "TE reduction: ε_yy of every region (exact for y-pol at normal incidence on x-periodic gratings); reflection only, T/A not computed")
    note!(R, @sprintf("%s, %d orders, %.3f s per wavelength", use_gpu ? "GPU (cuSOLVER Xgeev + ZGEMM)" : "CPU fallback", length(o), tsolve / length(λs)))
end
