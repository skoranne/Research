# configs.jl -- problem sizes shared by bench_ka.jl and bench_nesl.jl (total cells <= 2^20: the shared
# machine leaves only a few GB above the 25 GB MemAvailable floor, and GB10 GPU memory is unified).
const LIN_CONFIGS = vcat([(L, 256) for L in (16, 64, 256, 1024, 4096)],          # size sweep, n = 256
                         [(1, 2^20), (16, 2^16), (256, 4096), (65536, 16)])      # shape sweep, 2^20 cells
const CN_SIZES = [2^14, 2^16, 2^18, 2^20]
const NL_CONFIGS = vcat([(C, 256) for C in (4, 16, 64, 256, 1024, 4096)], [(1, 2^16), (64, 4096)])
const TARGET = Dict(:ka => 2^27, :cpp_gpu => 2^23, :cpp_cpu => 2^20, :cpp_cpu_nodag => 2^20, :cpp_gpu_nodag => 2^23, :cpp_gpu_t0 => 2^23, :jl_gpu => 2^22, :jl_cpu => 2^20)
reps(cells, rt; lo = 2, hi = 2000) = clamp(div(TARGET[rt], cells), lo, hi)
lin_reps(L, n, rt) = reps(L * n, rt)
cn_reps(M, rt) = reps(M, rt)
nl_reps(C, N, rt) = reps(C * N, rt; hi = 500) ÷ (rt === :ka ? 1 : 2) |> x -> max(x, 2)
