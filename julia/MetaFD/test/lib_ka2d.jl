# All KernelAbstractions-CPU workloads of t_fdtd2d.jl, t_unitcell.jl and t_metalens.jl, computed in ONE single-threaded
# child process (one compile of the 2D kernels instead of three; see lib_ka.jl). Results are cached per test process.
include(joinpath(@__DIR__, "lib_fdtd2d.jl"))
include(joinpath(@__DIR__, "lib_unitcell.jl"))
ka2d_all(full::Bool) = Dict("fd2" => fd2_all(full), "uc" => uc_all(full), "ml" => ml_all(full))
