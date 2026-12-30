# fdtd_vv.jl moved to MetaFDCore (julia/MetaFDCore/src/fdtd_vv.jl). This shim keeps
# `include("src/fdtd_vv.jl"); using .FDTDVV` working.
import MetaFDCore
isdefined(@__MODULE__, :FDTDVV) || Core.eval(@__MODULE__, :(const FDTDVV = MetaFDCore.FDTDVV))
