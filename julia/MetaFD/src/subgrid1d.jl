# subgrid1d.jl moved to MetaFDCore (julia/MetaFDCore/src/subgrid1d.jl). This shim keeps
# `include("src/subgrid1d.jl"); using .SubGrid1D` working.
import MetaFDCore
isdefined(@__MODULE__, :SubGrid1D) || Core.eval(@__MODULE__, :(const SubGrid1D = MetaFDCore.SubGrid1D))
