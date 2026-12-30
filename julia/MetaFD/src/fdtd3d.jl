# fdtd3d.jl moved to MetaFDCore (julia/MetaFDCore/src/fdtd3d.jl).
# This shim keeps `include("src/fdtd3d.jl")` working: it brings the same names into the including module.
using KernelAbstractions, LinearAlgebra
import MetaFDCore
MetaFDCore.import_names!(@__MODULE__, MetaFDCore.FDTD3D_NAMES)
