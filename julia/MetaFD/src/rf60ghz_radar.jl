# rf60ghz_radar.jl moved to MetaFDCore (julia/MetaFDCore/src/rf60ghz_radar.jl). This shim keeps
# `include("src/rf60ghz_radar.jl"); using .RF60GHzRadar` working.
import MetaFDCore
isdefined(@__MODULE__, :RF60GHzRadar) || Core.eval(@__MODULE__, :(const RF60GHzRadar = MetaFDCore.RF60GHzRadar))
