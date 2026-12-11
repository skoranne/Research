# Shared helpers for the Julia-1.x ports of the 2017/18 scripts in ../../../Simulation.
using DelimitedFiles, LinearAlgebra, Printf
const LEGACY_OUT = get(ENV, "LEGACY_OUT", joinpath(@__DIR__, "..", "results", "legacy"))
legacy_dir(name) = (d = joinpath(LEGACY_OUT, name); mkpath(d); d)
