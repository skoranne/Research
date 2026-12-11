################################################################################
# Port of Simulation/kozul.jl: spectrum of the semi-discrete matrix
#   A = tridiag(1, r(h,v), 1),  r(h,v) = -2 - h^2 X1(v)   (paper eq. rhv2)
# Fixes: diagm(v,k) -> diagm(k=>v); eig -> eigvals (LinearAlgebra);
#        results written to results/legacy/kozul/spectrum.dat (h v r spread).
################################################################################
include("common.jl")
const OUT = legacy_dir("kozul")
function RESULTANT_ENTRY(h,vc_ratio)
    alpha_a = 0.15; omega_a = 3.65; alpha_b = 1-alpha_a; omega_b = 4.65; chi_d = 5.5; eps_infty = 2.25
    X1_OMEGA = -(vc_ratio*vc_ratio)*eps_infty + (alpha_a*chi_d)/(1-(vc_ratio/omega_a)^2) +
               (alpha_b*chi_d)/(1-(vc_ratio/omega_b)^2)
    return -2-h^2*X1_OMEGA
end
function main()
    L = 1; rows = Vector{NTuple{5,Float64}}()
    for h in 0.01:0.005:0.1, v in 0.1:0.005:1
        r = RESULTANT_ENTRY(h,v); M = Int(round(L/h)+1)
        A = SymTridiagonal(fill(r, M), ones(M-1))
        ev = eigvals(A)
        push!(rows, (h, v, r, maximum(abs, ev) - minimum(abs, ev), minimum(abs, ev)))
    end
    writedlm(joinpath(OUT, "spectrum.dat"), rows)
    println("wrote ", length(rows), " rows; example: ", rows[1])
end
main()
