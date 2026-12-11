################################################################################
# Port of Simulation/wave_eqn.jl (leapfrog, CFL=1, Dirichlet ends).
# Fixes: `using DelimitedFiles`; Int(L/h) -> Int(round(L/h)); outputs to results/.
################################################################################
include("common.jl")
const OUT = legacy_dir("wave_eqn")
function wave_equation(L,h,v,T)
    CFL=1; dt = h/(CFL*v); M=Int(round(L/h))+1; S2=((v*dt)/h)^2
    E = zeros(M); EP = zeros(M); EPP = zeros(M)
    steps = Int(round(T/dt)); println("L=$L h=$h v=$v dt=$dt steps=$steps")
    EPP[1] = h; EP[2] = h
    writedlm(joinpath(OUT, "ep.dat"), EP)
    for i in 2:steps-1
        for j in 3:M-1
            E[j] = 2*EP[j] - EPP[j] + S2*(EP[j-1] - 2*EP[j] + EP[j+1])
        end
        E[1] = 0; E[M] = 0
        EPP .= EP; EP .= E
    end
    writedlm(joinpath(OUT, "e.dat"), E)
    writedlm(joinpath(OUT, "h.dat"), [1/v*(dt/h)*(E[j]-E[j+1]) for j in 1:M-1])
    @printf("pulse peak %.4g at x = %.3f (expected near v*T = %.3f)\n", maximum(E), (argmax(E)-1)*h, v*T)
    return E
end
wave_equation(10, 0.01, 2, 2)
