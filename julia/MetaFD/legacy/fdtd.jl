################################################################################
# Port of Simulation/fdtd.jl (2017, Julia 0.6) to Julia 1.x.
# Fixes:  `2.*c0` (parse error since 0.7)  -> `2.0*c0`
#         `t-T0` on a range                -> `t .- T0`
#         writedlm needs `using DelimitedFiles`
#         1000 E$n.txt files now go to results/legacy/fdtd/ (only every 50th kept)
# Physics kept as written: 1D Yee FDTD, normalised fields, Courant 0.5,
# soft Gaussian source at cell 60, 2-step-delay Mur-type ABC on both ends,
# and the ad-hoc "polarization" factor 1+0.5|E|^3 multiplying the H update in
# cells 100..200 (note: a Kerr term belongs in the D->E relation, not in H).
################################################################################
include("common.jl")
const OUT = legacy_dir("fdtd")
CFL  = 1;
c0   = 299792458.0;
h    = 0.6582119514;  # NB: this is hbar in eV*fs, not Planck's constant
dz   = 0.001;
dt   = dz/(2.0*c0);
DT_DZ = c0*(dt/dz);
eps0 = 8.854187e-12; println("EPS0 = $eps0");
mu0  = 1.256637e-6;  println("MU0 = $mu0");
print("This should be 1: "); println(eps0*mu0*(c0^2));
lambda = 1.55; wave_energy = 1.5; frequency = (wave_energy / h);
EFIELD_WIDTH = 10; T0 = 30;
polarization(A, B, position, E) = (position >= A && position <= B) ? 1 + 0.5*abs(E^3) : 1.0

function fdtd(M; N = 1000, save_every = 50, nonlinear = true, tag = "")
    t = 1:N
    SOURCE = exp.(-0.5*((t .- T0).^2) / (EFIELD_WIDTH^2))
    writedlm(joinpath(OUT, "M.txt"), SOURCE, " ")
    ZSOURCE = 60
    Z = (0:M-1) .* dz
    writedlm(joinpath(OUT, "Z.txt"), Z, " ")
    MHY = fill(DT_DZ, M); MEX = fill(DT_DZ, M)
    HY = zeros(M); EX = zeros(M)
    E3 = E2 = E1 = 0.0; H3 = H2 = H1 = 0.0
    snaps = Vector{Vector{Float64}}(); snaps_last = zeros(M)
    for n in 1:N
        for j in 1:M-1
            HY[j] += (nonlinear ? polarization(100, 200, j, EX[j]) : 1.0) * MHY[j] * (EX[j+1] - EX[j])
        end
        HY[M] += MHY[M] * (E3 - EX[M])
        EX[ZSOURCE] += SOURCE[n]
        H3 = H2; H2 = H1; H1 = HY[1]
        EX[1] += MEX[1] * (HY[1] - H3)
        for j in 2:M
            EX[j] += MEX[j] * (HY[j] - HY[j-1])
        end
        E3 = E2; E2 = E1; E1 = EX[M]
        if !all(isfinite, EX)
            @printf("  [%s] non-finite field at step %d (max|E| one step earlier = %.3g)\n", tag, n, maximum(abs, snaps_last))
            return EX, snaps
        end
        snaps_last .= EX
        if n % save_every == 0
            writedlm(joinpath(OUT, "E$(tag)$n.txt"), EX, " ")
            push!(snaps, copy(EX))
        end
    end
    return EX, snaps
end
@printf("dt = %g  dz = %g  frequency = %g\n", dt, dz, frequency)
EX, snaps = fdtd(300; tag = "nl")
@printf("as written (nonlinear H factor): final max|E| = %.4e\n", maximum(abs, EX))
EXl, snapsl = fdtd(300; nonlinear = false, tag = "lin")
@printf("linear (factor off):            final max|E| = %.4e, peak during run = %.3f\n",
        maximum(abs, EXl), maximum(maximum.(x -> abs.(x), snapsl)))
writedlm(joinpath(OUT, "snapshots_linear.dat"), hcat(snapsl...), " ")
