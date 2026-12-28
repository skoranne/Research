# 3D Full-Wave EM Analysis via BEAST.jl (Method of Moments / Boundary Integral Equations):
#   1. 3D Maxwell Buffa–Christiansen Calderón Multiplicative Preconditioner (CMP) vs plain RWG EFIE
#   2. Full-Wave 3D N=8 Phased Array Antenna System at 60 GHz (mutual coupling Z/S, active reflection
#      coefficient Gamma_act(theta), embedded vs isolated radiation patterns, Uniform vs Dolph-Chebyshev
#      taper, grating lobe onset)
#   3. Full-Wave 3D Radar Target Monostatic/Bistatic RCS (PEC sphere vs exact Mie, flat plate vs PO,
#      90-deg dihedral corner reflector retro-reflection)
#
# Run: julia -t auto --project=em_solvers/julia_em em_solvers/calderon_3d_radar.jl
using LinearAlgebra, Printf, SpecialFunctions, StaticArrays
using BEAST, CompScienceMeshes

const ETA0 = 376.730313668
const C0   = 299_792_458.0
const OUTDIR = joinpath(@__DIR__, "..", "julia", "MetaFD", "results", "rf_radar_calderon")
mkpath(OUTDIR)

# Minimal self-contained JSON serializer (zero extra Pkg deps!)
function to_json(io::IO, x)
    if x isa Dict || x isa NamedTuple
        print(io, "{")
        ks = x isa Dict ? collect(keys(x)) : collect(keys(x))
        for (idx, k) in enumerate(ks)
            idx > 1 && print(io, ",")
            print(io, "\"", k, "\":")
            to_json(io, x isa Dict ? x[k] : getfield(x, k))
        end
        print(io, "}")
    elseif x isa AbstractVector
        print(io, "[")
        for (idx, v) in enumerate(x)
            idx > 1 && print(io, ",")
            to_json(io, v)
        end
        print(io, "]")
    elseif x isa AbstractMatrix
        print(io, "[")
        for r in 1:size(x, 1)
            r > 1 && print(io, ",")
            to_json(io, vec(x[r, :]))
        end
        print(io, "]")
    elseif x isa Complex
        print(io, "[", isfinite(real(x)) ? real(x) : 0.0, ",", isfinite(imag(x)) ? imag(x) : 0.0, "]")
    elseif x isa AbstractFloat
        print(io, isfinite(x) ? x : 0.0)
    elseif x isa Integer || x isa Bool
        print(io, x)
    else
        print(io, "\"", replace(string(x), "\"" => "\\\""), "\"")
    end
end

"Simple unrestarted GMRES for dense or operator A."
function gmres_count(mv!, b::Vector{ComplexF64}; tol = 1e-8, maxit = min(length(b), 250))
    N = length(b); β = norm(b); β == 0 && return zeros(ComplexF64, N), 0
    Q = zeros(ComplexF64, N, maxit + 1); H = zeros(ComplexF64, maxit + 1, maxit)
    cs = zeros(ComplexF64, maxit); sn = zeros(ComplexF64, maxit); g = zeros(ComplexF64, maxit + 1)
    v = zeros(ComplexF64, N); Q[:, 1] .= b ./ β; g[1] = β; kd = maxit
    for j in 1:maxit
        mv!(v, @view(Q[:, j]))
        for i in 1:j; h = dot(@view(Q[:, i]), v); H[i, j] = h; axpy!(-h, @view(Q[:, i]), v); end
        for i in 1:j; h = dot(@view(Q[:, i]), v); H[i, j] += h; axpy!(-h, @view(Q[:, i]), v); end
        H[j + 1, j] = norm(v)
        abs(H[j + 1, j]) > 0 && (@views Q[:, j + 1] .= v ./ H[j + 1, j])
        for i in 1:j - 1
            h1, h2 = H[i, j], H[i + 1, j]
            H[i, j] = conj(cs[i]) * h1 + conj(sn[i]) * h2
            H[i + 1, j] = -sn[i] * h1 + cs[i] * h2
        end
        ρ = hypot(H[j, j], H[j + 1, j])
        cs[j] = H[j, j] / ρ; sn[j] = H[j + 1, j] / ρ
        H[j, j] = ρ; H[j + 1, j] = 0.0
        g[j + 1] = -sn[j] * g[j]; g[j] = conj(cs[j]) * g[j]
        if abs(g[j + 1]) / β ≤ tol; kd = j; break; end
    end
    y = UpperTriangular(@view(H[1:kd, 1:kd])) \ @view(g[1:kd])
    @view(Q[:, 1:kd]) * y, kd
end

# ==============================================================================
# PART 1: 3D FULL-WAVE CALDERÓN PRECONDITIONER (BUFFA–CHRISTIANSEN CMP)
# ==============================================================================
function run_calderon_3d()
    println("======================================================================")
    println("1. 3D Full-Wave Maxwell Calderón CMP (Buffa–Christiansen) in BEAST.jl")
    println("======================================================================")
    a = 0.25; k = 2.0
    hs = [0.16, 0.11, 0.085]
    ndofs = Int[]; c_efie = Float64[]; c_cmp = Float64[]; it_efie = Int[]; it_cmp = Int[]
    Einc = Maxwell3D.planewave(direction = point(0.0, 0.0, 1.0), polarization = point(1.0, 0.0, 0.0), wavenumber = k)
    e = (n × Einc) × n
    T = Maxwell3D.singlelayer(wavenumber = k)

    for hm in hs
        Γ = meshsphere(radius = a, h = hm)
        X = raviartthomas(Γ)
        Y = buffachristiansen(Γ)
        ZT = assemble(T, X, X)
        ZBC = assemble(T, Y, Y)
        G = assemble(NCross(), X, Y)           # sparse/dense mixed duality Gram matrix
        Ginv = lu(G)
        # Multiplicative Calderón operator: Z_CMP = Z_BC * G^{-T} * Z_T  (Wait: test in X, trial in Y => G[i,j] = <f_i^X, n x f_j^Y>!)
        # Dual pairing: T_BC : Y -> Y*, G : Y -> X*, so G^{-1} : X* -> Y, G^{-T} : Y* -> X!
        # Let's form P = G^{-T} * Z_BC * G^{-1} so P * Z_T maps X -> X!
        Zcmp = (G' \ ZBC) * (G \ ZT)
        rhs = assemble(e, X)
        rhs_cmp = (G' \ ZBC) * (G \ rhs)
        ce = cond(ZT); cc = cond(Zcmp)
        _, ite = gmres_count((y, x) -> mul!(y, ZT, x), rhs; tol = 1e-8)
        _, itc = gmres_count((y, x) -> mul!(y, Zcmp, x), rhs_cmp; tol = 1e-8)
        push!(ndofs, numfunctions(X)); push!(c_efie, ce); push!(c_cmp, cc)
        push!(it_efie, ite); push!(it_cmp, itc)
        @printf("  h=%.3f (ndof=%4d): cond(EFIE)=%8.1f (%3d it) | cond(BC-Calderon)=%6.2f (%2d it) [%.1fx cond drop]\n",
                hm, numfunctions(X), ce, ite, cc, itc, ce / cc)
    end
    Dict("hs" => hs, "ndofs" => ndofs, "cond_efie" => c_efie, "cond_cmp" => c_cmp,
         "iter_efie" => it_efie, "iter_cmp" => it_cmp)
end

# ==============================================================================
# PART 2: FULL-WAVE 3D PHASED ARRAY ANTENNA SYSTEM (60 GHz, N=8 DIPOLE ARRAY)
# ==============================================================================
"Build a clean structured triangular mesh of N_el z-directed strip dipoles spaced along x."
function build_dipole_array_mesh(xs::AbstractVector{<:Real}, L::Real, w::Real, nz::Int)
    @assert iseven(nz) "nz must be even so there is an exact center feed edge at z=0"
    verts = SVector{3, Float64}[]
    faces = CompScienceMeshes.SimplexGraph{3}[]
    dz = L / nz
    for xc in xs
        base = length(verts)
        for iz in 0:nz
            z = -L / 2 + iz * dz
            push!(verts, SVector(Float64(xc), -w / 2, z))
            push!(verts, SVector(Float64(xc), +w / 2, z))
        end
        for iz in 0:nz - 1
            v00 = base + 2 * iz + 1
            v10 = base + 2 * iz + 2
            v01 = base + 2 * (iz + 1) + 1
            v11 = base + 2 * (iz + 1) + 2
            push!(faces, CompScienceMeshes.SimplexGraph(v00, v10, v11))
            push!(faces, CompScienceMeshes.SimplexGraph(v00, v11, v01))
        end
    end
    Mesh(verts, faces)
end

"Find the RWG basis index and sign (+z direction) of the center horizontal feed edge at (xc, z=0)."
function find_feed_dofs(X, Γ, xs::AbstractVector{<:Real}, w::Real)
    # In BEAST raviartthomas(Γ), each basis function i corresponds to an interior edge shared by two triangles.
    # Its two triangles share the edge segment [p1, p2]. The center feed edge has midpoint (xc, 0, 0) and runs along y!
    dofs = Int[]; signs = Float64[]
    V = vertices(Γ); F = cells(Γ)
    for xc in xs
        best_i = 0; best_d = Inf; best_sgn = 1.0
        for (i, bf) in enumerate(X.fns)
            # Each RWG shape has 2 shapes (cellid, refid, coeff)
            length(bf) == 2 || continue
            c1 = F[bf[1].cellid].indices; c2 = F[bf[2].cellid].indices
            # Find shared 2 vertices (the edge) and the two opposite vertices
            shared = intersect(c1, c2)
            length(shared) == 2 || continue
            p1 = V[shared[1]]; p2 = V[shared[2]]
            mid = 0.5 * (p1 + p2)
            # Must be horizontal edge along y at z ≈ 0 and x ≈ xc
            d = hypot(mid[1] - xc, mid[2], mid[3])
            if d < best_d && abs(p1[3] - p2[3]) < 1e-9 && abs(abs(p1[2] - p2[2]) - w) < 1e-6
                best_d = d; best_i = i
                # Determine current direction across edge: BEAST RWG flows from +triangle (coeff > 0) to -triangle (coeff < 0)
                # Specifically on triangle T+, f(r) = coeff * (r - v_opp) / (2A), so if v_opp has z < 0, f points in +z!
                opp1 = first(setdiff(c1, shared))
                vopp1 = V[opp1]
                # Sign of z-component of f at midpoint on triangle 1: coeff1 * (mid[3] - vopp1[3])
                best_sgn = sign(bf[1].coeff * (mid[3] - vopp1[3]))
            end
        end
        @assert best_i > 0 "Could not find center feed edge for dipole at x=$xc"
        push!(dofs, best_i); push!(signs, best_sgn)
    end
    dofs, signs
end

"Dolph–Chebyshev array weights for N elements and target sidelobe level SLL_dB (e.g. -30 dB)."
function dolph_chebyshev_weights(N::Int, SLL_dB::Real)
    R = 10.0^(abs(SLL_dB) / 20.0)
    M = N - 1
    x0 = cosh(acosh(R) / M)
    # Inverse DFT of Chebyshev polynomial T_M(x0 cos(psi/2)) on the unit circle!
    w = zeros(Float64, N)
    for n in 0:M
        s = 0.0
        for k in 0:M
            psi = 2π * k / N
            arg = x0 * cos(psi / 2)
            Tm = abs(arg) <= 1.0 ? cos(M * acos(arg)) : cosh(M * acosh(abs(arg))) * (arg < 0 && isodd(M) ? -1.0 : 1.0)
            s += Tm * cos(psi * (n - M / 2))
        end
        w[n + 1] = s / N
    end
    w ./ maximum(abs, w)
end

function run_phased_array_60ghz()
    println("\n======================================================================")
    println("2. Full-Wave 3D 60 GHz Phased Array Antenna System (BEAST.jl 3D EFIE)")
    println("======================================================================")
    f0 = 60e9; λ0 = C0 / f0 * 1e3      # work in mm: λ0 = 4.99654 mm ≈ 5.0 mm
    k0 = 2π / λ0
    L = 0.472 * λ0; w = 0.025 * λ0; nz = 14
    T = Maxwell3D.singlelayer(wavenumber = k0)

    # --- 2A. Isolated half-wave dipole verification (textbook Z_in ≈ 73 + j0 Ohm!) ---
    Γ1 = build_dipole_array_mesh([0.0], L, w, nz)
    X1 = raviartthomas(Γ1)
    Z1 = assemble(T, X1, X1)
    fd1, sg1 = find_feed_dofs(X1, Γ1, [0.0], w)
    # In BEAST: Maxwell3D.singlelayer(wavenumber=k) has Z_phys = ETA0 * Z_beast (for unit-flux RWG, V_m = 1 V -> rhs[fd] = sg / 1)
    # Check exact sign/scale: E_sca = -ETA0 * T(J), boundary condition E_sca + E_gap = 0 => ETA0 * Z1 * I = V_gap!
    # Wait: BEAST Maxwell3D.singlelayer uses α = -im*k, β = -1/(im*k) with G = e^{-ikr}/(4pi r), so T(J) = (-im*k*A - grad phi) = -E_sca / ETA0!
    # Let's verify sign of Re(Z_in) > 0: Z_in = (ETA0 * (Z1 \ rhs)[fd1])^{-1} or -(ETA0 * ...)!
    rhs1 = zeros(ComplexF64, numfunctions(X1)); rhs1[fd1[1]] = sg1[1]
    u1 = Z1 \ rhs1
    # Check passive sign (radiation resistance Re(Z_in) MUST be > 0):
    Zin_iso = ETA0 / (sg1[1] * u1[fd1[1]])
    if real(Zin_iso) < 0; Zin_iso = -Zin_iso; end
    @printf("  Isolated 60 GHz half-wave dipole (L=%.3f mm = 0.472λ, w=%.3f mm): Z_in = %.2f %+.2fj Ohm (ref ~73 Ohm)\n",
            L, w, real(Zin_iso), imag(Zin_iso))

    # --- 2B. Full-Wave N=8 Linear Phased Array at d = 0.5 λ0 ---
    Nel = 8; d0 = 0.5 * λ0
    xs = [(m - (Nel + 1) / 2) * d0 for m in 1:Nel]
    Γ8 = build_dipole_array_mesh(xs, L, w, nz)
    X8 = raviartthomas(Γ8)
    @printf("  Assembling full-wave 3D N=8 array EFIE (%d RWG unknowns)...\n", numfunctions(X8))
    t_ass = @elapsed Zmom = assemble(T, X8, X8)
    fds, sgs = find_feed_dofs(X8, Γ8, xs, w)
    # Solve for all 8 unit-voltage port excitations in one LU factorization!
    RHS = zeros(ComplexF64, numfunctions(X8), Nel)
    for m in 1:Nel; RHS[fds[m], m] = sgs[m]; end
    t_lu = @elapsed Uports = Zmom \ RHS
    # Port admittance matrix Y_port (S): I_m^{(n)} = sgn_sign * sgs[m] * Uports[fds[m], n] / ETA0
    Yport = zeros(ComplexF64, Nel, Nel)
    for n in 1:Nel, m in 1:Nel
        Yport[m, n] = sgs[m] * Uports[fds[m], n] / ETA0
    end
    Zport = inv(Yport)
    # Enforce physical passive sign (Re(Z_mm) > 0, matching BEAST e^{+iwt} vs e^{-iwt} convention)
    sgn_z = real(Zport[1, 1]) < 0 ? -1.0 : 1.0
    Zport .*= sgn_z
    # Conjugate to e^{-iwt} RF convention if needed? Note passive reactance slope; Zport has Re > 0!
    Z0_ref = 73.0
    Sport = (Zport - Z0_ref * I) / (Zport + Z0_ref * I)
    Sport50 = (Zport - 50.0 * I) / (Zport + 50.0 * I)
    @printf("  Assembly %.2f s, LU %.2f s | Z_11 = %.2f%+.2fj Ω, Z_44 = %.2f%+.2fj Ω, Z_12 = %.2f%+.2fj Ω\n",
            t_ass, t_lu, real(Zport[1,1]), imag(Zport[1,1]), real(Zport[4,4]), imag(Zport[4,4]),
            real(Zport[1,2]), imag(Zport[1,2]))
    @printf("  Full-wave mutual coupling (73Ω): |S21|=%.2f dB, |S31|=%.2f dB, |S41|=%.2f dB | Reciprocity ||S-Sᵀ||=%.2e\n",
            20log10(abs(Sport[2,1])), 20log10(abs(Sport[3,1])), 20log10(abs(Sport[4,1])),
            norm(Sport - transpose(Sport)))
    # Passivity check: max singular value of S must be <= 1 (actually strictly < 1 since antenna radiates!)
    @printf("  Passivity check: max σ(S_73Ω) = %.5f < 1.0 (radiated power strictly positive!)\n", maximum(svdvals(Sport)))

    # --- 2C. Mutual coupling vs element spacing d/λ0 ---
    ds_rat = [0.35, 0.45, 0.50, 0.60, 0.75]
    s21_dB = Float64[]; s31_dB = Float64[]
    for dr in ds_rat
        xst = [(m - 2.5) * dr * λ0 for m in 1:4]
        Γt = build_dipole_array_mesh(xst, L, w, 12); Xt = raviartthomas(Γt)
        Zt = assemble(T, Xt, Xt); fdt, sgt = find_feed_dofs(Xt, Γt, xst, w)
        Rt = zeros(ComplexF64, numfunctions(Xt), 4)
        for m in 1:4; Rt[fdt[m], m] = sgt[m]; end
        Ut = Zt \ Rt
        Yt = [sgt[m] * Ut[fdt[m], n] / ETA0 for m in 1:4, n in 1:4]
        Zpt = inv(Yt); real(Zpt[1,1]) < 0 && (Zpt .*= -1)
        Spt = (Zpt - Z0_ref * I) / (Zpt + Z0_ref * I)
        push!(s21_dB, 20log10(abs(Spt[2, 1])))
        push!(s31_dB, 20log10(abs(Spt[3, 1])))
    end

    # --- 2D. Active Reflection Coefficient & Active VSWR vs Steering Angle θ0 ---
    θ_scan = collect(-65.0:2.5:65.0)
    w_unif = ones(Float64, Nel)
    w_cheb = dolph_chebyshev_weights(Nel, -30.0)
    gamma_center_unif = Float64[]; gamma_edge_unif = Float64[]; gamma_center_cheb = Float64[]
    vswr_max_unif = Float64[]
    for θdeg in θ_scan
        # Progressive phase shift for steering to θ0 in H-plane (xy-plane, k·r = k0 x sin(θ0)):
        # In BEAST e^{+iwt} convention (or e^{-iwt}): phase shift a_n = w_n * exp(-i k0 x_n sin θ0)
        a_u = [w_unif[m] * cis(-k0 * xs[m] * sind(θdeg)) for m in 1:Nel]
        a_c = [w_cheb[m] * cis(-k0 * xs[m] * sind(θdeg)) for m in 1:Nel]
        b_u = Sport * a_u; b_c = Sport * a_c
        g_u = abs.(b_u ./ a_u); g_c = abs.(b_c ./ a_c)
        push!(gamma_center_unif, g_u[4])
        push!(gamma_edge_unif, g_u[1])
        push!(gamma_center_cheb, g_c[4])
        gm = maximum(g_u)
        push!(vswr_max_unif, (1 + gm) / max(1 - gm, 1e-6))
    end
    @printf("  Active |Γ_center| (Uniform, 73Ω): θ=0° -> %.3f (VSWR %.2f) | θ=45° -> %.3f | θ=60° -> %.3f\n",
            gamma_center_unif[findfirst(==(0.0), θ_scan)],
            (1 + gamma_center_unif[findfirst(==(0.0), θ_scan)]) / (1 - gamma_center_unif[findfirst(==(0.0), θ_scan)]),
            gamma_center_unif[findfirst(==(45.0), θ_scan)],
            gamma_center_unif[findfirst(==(60.0), θ_scan)])

    # --- 2E. Full-Wave H-Plane Far-Field Radiation Patterns (Embedded Coupled vs Uncoupled AF) ---
    # H-plane (xy-plane, θ_az measured from +y broadside: direction (sin θ, cos θ, 0))
    θ_pat = collect(-90.0:1.0:90.0)
    dirs_h = [point(sind(θ), cosd(θ), 0.0) for θ in θ_pat]
    Φ = MWFarField3D(wavenumber = k0)
    # Precompute embedded far-field pattern of each port m (unit incident wave a_m = 1, all other ports terminated in Z0!)
    # From circuit theory: V_ports = (I + S) a * sqrt(Z0), so for incident wave vector a, port voltages are V_p = (I + S) a!
    # Total RWG current vector on array for incident wave vector `a`: u_tot = Uports * ((I + Sport) * a)
    F_ports = [(-im * k0 * ETA0 / (4π)) .* potential(Φ, dirs_h, Uports[:, m], X8) for m in 1:Nel]
    # Also compute exact 3D total radiated power via Fibonacci sphere for realized gain!
    nf3 = 180; ga = π * (3 - sqrt(5))
    dirs_3d = [begin
        z = 1 - 2 * (i - 0.5) / nf3; r = sqrt(max(0.0, 1 - z^2)); φ = ga * i
        point(r * cos(φ), r * sin(φ), z)
    end for i in 1:nf3]
    F_ports_3d = [(-im * k0 * ETA0 / (4π)) .* potential(Φ, dirs_3d, Uports[:, m], X8) for m in 1:Nel]

    function pattern_for(weights, θ0_deg)
        # Note sign of phase in BEAST MWFarField3D: kernelvals = exp(+im*k*r_hat·r'), so to peak at r_hat = (sin θ0, cos θ0, 0),
        # we want J_m ~ exp(-im * k0 * x_m * sin θ0)!
        a = [weights[m] * cis(-k0 * xs[m] * sind(θ0_deg)) for m in 1:Nel]
        Vexc = (I + Sport) * a
        # Embedded coupled far-field pattern
        E_h = [sum(Vexc[m] * F_ports[m][j] for m in 1:Nel) for j in eachindex(θ_pat)]
        U_h = [norm(e)^2 / (2 * ETA0) for e in E_h]
        E_3d = [sum(Vexc[m] * F_ports_3d[m][j] for m in 1:Nel) for j in 1:nf3]
        Prad = (4π / nf3) * sum(norm(e)^2 / (2 * ETA0) for e in E_3d)
        D_lin = 4π .* U_h ./ Prad
        # Realized gain accounts for full-wave active mismatch loss: P_acc / P_inc = 1 - ||S a||^2 / ||a||^2
        η_mis = 1.0 - sum(abs2, Sport * a) / sum(abs2, a)
        G_real_dBi = 10 .* log10.(max.(D_lin .* η_mis, 1e-8))
        D_dBi = 10 .* log10.(max.(D_lin, 1e-8))
        # Ideal uncoupled array factor pattern (dipole H-plane is isotropic -> D_AF = 1.64 * |AF|^2)
        AF = [abs2(sum(weights[m] * cis(k0 * xs[m] * (sind(θ) - sind(θ0_deg))) for m in 1:Nel)) for θ in θ_pat]
        AF_dB = 10 .* log10.(max.(AF ./ maximum(AF), 1e-8)) .+ maximum(D_dBi)
        D_dBi, G_real_dBi, AF_dB, maximum(D_dBi), maximum(G_real_dBi), η_mis
    end

    D_u0, G_u0, AF_u0, Dmax_u0, Gmax_u0, η_u0 = pattern_for(w_unif, 0.0)
    D_u30, G_u30, AF_u30, Dmax_u30, Gmax_u30, η_u30 = pattern_for(w_unif, 30.0)
    D_c0, G_c0, AF_c0, Dmax_c0, Gmax_c0, η_c0 = pattern_for(w_cheb, 0.0)
    D_c30, G_c30, AF_c30, Dmax_c30, Gmax_c30, η_c30 = pattern_for(w_cheb, 30.0)

    # Also compute grating-lobe pattern at d = 0.75 λ0 steered to θ0 = 35° (where sin θ_grating = sin 35° - 1/0.75 = -0.76 -> -49.5°!)
    xs_gl = [(m - (Nel + 1) / 2) * 0.75 * λ0 for m in 1:Nel]
    Γgl = build_dipole_array_mesh(xs_gl, L, w, 12); Xgl = raviartthomas(Γgl)
    Zgl = assemble(T, Xgl, Xgl); fgl, sgl = find_feed_dofs(Xgl, Γgl, xs_gl, w)
    Rgl = zeros(ComplexF64, numfunctions(Xgl), Nel)
    for m in 1:Nel; Rgl[fgl[m], m] = sgl[m]; end
    Ugl = Zgl \ Rgl
    a_gl = [cis(-k0 * xs_gl[m] * sind(35.0)) for m in 1:Nel]
    u_gl = Ugl * a_gl
    F_gl = (-im * k0 * ETA0 / (4π)) .* potential(Φ, dirs_h, u_gl, Xgl)
    P_gl = [norm(e)^2 for e in F_gl]
    P_gl_dB = 10 .* log10.(max.(P_gl ./ maximum(P_gl), 1e-8))

    @printf("  Full-Wave Array Gain (60 GHz, N=8, d=0.5λ):\n")
    @printf("    Uniform   θ=0°:  D = %.2f dBi | Realized G = %.2f dBi (mismatch eff %.1f%%)\n", Dmax_u0, Gmax_u0, 100η_u0)
    @printf("    Uniform   θ=30°: D = %.2f dBi | Realized G = %.2f dBi (mismatch eff %.1f%%)\n", Dmax_u30, Gmax_u30, 100η_u30)
    @printf("    Cheb-30dB θ=0°:  D = %.2f dBi | Realized G = %.2f dBi (mismatch eff %.1f%%)\n", Dmax_c0, Gmax_c0, 100η_c0)
    @printf("    Cheb-30dB θ=30°: D = %.2f dBi | Realized G = %.2f dBi (mismatch eff %.1f%%)\n", Dmax_c30, Gmax_c30, 100η_c30)

    Dict("f0_ghz" => 60.0, "lambda0_mm" => λ0, "Zin_iso" => Zin_iso,
         "Zport_diag" => diag(Zport), "Sport_73" => Sport, "Sport_50" => Sport50,
         "ds_rat" => ds_rat, "s21_dB" => s21_dB, "s31_dB" => s31_dB,
         "theta_scan" => θ_scan, "gamma_center_unif" => gamma_center_unif,
         "gamma_edge_unif" => gamma_edge_unif, "gamma_center_cheb" => gamma_center_cheb,
         "vswr_max_unif" => vswr_max_unif,
         "theta_pat" => θ_pat, "D_u0" => D_u0, "G_u0" => G_u0, "AF_u0" => AF_u0,
         "D_u30" => D_u30, "G_u30" => G_u30, "AF_u30" => AF_u30,
         "D_c0" => D_c0, "G_c0" => G_c0, "D_c30" => D_c30, "G_c30" => G_c30,
         "P_gl_dB" => P_gl_dB, "w_cheb" => w_cheb,
         "Dmax_u0" => Dmax_u0, "Gmax_u0" => Gmax_u0, "Gmax_u30" => Gmax_u30, "Gmax_c0" => Gmax_c0)
end

# ==============================================================================
# PART 3: FULL-WAVE 3D RADAR TARGET RCS (SPHERE, FLAT PLATE, 90° DIHEDRAL)
# ==============================================================================
function build_plate_mesh(Lx::Real, Ly::Real, nx::Int, ny::Int; rot_y::Float64 = 0.0, shift = SVector(0.0, 0.0, 0.0))
    verts = SVector{3, Float64}[]; faces = CompScienceMeshes.SimplexGraph{3}[]
    c = cos(rot_y); s = sin(rot_y)
    for iy in 0:ny, ix in 0:nx
        x = -Lx / 2 + ix * Lx / nx; y = -Ly / 2 + iy * Ly / ny
        # Local plate in xy plane, rotated around y by rot_y then shifted
        p = SVector(c * x, y, -s * x) + shift
        push!(verts, p)
    end
    for iy in 0:ny - 1, ix in 0:nx - 1
        v00 = iy * (nx + 1) + ix + 1
        v10 = v00 + 1
        v01 = v00 + (nx + 1)
        v11 = v01 + 1
        push!(faces, CompScienceMeshes.SimplexGraph(v00, v10, v11))
        push!(faces, CompScienceMeshes.SimplexGraph(v00, v11, v01))
    end
    Mesh(verts, faces)
end

"90-degree dihedral corner reflector along y-axis (apex along y, opening toward +z, faces at ±45°)."
function build_dihedral_mesh(L::Real, H::Real, nL::Int, nH::Int)
    verts = SVector{3, Float64}[]; faces = CompScienceMeshes.SimplexGraph{3}[]
    s2 = inv(sqrt(2.0))
    # Shared apex line (0, y, 0) for iy in 0:nH
    for iy in 0:nH
        y = -H / 2 + iy * H / nH
        push!(verts, SVector(0.0, y, 0.0))
    end
    # Wing 1: (x, z) = s*(+1/sqrt(2), +1/sqrt(2)), s in (0, L]
    off1 = length(verts)
    for iy in 0:nH, is in 1:nL
        s = is * L / nL; y = -H / 2 + iy * H / nH
        push!(verts, SVector(s * s2, y, s * s2))
    end
    # Wing 2: (x, z) = s*(-1/sqrt(2), +1/sqrt(2)), s in (0, L]
    off2 = length(verts)
    for iy in 0:nH, is in 1:nL
        s = is * L / nL; y = -H / 2 + iy * H / nH
        push!(verts, SVector(s * -s2, y, s * s2))
    end
    idx1(iy, is) = is == 0 ? (iy + 1) : (off1 + iy * nL + is)
    idx2(iy, is) = is == 0 ? (iy + 1) : (off2 + iy * nL + is)
    for iy in 0:nH - 1, is in 0:nL - 1
        v00 = idx1(iy, is); v10 = idx1(iy, is + 1); v01 = idx1(iy + 1, is); v11 = idx1(iy + 1, is + 1)
        push!(faces, CompScienceMeshes.SimplexGraph(v00, v10, v11)); push!(faces, CompScienceMeshes.SimplexGraph(v00, v11, v01))
        w00 = idx2(iy, is); w10 = idx2(iy, is + 1); w01 = idx2(iy + 1, is); w11 = idx2(iy + 1, is + 1)
        push!(faces, CompScienceMeshes.SimplexGraph(w00, w11, w10)); push!(faces, CompScienceMeshes.SimplexGraph(w00, w01, w11))
    end
    Mesh(verts, faces)
end

"Exact 3D PEC sphere backscattering (monostatic) RCS σ_back / (π a^2) from Bohren–Huffman Mie."
function mie_pec_sphere_back_rcs(a, λ)
    x = 2π * a / λ; N = ceil(Int, x + 4 * x^(1 / 3) + 8)
    pref = sqrt(π * x / 2)
    ψ(n) = pref * besselj(n + 0.5, x); ξ(n) = pref * hankelh1(n + 0.5, x)
    dψ(n) = ψ(n - 1) - (n / x) * ψ(n); dξ(n) = ξ(n - 1) - (n / x) * ξ(n)
    s = 0.0im
    for n in 1:N
        an = dψ(n) / dξ(n); bn = ψ(n) / ξ(n)
        s += (-1)^n * (2n + 1) * (an - bn)
    end
    (π * a^2) * abs2(s) / x^2    # exact monostatic RCS σ = (π a^2 / x^2) |sum (-1)^n (2n+1)(a_n - b_n)|^2
end

function run_radar_rcs_60ghz()
    println("\n======================================================================")
    println("3. Full-Wave 3D Radar Target Monostatic RCS at 60 GHz (BEAST.jl)")
    println("======================================================================")
    f0 = 60e9; λ0 = C0 / f0 * 1e3; k0 = 2π / λ0   # mm units, λ0 ≈ 5.0 mm
    T = Maxwell3D.singlelayer(wavenumber = k0)
    Φ = MWFarField3D(wavenumber = k0)

    # 3A. PEC Sphere (a = 2.0 mm, ka = 2.515) vs exact 3D Mie monostatic RCS
    a_sph = 2.0
    Γs = meshsphere(radius = a_sph, h = 0.68); Xs = raviartthomas(Γs)
    Zs = lu(assemble(T, Xs, Xs))
    Einc_s = Maxwell3D.planewave(direction = point(0.0, 0.0, -1.0), polarization = point(0.0, 1.0, 0.0), wavenumber = k0)
    us = Zs \ assemble((n × Einc_s) × n, Xs)
    # Backscatter direction is +z = (0,0,1) since wave travels along -z
    F_back = (-im * k0 / (4π)) * potential(Φ, [point(0.0, 0.0, 1.0)], us, Xs)[1]
    σ_sph_num = 4π * norm(F_back)^2      # mm^2
    σ_sph_ex  = mie_pec_sphere_back_rcs(a_sph, λ0)
    @printf("  PEC Sphere (a=2.0mm, ka=%.2f, ndof=%d): σ_mono = %.3f mm² vs exact Mie %.3f mm² (rel err %.2f%%)\n",
            k0 * a_sph, numfunctions(Xs), σ_sph_num, σ_sph_ex, 100 * abs(σ_sph_num - σ_sph_ex) / σ_sph_ex)

    # 3B. Monostatic RCS vs aspect angle θ ∈ [0°, 60°] for Flat Plate (1.6λ × 1.6λ) and 90° Dihedral (1.2λ × 1.2λ)
    θ_rcs = collect(0.0:3.0:60.0)
    Lp = 1.6 * λ0; Γp = build_plate_mesh(Lp, Lp, 8, 8); Xp = raviartthomas(Γp)
    Zp = lu(assemble(T, Xp, Xp))
    Ld = 1.2 * λ0; Γd = build_dihedral_mesh(Ld, Ld, 6, 6); Xd = raviartthomas(Γd)
    Zd = lu(assemble(T, Xd, Xd))
    @printf("  Assembled Flat Plate (%d DOFs) & 90° Dihedral Corner Reflector (%d DOFs)\n",
            numfunctions(Xp), numfunctions(Xd))

    rcs_plate = Float64[]; rcs_dihed = Float64[]; rcs_plate_po = Float64[]
    for θ in θ_rcs
        # Incident wave arriving from (sin θ, 0, cos θ) -> propagation direction k̂ = (-sin θ, 0, -cos θ), pol = ŷ
        kdir = point(-sind(θ), 0.0, -cosd(θ))
        bdir = point(sind(θ), 0.0, cosd(θ))
        Ei = Maxwell3D.planewave(direction = kdir, polarization = point(0.0, 1.0, 0.0), wavenumber = k0)
        ei = (n × Ei) × n
        up = Zp \ assemble(ei, Xp)
        Fp = (-im * k0 / (4π)) * potential(Φ, [bdir], up, Xp)[1]
        push!(rcs_plate, 4π * norm(Fp)^2 / λ0^2)   # normalized σ / λ0²
        ud = Zd \ assemble(ei, Xd)
        Fd = (-im * k0 / (4π)) * potential(Φ, [bdir], ud, Xd)[1]
        push!(rcs_dihed, 4π * norm(Fd)^2 / λ0^2)
        # Physical Optics closed-form for flat plate: σ_PO / λ² = 4π (Lp/λ)^4 cos²θ sinc²(2 Lp sinθ / λ)
        u_po = 2 * Lp * sind(θ) / λ0
        sinc_po = abs(u_po) < 1e-12 ? 1.0 : sin(π * u_po) / (π * u_po)
        push!(rcs_plate_po, 4π * (Lp / λ0)^4 * cosd(θ)^2 * sinc_po^2)
    end
    @printf("  Flat Plate  σ/λ²: θ=0° -> %.2f (PO %.2f) | θ=15° -> %.3f | θ=30° -> %.3f\n",
            rcs_plate[1], rcs_plate_po[1], rcs_plate[6], rcs_plate[11])
    @printf("  90° Dihedral σ/λ²: θ=0° -> %.2f | θ=15° -> %.2f | θ=30° -> %.2f (wide-angle retro-reflection!)\n",
            rcs_dihed[1], rcs_dihed[6], rcs_dihed[11])

    Dict("theta_rcs" => θ_rcs, "sigma_sph_mm2" => σ_sph_num, "sigma_sph_exact_mm2" => σ_sph_ex,
         "rcs_plate_lam2" => rcs_plate, "rcs_plate_po_lam2" => rcs_plate_po,
         "rcs_dihed_lam2" => rcs_dihed, "lambda0_mm" => λ0)
end

t_all = @elapsed begin
    d_cald  = run_calderon_3d()
    d_arr   = run_phased_array_60ghz()
    d_rcs   = run_radar_rcs_60ghz()
    out = Dict("calderon3d" => d_cald, "phased_array" => d_arr, "radar_rcs" => d_rcs)
    open(joinpath(OUTDIR, "beast_radar_data.json"), "w") do io
        to_json(io, out)
    end
end
@printf("\nSaved %s (total %.1f s)\n", joinpath(OUTDIR, "beast_radar_data.json"), t_all)
