# Runner for solver `tmm`: closed-form thin-film optics at normal incidence + analytic χ2 SHG of every nonlinear layer.
#   julia --project=julia/MetaFD gui/jobs/run_tmm.jl job.json result.json
# Linear: plane wave polarised along lab x or y; each (diagonal anisotropic) layer is seen through ε along that axis.
# Interface conditions (E and dE/dz continuous) for all layers are solved as one small linear system.
# SHG: P_i(2ω) = ε0 (χ_iaa / 2) E_a(z)² (a = FF polarisation axis, i = x, y; P_z does not radiate at normal incidence).
# The SH amplitude leaving into side s with polarisation b is E_out = i k0² γ_b / (4 k_s) E_inc² with
#   γ_b = Σ_nl layers ∫ χ_baa E_a(z)² F_b(z) dz,  F_b = field of a unit plane wave at 2ω incident from side s (reciprocity),
# and the integral of the products of exponentials is done exactly.  η/I = Σ_{s,b} n_s |C|² / (½ c ε0 n_in²).
# Same physics and normalisation as the RCWA route (scripts/81_ln_design.jl shg_eff), independent implementation.
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
job, out = load_job()
include(joinpath(@__DIR__, "lib", "structure_rcwa.jl"))
using .StructureRCWA

"""Field of a unit plane wave (axis `ax`) at λ incident from `side` on the stack (eps functions sup, layers, sub).
Returns (r, t, layers [(A, B, k, d)]) with E = A e^{ik z'} + B e^{-ik z'} in each layer (z' from the layer top, +z down)."""
function stack_fields(λ, ax, sup, sub, Ls, side)
    k0 = 2π / λ
    kz(e) = (q = k0 * sqrt(complex(e)); imag(q) < 0 ? -q : q)
    k = [kz(sup(λ)[ax]); [kz(L.bg(λ)[ax]) for L in Ls]; kz(sub(λ)[ax])]
    d = [L.d for L in Ls]
    N = length(Ls)
    # unknowns: x = [r, A1, B1, ..., AN, BN, t];  top half-space E = I0 e^{ik0 z} + r e^{-ik0 z};
    # bottom: E = t e^{iks (z - zb)} + Ib e^{-iks (z - zb)}
    I0, Ib = side === :top ? (1.0 + 0im, 0.0im) : (0.0im, 1.0 + 0im)
    n = 2N + 2
    M = zeros(ComplexF64, n, n); rhs = zeros(ComplexF64, n)
    for j in 0:N                      # interface below region j (0 = superstrate)
        r1 = 2j + 1; r2 = 2j + 2
        # above side values at the interface
        if j == 0
            M[r1, 1] += 1; M[r2, 1] += -im * k[1]
            rhs[r1] -= I0; rhs[r2] -= im * k[1] * I0
        else
            e1 = cis(k[j+1] * d[j]); e2 = cis(-k[j+1] * d[j])
            cA = 2j; cB = 2j + 1
            M[r1, cA] += e1; M[r1, cB] += e2
            M[r2, cA] += im * k[j+1] * e1; M[r2, cB] += -im * k[j+1] * e2
        end
        # below side values (subtract)
        if j == N
            M[r1, n] -= 1; M[r2, n] -= im * k[end]
            rhs[r1] += Ib; rhs[r2] += -im * k[end] * Ib
        else
            cA = 2(j + 1); cB = 2(j + 1) + 1
            M[r1, cA] -= 1; M[r1, cB] -= 1
            M[r2, cA] -= im * k[j+2]; M[r2, cB] -= -im * k[j+2]
        end
    end
    x = M \ rhs
    r = x[1]; t = x[n]
    lay = [(x[2j], x[2j+1], k[j+1], d[j]) for j in 1:N]
    r, t, lay, k
end
"∫_0^d e^{iΔz} dz"
expint(Δ, d) = abs(Δ * d) < 1e-9 ? complex(d) : (cis(Δ * d) - 1) / (im * Δ)
"∫ E(z)² F(z) dz over one layer, E = (A, B, k), F = (C, D, q)."
function tri_int(E, F, d)
    A, B, k = E; C, D, q = F
    s = 0.0im
    for (a, ka) in ((A, k), (B, -k)), (b, kb) in ((A, k), (B, -k)), (c, kc) in ((C, q), (D, -q))
        s += a * b * c * expint(ka + kb + kc, d)
    end
    s
end

run_job(job, out) do R
    s = job["structure"]
    m = rcwa_model(s; M = 0)
    S = m.S
    any(L -> !isempty(L.blocks), S.layers) && error("tmm handles unpatterned stacks only (pattern.type = none); this structure is patterned")
    abs(m.θ) > 1e-9 && warn!(R, "tmm is normal-incidence only: theta_deg ignored")
    pol = string(get(s["source"], "pol", "y"))
    ax = pol in ("x", "s") ? 1 : 2
    side = m.side
    χ = m.χ
    Ls = S.layers
    nl = [L.bg_nl for L in Ls]
    function point(λ)
        r, t, lay, k = stack_fields(λ, ax, S.sup, S.sub, Ls, side)
        nin = real(sqrt((side === :top ? S.sup : S.sub)(λ)[ax])); nout = real(sqrt((side === :top ? S.sub : S.sup)(λ)[ax]))
        Rr = abs2(r); Tt = nout / nin * abs2(t)
        ηs = Dict(:top => 0.0, :bottom => 0.0)
        if any(nl)
            λh = λ / 2; k0 = 2π / λh
            for out_side in (:top, :bottom), b in (1, 2)
                any(χ[b, ax, ax] != 0 for _ in 1:1) || continue
                _, _, F, _ = stack_fields(λh, b, S.sup, S.sub, Ls, out_side)
                γ = sum((χ[b, ax, ax] * tri_int((lay[j][1], lay[j][2], lay[j][3]), (F[j][1], F[j][2], F[j][3]), lay[j][4])
                         for j in eachindex(Ls) if nl[j]); init = 0.0im)
                n = real(sqrt((out_side === :top ? S.sup : S.sub)(λh)[b]))
                C = k0^2 * abs(γ) / (4 * n * k0) * 1e-12
                ηs[out_side] += n * C^2 / (0.5 * StructureRCWA.CEPS * nin^2) * 1e4
            end
        end
        (Rr, Tt, ηs[:top] + ηs[:bottom], ηs[:top], ηs[:bottom])
    end
    λ0 = m.λ
    a = param(job, "lambda_min", λ0 - 0.1); b = param(job, "lambda_max", λ0 + 0.1); np_ = param(job, "points", 201)
    λs = collect(range(a, b, length = np_))
    p0 = point(λ0)
    ps = [point(λ) for λ in λs]
    ser = Dict{String,Any}("R" => [p[1] for p in ps], "T" => [p[2] for p in ps], "A" => [1 - p[1] - p[2] for p in ps])
    if any(nl)
        ser["eta_shg_cm2_W"] = [p[3] for p in ps]; ser["eta_shg_top_cm2_W"] = [p[4] for p in ps]; ser["eta_shg_bottom_cm2_W"] = [p[5] for p in ps]
    end
    R["spectra"] = Dict("x" => λs, "xlabel" => "λ (µm)", "series" => ser)
    M_ = R["metrics"]
    M_["R"] = p0[1]; M_["T"] = p0[2]; M_["A"] = 1 - p0[1] - p0[2]
    if any(nl)
        M_["eta_shg_cm2_W"] = p0[3]; M_["eta_shg_top_cm2_W"] = p0[4]; M_["eta_shg_bottom_cm2_W"] = p0[5]
        note!(R, "SHG: in-plane P(2ω) = ε0 (χ_iaa/2) E_a², both SH polarisations, both sides; exact z-integrals (no grid)")
    else
        note!(R, "no χ2 layer: linear only")
    end
    note!(R, "normal incidence, polarisation along lab $(ax == 1 ? "x" : "y"); layers seen through ε_$(ax == 1 ? "xx" : "yy")")
    progress(@sprintf("tmm: R = %.5f T = %.5f η/I = %.5e cm²/W (top %.4e bottom %.4e)", p0...))
end
