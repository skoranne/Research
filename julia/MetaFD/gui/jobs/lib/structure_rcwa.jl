# Structure document (gui/SCHEMA.md, "metafd-structure/1") -> SPDC/RCWA model, shared by the MetaFD Studio server
# (server/design.jl includes this file) and by job runners in gui/jobs/:
#
#     include(joinpath(GUI_ROOT, "jobs", "lib", "structure_rcwa.jl"))     # includes src/spdc.jl if SPDC is not loaded
#     using .StructureRCWA
#     S, o = to_rcwa(structure)                      # SPDC.Structure + RCWA orders (M from the document or defaults)
#     m = rcwa_model(structure)                      # NamedTuple: S, o, M, dim, χ (lab, pm/V), λ, pol, θ, φ, side, notes
#     ηI, ch = shg_eff(m.S, m.o, λ, m.χ; M = m.M)   # SHG η/I (cm²/W) by reciprocity, the validated route of scripts/81_ln_design.jl
#
# Conventions (as src/spdc.jl): lengths µm, lab z = depth (+z from the superstrate into the substrate), time e^{-iωt}.
# Materials by name: air, SiO2 (Malitson), LiNbO3 (Zelmon, uniaxial, c-axis from crystal.c_axis), Si (single oscillator,
# lossless; VacuumCell.silicon), SiN (Luke 2015), TiO2 (rutile ordinary, DeVore 1951), Au (Drude ωp 9.0 eV, γ 35 meV;
# VacuumCell.gold_drude), ITO (generic Drude, ENZ ≈ 1.27 µm), or {"n": 2.0} / {"eps": [ex, ey, ez]} constants.
# loss_Q (optional) adds Im ε = Re ε / Q to LiNbO3 only (the loss-cap proxy of scripts/81_ln_design.jl, eps_ln_lossy).
# Patterns act on the FIRST layer with "patterned": true:  the top `etch_um` of it is patterned (etched regions take the
# superstrate material), the remaining thickness stays a uniform film.  Circles / ellipses are staircased into
# rectangles (RCWA here is Manhattan, Li's factorisation).  2D conductive sheets are thin (1 nm) layers with
# ε = 1 + iσ/(ε0 ω d) (an approximation of the sheet boundary condition, exact as d -> 0 for the tangential field).

isdefined(@__MODULE__, :SPDC) || include(joinpath(@__DIR__, "..", "..", "..", "src", "spdc.jl"))

module StructureRCWA
using LinearAlgebra
import ..SPDC
const SP = SPDC
const RC = SPDC.RCWA

export to_rcwa, rcwa_model, material_eps, chi2_lab, shg_eff, order_flux, orders_for, grid_for, film_twin,
       pol_vector, MATERIAL_NAMES, overlap_fast, synth_matrix, nonlinear_thickness, set_param!, get_param, eps_ln_axes

const C0 = 299_792_458.0
const EPS0 = 8.8541878128e-12
const CEPS = C0 * EPS0
const HBAR_EV = 6.582119569e-16                    # eV s
ev2w(E) = E / HBAR_EV                              # eV -> rad/s
const MATERIAL_NAMES = ["air", "SiO2", "LiNbO3", "Si", "SiN", "TiO2", "Au", "ITO"]

# ---------------------------------------------------------------- material models (λ in µm -> complex ε)
"ω (rad/s) at λ (µm)."
omega(λ) = 2π * C0 / (λ * 1e-6)
eps_si(λ) = (w0 = 6.6e15; w = omega(λ); complex(1 + 10.87 * w0^2 / (w0^2 - w^2)))
eps_sin(λ) = complex(1 + 3.0249λ^2 / (λ^2 - 0.1353406^2) + 40314λ^2 / (λ^2 - 1239.842^2))
eps_tio2(λ) = complex(5.913 + 0.2441 / (λ^2 - 0.0803))
eps_au(λ) = (wp = ev2w(9.0); g = ev2w(0.035); w = omega(λ); 1 - wp^2 / (w * (w + im * g)))
eps_ito(λ) = (wp = ev2w(1.93); g = ev2w(0.11); w = omega(λ); 3.91 - wp^2 / (w * (w + im * g)))

"Index (1, 2, 3) of the LN c-axis in the lab frame."
caxis_index(s) = (c = lowercase(string(get(get(s, "crystal", Dict()), "c_axis", "y"))); c == "x" ? 1 : c == "z" ? 3 : 2)

"LiNbO3 (Zelmon) lab-frame diagonal ε with the c-axis along lab axis `ax` (ax = 2: SPDC.eps_ln_xcut)."
function eps_ln_axes(ax)
    ax == 2 && return SP.eps_ln_xcut
    λ -> (o = complex(SP.n_ln(λ, :o)^2); e = complex(SP.n_ln(λ, :e)^2); ntuple(i -> i == ax ? e : o, 3))
end

"""material_eps(m, s) -> λ -> (εxx, εyy, εzz).  `m` = material name or {"n": ..} / {"eps": [..]}; `s` = structure
(for the LN c-axis and loss_Q).

Thread safety: the returned closures must not assign to a variable of this function's scope.  A closure that does
(`λ -> (e = f(λ); ...)` while `e` is also a local of material_eps) captures `e` as ONE shared Core.Box, so concurrent
calls on Julia threads overwrite each other's ε (this made threaded η_SHG sweeps of lossy-LN structures differ from serial
by up to ~20 % — gui/test/t_determinism.jl).  Keep closure temporaries `local` and give outer temporaries other names."""
function material_eps(m, s = Dict{String,Any}())
    if m isa AbstractDict
        if haskey(m, "eps")
            ev = m["eps"]; v = ev isa AbstractVector ? ComplexF64.(ev) : fill(ComplexF64(ev), 3)
            t = (v[1], v[2], v[3]); return λ -> t
        elseif haskey(m, "n")
            en = complex(Float64(m["n"])^2); return λ -> (en, en, en)
        end
        error("material dict needs \"n\" or \"eps\"")
    end
    name = lowercase(string(m))
    iso(f) = λ -> (local e = f(λ); (e, e, e))
    if name in ("air", "vacuum")
        return SP.eps_air
    elseif name in ("sio2", "silica", "glass")
        return SP.eps_sio2
    elseif name in ("linbo3", "ln", "lithium niobate")
        f = eps_ln_axes(caxis_index(s))
        Q = get(s, "loss_Q", nothing)
        (Q === nothing || !(Q isa Number) || !(isfinite(Q)) || Q <= 0) && return f
        Qm = Float64(Q)
        return λ -> (local e = f(λ); ntuple(i -> e[i] * (1 + im / Qm), 3))
    elseif name == "si"
        return iso(eps_si)
    elseif name in ("sin", "si3n4")
        return iso(eps_sin)
    elseif name == "tio2"
        return iso(eps_tio2)
    elseif name in ("au", "gold")
        return iso(eps_au)
    elseif name == "ito"
        return iso(eps_ito)
    end
    error("unknown material \"$(m)\" (known: $(join(MATERIAL_NAMES, ", ")), or {\"n\": ..} / {\"eps\": [..]})")
end
is_ln(m) = !(m isa AbstractDict) && lowercase(string(m)) in ("linbo3", "ln", "lithium niobate")

"""chi2_lab(s) -> χ[i,j,k] (pm/V, χ = 2d) of LiNbO3 (3m, Kleinman) in the lab frame for crystal.c_axis = x | y | z.
c_axis = y reproduces SPDC.chi2_ln_lab exactly (X-cut: crystal (X, Y, Z) = lab (z, x, y))."""
function chi2_lab(s)
    cr = get(s, "crystal", Dict())
    d33 = Float64(get(cr, "d33_pm_V", 25.2)); d31 = Float64(get(cr, "d31_pm_V", 4.4)); d22 = Float64(get(cr, "d22_pm_V", 2.1))
    ax = caxis_index(s)
    ax == 2 && return SP.chi2_ln_lab(; d33, d31, d22)
    dc = zeros(3, 3, 3)
    set!(i, j, k, v) = (for p in unique([(j, k), (k, j)]); dc[i, p...] = v; end)
    X, Y, Z = 1, 2, 3
    set!(Z, Z, Z, d33); set!(Z, X, X, d31); set!(Z, Y, Y, d31)
    set!(X, X, Z, d31); set!(Y, Y, Z, d31)
    set!(Y, Y, Y, d22); set!(Y, X, X, -d22); set!(X, X, Y, -d22)
    lab = ax == 3 ? (1, 2, 3) : (2, 3, 1)          # Z-cut: identity;  c along x: crystal (X, Y, Z) = lab (y, z, x)
    χ = zeros(3, 3, 3)
    for i in 1:3, j in 1:3, k in 1:3
        χ[lab[i], lab[j], lab[k]] = 2dc[i, j, k]
    end
    χ
end

# ---------------------------------------------------------------- geometry
_num(d, k, default) = (v = get(d, k, nothing); v === nothing ? Float64(default) : Float64(v))
function period_of(p)
    P = get(p, "period_um", [1.0, 1.0])
    P isa AbstractVector ? (Float64(P[1]), Float64(length(P) > 1 ? P[2] : P[1])) : (Float64(P), Float64(P))
end
pattern_dim(t) = t in ("grating", "dimer_grating") ? 1 : t in ("pillar_array", "nanodisk_array", "metalens") ? 2 : 0

"Rectangles (x1, x2, y1, y2) of one patterned feature (in the cell [0, Lx) × [0, Ly)); circles staircased into nst slices."
function feature_rects(p, Lx, Ly)
    t = string(get(p, "type", "none"))
    if t == "grating"
        w = clamp(_num(p, "fill", 0.5), 0.0, 1.0) * Lx
        return [(Lx / 2 - w / 2, Lx / 2 + w / 2, 0.0, Ly)]
    elseif t == "dimer_grating"
        f = clamp(_num(p, "fill", 0.7), 0.0, 1.0); α = clamp(_num(p, "alpha", 0.15), 0.0, 1.0)
        w1 = f * Lx / 2; w2 = f * (1 - α) * Lx / 2
        return [(Lx / 4 - w1 / 2, Lx / 4 + w1 / 2, 0.0, Ly), (3Lx / 4 - w2 / 2, 3Lx / 4 + w2 / 2, 0.0, Ly)]
    elseif t in ("pillar_array", "nanodisk_array", "metalens")
        w = _num(p, "w_um", 0.4); d = t == "nanodisk_array" ? w : _num(p, "d_um", w)
        shape = t == "nanodisk_array" ? "circle" : string(get(p, "shape", "square"))
        w = min(w, Lx * 0.999); d = min(d, Ly * 0.999)
        cx, cy = Lx / 2, Ly / 2
        if shape in ("circle", "ellipse", "disk")
            nst = 10                                   # equal-height slices, width from the chord at the slice centre
            r = Tuple{Float64,Float64,Float64,Float64}[]
            for k in 1:nst
                y1 = cy - d / 2 + (k - 1) * d / nst; y2 = y1 + d / nst; yc = (y1 + y2) / 2 - cy
                hw = w / 2 * sqrt(max(0.0, 1 - (2yc / d)^2))
                push!(r, (cx - hw, cx + hw, y1, y2))
            end
            return r
        end
        return [(cx - w / 2, cx + w / 2, cy - d / 2, cy + d / 2)]
    end
    Tuple{Float64,Float64,Float64,Float64}[]
end

"""rcwa_model(s; M = nothing) -> (S, o, M, dim, χ, λ, pol, θ, φ, side, sheets, notes, nl_t)
Converts a structure document. M = Fourier truncation (orders -M:M per periodic axis); defaults 15 (1D) / 3 (2D),
overridable by s["rcwa"]["M"] or the keyword."""
function rcwa_model(s; M = nothing)
    notes = String[]
    p = get(s, "pattern", Dict{String,Any}())
    ptype = string(get(p, "type", "none"))
    Lx, Ly = period_of(p)
    dim = pattern_dim(ptype)
    if dim == 0                                         # unpatterned: 1D cell (1 order suffices)
        dim = 1; Lx = max(Lx, 1e-3)
    end
    dim == 1 && (Ly = 1.0)
    sup = material_eps(get(s, "superstrate", "air"), s)
    sub = material_eps(get(s, "substrate", "SiO2"), s)
    layers = SP.Layer[]
    sheets = get(s, "sheets", Any[])
    src = get(s, "source", Dict{String,Any}())
    λ = _num(src, "lambda_um", 1.55)
    sheet_layer(sh) = begin
        σ = _num(sh, "sigma_S", 6.08e-5); dsh = 1e-3
        f = λx -> (local e = 1 + im * σ / (EPS0 * omega(λx) * dsh * 1e-6); (e, e, e))
        SP.Layer(dsh, f, false)
    end
    addsheets(zi) = for sh in sheets
        round(Int, _num(sh, "z_index", 0)) == zi && (push!(layers, sheet_layer(sh)); push!(notes, "2D sheet at interface $(zi) modelled as a 1 nm layer with ε = 1 + iσ/(ε0 ω d)"))
    end
    addsheets(0)
    done = false
    nl_t = 0.0
    for (li, L) in enumerate(get(s, "layers", Any[]))
        t = _num(L, "thickness_um", 0.1); t > 0 || continue
        mat = get(L, "material", "LiNbO3"); fe = material_eps(mat, s)
        nl = Bool(get(L, "nonlinear", is_ln(mat))) && is_ln(mat)
        nl && (nl_t += t)
        if !done && Bool(get(L, "patterned", false)) && ptype in ("grating", "dimer_grating", "pillar_array", "nanodisk_array", "metalens")
            done = true
            e = clamp(_num(p, "etch_um", t), 0.0, t)
            rects = feature_rects(p, Lx, Ly)
            if e > 1e-9
                push!(layers, SP.Layer(e, sup, false, [SP.Block(r..., fe, nl) for r in rects]))
            end
            t - e > 1e-9 && push!(layers, SP.Layer(t - e, fe, nl))
        else
            push!(layers, SP.Layer(t, fe, nl))
        end
        addsheets(li)
    end
    isempty(layers) && push!(layers, SP.Layer(1e-3, sup, false))
    S = SP.Structure(Lx, Ly, dim, sup, sub, layers)
    rc = get(s, "rcwa", nothing)
    Mv = M !== nothing ? M : rc isa AbstractDict && haskey(rc, "M") ? round(Int, rc["M"]) : nothing
    unpat = all(L -> isempty(L.blocks), layers)
    Mv = unpat ? 0 : Mv === nothing ? (dim == 1 ? 15 : 3) : Mv
    o = orders_for(S, Mv)
    ptype == "metalens" && push!(notes, "metalens: the RCWA unit cell is one pillar of width w_um (local periodic approximation)")
    rot = _num(p, "rot_deg", 0.0)
    (dim == 2 && abs(rot) > 1e-9) && push!(notes, "rot_deg ignored by the RCWA conversion (axis-aligned Manhattan cells only)")
    θ = deg2rad(_num(src, "theta_deg", 0.0)); φ = deg2rad(_num(src, "phi_deg", 0.0))
    side = string(get(src, "side", "top")) == "bottom" ? :bottom : :top
    pol = pol_vector(S, λ, side, θ, φ, string(get(src, "pol", "y")))
    (S = S, o = o, M = Mv, dim = dim, χ = chi2_lab(s), λ = λ, pol = pol, θ = θ, φ = φ, side = side, notes = notes,
     nl_t = nl_t, ptype = ptype)
end
"to_rcwa(s; M) -> (S::SPDC.Structure, orders::RCWA.Orders)"
to_rcwa(s; M = nothing) = (m = rcwa_model(s; M); (m.S, m.o))

orders_for(S, M) = M == 0 ? RC.orders_1d(0) : S.dim == 1 ? RC.orders_1d(M) : RC.orders_rect(M)
grid_for(S, M) = M == 0 ? (1, 1) : S.dim == 1 ? (max(8(2M + 1), 64), 1) : (max(4(2M + 1), 48), max(4(2M + 1), 48))

"Unit polarisation vector of the incident wave: pol = x | y | s | p (x/y pick the s/p vector closest to that axis)."
function pol_vector(S, λ, side, θ, φ, pol)
    n = sqrt(real((side === :top ? S.sup : S.sub)(λ)[1]))
    k = 2π * n / λ
    d = SP.plane_direction(n, λ, k * sin(θ) * cos(φ), k * sin(θ) * sin(φ), side === :top ? 1 : -1)
    sv, pv = SP.pol_basis(d)
    v = pol == "s" ? sv : pol == "p" ? pv : pol == "x" ? (abs(sv[1]) >= abs(pv[1]) ? sv : pv) : (abs(sv[2]) >= abs(pv[2]) ? sv : pv)
    ComplexF64.(v)
end

"Unpatterned film twin: same stack with the patterned layers made uniform (same LN thickness), for the enhancement ratio."
function film_twin(s)
    f = deepcopy(s)
    f["pattern"] = Dict{String,Any}("type" => "none", "period_um" => [1.0, 1.0])
    f
end
nonlinear_thickness(s) = rcwa_model(s; M = 0).nl_t

# ---------------------------------------------------------------- linear power flux per order
"""order_flux(sol) -> (R, T, refl, trans): power reflection / transmission (summed over propagating orders) and per-order
lists of (Gx, Gy, fraction).  Isotropic half-spaces: S_z ∝ Re(kz) |E|²."""
function order_flux(sol)
    S = sol.S; N = length(sol.o); λ = sol.λ
    n1 = sqrt(S.sup(λ)[1]); n3 = sqrt(S.sub(λ)[1])
    nin = sol.inc.side === :top ? n1 : n3
    pinc = (p = sol.inc.pol; abs2(p[1]) + abs2(p[2]) + abs2(p[3]))
    kxi, kyi = sol.kx[1], sol.ky[1]
    kzin = real(sqrt(nin^2 - kxi^2 - kyi^2))
    function side_flux(et, n, sgn)
        out = Tuple{Int,Int,Float64}[]; tot = 0.0
        for i in 1:N
            kx, ky = sol.kx[i], sol.ky[i]
            kz = sqrt(complex(n^2 - kx^2 - ky^2))
            (real(kz) > 1e-9 && abs(imag(kz)) < 1e-9 * abs(kz) + 1e-12) || continue
            ex, ey = et[i], et[N+i]
            ez = sgn * (kx * ex + ky * ey) / kz
            pw = real(kz) * (abs2(ex) + abs2(ey) + abs2(ez)) / (kzin * pinc)
            tot += pw; push!(out, (sol.o.G[i, 1], sol.o.G[i, 2], pw))
        end
        tot, out
    end
    et_top = sol.m0.W * sol.b0                      # outgoing into the superstrate (travels -z)
    et_bot = sol.ms.W * sol.ft                      # outgoing into the substrate (+z)
    Rt, rl = side_flux(et_top, n1, +1)              # E·k = 0 with k = (kx, ky, -kz): ez = (kx ex + ky ey)/kz
    Tb, tl = side_flux(et_bot, n3, -1)
    sol.inc.side === :top ? (Rt, Tb, rl, tl) : (Tb, Rt, tl, rl)
end

# ---------------------------------------------------------------- fast overlap (same quadrature as SPDC.overlap_gamma)
"Synthesis matrix E[p, i] = e^{2πi (m_i x_p/Lx + n_i y_p/Ly)} on the pixel centres (p = i + (j-1) nx)."
function synth_matrix(S, o, nx, ny)
    xs = [(i - 0.5) / nx for i in 1:nx]; ys = [(j - 0.5) / ny for j in 1:ny]
    N = length(o)
    E = Matrix{ComplexF64}(undef, nx * ny, N)
    for c in 1:N, j in 1:ny, i in 1:nx
        E[i+(j-1)*nx, c] = cispi(2 * (o.G[c, 1] * xs[i] + (S.dim == 1 ? 0 : o.G[c, 2] * ys[j])))
    end
    E
end
"(Ex, Ey, Ez) periodic parts on the pixel grid (vectors of length nx ny), as SPDC.field_grid."
function field_vec(sol, l, s, E::Matrix{ComplexF64}, ezv::Vector{ComplexF64})::NTuple{3,Vector{ComplexF64}}
    N = length(sol.o)
    e, h = SP.layer_eh(sol, l, s)
    dz = -(sol.kx .* h[N+1:2N] .- sol.ky .* h[1:N])
    E * e[1:N], E * e[N+1:2N], (E * dz) ./ ezv
end
function _tensor_sum(Ep::NTuple{3,Vector{ComplexF64}}, Fs::NTuple{3,Vector{ComplexF64}}, Fi::NTuple{3,Vector{ComplexF64}},
                     w8::Vector{ComplexF64}, nzs)
    acc = 0.0im
    for (i, j, k, c) in nzs
        a = Ep[i]; b = Fs[j]; d = Fi[k]
        t = 0.0im
        @inbounds @simd for p in eachindex(w8)
            t += a[p] * b[p] * d[p] * w8[p]
        end
        acc += c * t
    end
    acc
end
"""overlap_fast(sp, ss, si, χ; nx, ny, nz, E) == SPDC.overlap_gamma (identical pixel-centre / Gauss quadrature) but with
the Fourier synthesis as a precomputed matrix product instead of a freshly planned FFT per call (10-20x faster)."""
function overlap_fast(sp, ss, si, χ; nx = 64, ny = 64, nz = 16, E = nothing)
    ny = sp.S.dim == 1 ? 1 : ny
    _overlap(sp, ss, si, χ, nx, ny, nz, E === nothing ? synth_matrix(sp.S, sp.o, nx, ny) : E)
end
function _overlap(sp, ss, si, χ, nx, ny, nz, E::Matrix{ComplexF64})
    S = sp.S
    Kx = sp.inc.kx + ss.inc.kx + si.inc.kx; Ky = sp.inc.ky + ss.inc.ky + si.inc.ky
    xs = [(i - 0.5) * S.Lx / nx for i in 1:nx]; ys = [(j - 0.5) * S.Ly / ny for j in 1:ny]
    ph = vec([cis(Kx * x + Ky * y) for x in xs, y in ys])
    dA = S.Lx * S.Ly / (nx * ny)
    nzs = [(i, j, k, χ[i, j, k]) for i in 1:3, j in 1:3, k in 1:3 if χ[i, j, k] != 0]
    γ = 0.0im
    for (l, L) in enumerate(S.layers)
        (L.bg_nl || any(b -> b.nl, L.blocks)) || continue
        ez = [vec(SP.layer_maps(L, S, sol.λ, nx, ny)[1]) for sol in (sp, ss, si)]
        nlm = vec(SP.layer_maps(L, S, sp.λ, nx, ny)[2])
        w8 = ph .* nlm
        zs, wz = SP._gauss(nz, 0.0, L.d)
        for (z, w) in zip(zs, wz)
            Ep = field_vec(sp, l, z, E, ez[1]); Fs = field_vec(ss, l, z, E, ez[2]); Fi = field_vec(si, l, z, E, ez[3])
            acc = _tensor_sum(Ep, Fs, Fi, w8, nzs)
            γ += w * acc * dA
        end
    end
    γ
end

# ---------------------------------------------------------------- SHG by reciprocity (scripts/81_ln_design.jl, generalised)
"""
    shg_eff(S, o, λf, χ; M, side_in = :top, pol = (0, 1, 0), θ = 0, φ = 0, nz = 20, sides = (:top, :bottom), only0 = false,
            les_f, les_h, sp) -> (ηI_total, channels)

SHG efficiency per FF intensity η/I = P_SH / (P_FF I_FF) in cm²/W, summed over every propagating SH channel (both sides,
all orders, both polarisations), by reciprocity: P(2ω) = ε0 (χ/2) E E radiates into the out-channel (side, G, e) the
amplitude E_out = C E_inc², C = i k0² γ / (4 kz A) × 1e-12 (m/V), γ = overlap_gamma(reverse, pump, pump).
For y-pol, normal incidence and χ = chi2_ln_lab() this is exactly `shg_eff` of scripts/81_ln_design.jl (validated against
the 1D χ2 FDTD to 0.1-0.6 %, results/ln_design/shg_validation.txt).  Each channel is a NamedTuple
(side, Gx, Gy, which, ηI, C, pol, kx, ky, n, cosθ).
"""
function shg_eff(S, o, λf, χ; M = 0, side_in = :top, pol = (0.0im, 1.0 + 0im, 0.0im), θ = 0.0, φ = 0.0, nz = 20,
                 les_f = nothing, les_h = nothing, sides = (:top, :bottom), only0 = false, sp = nothing)
    nx, ny = grid_for(S, M)
    sp === nothing && (sp = SP.pump_solution(S, o, λf, side_in, ComplexF64.(pol); θ, φ, les = les_f))
    λh = λf / 2; k0 = 2π / λh; A = S.Lx * S.Ly
    nin = sqrt(real((side_in === :top ? S.sup : S.sub)(λf)[1]))
    les_h === nothing && (les_h = [SP.layer_eps(L, S, o, λh) for L in S.layers])
    tot = 0.0
    ch = NamedTuple[]
    E = synth_matrix(S, o, nx, S.dim == 1 ? 1 : ny)
    for side in sides
        n = sqrt(real((side === :top ? S.sup : S.sub)(λh)[1])); k = n * k0
        for i in 1:length(o)
            only0 && (o.G[i, 1] != 0 || o.G[i, 2] != 0) && continue
            kx = 2sp.inc.kx + 2π * o.G[i, 1] / S.Lx; ky = 2sp.inc.ky + (S.dim == 1 ? 0.0 : 2π * o.G[i, 2] / S.Ly)
            kx^2 + ky^2 < k^2 * (1 - 1e-9) || continue
            for which in 1:2
                rs, ps, _, cosθ = SP.reverse_solution(S, o, λh, side, kx, ky, which; les = les_h)
                γ = overlap_fast(rs, sp, sp, χ; nx, ny, nz, E)
                C = im * k0^2 * γ / (4 * k * cosθ * A) * 1e-12
                ηI = n * abs2(C) * cosθ / (0.5 * CEPS * nin^2) * 1e4
                tot += ηI
                push!(ch, (side = side, Gx = o.G[i, 1], Gy = S.dim == 1 ? 0 : o.G[i, 2], which = which, ηI = ηI, C = C,
                           pol = ps, kx = kx, ky = ky, n = n, cosθ = cosθ))
            end
        end
    end
    tot, ch
end

# ---------------------------------------------------------------- structure-document parameters (DOE / optimiser)
"Read a named design parameter from a structure document."
function get_param(s, name)
    p = s["pattern"]
    L = first_patterned(s)
    name == "period" ? Float64(p["period_um"][1]) :
    name == "period_y" ? Float64(p["period_um"][end]) :
    name == "alpha" ? Float64(p["alpha"]) :
    name == "fill" ? Float64(p["fill"]) :
    name == "etch" ? Float64(p["etch_um"]) :
    name == "w" ? Float64(p["w_um"]) :
    name == "d" ? Float64(get(p, "d_um", p["w_um"])) :
    name == "thickness" ? Float64(L["thickness_um"]) :
    name == "lambda" ? Float64(s["source"]["lambda_um"]) :
    name == "theta" ? Float64(get(s["source"], "theta_deg", 0.0)) :
    name == "loss_Q" ? Float64(something(get(s, "loss_Q", nothing), Inf)) :
    error("unknown parameter $(name)")
end
function first_patterned(s)
    ls = s["layers"]
    i = findfirst(L -> Bool(get(L, "patterned", false)), ls)
    ls[i === nothing ? 1 : i]
end
"Set a named design parameter in place (period sets Λx, and Λy too for 2D patterns; thickness keeps a full etch full)."
function set_param!(s, name, v)
    p = s["pattern"]
    if name == "period"
        P = p["period_um"]; P isa AbstractVector || (P = [P, P])
        p["period_um"] = pattern_dim(string(p["type"])) == 2 ? [v, v] : [v, length(P) > 1 ? P[2] : v]
    elseif name == "period_y"; p["period_um"] = [p["period_um"][1], v]
    elseif name == "alpha"; p["alpha"] = v
    elseif name == "fill"; p["fill"] = v
    elseif name == "etch"; p["etch_um"] = v
    elseif name == "w"; p["w_um"] = v
    elseif name == "d"; p["d_um"] = v
    elseif name == "thickness"
        L = first_patterned(s); old = Float64(L["thickness_um"])
        L["thickness_um"] = v
        e = Float64(get(p, "etch_um", old)); (e >= old - 1e-9 || e > v) && (p["etch_um"] = v)
    elseif name == "lambda"; s["source"]["lambda_um"] = v
    elseif name == "theta"; s["source"]["theta_deg"] = v
    elseif name == "loss_Q"; s["loss_Q"] = v
    else error("unknown parameter $(name)")
    end
    s
end

end # module StructureRCWA
