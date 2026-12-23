# All-nitride technology for the projective-plane optical circuit switch: the assumptions that stand for a process of the
# SkyWater SP90 class, and the models that the redesign needs beyond src/pic2d.jl, src/pic_trans.jl and src/pgocs.jl.
# Add-on file (not part of the MetaFD module): include pic2d.jl, pic_trans.jl and pgocs.jl first (`using .PGOCS`).
#
# Public about SP90 (see results/skywater_tfln/summary.txt on the branch studio): a 200 mm silicon nitride platform for
# 400-2000+ nm with several nitride layers and thicknesses, heaters, edge couplers, crossings, thin-film lithium niobate,
# bonded III-V and tapered-fibre packaging. No silicon waveguide layer. NOT public: thicknesses, indices, losses, design
# rules. Every dimension in `SP90` is therefore an assumption of this redesign, chosen for the reason given beside it.
#
#   SP90                     the assumed stack and element geometry
#   sp90_slab_index          TE0 / TM0 index of the nitride film (the core index of the top-view models)
#   sp90_strip_index         effective index of the strip mode of a polarisation (effective-index method)
#   sp90_coupling_length     cross-over length of two parallel strips from their supermodes
#   sp90_dneff_dT            thermo-optic coefficient of the strip mode from those of nitride and oxide
#   sp90_decay_length        decay length of the coupling with the gap
#   sp90_path_phase          coupling phase that a bend or a bulge contributes
#   sp90_winc_design         one wavelength-insensitive coupler for both polarisations (circuit model)
#   sp90_idle_unpowered      element model in which the resting state of an element is the one that needs no heater power
#   sp90_driven              number of heated elements of one connection
#   sp90_power               heater power of a set of connections

"""
The assumed stack (um). `t`, `w`: nitride core, chosen so that the quasi-TE and quasi-TM modes couple alike (see
`sp90_coupling_length`) and both are single-mode; `gap`: coupler gap, wide enough for 200 mm deep-UV lithography;
`sep`, `Ls`: port spacing and S-bend length of the coupler length sweep; `w_route`: width of a wiring guide;
`hop_gaps`: candidate thicknesses of the oxide on each side of the patch layer that is present only at a layer
transition (the two wiring layers are then 2 hop_gap + t apart; the budget chooses); `t_box`: oxide under the lower layer; `t_clad`: oxide between a core and its heater.
"""
const SP90 = (t = 0.5, w = 0.6, gap = 0.5, sep = 3.0, Ls = 16.0, w_route = 1.0, hop_gaps = (0.30, 0.35, 0.45),
              t_box = 4.0, t_clad = 2.0, dndT_sin = 2.45e-5, dndT_sio2 = 0.95e-5)
"Oxide between the two wiring layers when the patch layer of a transition has `hop_gap` of oxide on each side."
sp90_layer_gap(hop_gap; t = SP90.t) = 2hop_gap + t

"Index of the fundamental slab mode of the nitride film: `:te` (E in the plane of the film) or `:tm`."
sp90_slab_index(pol::Symbol; t = SP90.t, lam = 1.31, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2) =
    pic_slab_mode(n_core, n_clad, t, lam; pol = pol == :te ? :E : pol == :tm ? :H : throw(ArgumentError("pol must be :te or :tm"))).neff

"""
    sp90_strip_index(pol; w, t, lam, n_core, n_clad) -> neff

Effective index of the quasi-TE (`:te`) or quasi-TM (`:tm`) mode of a strip `w` x `t`: slab mode of the film, then the
lateral slab of that index in the other polarisation. NaN when the strip does not guide.
"""
function sp90_strip_index(pol::Symbol; w = SP90.w, t = SP90.t, lam = 1.31, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2)
    ns = sp90_slab_index(pol; t = t, lam = lam, n_core = n_core, n_clad = n_clad)
    isnan(ns) ? NaN : pic_slab_mode(ns, n_clad, w, lam; pol = pol == :te ? :H : :E).neff
end

"""
    sp90_coupling_length(pol, lam; w, t, gap, dx) -> Lpi (um)

Length over which the light crosses completely between two parallel strips, lam / (2 (n_even - n_odd)), from the two
supermodes of the top-view model (finite differences). `pol` is "te"/"tm" or :te/:tm.
"""
function sp90_coupling_length(pol, lam; w = SP90.w, t = SP90.t, gap = SP90.gap, dx = 0.005, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2)
    p = Symbol(pol); ns = sp90_slab_index(p; t = t, lam = lam, n_core = n_core, n_clad = n_clad)
    m = pic_stack_modes([(-(w + gap) / 2, w, ns), ((w + gap) / 2, w, ns)], n_clad, lam; nmodes = 2, dx = dx, window = (-5.0, 5.0), pol = p == :te ? :H : :E)
    lam / (2 * (m.neff[1] - m.neff[2]))
end

"""
    sp90_dneff_dT(pol; w, t, lam, dndT_core, dndT_clad) -> (dneff_dT, share_core, share_clad)

Change of the strip-mode index per kelvin when core and cladding are at the same temperature, from the derivatives of
`sp90_strip_index` with respect to the two material indices (central differences).
"""
function sp90_dneff_dT(pol::Symbol; w = SP90.w, t = SP90.t, lam = 1.31, dndT_core = SP90.dndT_sin, dndT_clad = SP90.dndT_sio2, d = 1e-4)
    f(a, b) = sp90_strip_index(pol; w = w, t = t, lam = lam, n_core = PIC_N_SIN + a, n_clad = PIC_N_SIO2 + b)
    sc = (f(d, 0.0) - f(-d, 0.0)) / 2d; sl = (f(0.0, d) - f(0.0, -d)) / 2d
    (dneff_dT = sc * dndT_core + sl * dndT_clad, share_core = sc, share_clad = sl)
end

"""
    sp90_decay_length(pol, lam; g1, g2) -> ell (um)

The coupling between two strips falls as exp(-gap / ell); `ell` from the supermodes at the gaps g1 and g2.
"""
sp90_decay_length(pol, lam; g1 = SP90.gap, g2 = SP90.gap + 0.4, kw...) =
    (g2 - g1) / log(sp90_coupling_length(pol, lam; gap = g2, kw...) / sp90_coupling_length(pol, lam; gap = g1, kw...))

"""
    sp90_path_phase(c1, ell, extra, L; n=2000) -> coupling phase (rad)

Coupling phase collected along a stretch of length `L` in which the edge-to-edge gap exceeds the coupler gap by
`extra(y)` (um): the integral of c1 exp(-extra(y) / ell), where c1 is the phase per length at the coupler gap. This
is the part of a directional coupler that its bends contribute.
"""
sp90_path_phase(c1, ell, extra, L; n::Int = 2000) = c1 * sum(exp(-extra((j - 0.5) * L / n) / ell) for j in 1:n) * L / n

"""
    sp90_winc_design(fits, neffs, lams; Lmax=30, total=40) -> (err, La, Lb, dL)

Grid search of one wavelength-insensitive coupler (lengths La, Lb, path difference dL; `pic_winc_model`) for several
polarisations at once: `fits` is a vector of (c0, c1) coupler fits and `neffs` the strip indices of each. `err` is the
largest |kappa - 1/2| over all polarisations and wavelengths.
"""
function sp90_winc_design(fits, neffs, lams; Lmax = 30.0, total = 40.0)
    best = (Inf, 0.0, 0.0, 0.0)
    for La in 2:0.5:Lmax, Lb in 2:0.5:min(La, total - La), dL in 0:0.005:0.8
        e = maximum(maximum(abs.(pic_winc_model(c0, c1, ne, lams, La, Lb, dL) .- 0.5)) for ((c0, c1), ne) in zip(fits, neffs))
        e < best[1] && (best = (e, Float64(La), Float64(Lb), Float64(dL)))
    end
    best
end

"""
    sp90_idle_unpowered(E) -> ElementModel

The element model of `PGOCS` rests idle elements in its state 0, which `ElementModel` defines as the heated state (arm
phase pi). With thousands of idle elements that is not acceptable for a thermo-optic switch, so here the two states are
exchanged: state 0, in which every idle element rests, is the unheated one (phase 0), and state 1 is heated. The leak
of an idle element is then (1 - 2 kappa)^2 and no longer the extinction floor.
"""
sp90_idle_unpowered(E::ElementModel) = ElementModel((E.t[2], E.t[1]), (E.leak[2], E.leak[1]))

"""
    sp90_driven(F, a, b) -> number of heated elements of the connection a -> b

With `sp90_idle_unpowered` the heated elements of a path are those whose state bit is 1: the ones in the binary
expansions of the two selector branches and of the two hub terminals.
"""
function sp90_driven(F::Fabric, a::Integer, b::Integer)
    _, ri, ro, ti, to = route(F, a, b)
    count_ones(ri) + count_ones(ro) + count_ones(ti) + count_ones(to)
end

"""
    sp90_power(F, perm, P_pi_mW) -> (total_W, driven, mean_per_path, max_per_path)

Heater power of the connections `perm` (0 = idle port) when every heated element takes `P_pi_mW` and nothing else is
powered.
"""
function sp90_power(F::Fabric, perm::AbstractVector{<:Integer}, P_pi_mW::Real)
    n = [sp90_driven(F, a, perm[a]) for a in 1:F.N if perm[a] != 0]
    isempty(n) && return (total_W = 0.0, driven = 0, mean_per_path = 0.0, max_per_path = 0)
    (total_W = sum(n) * P_pi_mW * 1e-3, driven = sum(n), mean_per_path = sum(n) / length(n), max_per_path = maximum(n))
end
