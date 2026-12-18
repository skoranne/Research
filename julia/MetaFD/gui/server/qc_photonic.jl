# Quantum computer page, part 2: compiler from the basis circuit (qc_qasm.jl) to dual-rail linear optics on LNOI,
# Clements decomposition, exact Fock-space simulation by permanents, noise / loss budget, MZI-phase grid rounding,
# netlist "metafd-photonic/1" and noise sidecar for the MINSPM hand-off.
#
# Component conventions (written into every netlist under "conventions"):
#   bs{eta}        on (m0, m1): [[√η, i√(1-η)], [i√(1-η), √η]]   (η = probability to stay in the same mode)
#   mzi{theta,phi} on (m0, m1): U = B·diag(e^{iθ},1)·B·diag(e^{iφ},1), B = bs(1/2)
#                  = i e^{iθ/2} [[e^{iφ} sin(θ/2), cos(θ/2)], [e^{iφ} cos(θ/2), -sin(θ/2)]]
#   ps{phi}        on (m): e^{iφ}
#   matrices act on mode amplitudes: output mode j gets Σ_i U[j,i] × input mode i (creation operators a_i† -> Σ_j U[j,i] a_j†).
#   Dual rail: qubit q uses rails (2q, 2q+1); |0⟩ = photon in rails[1], |1⟩ = photon in rails[2].
#   A phase applied to BOTH rails of one qubit is a global phase (every logical basis state has exactly one photon
#   per rail pair), so single-qubit gadgets emit only the relative phase on rail |1⟩.
# Functions take untyped circuit arguments (qc_qasm.jl is loaded after this file).

const QC_SQ13 = sqrt(1 / 3)
qc_bsm(η) = ComplexF64[sqrt(η) im*sqrt(1 - η); im*sqrt(1 - η) sqrt(η)]
qc_mzim(θ, φ; η1 = 0.5, η2 = 0.5) = qc_bsm(η2) * Diagonal(ComplexF64[cis(θ), 1]) * qc_bsm(η1) * Diagonal(ComplexF64[cis(φ), 1])

# ---------------------------------------------------------------- Knill heralded CZ (p = 2/27)
# 4-mode real orthogonal network on (c1, t1, a1, a2); one photon in each ancilla a1, a2; herald = one photon in each of
# a1, a2.  Conditional map on the |1⟩ rails = (√(2/27)) diag(1, 1, 1, -1).  (Knill, PRA 66, 052306 (2002).)  Found here by
# a numerical search over O(4) (max success 0.0740741 = 2/27) and identified in closed form; checked at load time.
const QC_KNILL = let a = sqrt(3 - sqrt(6)) / 3, b = sqrt(3 + sqrt(6)) / 3, c = sqrt((3 - sqrt(6)) / 2) / 3, d = sqrt((3 + sqrt(6)) / 2) / 3
    Float64[-1/3 -sqrt(2)/3 -sqrt(2)/3 2/3;
            sqrt(2)/3 -1/3 2/3 sqrt(2)/3;
            -a -b c -d;
            -b a d c]
end

# ---------------------------------------------------------------- permanents / Fock amplitudes
"Permanent by Ryser's formula with Gray code (k ≤ ~20)."
function qc_perm(M::AbstractMatrix{T}) where {T}
    n = size(M, 1)
    n == 0 && return one(ComplexF64)
    n == 1 && return ComplexF64(M[1, 1])
    rs = zeros(ComplexF64, n); tot = zero(ComplexF64); g = 0
    for k in 1:(1<<n)-1
        bit = trailing_zeros(k); gn = g ⊻ (1 << bit)
        sgn = (gn >> bit) & 1 == 1 ? 1 : -1
        @inbounds for i in 1:n; rs[i] += sgn * M[i, bit+1]; end
        g = gn
        p = one(ComplexF64)
        @inbounds for i in 1:n; p *= rs[i]; end
        tot += isodd(n - count_ones(g)) ? -p : p
    end
    tot
end
"Amplitude ⟨out|U|in⟩ for occupation lists given as mode index lists (repeated index = multiple photons)."
function qc_fock_amp(T::AbstractMatrix, inm::Vector{Int}, outm::Vector{Int})
    length(inm) == length(outm) || return 0.0im
    fact(v) = prod(factorial(count(==(m), v)) for m in unique(v); init = 1)
    qc_perm(T[outm .+ 1, inm .+ 1]) / sqrt(fact(inm) * fact(outm))
end

# ---------------------------------------------------------------- single-qubit gadgets
"""Decompose a 2x2 unitary U ∝ diag(1, e^{iδ}) · MZI(θ, φ) (up to a global phase).  Diagonal U -> (:ps, δ)."""
function qc_decompose_1q(U::AbstractMatrix; tol = 1e-12)
    nrm = sqrt(abs2(U[1, 1]) + abs2(U[1, 2]))
    s, c = abs(U[1, 1]) / nrm, abs(U[1, 2]) / nrm
    c < tol && return (kind = :ps, θ = 0.0, φ = 0.0, δ = qc_wrapp(angle(U[2, 2]) - angle(U[1, 1])))
    θ = 2atan(s, c)
    g = angle(im * cis(θ / 2))
    α = angle(U[1, 2]) - g
    φ = s > tol ? angle(U[1, 1]) - α - g : 0.0
    β = s > tol ? angle(U[2, 2]) - angle(-im * cis(θ / 2)) : angle(U[2, 1]) - g - φ
    (kind = :mzi, θ = θ, φ = qc_wrapp(φ), δ = qc_wrapp(β - α))
end
qc_wrapp(x) = (y = mod(x + π, 2π) - π; y <= -π + 1e-15 ? π : y)

# ---------------------------------------------------------------- Clements
"""qc_clements(U) -> (mzis, D): U = diag(e^{iD}) · Π MZI, mzis = [(m, θ, φ)] in TIME order acting on adjacent modes
(m, m+1) (0-based), each with the mzi convention above.  Clements et al., Optica 3, 1460 (2016)."""
function qc_clements(U0::AbstractMatrix)
    U = Matrix{ComplexF64}(U0); N = size(U, 1)
    R = Tuple{Int,Float64,Float64}[]; L = Tuple{Int,Float64,Float64}[]
    function rightnull!(r, a)          # null U[r,a] with M^† on columns (a, a+1), 1-based
        b = a + 1; ua, ub = U[r, a], U[r, b]
        θ = 2atan(abs(ub), abs(ua)); φ = (abs(ua) > 0 && abs(ub) > 0) ? angle(ua) - angle(-ub) : 0.0
        M = qc_mzim(θ, φ); U[:, [a, b]] = U[:, [a, b]] * M'
        push!(R, (a - 1, θ, φ))
    end
    function leftnull!(r, cidx)        # null U[r,c] with M on rows (r-1, r)
        a = r - 1; ua, ub = U[a, cidx], U[r, cidx]
        θ = 2atan(abs(ua), abs(ub)); φ = (abs(ua) > 0 && abs(ub) > 0) ? angle(ub) - angle(ua) : 0.0
        M = qc_mzim(θ, φ); U[[a, r], :] = M * U[[a, r], :]
        push!(L, (a - 1, θ, φ))
    end
    for i in 1:N-1
        if isodd(i)
            for j in 0:i-1; rightnull!(N - j, i - j); end
        else
            for j in 1:i; leftnull!(N + j - i, j); end
        end
    end
    D = angle.(diag(U))
    # U0 = L1^† … Lk^† D Rm … R1 ; move D to the left: M(θ,φ)^† diag(α,β) = diag(β-φ-γ, β-γ) M(θ, α-β), γ = π + θ
    mid = Tuple{Int,Float64,Float64}[]
    for (m, θ, φ) in reverse(L)
        α, β = D[m+1], D[m+2]; γ = π + θ
        D[m+1] = β - φ - γ; D[m+2] = β - γ
        push!(mid, (m, θ, qc_wrapp(α - β)))
    end
    # time order: R1..Rm, then mid reversed (M'_k … M'_1 with M'_1 applied last)
    vcat(R, mid), qc_wrapp.(D)
end
function qc_clements_reconstruct(mzis, D, N)
    T = Matrix{ComplexF64}(I, N, N)
    for (m, θ, φ) in mzis
        T[[m + 1, m + 2], :] = qc_mzim(θ, φ) * T[[m + 1, m + 2], :]
    end
    Diagonal(cis.(D)) * T
end
"Haar-random unitary (QR of a complex Gaussian matrix)."
function qc_haar(N, rng)
    Z = (randn(rng, N, N) .+ im .* randn(rng, N, N)) ./ sqrt(2)
    F = qr(Z); Q = Matrix(F.Q); R = F.R
    Q * Diagonal(sign.(diag(R)))
end

# ---------------------------------------------------------------- grid rounding (support preserving)
"""Round φ to the grid 2π/M.  SUPPORT-PRESERVING: a nonzero phase is never rounded to 0; a phase that would round to
0 is clamped to ±2π/M with its sign kept.  Returns (rounded, k)."""
function qc_round_phase(φ::Real, M::Integer; zero_tol = 1e-12)
    M >= 8 || throw(ArgumentError("phase grids start at 2π/8 (M ≥ 8), got M = $(M)"))
    x = qc_wrapp(φ); st = 2π / M
    abs(x) <= zero_tol && return (0.0, 0)
    k = round(Int, x / st)
    k == 0 && (k = x > 0 ? 1 : -1)
    k = mod(k + M ÷ 2, M) - M ÷ 2            # keep in (-M/2, M/2]
    k == -M ÷ 2 && (k = M ÷ 2)
    (k * st, k)
end

# ---------------------------------------------------------------- compiler
"""Post-selected (Ralph / Hofmann–Takeuchi) CZ gadgets compose only if their failure branches cannot be undone later.
A failure of a gadget on (a, b) leaves both photons in the rails of a OR of b (the dumps catch the rest); the final
coincidence filter rejects it unless a LATER two-qubit gadget path moves a photon between a and b again (leakage and
return).  Returns, for each gate, `true` if it is a two-qubit gate whose qubits are reconnected by later two-qubit gates
(conservative: graph connectivity of the later gates, ignoring time order within them).  Measurements are terminal and
mid-circuit reset is not supported, so nothing separates gadgets in time."""
function qc_return_paths(circ)
    n = circ.n; par = collect(0:n-1)
    find(x) = (while par[x+1] != x; par[x+1] = par[par[x+1]+1]; x = par[x+1]; end; x)
    unite(a, b) = (ra = find(a); rb = find(b); ra != rb && (par[ra+1] = rb))
    out = falses(length(circ.gates))
    for k in length(circ.gates):-1:1
        g = circ.gates[k]
        length(g.qubits) == 2 || continue
        a, b = g.qubits
        out[k] = find(a) == find(b)
        unite(a, b)
    end
    out
end
"Gadget scheme per gate for cz_kind = ralph | knill | auto (auto: Knill exactly where a post-selected gadget would have a return path)."
function qc_cz_kinds(circ, cz_kind)
    rp = qc_return_paths(circ)
    [length(g.qubits) == 2 ? (cz_kind == "auto" ? (rp[k] ? "knill" : "ralph") : cz_kind) : "" for (k, g) in enumerate(circ.gates)], rp
end

"""qc_photonic_compile(circ; cz_kind = "auto" | "ralph" | "knill", M = 0, round_gadgets = false, name) -> netlist Dict ("metafd-photonic/1").
`circ` is the AFTER-peephole basis circuit; every component carries "gadget_of" = 0-based index of its logical gate.
Grid M > 0 rounds (support-preserving) only the DAC-driven logical phases: the MZIs / phase shifters of single-qubit
gates, including the H pair that turns a CZ gadget into a CX. Gadget-internal phases (the Knill CZ mesh) are set at
fabrication / calibration and stay exact unless `round_gadgets = true` (the old behaviour, which breaks the heralded CZ).
Each rounded component carries "rounded" => true with <key>_k, <key>_exact and "M"."""
function qc_photonic_compile(circ; cz_kind::AbstractString = "auto", M::Integer = 0, name::AbstractString = "circuit",
                             round_gadgets::Bool = false)
    n = circ.n
    comps = Dict{String,Any}[]; gadgets = Dict{String,Any}[]
    nmodes = Ref(2n)
    add!(d) = (d["index"] = length(comps); d["order"] = length(comps); push!(comps, d); d["index"])
    rails(q) = [2q, 2q + 1]
    function addphase!(d, key, val; internal::Bool = false)
        if M > 0 && (!internal || round_gadgets)
            r, k = qc_round_phase(val, M); d[key] = r; d[key*"_k"] = k; d["M"] = M; d[key*"_exact"] = val; d["rounded"] = true
        else
            d[key] = val
        end
    end
    for q in 0:n-1
        add!(Dict{String,Any}("type" => "source", "modes" => [2q], "photons" => 1, "role" => "qubit",
                              "kind" => "heralded SPDC single photon", "logical" => "|0> of qubit $(q)"))
    end
    function oneq!(U, q, gi, label)
        dec = qc_decompose_1q(U)
        ids = Int[]
        if dec.kind == :mzi
            d = Dict{String,Any}("type" => "mzi", "modes" => rails(q), "gadget_of" => gi, "gate" => label)
            addphase!(d, "theta", dec.θ); addphase!(d, "phi", dec.φ); push!(ids, add!(d))
        end
        if abs(dec.δ) > 1e-12
            d = Dict{String,Any}("type" => "ps", "modes" => [2q + 1], "gadget_of" => gi, "gate" => label)
            addphase!(d, "phi", dec.δ); push!(ids, add!(d))
        end
        ids
    end
    pfac = 1.0
    hm = qc_matrix("h", Float64[])
    kinds, retp = qc_cz_kinds(circ, cz_kind)
    warns = String[]
    for (k, g) in enumerate(circ.gates)
        gi = k - 1
        if length(g.qubits) == 1
            ids = oneq!(qc_matrix(g.name, g.params), g.qubits[1], gi, g.name)
            push!(gadgets, Dict("gate_index" => gi, "gate" => g.name, "qubits" => g.qubits, "components" => ids,
                                "p_success" => 1.0, "kind" => "single-qubit"))
            continue
        end
        c, t = g.qubits
        ids = Int[]
        g.name == "cx" && append!(ids, oneq!(hm, t, gi, "cx:h"))
        kind = kinds[k]
        gad = Dict{String,Any}("gate_index" => gi, "gate" => g.name, "qubits" => g.qubits, "kind" => kind,
                               "return_path" => retp[k])
        if kind == "ralph" && retp[k]
            push!(warns, "gate $(gi) ($(g.name) q$(c),q$(t)): post-selected Ralph CZ with a later gadget path back between q$(c) and q$(t): failure branches can return to the one-photon-per-qubit pattern, so the whole-netlist post-selected state is wrong (grover2 all-Ralph F = 0.64; MINSPM synthetic CZ·CZ F = 0.31) although each gadget alone is exact. Use cz_kind = auto (heralded Knill gadgets here).")
        end
        if kind == "knill"
            a1 = nmodes[]; a2 = nmodes[] + 1; nmodes[] += 2
            for a in (a1, a2)
                push!(ids, add!(Dict{String,Any}("type" => "source", "modes" => [a], "photons" => 1, "role" => "ancilla",
                                                 "kind" => "heralded SPDC single photon", "gadget_of" => gi)))
            end
            modes = [2c + 1, 2t + 1, a1, a2]
            # Clements mesh of the 4x4 network on the listed modes (adjacency = list order)
            mz, D = qc_clements(QC_KNILL)
            for (m, θ, φ) in mz
                d = Dict{String,Any}("type" => "mzi", "modes" => [modes[m+1], modes[m+2]], "gadget_of" => gi, "gate" => "cz:knill-mesh")
                addphase!(d, "theta", θ; internal = true); addphase!(d, "phi", φ; internal = true); push!(ids, add!(d))
            end
            for (j, δ) in enumerate(D)
                abs(δ) > 1e-12 || continue
                d = Dict{String,Any}("type" => "ps", "modes" => [modes[j]], "gadget_of" => gi, "gate" => "cz:knill-mesh")
                addphase!(d, "phi", δ; internal = true); push!(ids, add!(d))
            end
            gad["herald"] = Dict("modes" => [a1, a2], "pattern" => [1, 1])
            gad["ancilla_photons"] = Dict("modes" => [a1, a2], "n" => [1, 1])
            gad["p_success"] = 2 / 27; pfac *= 2 / 27
        else
            vc = nmodes[]; vt = nmodes[] + 1; nmodes[] += 2
            push!(ids, add!(Dict{String,Any}("type" => "bs", "modes" => [2c, vc], "eta" => 1 / 3, "gadget_of" => gi, "gate" => "cz:ralph")))
            push!(ids, add!(Dict{String,Any}("type" => "bs", "modes" => [2t, vt], "eta" => 1 / 3, "gadget_of" => gi, "gate" => "cz:ralph")))
            push!(ids, add!(Dict{String,Any}("type" => "bs", "modes" => [2c + 1, 2t + 1], "eta" => 1 / 3, "gadget_of" => gi, "gate" => "cz:ralph")))
            gad["postselect"] = Dict("condition" => "exactly one photon in each of the rail pairs of qubits $(c) and $(t) (coincidence)",
                                     "vacuum_ancilla_modes" => [vc, vt])
            gad["p_success"] = 1 / 9; pfac *= 1 / 9
        end
        g.name == "cx" && append!(ids, oneq!(hm, t, gi, "cx:h"))
        gad["components"] = ids
        push!(gadgets, gad)
    end
    composes = isempty(warns)
    M > 0 && round_gadgets && any(==("knill"), kinds) &&
        push!(warns, "Knill mesh phases are generic angles; rounding them to the 2π/$(M) grid makes the heralded CZ inexact (round_gadgets = true; the default keeps gadget-internal phases exact)")
    for m in 0:nmodes[]-1
        role = m < 2n ? "readout" : any(gd -> haskey(gd, "herald") && m in gd["herald"]["modes"], gadgets) ? "herald" : "dump"
        add!(Dict{String,Any}("type" => "detector", "modes" => [m], "role" => role, "kind" => "threshold"))
    end
    Dict{String,Any}("schema" => "metafd-photonic/1", "name" => name, "n_qubits" => n, "modes" => nmodes[],
        "cz_kind" => cz_kind, "grid" => M > 0 ? Dict("M" => M, "step_rad" => 2π / M, "rule" => "support-preserving: nonzero phase never rounded to 0; would-be-0 clamps to ±2π/M with sign",
                               "round_gadgets" => round_gadgets,
                               "applies_to" => round_gadgets ? "every mzi/ps phase, including gadget-internal (Knill mesh) phases" :
                                               "logical (DAC-driven) phases only: mzi/ps of single-qubit gates and the cx:h pair; gadget-internal phases (gate cz:knill-mesh) are exact (fixed at fabrication / calibration)",
                               "marker" => "a rounded component has \"rounded\": true, <key>_k (integer step), <key>_exact and \"M\"; components without \"rounded\" carry exact phases") : nothing,
        "conventions" => Dict(
            "bs" => "on (m0,m1): [[sqrt(eta), i sqrt(1-eta)], [i sqrt(1-eta), sqrt(eta)]]",
            "mzi" => "on (m0,m1): B diag(e^{i theta},1) B diag(e^{i phi},1), B = bs(1/2) = i e^{i theta/2} [[e^{i phi} sin(theta/2), cos(theta/2)], [e^{i phi} cos(theta/2), -sin(theta/2)]]",
            "ps" => "e^{i phi} on the mode", "matrix_action" => "output mode j amplitude = sum_i U[j,i] input i",
            "dual_rail" => "|0> = rails[0], |1> = rails[1]; per-qubit common phases dropped (global phase)",
            "gadget_of" => "0-based index of the gate statement in <name>.after.qasm", "phases" => "radians",
            "order" => "components act in increasing \"order\" (= \"index\"): sources first, then gadgets in after.qasm gate order (each gadget's components in their listed order), detectors last; the transfer matrix is the product in this order",
            "gadget_qubits" => "gadget.qubits = after.qasm operand order; for cx it is [control, target] (cx = H_t · CZ · H_t, the H parts are the components with gate \"cx:h\"); cz is symmetric",
            "ralph" => "gadget kind ralph: bs(1/3) on [2c, vc], bs(1/3) on [2t, vt], bs(1/3) on [2c+1, 2t+1]; post-selection: one photon in each rail pair of c and t, vacuum on postselect.vacuum_ancilla_modes; p = 1/9",
            "knill" => "gadget kind knill: two ancilla sources (components with role \"ancilla\" and gadget_of = this gadget) put one photon each into herald.modes = [a1, a2]; the 4-mode network (Clements mesh of the Knill 2002 unitary) acts on modes [2c+1, 2t+1, a1, a2] in that order; success = herald.pattern[j] photons detected on herald.modes[j] (pattern [1, 1]) and one photon per qubit rail pair; p = 2/27, heralded (no other post-selection needed for this gadget)",
            "herald" => "gadget.herald = {\"modes\": [a1, a2], \"pattern\": [n1, n2]} (parallel lists); gadget.ancilla_photons = {\"modes\": [a1, a2], \"n\": [1, 1]} (the ancilla inputs)",
            "return_path" => "gadget.return_path = true: a later two-qubit gadget path reconnects this gadget's qubits; a post-selected (ralph) gadget with return_path does not compose (see netlist warnings)",
            "metafd_perm" => "not emitted: the compiler keeps the input qubit order. If ever emitted it reads `// metafd-perm: p0 p1 ... p(n-1)` (space-separated): before-qubit q is carried by after-wire p_q",
            "detectors" => "threshold (click / no click, not photon-number resolving), one per mode; role readout | herald | dump"),
        "logical" => [Dict("qubit" => q, "rails" => rails(q)) for q in 0:n-1],
        "components" => comps, "gadgets" => gadgets, "p_success_ideal" => pfac, "warnings" => warns,
        "postselection_composes" => composes,
        "photons" => sum(c["photons"] for c in comps if c["type"] == "source"))
end

# ---------------------------------------------------------------- transfer matrix and simulation
"""Linear transfer matrix of the netlist (N x N, sub-unitary with loss).  `noise` = nothing or a NamedTuple with
per-component arrays loss_db, sigma_phase, sigma_refl (indexed by component index + 1) and an rng."""
function qc_transfer(net; noise = nothing)
    N = net["modes"]; T = Matrix{ComplexF64}(I, N, N)
    for c in net["components"]
        ty = c["type"]; ty in ("mzi", "ps", "bs") || continue
        md = Int.(c["modes"]) .+ 1; k = c["index"] + 1
        sp = noise === nothing ? 0.0 : noise.sigma_phase[k]; sr = noise === nothing ? 0.0 : noise.sigma_refl[k]
        rn() = noise === nothing ? 0.0 : randn(noise.rng)
        loc = if ty == "mzi"
            qc_mzim(c["theta"] + sp * rn(), c["phi"] + sp * rn(); η1 = clamp(0.5 + sr * rn(), 0, 1), η2 = clamp(0.5 + sr * rn(), 0, 1))
        elseif ty == "ps"
            fill(cis(c["phi"] + sp * rn()), 1, 1)
        else
            qc_bsm(clamp(c["eta"] + sr * rn(), 0, 1))
        end
        T[md, :] = loc * T[md, :]
        if noise !== nothing && noise.loss_db[k] > 0
            T[md, :] .*= sqrt(10^(-noise.loss_db[k] / 10))
        end
    end
    T
end
qc_sources(net) = sort(reduce(vcat, [fill(c["modes"][1], c["photons"]) for c in net["components"] if c["type"] == "source"]; init = Int[]))
function qc_heralds(net)
    hm = Int[]
    for gd in net["gadgets"]
        haskey(gd, "herald") || continue
        for (m, k) in zip(gd["herald"]["modes"], gd["herald"]["pattern"]); append!(hm, fill(m, k)); end
    end
    hm
end
"Post-selected / heralded logical output amplitudes (2^n, index b = Σ r_q 2^q) from the transfer matrix."
function qc_logical_out(net, T)
    n = net["n_qubits"]; ins = qc_sources(net); hm = qc_heralds(net)
    ψ = zeros(ComplexF64, 1 << n)
    for b in 0:(1<<n)-1
        outm = vcat([2q + ((b >> q) & 1) for q in 0:n-1], hm)
        ψ[b+1] = qc_fock_amp(T, ins, sort(outm))
    end
    ψ
end
"(p_success, fidelity) of the post-selected output vs the ideal statevector ψ0 (normalised)."
function qc_pf(ψ, ψ0)
    p = sum(abs2, ψ)
    p < 1e-300 && return (0.0, 0.0)
    p, abs2(sum(conj.(ψ0) .* ψ)) / p
end

"""Distinguishable-photon post-selected density matrix (photons in orthogonal internal states): photon j -> slot σ(j)
(slot = qubit rail pair or herald mode); coherent over rail choices for a fixed σ.  Returns ρ (2^n x 2^n, unnormalised)."""
function qc_rho_distinguishable(net, T)
    n = net["n_qubits"]; ins = qc_sources(net); hm = qc_heralds(net)
    np_ = length(ins); slots = vcat([(:q, q) for q in 0:n-1], [(:h, m) for m in hm])
    length(slots) == np_ || return nothing
    np_ <= 8 || return nothing
    D = 1 << n; ρ = zeros(ComplexF64, D, D)
    perms = qc_permutations(np_)
    for σ in perms
        φ = zeros(ComplexF64, D)
        for b in 0:D-1
            a = one(ComplexF64)
            for j in 1:np_
                s = slots[σ[j]]
                mode = s[1] === :q ? 2s[2] + ((b >> s[2]) & 1) : s[2]
                a *= T[mode+1, ins[j]+1]
            end
            φ[b+1] = a
        end
        # identical herald slots (same mode twice) would need 1/k! – herald patterns here are single photons per mode
        ρ .+= φ * φ'
    end
    ρ
end
function qc_permutations(n)
    out = Vector{Int}[]
    function rec(p, rest)
        isempty(rest) && (push!(out, copy(p)); return)
        for (i, r) in enumerate(rest)
            push!(p, r); rec(p, [rest[1:i-1]; rest[i+1:end]]); pop!(p)
        end
    end
    rec(Int[], collect(1:n)); out
end

"Logical-level simulation of a netlist (any n ≤ 14): single-qubit gadgets from their components, CZ gadgets ideal."
function qc_netlist_logical(net)
    n = net["n_qubits"]; ψ = zeros(ComplexF64, 1 << n); ψ[1] = 1
    comps = net["components"]
    for gd in net["gadgets"]
        qs = Int.(gd["qubits"])
        if length(qs) == 1
            q = qs[1]; U = Matrix{ComplexF64}(I, 2, 2)
            for i in gd["components"]
                c = comps[i+1]
                loc = c["type"] == "mzi" ? qc_mzim(c["theta"], c["phi"]) : ComplexF64[1 0; 0 cis(c["phi"])]
                U = loc * U
            end
            qc_apply!(ψ, U, [q])
        else
            c, t = qs
            # gadget = (h-part) CZ (h-part) for cx: recover the single-qubit parts from the mzi/ps on the target rails
            pre = Matrix{ComplexF64}(I, 2, 2); post = Matrix{ComplexF64}(I, 2, 2); seen = false
            for i in gd["components"]
                cc = comps[i+1]
                if get(cc, "gate", "") == "cx:h"
                    loc = cc["type"] == "mzi" ? qc_mzim(cc["theta"], cc["phi"]) : ComplexF64[1 0; 0 cis(cc["phi"])]
                    seen ? (post = loc * post) : (pre = loc * pre)
                elseif !seen && cc["type"] != "source"
                    seen = true
                end
            end
            qc_apply!(ψ, pre, [t])
            qc_apply!(ψ, qc_matrix("cz", Float64[]), [c, t])
            qc_apply!(ψ, post, [t])
        end
    end
    ψ
end

# ---------------------------------------------------------------- noise budget
const QC_NOISE_DEFAULTS = Dict{String,Any}(
    "loss_db_mzi" => 0.1, "loss_db_ps" => 0.02, "loss_db_bs" => 0.05, "wg_db_per_cm" => 0.1, "len_cm_per_component" => 0.03,
    "coupler_db" => 1.5, "sigma_phase" => 0.01, "sigma_refl" => 0.005,
    "eta_det" => 0.9, "eta_herald" => 0.8, "mu" => 0.01, "V" => 0.97, "dark" => 1e-6, "n_traj" => 200)

"Per-component sidecar from the budget (loss_db includes the waveguide length of the component)."
function qc_noise_sidecar(net, b)
    comps = Dict{String,Any}()
    wg = b["wg_db_per_cm"] * b["len_cm_per_component"]
    for c in net["components"]
        ty = c["type"]
        ty in ("mzi", "ps", "bs") || continue
        L = ty == "mzi" ? b["loss_db_mzi"] : ty == "ps" ? b["loss_db_ps"] : b["loss_db_bs"]
        comps[string(c["index"])] = Dict("loss_db" => L + wg, "sigma_phase" => ty == "bs" ? 0.0 : b["sigma_phase"],
                                         "sigma_refl" => ty == "ps" ? 0.0 : b["sigma_refl"])
    end
    Dict("schema" => "metafd-photonic-noise/1", "name" => net["name"], "components" => comps,
         "globals" => Dict("eta_det" => b["eta_det"], "eta_herald" => b["eta_herald"], "mu" => b["mu"], "V" => b["V"],
                           "dark" => b["dark"], "coupler_db" => b["coupler_db"]),
         "model" => Dict(
            "loss_db" => "per component, applied to EVERY mode the component acts on (both arms, including the vacuum-ancilla arm of a Ralph bs and the ancilla modes of a Knill mesh); includes waveguide dB/cm x length",
            "sigma_phase" => "rad, Gaussian, independent per phase (theta and phi of an mzi, phi of a ps)",
            "sigma_refl" => "absolute Gaussian error of eta; for an mzi the two internal 50:50 splitters are INDEPENDENT; for a bs on its eta",
            "coupler_db" => "per facet; every photon (qubit and ancilla) crosses 2 facets (in + out): factor 10^(-2 coupler_db/10) per photon",
            "eta_det" => "detector efficiency, once per photon",
            "eta_herald" => "source heralding efficiency P(photon present | herald click), once per source photon (qubit and ancilla sources)",
            "mu" => "mean number of pairs per pump pulse per source; given a herald the probability of an extra pair is ≈ mu (thermal statistics, mu << 1); with threshold detectors such events are not rejected: fidelity factor (1 - mu)^N",
            "V" => "HOM visibility of two independent sources = Tr(rho_a rho_b) (mixed / impure photons); used as the mixture weight of the indistinguishable component (V, not sqrt V); MetaFD applies V^(N-1) to the whole netlist",
            "dark" => "dark-count probability per detector per gate window",
            "detectors" => "threshold"),
         "notes" => "loss_db per component (incl. waveguide dB/cm x length); sigma_phase rad (Gaussian, per phase); sigma_refl absolute error of eta for bs and for each internal 50:50 bs of an mzi (independent)")
end
function qc_noise_arrays(net, side, rng)
    K = length(net["components"])
    L = zeros(K); sp = zeros(K); sr = zeros(K)
    for (k, v) in side["components"]
        i = parse(Int, k) + 1
        L[i] = v["loss_db"]; sp[i] = v["sigma_phase"]; sr[i] = v["sigma_refl"]
    end
    (loss_db = L, sigma_phase = sp, sigma_refl = sr, rng = rng)
end

"""Noise Monte Carlo (n_qubits ≤ 4, photons ≤ 12): per trajectory sample phase / reflectivity errors, include component
losses, exact permanents -> post-selected p and fidelity.  Global factors: detector / herald / coupler efficiencies
(p_success × η^N), HOM visibility (mixture of indistinguishable and fully distinguishable photons with weight
V^(N-1)), multi-pair μ (threshold detectors: F × (1-μ)^N_src), dark counts (false-coincidence fraction)."""
function qc_noise_mc(net, ψ0, b; seed = 1)
    n = net["n_qubits"]; N = net["photons"]
    rng = MersenneTwister(seed)
    side = qc_noise_sidecar(net, b)
    nz = qc_noise_arrays(net, side, rng)
    ntraj = clamp(round(Int, b["n_traj"]), 1, 5000)
    ps = Float64[]; Fs = Float64[]
    for _ in 1:ntraj
        T = qc_transfer(net; noise = nz)
        p, F = qc_pf(qc_logical_out(net, T), ψ0)
        push!(ps, p); push!(Fs, F)
    end
    T0 = qc_transfer(net)
    ψn = qc_logical_out(net, T0); p0, F0 = qc_pf(ψn, ψ0)
    V = b["V"]; w = V^(max(N - 1, 0))
    ρd = qc_rho_distinguishable(net, T0)
    Fv = if ρd === nothing
        w + (1 - w) * 0.5      # crude when too many photons for the labelled-photon sum
    else
        ρi = ψn * ψn'; ρ = w .* ρi .+ (1 - w) .* ρd
        real(ψ0' * ρ * ψ0) / real(tr(ρ)) / max(F0, 1e-300)
    end
    ηc = 10^(-b["coupler_db"] / 10)
    glob = (b["eta_det"] * b["eta_herald"] * ηc^2)^N
    Fmu = (1 - b["mu"])^N
    ptrue = mean_(ps) * glob
    pfalse = (2net["modes"]) * b["dark"] * mean_(ps) * (b["eta_det"] * b["eta_herald"] * ηc^2)^(N - 1)
    Fdark = ptrue / (ptrue + pfalse)
    Fm = mean_(Fs); sd = ntraj > 1 ? sqrt(sum(abs2, Fs .- Fm) / (ntraj - 1)) : 0.0
    fac = Fv * Fmu * Fdark
    Dict("fidelity_mean" => Fm * fac, "fidelity_ci" => [(Fm - 1.96sd / sqrt(ntraj)) * fac, (Fm + 1.96sd / sqrt(ntraj)) * fac],
         "fidelity_phase_loss_only" => Fm, "fidelity_nominal" => F0, "p_success_nominal" => p0,
         "p_success_mean_chip" => mean_(ps), "p_success" => ptrue, "n_traj" => ntraj,
         "factors" => Dict("distinguishability" => Fv, "multipair" => Fmu, "dark" => Fdark, "global_efficiency" => glob,
                           "V_weight" => w),
         "photons" => N)
end
mean_(v) = isempty(v) ? NaN : sum(v) / length(v)

# ---------------------------------------------------------------- other modalities (generic literature-typical numbers)
const QC_MODALITIES = [
    Dict{String,Any}("id" => "sc", "name" => "Superconducting transmons (linear / heavy-hex NN)", "native" => "rz (virtual), sx, x, cz/ecr",
                     "e1" => 2.5e-4, "e2" => 5e-3, "ero" => 1e-2, "t1q_ns" => 35, "t2q_ns" => 300, "T2_us" => 100, "connectivity" => "line"),
    Dict{String,Any}("id" => "ion", "name" => "Trapped ions (all-to-all)", "native" => "rz, r(θ,φ), MS / rzz",
                     "e1" => 1e-4, "e2" => 2e-3, "ero" => 3e-3, "t1q_ns" => 10_000, "t2q_ns" => 200_000, "T2_us" => 1e6, "connectivity" => "all"),
    Dict{String,Any}("id" => "atom", "name" => "Neutral atoms (Rydberg CZ, reconfigurable)", "native" => "rz, r(θ,φ), cz",
                     "e1" => 5e-4, "e2" => 5e-3, "ero" => 1e-2, "t1q_ns" => 500, "t2q_ns" => 500, "T2_us" => 1e6, "connectivity" => "all")]

"Gate counts / depth / fidelity estimate for one modality from the basis circuit."
function qc_modality_estimate(circ, m)
    n1 = count(g -> length(g.qubits) == 1 && !(g.name in ("z", "s", "sdg", "t", "tdg", "rz")), circ.gates)   # physical 1q pulses
    nz = count(g -> g.name in ("z", "s", "sdg", "t", "tdg", "rz"), circ.gates)
    n2 = count(g -> length(g.qubits) == 2, circ.gates)
    ncx = count(g -> g.name == "cx", circ.gates)
    swaps = 0
    if m["connectivity"] == "line"
        for g in circ.gates
            length(g.qubits) == 2 && (swaps += max(0, abs(g.qubits[1] - g.qubits[2]) - 1) * 2)
        end
    end
    virt_z = m["id"] == "sc"
    p1 = n1 * (m["id"] == "sc" ? 2 : 1) + 2ncx + (virt_z ? 0 : nz)       # h ≈ 2 sx-type pulses on SC; cx = cz + 2 h-like
    p2 = n2 + 3swaps
    depth = qc_depth(circ) + 3swaps
    tns = depth * max(m["t1q_ns"], m["t2q_ns"])
    F = (1 - m["e1"])^p1 * (1 - m["e2"])^p2 * (1 - m["ero"])^circ.n * exp(-circ.n * tns / (m["T2_us"] * 1e3))
    Dict("id" => m["id"], "name" => m["name"], "native" => m["native"], "oneq" => p1, "twoq" => p2, "swaps" => swaps,
         "depth" => depth, "time_us" => tns / 1e3, "fidelity" => F)
end
