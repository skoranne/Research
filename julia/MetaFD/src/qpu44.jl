# PRAMATRA 4x4: a chip of 16 qubit sites on a square grid. Needs qpuopt.jl (and the studio's QASM reader), QPUClock, TileTune.
#
# Hardware model. Each site is one lane: a delay loop that holds the photon of its present node, a GHZ source that makes the node's photons (and leaves, qpuleaf.jl), a read tile and detectors. A link tile sits on each of the 24 edges of
# the grid, so a controlled sign is possible only between neighbours; anything else needs SWAPs (three controlled signs each). The grid of link tiles is planar, but the photons of the four inner sites must cross a link guide on
# their way to the edge (fibre and detectors sit at the edge).
# Loss of one photon is the product of its parts (published numbers, arXiv 2404.17570, unless noted): see `loss_budget`.
using LinearAlgebra
"Grid of rows x cols sites, numbered row by row from 0; edges between neighbours."
struct Grid; rows::Int; cols::Int; end
sites(g::Grid) = g.rows * g.cols
xy(g::Grid, s) = (s ÷ g.cols, s % g.cols)
adjacent(g::Grid, a, b) = (p = xy(g, a); q = xy(g, b); abs(p[1] - q[1]) + abs(p[2] - q[2]) == 1)
edges(g::Grid) = [(a, b) for a in 0:sites(g)-1 for b in a+1:sites(g)-1 if adjacent(g, a, b)]
inner(g::Grid, s) = (p = xy(g, s); 0 < p[1] < g.rows - 1 && 0 < p[2] < g.cols - 1)
"Next site on a shortest path from a to b (rows first)."
step_to(g::Grid, a, b) = (p = xy(g, a); q = xy(g, b); p[1] != q[1] ? a + g.cols * sign(q[1] - p[1]) : a + sign(q[2] - p[2]))

"""Loss of one photon from source to detector, by part (fractions). mm: guide length on the chip; delay_ns: time it waits in fibre (1e-5 per ns, from 0.2 dB/km); fast: it passes a fast electro-optic phase shifter (read tile).
Parts: chip-fibre crossings (out and back in for each delay: 120 mdB each), detector (median 93.4 %), couplers (0.5 mdB per column passed, 7 columns for a tunable link tile), crossings (1.6 mdB), SiN guide 0.39 dB/m (multimode),
barium titanate shifter 100 mdB."""
function loss_budget(; inner_site = false, delays = 1, delay_ns = 40.0, mm = 10.0, fast = true, fibre_mdB = 120.0, detector = 0.934, coupler_mdB = 0.5, columns = 7 + 3, crossing_mdB = 1.6, guide_dB_m = 0.39, eo_mdB = 100.0)
    dB = Dict("chip-fibre" => 2delays * fibre_mdB / 1000, "couplers" => columns * coupler_mdB / 1000, "crossings" => (inner_site ? 2 : 0) * crossing_mdB / 1000, "guides" => guide_dB_m * mm / 1000, "fast shifter" => fast ? eo_mdB / 1000 : 0.0)
    part = Dict(k => 1 - 10^(-v / 10) for (k, v) in dB); part["detector"] = 1 - detector; part["fibre delay"] = 1 - (1 - 1e-5)^(delays * delay_ns)
    (total = 1 - prod(1 - v for v in values(part)), parts = sort(collect(part); by = x -> -x[2]))
end

"""route_qasm(src, g; place) -> (qasm, info): the program on the sites of the grid. Gates are lowered to one-qubit gates and cx/cz; a two-qubit gate between sites that are not neighbours moves its first qubit along a shortest path
with SWAPs (three cx each) until they are. Measurements go to the same classical bits, so the readout distribution does not change. place[q+1] = site of logical qubit q at the start (default: greedy by interaction)."""
function route_qasm(src, g::Grid; place = nothing)
    raw = Any[]; c = qc_parse(src; maxq = sites(g), ops = raw); n = c.n; n <= sites(g) || throw(ApiError(400, "$n qubits do not fit on $(g.rows) x $(g.cols) sites")); ops = QOP[]
    for o in raw
        x = (kind = o[1], g = nothing, q = o[1] == "gate" ? -1 : Int(o[2]), c = o[1] == "measure" ? Int(o[3]) : -1, cond = o[end-1], val = BigInt(o[end])); o[1] == "gate" || (push!(ops, x); continue)
        for l in qc_lower(c.gates[o[2]]); push!(ops, (; x..., g = l)); end
    end
    pos = place === nothing ? greedy_place(ops, n, g) : copy(place); out = QOP[]; swaps = 0
    for o in ops
        if o.kind != "gate"; push!(out, (; o..., q = pos[o.q+1])); continue; end
        q = o.g.qubits
        if length(q) == 2
            hops = 0
            while !adjacent(g, pos[q[1]+1], pos[q[2]+1])
                (hops += 1) > g.rows + g.cols && error("route_qasm: no path between sites $(pos[q[1]+1]) and $(pos[q[2]+1]) (qubits $q, places $pos)"); a = pos[q[1]+1]; b = step_to(g, a, pos[q[2]+1]); for (u, v) in ((a, b), (b, a), (a, b)); push!(out, qo_gate("cx", u, v; like = o)); end; swaps += 1
                k = findfirst(==(b), pos); pos[q[1]+1] = b; k === nothing || (pos[k] = a)
            end
        end
        push!(out, (; o..., g = QcGate(o.g.name, [pos[x+1] for x in q], o.g.params)))
    end
    c2 = (; qregs = [("s", 0, sites(g))], cregs = c.cregs); (qasm = qo_write(out, c2), info = (swaps = swaps, two_qubit = qo_links(out), place = pos))
end
"Start places: the qubit with most partners in the middle, then each next qubit next to the partners it has most gates with."
function greedy_place(ops, n, g::Grid)
    w = zeros(Int, n, n); for o in ops; if o.kind == "gate" && length(o.g.qubits) == 2; a, b = o.g.qubits .+ 1; w[a, b] += 1; w[b, a] += 1; end; end
    pos = fill(-1, n); free = Set(0:sites(g)-1); mid = (g.rows ÷ 2) * g.cols + g.cols ÷ 2; dist(a, b) = (p = xy(g, a); q = xy(g, b); abs(p[1] - q[1]) + abs(p[2] - q[2]))
    for q in sortperm([-sum(w[i, :]) for i in 1:n]; alg = MergeSort)
        cost(s) = sum(w[q, j] * dist(s, pos[j]) for j in 1:n if pos[j] >= 0; init = 0) * 100 + dist(s, mid); s = argmin(cost, collect(free)); pos[q] = s; delete!(free, s)
    end
    pos
end
"Controlled signs of a plan that join sites that are not neighbours (must be empty after route_qasm)."
grid_violations(pl, g::Grid) = [(o.q - 1, o.r - 1) for o in pl.ops if o.kind === :cz && !adjacent(g, o.q - 1, o.r - 1)]

# ------------------------------------------------------------------ lookahead router + PG-OCS all-to-all + Sinai QRNG + <$20k BOM
"""route_qasm_opt(src, g::Grid; cancel = true) -> (qasm, info): SABRE-style lookahead SWAP router on the 4x4 grid with optional post-routing adjacency-preserving CNOT cancellation.
Pass `cancel = false` for identity-chain link benchmarks (e.g. `cz^(2n)`) so benchmark gates are not cancelled away!"""
function route_qasm_opt(src, g::Grid; cancel::Bool = true)
    raw = Any[]; c = qc_parse(src; maxq = sites(g), ops = raw); n = c.n; n <= sites(g) || throw(ApiError(400, "$n qubits do not fit on $(g.rows) x $(g.cols) sites"))
    ops = QOP[]
    for o in raw
        x = (kind = o[1], g = nothing, q = o[1] == "gate" ? -1 : Int(o[2]), c = o[1] == "measure" ? Int(o[3]) : -1, cond = o[end-1], val = BigInt(o[end]))
        o[1] == "gate" || (push!(ops, x); continue)
        for l in qc_lower(c.gates[o[2]]); push!(ops, (; x..., g = l)); end
    end
    dist(a, b) = (p = xy(g, a); q = xy(g, b); abs(p[1] - q[1]) + abs(p[2] - q[2]))
    # Candidate initial placements: greedy_place + alternative center seeds
    w = zeros(Int, n, n); for o in ops; if o.kind == "gate" && length(o.g.qubits) == 2; a, b = o.g.qubits .+ 1; w[a, b] += 1; w[b, a] += 1; end; end
    function place_from(mid)
        pos = fill(-1, n); free = Set(0:sites(g)-1)
        for q in sortperm([-sum(w[i, :]) for i in 1:n]; alg = MergeSort)
            cost(s) = sum(w[q, j] * dist(s, pos[j]) for j in 1:n if pos[j] >= 0; init = 0) * 100 + dist(s, mid)
            s = argmin(cost, collect(free)); pos[q] = s; delete!(free, s)
        end; pos
    end
    starts = [greedy_place(ops, n, g), place_from(5), place_from(6), place_from(9)]
    # Precompute future 2-qubit gates for lookahead scoring
    two_idx = [i for (i, o) in enumerate(ops) if o.kind == "gate" && length(o.g.qubits) == 2]
    function run_from(init_pos)
        pos = copy(init_pos); out = QOP[]; swaps = 0; tptr = 1
        for (idx, o) in enumerate(ops)
            if o.kind != "gate"; push!(out, (; o..., q = pos[o.q + 1])); continue; end
            q = o.g.qubits
            if length(q) == 2
                while tptr <= length(two_idx) && two_idx[tptr] <= idx; tptr += 1; end
                fut = two_idx[tptr:min(length(two_idx), tptr + 7)]
                hops = 0
                while !adjacent(g, pos[q[1] + 1], pos[q[2] + 1])
                    (hops += 1) > 2(g.rows + g.cols) && error("route_qasm_opt: routing stuck")
                    p1, p2 = pos[q[1]+1], pos[q[2]+1]; cur_d = dist(p1, p2)
                    # Evaluate every adjacent swap on p1 or p2 that strictly reduces dist(p1, p2)
                    best_sc = (typemax(Int), typemax(Int)); best_mv = (p1, step_to(g, p1, p2), 1)
                    for (side, u, other) in ((1, p1, p2), (2, p2, p1))
                        for v in 0:sites(g)-1
                            adjacent(g, u, v) && dist(v, other) < cur_d || continue
                            # Simulate swap (u, v) on pos and score lookahead distance
                            k = findfirst(==(v), pos); pos[q[side]+1] = v; k === nothing || (pos[k] = u)
                            sc = 0
                            for (wi, fi) in enumerate(fut)
                                fq = ops[fi].g.qubits; sc += (9 - wi) * dist(pos[fq[1]+1], pos[fq[2]+1])
                            end
                            pos[q[side]+1] = u; k === nothing || (pos[k] = v)
                            key_ = (sc, dist(v, 5))
                            key_ < best_sc && ((best_sc, best_mv) = (key_, (u, v, side)))
                        end
                    end
                    ua, ub, side = best_mv
                    for (p_, q_) in ((ua, ub), (ub, ua), (ua, ub)); push!(out, qo_gate("cx", p_, q_; like = o)); end
                    swaps += 1; displaced = findfirst(==(ub), pos); pos[q[side]+1] = ub; displaced !== nothing && (pos[displaced] = ua)
                end
            end
            push!(out, (; o..., g = QcGate(o.g.name, [pos[x+1] for x in q], o.g.params)))
        end
        # Adjacent inverse/phase cancellation preserves exact grid adjacency (only removes/merges existing neighbour gates)
        cancel && (out = qo_cancel(out))
        (out = out, swaps = swaps, two_qubit = qo_links(out), place = pos)
    end
    best = run_from(starts[1])
    for st in starts[2:end]; cand = run_from(st); cand.two_qubit < best.two_qubit && (best = cand); end
    c2 = (; qregs = [("s", 0, sites(g))], cregs = c.cregs)
    (qasm = qo_write(best.out, c2), info = (swaps = best.swaps, two_qubit = best.two_qubit, place = best.place))
end

"""loss_budget_arch(arch; ...) -> NamedTuple: photon loss breakdown across four PRAMATRA 4x4 hardware architectures:
  :grid_today   — nearest-neighbor 4x4, published parts (arXiv 2404.17570), link vs read photon separated (link photons bypass fast EO shifters)
  :pgocs_target — 4x4 with our 4-stage WINC PG-OCS optical switch (0.032 dB/stage, pg_ocs.tex -> 0 SWAPs!), waveguide-integrated SNSPD (98 %), single recirculating fibre loop (two-tip taper 0.10 dB)
  :pgocs_sin    — same PG-OCS 4x4 using an ultra-low-loss Si3N4 on-chip spiral delay (10 ns = 1.5 m at 0.05 dB/m -> 0.075 dB, ZERO chip-fibre crossings!)
  :proto_810nm  — <20k USD room-temperature 810 nm Si3N4 MPW + Si-SPAD (62 % QE) benchtop 4x4 demonstrator."""
function loss_budget_arch(arch::Symbol; role::Symbol = :link, inner_site::Bool = false)
    if arch === :grid_today
        # Published PsiQuantum parts (arXiv 2404.17570); link photons do NOT traverse fast EO shifters (only read photons do)
        return loss_budget(; inner_site, delays = 1, delay_ns = 40.0, fast = (role === :read))
    elseif arch === :pgocs_target
        # 4-stage WINC MZI PG-OCS (4 * 0.032 = 0.128 dB from pg_ocs.tex), waveguide-integrated SNSPD (98 %), two-tip facet (100 mdB), boosted tile (5 columns)
        dB = Dict("chip-fibre (2-tip)" => 2 * 0.10, "PG-OCS (4 WINC stages)" => 4 * 0.032, "couplers (link/read)" => (role === :link ? 5 : 2) * 0.0005,
                  "crossings (SiN 1.4um)" => 4 * 0.0003, "guides (SiN 10 mm)" => 0.0002, "fast EO shifter" => role === :read ? 0.08 : 0.0)
        part = Dict(k => 1 - 10^(-v / 10) for (k, v) in dB); part["detector (wg-SNSPD)"] = 1 - 0.98; part["fibre delay (40 ns)"] = 1 - (1 - 1e-5)^40
        return (total = 1 - prod(1 - v for v in values(part)), parts = sort(collect(part); by = x -> -x[2]))
    elseif arch === :pgocs_sin
        # All-on-chip SiN spiral delay (10 ns = 1.5 m at 0.05 dB/m = 0.075 dB; zero chip-fibre loss!) + waveguide SNSPD (98 %) + PG-OCS
        dB = Dict("SiN spiral delay (10 ns)" => 0.075, "PG-OCS (4 WINC stages)" => 4 * 0.032, "couplers" => 5 * 0.0005,
                  "crossings (SiN)" => 4 * 0.0003, "fast EO shifter" => role === :read ? 0.08 : 0.0)
        part = Dict(k => 1 - 10^(-v / 10) for (k, v) in dB); part["detector (wg-SNSPD)"] = 1 - 0.98
        return (total = 1 - prod(1 - v for v in values(part)), parts = sort(collect(part); by = x -> -x[2]))
    elseif arch === :proto_810nm
        # <20k USD benchtop 810 nm Si3N4 MPW + room-temp Si-SPAD array (62 % QE, zero cryostat!)
        dB = Dict("fibre-SiN edge coupler (2x)" => 2 * 0.80, "SiN 4-stage thermal OCS" => 0.40, "SiN waveguides + couplers" => 0.25,
                  "bandpass filter (3 nm)" => 0.30, "fast EOM (read ch)" => role === :read ? 0.80 : 0.0)
        part = Dict(k => 1 - 10^(-v / 10) for (k, v) in dB); part["Si-SPAD (810 nm, room-T)"] = 1 - 0.62
        return (total = 1 - prod(1 - v for v in values(part)), parts = sort(collect(part); by = x -> -x[2]))
    else
        throw(ArgumentError("unknown architecture: $arch"))
    end
end

"Co-integrated Hexagonal Sinai Billiard PIC QRNG specification (from Research/LaTeX/billiards_pic.tex) for Bell/CHSH basis selection and Pauli twirling."
sinai_qrng_spec() = (
    geometry = "Regular hexagon (side a = 30 um) with centred dispersing disc r = 0.76 a = 22.8 um (strictly > 3/4 a horizon theorem; <= 3 wall hits between disc visits)",
    platform = "Si3N4 core (0.5 um film, neff = 1.8718, ng = 2.139; die 2.10 x 1.49 mm = 3.1 mm^2, directly co-integrable on PRAMATRA SiN PICs)",
    keying = "Equiprobable 4-bit APSK (amplitude rings x phase sectors) read by 90-deg optical hybrids + balanced PDs",
    min_entropy_bits_per_symbol = 3.27,
    temp_range_bits = (3.19, 3.31),
    rate_gbps = 16.0,
    energy_pj_per_bit = 15.0,
    laser_power_mW = 10.0,
    roles_in_qpu = [
        "Spacelike/independent random basis selection for CHSH and Mermin Bell-inequality certification",
        "Randomized compiling (Pauli twirling) converting coherent FDTD phase/coupler bias into stochastic Pauli noise for QEC",
        "Device-specific PUF attestation / session key seeding (cavity speckle key)"
    ]
)

"Itemized <20,000 USD Phase-1A Bill of Materials for a practical room-temperature 810 nm Si3N4 2-photon PRAMATRA prototype (single-pair HOM, link-tile fidelity, and Bell/CHSH benchtop validation using a single VHG CW 405 nm pump + 1 ppKTP crystal + 4x 62%-QE reach-through Si-SPADs + passive Si3N4 MPW). Note: 4-photon independent-source fusion/GHZ-3 requires upgrading to a sub-ps mode-locked pump (see `bom_4photon_upgrade()`) because a narrow-linewidth CW/100 ps diode with 3 nm filters yields heralded spectral purity ~0.003."
function bom_20k()
    items = [
        (subsystem = "Photonic IC (Passive Si3N4 MPW)", part = "5 x 5 mm passive Si3N4 + TiN thermal-heater MPW shuttle block (Ligentec AN150/AN800 or Cornerstone/ANT): Benes 4x4 OCS + passive path-matched link tile + Grice 8-mode tile + PCM + V-groove fibre-array attach (passive/thermal only; hybrid EO & PD QRNG require custom options)", vendor = "Ligentec / Cornerstone / ANT MPW", qty = 1, unit_usd = 4800, total_usd = 4800),
        (subsystem = "Pump Laser (CW 2-Photon SPDC)", part = "405 nm VHG-stabilized single-frequency CW diode laser (40–100 mW, <1 MHz linewidth) + current/TEC controller (Phase-1A single-pair 2-photon HOM & Bell/CHSH; 4-photon independent-source interference requires sub-ps mode-locked pump)", vendor = "Thorlabs / Ondax / Coherent OEM", qty = 1, unit_usd = 1400, total_usd = 1400),
        (subsystem = "Entangled Photon Source (1x ppKTP)", part = "1x Type-II ppKTP crystal (10 mm, 405->810 nm degenerate, temperature-tuned oven) + dichroics + 3 nm bandpass filters + PM fibre collimators (single degenerate pair source for 2-photon validation)", vendor = "Raicol / Castech + Semrock + Thorlabs", qty = 1, unit_usd = 1550, total_usd = 1550),
        (subsystem = "Single-Photon Detectors (4 ch Si-SPAD)", part = "4x fibre-coupled reach-through Si-SPAD modules (810 nm QE ~62 %, <60 ps jitter, <200 cps dark, ZERO cryostat; OEM module pricing ~USD 1,850/ch for 4-channel 2-photon link/CHSH readout; note free-space CMOS arrays like SPAD23 have ~10–15 % PDE at 810 nm)", vendor = "Excelitas SPCM-AQRH OEM / Laser Components COUNT / MPD", qty = 4, unit_usd = 1850, total_usd = 7400),
        (subsystem = "Clocked FPGA + TDC Controller", part = "Xilinx Kintex-7 / Zynq FPGA board (Genesys 2 / XEM7310) running carry-chain TDC (<80 ps bin) + clocked PRAMATRA feed-forward FSM + USB/Ethernet .qpue telemetry", vendor = "Digilent / Opal Kelly", qty = 1, unit_usd = 1100, total_usd = 1100),
        (subsystem = "Phase-Shifter DAC Drivers", part = "32-ch 16-bit DAC driver boards (2x TI DAC81416 EVM + op-amp current buffers for thermal MZI heaters on PIC, 16-bit grid 2pi/65536)", vendor = "Texas Instruments / custom 4-layer PCB", qty = 2, unit_usd = 350, total_usd = 700),
        (subsystem = "Benchtop EO Feed-Forward (Off-Chip)", part = "810 nm fibre-coupled LiNbO3 electro-optic phase modulator + RF driver (off-chip benchtop dynamic feed-forward for iterative QPE / teleportation)", vendor = "AdvR / iXblue / Thorlabs", qty = 1, unit_usd = 1400, total_usd = 1400),
        (subsystem = "Optical Delays & PM Interconnect", part = "PM780-HP fibre delay coils (10–40 ns), FC/APC mating sleeves, manual polarization paddles, 2x2 fibre beam splitters (Phase-0 benchtop test)", vendor = "Thorlabs / OZ Optics", qty = 1, unit_usd = 500, total_usd = 500),
        (subsystem = "Optomechanics & Thermal Control", part = "600 x 900 mm optical breadboard, 3-axis fibre-array stage, Peltier TEC mount + PID controller for PIC & ppKTP stabilization", vendor = "Thorlabs / Arroyo Instruments", qty = 1, unit_usd = 500, total_usd = 500),
    ]
    total = sum(x.total_usd for x in items)
    # Realistic 810 nm single-pair (2-photon) coincidence calculation:
    # Pair rate from 1x ppKTP source ~ 2.0e5 pairs/s at 15 mW CW pump; single-photon system transmission eta_tot = 1 - loss_budget_arch(:proto_810nm).total
    eta = 1 - loss_budget_arch(:proto_810nm; role = :link).total
    pair_rate = 2.0e5 # Hz from 1 ppKTP crystal
    two_fold_Hz = pair_rate * eta^2
    # 4-photon pulsed rate is ONLY physically achievable with the Phase-1B sub-ps mode-locked pump upgrade (80 MHz, tau_p ~ 150 fs -> spectral purity > 0.96);
    # kept here for reference alongside bom_4photon_upgrade().
    four_fold_pulsed_Hz = 80e6 * 0.01^2 * eta^4 # Phase-1B 80 MHz sub-ps mode-locked pump (p_pair = 0.01 -> g2 < 0.02)
    (items = items, total_usd = total, budget_usd = 20_000, margin_usd = 20_000 - total,
     wavelength_nm = 810, scope = "Phase-1A 2-photon CW/single-pair demo (HOM, link-tile fidelity, Bell/CHSH)",
     system_transmission = eta, two_fold_Hz = two_fold_Hz, four_fold_pulsed_Hz = four_fold_pulsed_Hz)
end

"Phase-1B incremental hardware upgrade required for independent-source 4-photon fusion, heralded GHZ-3 assembly, and 8-mode Grice PNR testing (resolves the CW/100 ps spectral-purity wall delta_nu_f / delta_nu_p ~ 312 -> purity ~ 0.003)."
function bom_4photon_upgrade()
    items = [
        (subsystem = "Sub-ps Mode-Locked Pump + SHG", part = "80 MHz Ti:Sapphire or Yb-fibre femtosecond oscillator (~150 fs, 810 nm -> BBO SHG 405 nm, Delta_nu_p ~ 3 THz matching 3 nm filter for heralded spectral purity > 0.95)", vendor = "Spectra-Physics / Coherent / Toptica FemtoFiber", qty = 1, unit_usd = 55000, total_usd = 55000),
        (subsystem = "Second Entangled Source (ppKTP)", part = "2nd Type-II ppKTP crystal + oven + 3 nm filters + motorized delay stage for 4-photon Hong-Ou-Mandel timing overlap (<50 fs)", vendor = "Raicol + Semrock + Thorlabs", qty = 1, unit_usd = 3500, total_usd = 3500),
        (subsystem = "Additional Reach-Through Si-SPADs (+12 ch)", part = "12 additional fibre-coupled 62%-QE Si-SPAD channels (total 16 ch; or 2x pseudo-PNR 1x4 fibre splitters per Grice output port — note true 75% Grice fusion requires PNR resolution)", vendor = "Excelitas / Laser Components / MPD", qty = 12, unit_usd = 2200, total_usd = 26400),
        (subsystem = "PNR Fibre-Splitter Multiplexers + TDC Expansion", part = "Pseudo-PNR 1x4 low-loss PM fibre splitters + high-channel-count TDC expansion for Grice 2-photon-per-port resolution", vendor = "Thorlabs / Swabian Instruments / Opal Kelly", qty = 1, unit_usd = 10100, total_usd = 10100),
    ]
    total = sum(x.total_usd for x in items)
    (items = items, upgrade_usd = total, cumulative_usd = total + bom_20k().total_usd,
     note = "Phase-1A (<USD 20k) validates passive PIC, Benes routing, 2-photon HOM, and Bell/CHSH; Phase-1B (+USD 95k) unlocks high-purity independent-source 4-photon fusion & GHZ-3.")
end
