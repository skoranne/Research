# Links with guarded leaves. Part of QPUClock (included there).
#
# First design: a node |0..0> + |1..1> spends one of its own photons in every try, so every one of its about 21 photons per link must arrive: one lost photon leaves an unknown sign on the node and ends the run.
# This design: a node keeps ONE photon of its own. For every link it is born with k leaves, each a small state |0..0> + |1..1> of m photons joined to the node by a controlled sign.
#   * All k leaf pairs of a link are tried at the same time in k link tiles.
#   * A leaf that is not used (failed try, lost photon, not needed) is read in the 0/1 basis. That cuts it off and leaves a sign that is known, and any ONE of its photons is enough to know it: that is what makes loss harmless.
#   * One pair that worked is read on the equator. Node - a - b - node with a, b read there is a controlled sign between the nodes: sum_ab (-1)^(Aa + ab + bB + sa + tb) = 2 (-1)^((A+s)(B+t)).
#     Its photons are read one after another; if one is lost before the last, the pair is cut off as above and the next one is used.
# What still ends a run: the last photon of the two used leaves, the node's own photon, all photons of an unused leaf, or no pair that worked. All of these are seen by the detectors, so such a run is thrown away and never gives a wrong answer.
# The idea of cutting off lost photons by reading a neighbour in the 0/1 basis is that of the tree codes of Varnava, Browne and Rudolph (2006); no novelty is claimed.

"""Errors of the machine. loss: chance that a photon does not reach a detector that sees it; storage: further loss per clock cycle of waiting; merge: chance of an unseen sign error for each merge that builds a node (about half the
missing visibility); lost photons are seen, sign errors are not."""
Base.@kwdef struct Noise; loss::Float64 = 0.0; storage::Float64 = 0.0; merge::Float64 = 0.0; end
gone(z::Noise, cycles) = 1 - (1 - z.loss) * (1 - z.storage)^cycles
"Chance of an odd number of sign errors in n merges."
oddsign(z::Noise, n) = (1 - (1 - 2z.merge)^n) / 2

"Weights of the four results when both leaves of a pair are read in the 0/1 basis."
function leaf_weights(W::Matrix{Float64}, X::Array{ComplexF64,4}); p = zeros(2, 2); @inbounds for b in 1:2, a in 1:2, B in 1:2, A in 1:2; p[a, b] += W[A, B] * abs2(X[A, B, a, b]); end; p; end
"Multiplies one leaf (side 1 or 2) by the row o of the read tile."
function leaf_row!(X::Array{ComplexF64,4}, R::Matrix{ComplexF64}, o::Int, side_::Int, f::Float64); @inbounds for b in 1:2, a in 1:2, B in 1:2, A in 1:2; X[A, B, a, b] *= R[o, side_ == 1 ? a : b] * f; end; end
"Operator on the nodes when the last photons of a and b click in detectors u, v."
function leaf_last(X::Array{ComplexF64,4}, Ra::Matrix{ComplexF64}, Rb::Matrix{ComplexF64}, u, v); O = zeros(ComplexF64, 2, 2); @inbounds for b in 1:2, a in 1:2, B in 1:2, A in 1:2; O[A, B] += X[A, B, a, b] * Ra[u, a] * Rb[v, b]; end; O; end
leaf_pick(p, x) = (s = 0.0; for i in eachindex(p); s += p[i]; s >= x && return i; end; length(p))

"""leaf_link(rng, tiles, W, k, m, z; detect, settle, fusion_photons, merges_per_link) -> NamedTuple: one link between two nodes A, B with weights W[A, B] of their 0/1 values.
E: operator on the two nodes that really happened (norm kept: sum W |E|^2 = sum W); pa, pb: signs and phases that the controller believes, so that E is about (-1)^(AB) exp(i(pa A + pb B)); status: :ok, :lost or :short;
hit: which node carries an unknown sign after a loss (A, B); pairs: record of each pair for the control signals; turns: number of pairs that were read on the equator; weight: chance that the tiles gave patterns that the ideal tile knows.
fusion_photons = 2 (standard 50% Type-II) or 4 (Grice 75% boosted Type-II with 1 ancilla Bell pair, requiring PNR detectors; any lost photon heralds a lost try and safely cuts off that leaf without harming the parent nodes).
merges_per_link = 0 defaults to k + m - 1 (serial linear-optical assembly); set to k for GHZ-3 leaves bonded onto a parent (offline heralding removes failure/loss, NOT unheralded HOM sign errors accumulated during assembly!);
set to 1 ONLY for deterministic spin-photon / quantum-emitter resource states prepared with zero optical assembly merges (only the single live fusion)."""
function leaf_link(rng, t::Tiles, W0, k, m, z::Noise; detect = 4, settle = 3, fusion_photons::Int = 2, merges_per_link::Int = 0)
    W = Matrix{Float64}(W0); D = ones(ComplexF64, 2, 2); ph = [0.0, 0.0]; weight = 1.0; n = length(t.links); sg(x) = isodd(x) ? -1.0 : 1.0; lost(c) = rand(rng) < gone(z, c)
    bad = [false, false]; rec = NamedTuple{(:kind, :id, :val, :gone),Tuple{Symbol,Int,Tuple,Int}}[]; T = Array{ComplexF64,4}[]; good = Int[]
    alive(j, c_wait = detect + 1) = (0 < j <= m - 1) && any(_ -> !lost(c_wait), 1:j)                                     # any one of j photons tells the value of an unused leaf
    function apply!(A); f = sqrt(sum(W) / sum(W .* abs2.(A))); A = A .* f; D .*= A; W .*= abs2.(A); end
    "Leaf pair read in the 0/1 basis with ja, jb photons left after waiting c_wait cycles; phases of a and b do not matter any more."
    function cut!(X, ja, jb, c_wait = detect + 1)
        p = leaf_weights(W, X); c = leaf_pick(p, rand(rng) * sum(p)); a, b = (c - 1) % 2 + 1, (c - 1) ÷ 2 + 1
        ka, kb = alive(ja, c_wait), alive(jb, c_wait); ka || (bad[1] = true); kb || (bad[2] = true); apply!(X[:, :, a, b]); ph[1] += π * (a - 1); ph[2] += π * (b - 1); (a - 1, b - 1)
    end
    for _ in 1:k
        X = [sg((A - 1) * (a - 1) + (b - 1) * (B - 1)) / 2 + 0im for A in 1:2, B in 1:2, a in 1:2, b in 1:2]
        if any(_ -> lost(1), 1:fusion_photons); push!(rec, (kind = :lost, id = 0, val = cut!(X, m - 1, m - 1), gone = 0)); push!(T, X); continue; end
        mixed = t.vis < 1 && rand(rng) > t.vis; fl = t.flip > 0 && rand(rng) < 2t.flip / 3 ? rand(rng, 1:2) : 0; side(e) = fl == 0 ? e : fl == 1 ? e[[2, 1], :] : e[:, [2, 1]]
        C = Matrix{ComplexF64}[mixed ? side(i <= n ? t.links[i].X : t.links[i-n].Y) : side(t.links[i].E) for i in 1:(mixed ? 2n : n)]
        w = sum(W) / 4; p = Float64[w * sum(abs2, e) for e in C]; tot = sum(p); c = leaf_pick(p, rand(rng) * tot); i = mod1(c, n); weight *= tot / sum(W); l = t.links[i]
        for a in 1:2, b in 1:2; for B in 1:2, A in 1:2; X[A, B, a, b] *= C[c][a, b]; end; end; X ./= sqrt(p[c] / sum(W)); push!(T, X)
        if l.link; push!(good, length(T)); push!(rec, (kind = :link, id = i, val = (0, 0), gone = 0)); else; push!(rec, (kind = :cut, id = i, val = cut!(X, m - 1, m - 1), gone = 0)); end
    end
    turns = 0; done = false; used = 0
    for g in good
        X = T[g]; l = t.links[rec[g].id]
        if done; rec[g] = (kind = :spare, id = rec[g].id, val = cut!(X, m - 1, m - 1), gone = 0); continue; end
        turns += 1; s = [0, 0]; broke = 0; X = copy(X); wait = detect + settle + (turns - 1) * detect
        for i in 1:m-2                                                                                                 # all but the last photon of both leaves: a loss can still be cut off
            la, lb = lost(wait + (i - 1) * detect), lost(wait + (i - 1) * detect)
            for (side_, l_) in ((1, la), (2, lb)); l_ && continue
                R = Matrix{ComplexF64}(t.read(i == 1 ? -(side_ == 1 ? l.pa : l.pb) : 0.0)); p = leaf_weights(W, X); z1 = side_ == 1 ? sum(p; dims = 2) : sum(p; dims = 1); q = Float64[sum(abs2(R[o, a]) * z1[a] for a in 1:2) for o in 1:2]; o = rand(rng) * sum(q) < q[1] ? 1 : 2
                leaf_row!(X, R, o, side_, sqrt(sum(W) / q[o])); s[side_] += o - 1; end
            la | lb && (broke = i; break)
        end
        if broke > 0; rec[g] = (kind = :broken, id = rec[g].id, val = cut!(X, m - 1 - broke, m - 1 - broke, wait + broke * detect), gone = broke); continue; end
        done = true; used = g; w2 = wait + (m - 2) * detect; Ra = Matrix{ComplexF64}(t.read(m == 2 ? -l.pa : 0.0)); Rb = Matrix{ComplexF64}(t.read(m == 2 ? -l.pb : 0.0))
        # Losing EITHER final equatorial leaf photon destroys the CZ bridge and leaves an unknown Z sign on the opposite parent node:
        la_last, lb_last = lost(w2), lost(w2)
        (la_last || lb_last) && (bad[1] = true; bad[2] = true)
        O = [leaf_last(X, Ra, Rb, u, v) for u in 1:2, v in 1:2]; q = Float64[sum(i -> W[i] * abs2(o[i]), 1:4) for o in O]; c = leaf_pick(q, rand(rng) * sum(q)); u, v = (c - 1) % 2 + 1, (c - 1) ÷ 2 + 1
        apply!(O[u, v]); s[1] += u - 1; s[2] += v - 1; ph[1] += π * s[2]; ph[2] += π * s[1]; rec[g] = (kind = :used, id = rec[g].id, val = (s[1] % 2, s[2] % 2, u - 1, v - 1), gone = 0)
    end
    for side_ in 1:2
        hit_sign = merges_per_link > 0 ? (rand(rng) < oddsign(z, merges_per_link)) : (rand(rng) < oddsign(z, k + m - 1))
        hit_sign && (D .*= side_ == 1 ? [1 1; -1 -1] : [1 -1; 1 -1])
    end
    (E = D, pa = ph[1], pb = ph[2], status = any(bad) ? :lost : done ? :ok : :short, hit = (bad[1], bad[2]), pairs = rec, used = used, turns = turns, weight = weight)
end
