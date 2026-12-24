# PGMODELS: several models on one server. Add-on file (not part of the MetaFD module):
#     include("../src/pgocs.jl"); include("../src/pg_llm.jl"); include("../src/pg_bcast.jl"); include("../src/pg_models.jl"); using .PGMODELS
#
# n engines, n memory modules, `a` models; a module holds one whole model and sends it to `a` fixed listeners (1 x a splitter); every engine has one
# fibre from one module of every model and picks one with an a:1 optical selector, which moves only when the engine changes its model.
# Two wirings with the same parts:
#   plane_wiring   engine k hears model c from module k + d_{(c - k) mod a} of PG(2,q) (PGBCAST.class_module); two engines share few modules
#   group_wiring   engines in groups of `a`, each group with its own `a` modules, one per model; no geometry needed
# A module reads its memory only while somebody listens: `active_modules` counts them, `pack` looks for the engines that keep the count low.
module PGMODELS
using ..PGOCS, ..PGBCAST
import ..PGOCS: Plane
using Random

export plane_wiring, group_wiring, wiring_check, active_modules, active_bound, pack, erlang_b, offered_load, sized_partition, change_us, reload_us, lost_share

"W[k+1, c+1] = module (0-based) that engine k hears for model c."
plane_wiring(P::Plane, shifts) = [class_module(P, shifts, k, c) for k in 0:P.n-1, c in 0:length(shifts)-1]
function group_wiring(n::Integer, a::Integer)
    n % a == 0 || throw(ArgumentError("$n engines do not form groups of $a"))
    [(k ÷ a) * a + c for k in 0:n-1, c in 0:a-1]
end

"True iff every module holds one model and has exactly `a` listeners. Then any choice of all engines works at once: no two engines compete for a port."
function wiring_check(W::AbstractMatrix{<:Integer})
    n, a = size(W); hears = zeros(Int, n); model = fill(-1, n)
    for k in 1:n, c in 1:a
        p = W[k, c] + 1; 1 <= p <= n || return false
        hears[p] += 1; model[p] in (-1, c) || return false; model[p] = c
    end
    all(==(a), hears)
end

"Modules with at least one listener when engine k runs model choice[k+1] (0-based; -1 = idle)."
active_modules(W, choice) = length(Set(W[k, choice[k]+1] for k in eachindex(choice) if choice[k] >= 0))
"No wiring with `a` listeners per module can do with fewer."
active_bound(demand, a::Integer) = sum(cld(d, a) for d in demand)

"""
    pack(W, demand; sweeps, seed) -> (choice, active)

Give demand[c+1] engines to every model c (sum <= n) so that few modules are active: simulated annealing over exchanges of two engines, started from
engines in order. An upper bound of the optimum; `active_bound` is the lower one.
"""
function pack(W, demand; sweeps::Integer = 400, seed::Integer = 1)
    n, a = size(W); sum(demand) <= n || throw(ArgumentError("more engines asked for than there are"))
    rng = Xoshiro(seed); ch = fill(-1, n); i = 0
    for c in sortperm(collect(demand); rev = true), _ in 1:demand[c]; i += 1; ch[i] = c - 1; end
    cnt = zeros(Int, n); for k in 1:n; ch[k] >= 0 && (cnt[W[k, ch[k]+1]+1] += 1); end
    # reward full stars: sum of squares of the listeners has the packed states as maxima; the count alone is flat
    act = count(>(0), cnt); best = copy(ch); nb = act; N = sweeps * n
    add!(k, c, s) = c < 0 ? 0 : (p = W[k, c+1] + 1; o = cnt[p]; cnt[p] += s; cnt[p]^2 - o^2)
    for it in 1:N
        T = 12.0 * (0.02)^(it / N); x, y = rand(rng, 1:n), rand(rng, 1:n); cx, cy = ch[x], ch[y]; cx == cy && continue
        g = add!(x, cx, -1) + add!(y, cy, -1) + add!(x, cy, 1) + add!(y, cx, 1)
        if g >= 0 || rand(rng) < exp(g / T)
            ch[x], ch[y] = cy, cx; act = count(>(0), cnt); act < nb && (nb = act; best = copy(ch))
        else
            add!(x, cy, -1); add!(y, cx, -1); add!(x, cx, 1); add!(y, cy, 1)
        end
    end
    (choice = best, active = nb)
end

# ---------------------------------------------------------------- engines as servers of sessions
"Erlang's loss formula: share of the sessions refused by n engines at an offered load of E sessions."
function erlang_b(n::Integer, E::Real)
    b = 1.0; for i in 1:n; b = E * b / (i + E * b); end; b
end
"Sessions refused in all, model c with share[c] of the load E and its own engines[c]."
refused(engines, share, E) = sum(s * erlang_b(m, s * E) for (m, s) in zip(engines, share))
"Largest load (sessions at a time) with at most `block` refused; engines and share as vectors for a partition, or one number of engines for the pool."
function offered_load(engines, share, block::Real)
    lo, hi = 0.0, 10.0 * sum(engines)
    for _ in 1:80; m = (lo + hi) / 2; refused(engines, share, m) <= block ? (lo = m) : (hi = m); end
    lo
end
offered_load(n::Integer, block::Real) = offered_load((n,), (1.0,), block)
"Best fixed division of n engines among models whose shares are known and stay: one engine at a time to the model where it saves most."
function sized_partition(n::Integer, share, block::Real)
    split(E) = (m = zeros(Int, length(share)); for _ in 1:n; g = [s * (erlang_b(q, s * E) - erlang_b(q + 1, s * E)) for (q, s) in zip(m, share)]; m[argmax(g)] += 1; end; m)
    lo, hi = 0.0, 10.0n
    for _ in 1:50; E = (lo + hi) / 2; refused(split(E), share, E) <= block ? (lo = E) : (hi = E); end
    split(lo), lo
end

# ---------------------------------------------------------------- time to change the model
"Time (us) until an engine that has finished a token starts one of another model: the frames of all modules start together, and those the selector needs to settle are lost."
change_us(settle_us, frame_us) = (ceil(settle_us / frame_us)) * frame_us
"Time (us) to copy `bytes` into a private memory at GBs."
reload_us(bytes, GBs) = bytes / (GBs * 1e3)
"Share of an engine's time lost when every session of `tokens` tokens starts with a change of model."
lost_share(change, tokens, token_us) = change / (change + tokens * token_us)
end # module
