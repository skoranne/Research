# The photonic parts of the switch and of the optical multiplier as outlines for engine.jl. Designed sizes: mmi_modes.jl.
include("engine.jl")
const M12 = (W = 5.75, L = 24.25, yo = 1.5, wt = 2.4); const M22 = (W = 5.0, L = 74.25, yo = 1.6, wt = 2.0); const LT = 12.0; const M44 = (W = 11.75, L = 193.0, yo = 3.055, wt = 2.4); const Y44 = 3.055 .* [1.5, 0.5, -0.5, -1.5]      # 4 x 4 hybrid of the summing multiplier: a on guide 1, b on guide 2, diode pairs (1, 4) and (2, 3)
"Multimode coupler. yin: guide positions at the input; amp: field put into each. dw: width error (um, all edges together), rough edges sigma (um)."
function coupler(d; yin, amp = ones(length(yin)), dw = 0.0, dt = 0.0, dT = 0.0, lam = 1.31, sigma = 0.0, Lc = 0.05, seed = 1, w0 = 1.0, lt = LT, yc = 6.0, name = "", yout = [d.yo, -d.yo])
    n, c = index(; lam = lam, t = 0.4 + dt, dT = dT); xa = 6.0 + lt; xb = xa + d.L; Lx = xb + lt + 6.0; e = [rough(sigma, Lc, 100seed + i) for i in 1:14]
    wa(x) = w0 + (d.wt - w0) * clamp((x - 6.0) / lt, 0, 1); wb(x) = w0 + (d.wt - w0) * clamp((Lx - 6.0 - x) / lt, 0, 1)
    ins(x, y) = begin u = y - yc
        xa <= x <= xb && return between(u, -(d.W + dw) / 2 + e[1](x), (d.W + dw) / 2 + e[2](x))
        x < xa ? any(between(u - yin[i], -(wa(x) + dw) / 2 + e[2i+1](x), (wa(x) + dw) / 2 + e[2i+2](x)) for i in eachindex(yin)) :
                 any(between(u - yout[i], -(wb(x) + dw) / 2 + e[2i+5](x), (wb(x) + dw) / 2 + e[2i+6](x)) for i in eachindex(yout)) end
    mon = Pair{String,Guide}["in$i" => Guide(5.0, yc + yin[i], w0 + dw) for i in eachindex(yin)]; append!(mon, ["out$i" => Guide(Lx - 3.5, yc + yout[i], w0 + dw) for i in eachindex(yout)])
    Part(name = name, inside = ins, ncore = n, nclad = c, lam = lam, src = [(Guide(3.0, yc + yin[i], w0 + dw), ComplexF64(amp[i])) for i in eachindex(yin)], mon = mon), Lx, 2yc
end
