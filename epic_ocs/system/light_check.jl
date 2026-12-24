# Every connection of the switch through the drawn waveguides, and the loss of its path.   julia --project=$HOME/GITHUB/bsc_julia light_check.jl
# For all 42 port pairs in both planes the cell bits the driver core would set (its reference model) are applied to the light netlist of the layout:
# the light of port a's modulator must reach photodiode b and no other. Controls: every single bit inverted, and every two neighbouring bits
# swapped on the bus; each fault that touches a used cell must break at least one connection.
import JSON, Printf
module D; include(joinpath(@__DIR__, "..", "eic", "ocs_driver_core.jl")); end
const LIGHT = JSON.parsefile(joinpath(@__DIR__, "..", "out", "epic_light.json")); const CFG = D.load_driver_cfg(); const C = LIGHT["cells"]
const FWD = Dict{Int,Any}(); for x in C; if x["split"]; FWD[x["root"]] = x; else; FWD[x["up"]] = x; FWD[x["dn"]] = x; end; end
"Follow the light of modulator a: (photodiode or nothing, waveguides passed, cells passed)."
function follow(bits, a)
    n = C[239+a]["up"]; ws = [LIGHT["laser"][a+1], n]; cs = 1
    while haskey(FWD, n)
        x = FWD[n]; b = bits[x["bit"]+1]; cs += 1
        if x["split"]; n = b ? x["up"] : x["dn"]; elseif n == (b ? x["up"] : x["dn"]); n = x["root"]; else return nothing, ws, cs; end
        push!(ws, n)
    end
    i = findfirst(==(n), LIGHT["switch_out"]); i === nothing ? nothing : i - 1, ws, cs
end
cases = [(a, b, p, (M = D.DrvModel(CFG); D.program!(M, a, b, p); D.model_bits(M))) for a in 0:6 for b in 0:6 for p in 0:1 if a != b]
good(bits, a, b) = follow(bits, a)[1] == b
ok = count(c -> good(c[4], c[1], c[2]), cases)
inv_ = count(i -> any(c -> (v = copy(c[4]); v[i] = !v[i]; !good(v, c[1], c[2])), cases), 1:238)
swp = [i for i in 1:237 if !any(c -> (v = copy(c[4]); (v[i], v[i+1]) = (v[i+1], v[i]); !good(v, c[1], c[2])), cases)]
println("drawn light paths: $ok of $(length(cases)) connections (42 pairs x 2 planes) arrive at their photodiode; bit inverted: $(inv_) of 238 caught; neighbours swapped: $(237 - length(swp)) of 237 caught", isempty(swp) ? "" : "; the other $(length(swp)) pairs hold equal bits in every connection: $(all(i -> all(c -> c[4][i] == c[4][i+1], cases), swp))")
# loss of a path: cells, crossings, waveguide, facet, photodiode; the crossing figure decides
N = LIGHT["nodes"]; path(c) = (r = follow(c[4], c[1]); (len = sum(N[string(w)]["len_um"] for w in r[2]) * 1e-4, x = sum(N[string(w)]["crossings"] for w in r[2]), cells = r[3]))
P = path.(cases); w = argmax(p -> p.x + p.len, P); println("worst path: $(w.cells) cells, $(w.x) crossings, $(round(w.len, digits = 2)) cm; crossings of a path $(extrema(p.x for p in P)), length $(round.(extrema(p.len for p in P), digits = 2)) cm")
O = JSON.parsefile(joinpath(@__DIR__, "..", "out", "fdtd", "optics.json")); xc = O["crossing_dB"]; cd = O["cell_loss_dB"]     # tpu/tpu_optics.jl: couplers and crossing of this chip by 2D FDTD
for (nm, xl) in (("designed crossing, 2D FDTD of this chip", xc), ("plain crossing of 1.0 um guides, 2D FDTD of this chip", 0.4155), ("optimised crossing of the published kind, ASSUMED", 0.02))
    il = [1.0 + cd * p.cells + xl * p.x + 0.2 * p.len for p in P]                  # facet 1 dB, cell from FDTD, 0.2 dB/cm assumed
    m = maximum(il); println(rpad(nm, 62), " $xl dB: path loss $(round(minimum(il), digits = 1)) .. $(round(m, digits = 1)) dB; laser for 90 uA of light current (0.9 A/W): $(round(10log10(0.1) + m, digits = 1)) dBm per port")
end
exit(ok == length(cases) && inv_ == 238 ? 0 : 1)
