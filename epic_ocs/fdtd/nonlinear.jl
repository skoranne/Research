# Accuracy and speed of the nonlinear 3D FDTD solver on one job with a known answer: 1.31 -> 0.655 um in periodically poled LiNbO3, against coupled-mode theory.
#   ./gpu.sh nonlinear.jl [KEY=VALUE...]      (GPU host)      or here:  julia --project=../../julia/MetaFD nonlinear.jl h=0.05 L=12
# Keys (comma separated lists allowed for h, E, prec, tol):
#   h=0.03          grid step in um; the film is 0.6 um, so take 0.6 / integer (0.05 0.04 0.03 0.025 0.02). Cost grows as 1/h^3 here (2 cells in z).
#   E=0.2           peak field of the pump in V/nm            L=36        length of the film in um
#   prec=32         32 or 64 bit numbers                       tol=1e-6    residual at which the nonlinear solve of E from D stops
#   scheme=compact4 yee2 (2nd order), exp4 or compact4 (4th), compact6 (6th)   poled=true  false: one domain, no phase matching
# Writes out/nonlinear.txt: field of the harmonic at the end, theory, deviation, million cell updates per second, solver iterations per step, failed cells.
# Theory is the undepleted-pump formula; at the default field a few per cent of the difference is depletion and the slab approximation, so judge the grid by the
# change from one h to the next, not by the deviation alone.
include("engine.jl"); mkpath("out"); BACKEND isa CPU || CUDA.allowscalar(false); include("shg.jl")
opt = Dict(String.(split(a, "=")) for a in ARGS); get_(k, d) = get(opt, k, d); nums(k, d) = parse.(Float64, split(get_(k, d), ","))
open("out/nonlinear.txt", "a") do io
    pr(x...) = (println(x...); println(io, x...); flush(io)); pr("h_um\tprec\ttol\tscheme\tE1\tL_um\tcells\tsteps\tE2_end\tE2_theory\tdeviation_percent\tMcells_per_s\titerations\tfailed\tseconds")
    for h in nums("h", "0.03"), E in nums("E", "0.2"), p in nums("prec", "32"), tol in nums("tol", "1e-6")
        T = p == 64 ? Float64 : Float32; pol = parse(Bool, get_("poled", "true")); s = shg_run(E, pol; h = h, Lc = parse(Float64, get_("L", "36")), T = T, tol = tol, scheme = Symbol(get_("scheme", "compact4")))
        th, i2 = shg_theory(s); e = abs(s.a2[i2]); pr(join((h, Int(p), tol, get_("scheme", "compact4"), E, get_("L", "36"), s.cells, s.steps, round(e, sigdigits = 5), round(th[i2], sigdigits = 5), round(100 * (e / th[i2] - 1), digits = 2), round(s.cells * s.steps / s.secs / 1e6, digits = 1), round(s.iters, digits = 2), s.fails, round(s.secs, digits = 1)), "\t")); GC.gc(); BACKEND isa CPU || CUDA.reclaim()
    end
end
