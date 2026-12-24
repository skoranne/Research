# The 4 x 4 coupler of the one-pass cell at all corners by mode propagation, seconds instead of hours; compare with the FDTD rows in out/fdtd/dot_check4.txt.
#   julia -t 8 --project=../../julia/MetaFD hybrid_corners.jl      -> ../out/fdtd/hybrid_corners.txt
include("hybrid_modes.jl"); const P0 = 3.055; const YS = P0 .* (1.5:-1:-1.5); nT(lam, t, dT) = pic_slab_mode(PIC_N_SIN + 2.45e-5dT, NC + 0.95e-5dT, t, lam; pol = :E).neff
io = open("../out/fdtd/hybrid_corners.txt", "w"); row(n; dw = 0.0, dt = 0.0, dT = 0.0, lam = 1.31, L = 193.0) = (q = quality(transfer(11.75 + dw, [L], YS, 2.4 + dw; lam, ns = nT(lam, 0.4 + dt, dT))[1], 1, 2); l = @sprintf("%-22s worst %.3f  rest %.3f  light kept %.3f  angle %.1f", n, q.worst, q.imb, q.tot, q.ang); println(l); println(io, l))
row("nominal"); for d in (-4.0, -2.0, 2.0, 4.0); row("length $d"; L = 193 + d); end
for d in (0.03, -0.03); row("width $d"; dw = d); end; for d in (0.02, -0.02); row("thickness $d"; dt = d); end; for d in (-67.0, 98.0); row("temperature $d K"; dT = d); end; for l in (1.271, 1.291, 1.331); row("wavelength $l"; lam = l); end
row("width, thickness, T +"; dw = 0.03, dt = 0.02, dT = 98.0); row("width, thickness, T -"; dw = -0.03, dt = -0.02, dT = -67.0); close(io)
