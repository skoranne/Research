# Mutations of src/billiard_pic3d.jl (three-dimensional parts, copper wall), killed by test/t_billiard_pic3d.jl.
for (n, a, b) in (("share of the core in a cell", "(n / 100, ", "(n / 90, "),
                  ("averages along and across exchanged", "w * (f / e1 + (1 - f) / e2) + (1 - w) /", "(1 - w) * (f / e1 + (1 - f) / e2) + w /"),
                  ("odd field even at the mirror", "odd && j == 0 && (D[i, 2] -= v)", "odd && j == 0 && (D[i, 2] += v)"),
                  ("even field odd at the mirror", "even && (D[i, 1-j] += v)", "even && (D[i, 1-j] -= v)"),
                  ("carrier not corrected for the time step", "ω = 2asin(k0 * dt / 2) / dt", "ω = k0"),
                  ("no damped rim", "9.0 / w * (d / w)^3", "0.0 / w * (d / w)^3"),
                  ("mirror plane without sign", "view(A, :, :, 2) .= .-view(A, :, :, 4)", "view(A, :, :, 2) .= view(A, :, :, 4)"),
                  ("half cell between E and H", "g = 2cos(s.n * k0 * h / 2)", "g = 2.0"),
                  ("source sends both ways", "hu .-= a * f(sg) .* ez", "hu .+= a * f(sg) .* ez"),
                  ("time step without the plasma frequency", "courant / sqrt(q2 + wp2 / 4)", "courant / sqrt(q2)"),
                  ("copper gains", "ja = (1 - γ * dt / 2)", "ja = (1 + γ * dt / 2)"),
                  ("copper above the film with the index of oxide", "km > kf + 1 && fix(", "false && fix("),
                  ("power near the film is all power", "sum(p[:, 1:min(nz, kf + round(Int, 0.5 / hz))])", "sum(p)"),
                  ("matching: mirror", "b[1, 1] = 0 ", "b[1, 1] = 2 / dz "),
                  ("matching: wall without end", "abs(z) < zmetal ? nm^2", "true ? nm^2"),
                  ("second mode without its power", "abs2(c[i]) * flux(i) / flux(m)", "abs2(c[i])"),
                  ("second mode at every angle", "n > nf * sind(deg) ? (i =", "true ? (i ="),
                  ("guided modes: only the first", "randn(Xoshiro(1), size(M, 1), 2m)", "randn(Xoshiro(1), size(M, 1), 1)"),
                  ("matching: normal incidence only", "k0 * nf * sind(deg), N, dz, s, film", "0 * nf * sind(deg), N, dz, s, film"))
    push!(MUTATIONS, ("billiard chip 3D: " * n, "src/billiard_pic3d.jl", a, b, ["billiard_pic3d"]))
end
