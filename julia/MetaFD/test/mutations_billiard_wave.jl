# Mutations of src/billiard_wave.jl (waves in the billiard cavity) and src/billiard_nist.jl (NIST SP 800-22 suite), killed by test/t_billiard_wave.jl and test/t_billiard_nist.jl.
for (n, a, b) in (("walls are staircases", "push!(edges, BWEdge(I, max(g, 1e-9h), c, w,", "push!(edges, BWEdge(I, h, c, w,"),
                  ("fourth-order correction dropped at half the nodes", "k4 = order == 4 ? 1 / 12 : 0.0", "k4 = order == 4 ? 1 / 24 : 0.0"),
                  ("disc left out", "hypot(x, y) > D.r + 1e-12 &&", "hypot(x, y) > -1.0 &&"),
                  ("wall loss without the angle of the edge", "g = e.g + L / e.c; r = S / e.c;", "g = e.g + L / e.c; r = S;"),
                  ("wall loss counted twice", "g = e.g + L / e.c; r = S / e.c;", "g = e.g + L / e.c; r = 2S / e.c;"),
                  ("inductance of the metal forgotten", "(real(z), -imag(z) / w)", "(real(z), 0.0)"),
                  ("wall term not averaged in time", "r += d * ((1 + C.a[m]) * q[m] + f(m))", "r += d * (2C.a[m] * q[m] + f(m))"),
                  ("Kerr term without the energy average", "f = (1 + 1.5chi * (e^2 + m^2)) * (e - m) + s * e - r", "f = (1 + 1.5chi * (e^2 + e * m)) * (e - m) + s * e - r"),
                  ("Kerr factor 3 dropped", "f = (1 + 1.5chi * (e^2 + m^2)) * (e - m) + s * e - r; d = f / (1 + s + 1.5chi", "f = (1 + 0.5chi * (e^2 + m^2)) * (e - m) + s * e - r; d = f / (1 + s + 1.5chi"),
                  ("port weight without the wall length", "wt[k] = h * e.c", "wt[k] = h"),
                  ("gain in the interior only", "g = g0 == 0 ? 0.0 : γ(I)", "g = 0.0"),
                  ("gain twice as large", "g0 = C.gain * dt / 2;", "g0 = C.gain * dt;"),
                  ("no saturation", "lin = !isfinite(C.sat)", "lin = true"),
                  ("beam bundle too narrow in angle", "θ = blur ? lam / (2π * w) * randn(rng)", "θ = blur ? lam / (20π * w) * randn(rng)"),
                  ("pulse runs backwards", "(y - y0) * vy - t; b =", "(y - y0) * vy + t; b ="),
                  ("levels at the lower end of a window lost", "w = filter(x -> a < x < lo, v)", "w = filter(x -> s < x < lo, v)"),
                  ("Markov path one step short", "b + m(127, P[2, 2])", "b + m(126, P[2, 2])"),
                  ("t-tuple without the root", "p = max(p, (q / (L - t + 1))^(1 / t))", "p = max(p, q / (L - t + 1))"),
                  ("guess scored on its own sample", "h[argmax(h[:, 1]), 2] / sum(h[:, 2])", "maximum(h[:, 2]) / n"))
    push!(MUTATIONS, ("billiard wave: " * n, "src/billiard_wave.jl", a, b, ["billiard_wave"]))
end
for (n, a, b) in (("rank by row weight", "r = 0; for b in M-1:-1:0; p = findnext", "r = 0; for b in M-1:-1:1; p = findnext"),
                  ("templates may overlap themselves", "all(k -> B >> k != B & (1 << (m - k) - 1), 1:m-1)", "all(k -> B >> k != B & (1 << (m - k) - 1), 1:m-2)"),
                  ("template count without the variance term of overlaps", "v = M * (1 / 2^m - (2m - 1) / 2.0^(2m))", "v = M / 2^m"),
                  ("Maurer table not updated", "i > Q && (s += log2(i - T[z+1])); T[z+1] = i", "i > Q ? (s += log2(i - T[z+1])) : (T[z+1] = i)"),
                  ("shift register keeps the old polynomial", "(L = n - L; copyto!(B, T); m = 1)", "(L = n - L; copyto!(B, C); m = 1)"),
                  ("last cycle of the walk dropped", "s != 0 && done()\n    π", "\n    π"),
                  ("variant without the state in the variance", "sqrt(2J * (4abs(x) - 2))", "sqrt(2J * 2)"),
                  ("limit at two deviations", "(1 - a - 3sqrt(", "(1 - a - 2sqrt("))
    push!(MUTATIONS, ("billiard NIST: " * n, "src/billiard_nist.jl", a, b, ["billiard_nist"]))
end
