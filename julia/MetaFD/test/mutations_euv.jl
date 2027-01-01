# Mutations of src/euv_fdtd.jl that t_euv.jl must kill.
push!(MUTATIONS, ("euv: TMM p admittance loses ε", "src/euv_fdtd.jl",
                  "pol === :s ? kz : ε * k0^2 / kz", "pol === :s ? kz : k0^2 / kz", ["euv"]))
push!(MUTATIONS, ("euv: r_p sign convention flipped", "src/euv_fdtd.jl",
                  "(rs = Γs * inc.Es, rp = -Γp * inc.Ep)", "(rs = Γs * inc.Es, rp = Γp * inc.Ep)", ["euv"]))
push!(MUTATIONS, ("euv: Crank–Nicolson conductivity doubled in the E update", "src/euv_fdtd.jl",
                  "e = εc[c]; σ = imag.(e) .* Ω ./ cfac; ei = real.(e)\n        todev(backend, T, (ei .- σ .* dt ./ 2)",
                  "e = εc[c]; σ = 2 .* imag.(e) .* Ω ./ cfac; ei = real.(e)\n        todev(backend, T, (ei .- σ .* dt ./ 2)", ["euv"]))
push!(MUTATIONS, ("euv: frequency pre-warp dropped", "src/euv_fdtd.jl",
                  "dt = 2 * sin(π / Nper) / w0", "dt = 2π / (Nper * w0)", ["euv"]))
push!(MUTATIONS, ("euv: multilayer injection not under-relaxed", "src/euv_fdtd.jl",
                  "? 1.0 : st.info[:relax]", "? 1.0 : 1.0", ["euv"]))
push!(MUTATIONS, ("euv: relaxation weights do not sum to 1", "src/euv_fdtd.jl",
                  "T(1 - β) .* st.Q1 .+ T(β) .* st.Pb", "T(1 - β) .* st.Q1 .+ T(β / 2) .* st.Pb", ["euv"]))
push!(MUTATIONS, ("euv: growth of the injection not checked", "src/euv_fdtd.jl",
                  "; check_growth(st.info[:qmax])", "", ["euv"]))
push!(MUTATIONS, ("euv: error estimate from the last period only", "src/euv_fdtd.jl",
                  "for m in n-w:n-1)", "for m in n-1:n-1)", ["euv"]))
push!(MUTATIONS, ("euv: compact dispersion root with the wrong sign of the quadratic term", "src/euv_fdtd.jl",
                  "c2 = 4s.α * t;", "c2 = -4s.α * t;", ["euv"]))
push!(MUTATIONS, ("euv: steady state without the multilayer reflection", "src/euv_fdtd.jl",
                  "copyto!(st.Q1, st.Pb); copyto!(st.Q2, st.Pb)\n    for l in", "fill!(st.Q1, 0); fill!(st.Q2, 0)\n    for l in", ["euv"]))
push!(MUTATIONS, ("euv: block DFT at the wrong sign of the source frequency", "src/euv_fdtd.jl",
                  "cis(2π * n / st.Nper) / st.Nper)", "cis(-2π * n / st.Nper) / st.Nper)", ["euv"]))
push!(MUTATIONS, ("euv: GMRES restart drops the incident wave from the residual", "src/euv_fdtd.jl",
                  "block_map!(w, st, block, true)", "block_map!(w, st, block, per == 0)", ["euv"]))
push!(MUTATIONS, ("euv: GMRES orders without those of the start vector", "src/euv_fdtd.jl",
                  "ntuple(c -> base[k][c] + sum(", "ntuple(c -> sum(", ["euv"]))
push!(MUTATIONS, ("euv: cubic averaging weight off in one coefficient", "src/euv_fdtd.jl",
                  "a - a^2 / 4 - a^3 / 3 + a^4 / 8", "a - a^2 / 4 - a^3 / 3 + a^4 / 9", ["euv"]))
push!(MUTATIONS, ("euv: negative loss next to edges left out", "src/euv_fdtd.jl",
                  "coef[i] * U[i] * tf", "0 * coef[i] * U[i] * tf", ["euv"]))
push!(MUTATIONS, ("euv: negative loss kept in the time stepping", "src/euv_fdtd.jl",
                  "max.(imag.(e), 0.0)", "imag.(e)", ["euv"]))
push!(MUTATIONS, ("euv: normal component averaged like a tangential one", "src/euv_fdtd.jl",
                  "c == 1 ? 1 ./ (Wx * (1 ./ (m * transpose(Wy))))", "c == 1 ? (Wx * m) * transpose(Wy)", ["euv"]))
push!(MUTATIONS, ("euv: absorbing layer strength not tied to its cells", "src/euv_fdtd.jl",
                  "pml_R = exp10(-npml / 2)", "pml_R = 1e-8", ["euv"]))
