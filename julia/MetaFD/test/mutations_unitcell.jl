# Mutations of src/unitcell.jl and src/metalens.jl, killed by test/t_unitcell.jl / test/t_metalens.jl.
push!(MUTATIONS, ("unitcell TMM r23 sign", "src/unitcell.jl",
    "r23 = (n2 - n3) / (n2 + n3)", "r23 = (n3 - n2) / (n2 + n3)", ["unitcell"]))
push!(MUTATIONS, ("unitcell pixel fill fraction half-width in y", "src/unitcell.jl",
    "fy = max(0.0, min(y2, y + h / 2) - max(y1, y - h / 2)) / h", "fy = max(0.0, min(y2, y + h) - max(y1, y - h / 2)) / h",
    ["unitcell"]))
push!(MUTATIONS, ("unitcell ridge off-centre", "src/unitcell.jl",
    "y0 = cell_y0(L); xc = L.P / 2", "y0 = cell_y0(L); xc = L.P / 3", ["unitcell"]))
push!(MUTATIONS, ("metalens hyperbolic phase sign", "src/metalens.jl",
    "2π / λ * (f - sqrt(x^2 + f^2))", "2π / λ * (sqrt(x^2 + f^2) - f)", ["metalens"]))
push!(MUTATIONS, ("metalens FWHM right crossing off by one", "src/metalens.jl",
    "xr = (ir - 2 + (Iline[ir-1] - half)", "xr = (ir - 1 + (Iline[ir-1] - half)", ["metalens"]))
push!(MUTATIONS, ("metalens angular spectrum propagates backwards", "src/metalens.jl",
    "ifft(fft(up) .* cis.(kz .* z))", "ifft(fft(up) .* cis.(-kz .* z))", ["metalens"]))
push!(MUTATIONS, ("metalens focal distance off by one row", "src/metalens.jl",
    "yf = (jf - 1) * h - (g.y0 + Ly.H)", "yf = jf * h - (g.y0 + Ly.H)", ["metalens"]))
