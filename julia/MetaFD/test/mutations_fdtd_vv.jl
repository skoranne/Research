# Mutations of src/fdtd_vv.jl, src/fdtd2d_te.jl, and src/fdtd3d.jl killed by test/t_fdtd_vv.jl.
push!(MUTATIONS, ("fdtd_vv: TMM transmission impedance factor inverted", "../MetaFDCore/src/fdtd_vv.jl",
    "a12 = -im * sp / nk\n            a21 = -im * nk * sp",
    "a12 = -im * nk * sp\n            a21 = -im * sp / nk", ["fdtd_vv"]))
push!(MUTATIONS, ("fdtd_vv: FDFD stretched-PML imaginary sign flipped (gain PML)", "../MetaFDCore/src/fdtd_vv.jl",
    "s_node[i] = 1.0 + im * sig_max * d^3 / k0",
    "s_node[i] = 1.0 - im * sig_max * d^3 / k0", ["fdtd_vv"]))
push!(MUTATIONS, ("fdtd_vv: S-matrix reciprocity uses adjoint instead of transpose", "../MetaFDCore/src/fdtd_vv.jl",
    "rec_inf = maximum(abs.(Sc .- transpose(Sc)))",
    "rec_inf = maximum(abs.(Sc .- Sc'))", ["fdtd_vv"]))
push!(MUTATIONS, ("fdtd_vv: 3D div_f(H) drops z-component", "../MetaFDCore/src/fdtd_vv.jl",
    "for ax in 1:3\n        deriv_fn(st, tmp, st.H[ax], ax, true)",
    "for ax in 1:2\n        deriv_fn(st, tmp, st.H[ax], ax, true)", ["fdtd_vv"]))
push!(MUTATIONS, ("fdtd_vv: 3D curl_f sign flipped in update_H! (breaks div H = 0)", "../MetaFDCore/src/fdtd3d.jl",
    "v = s * (dA - dB)",
    "v = s * (dA + dB)", ["fdtd_vv"]))
