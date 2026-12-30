# Mutation checks for src/calderon_szego.jl and src/rf60ghz_radar.jl
push!(MUTATIONS, (
    "calderon_mobius_sign",
    "src/calderon_szego.jl",
    "V = (M + A) / (I + A' * M)",
    "V = (M - A) / (I + A' * M)",
    ["calderon_rf"],
))

push!(MUTATIONS, (
    "calderon_maue_k2_sign",
    "src/calderon_szego.jl",
    "y[i] -= k2 * C.nrm[i, 1] * W.tmp3[i]",
    "y[i] += k2 * C.nrm[i, 1] * W.tmp3[i]",
    ["calderon_rf"],
))

push!(MUTATIONS, (
    "calderon_bie_log_split_sign",
    "src/calderon_szego.jl",
    "kV_sym = Rij * (-J0 * c4pi) + h * ((im / 4) * H0 + J0 * c4pi * lg)",
    "kV_sym = Rij * (+J0 * c4pi) + h * ((im / 4) * H0 + J0 * c4pi * lg)",
    ["calderon_rf"],
))

push!(MUTATIONS, (
    "calderon_cfie_eta_sign",
    "src/calderon_szego.jl",
    "A = 0.5I + Kp - im * η * V",
    "A = 0.5I - Kp - im * η * V",
    ["calderon_rf"],
))

push!(MUTATIONS, (
    "rf60_rollett_delta_sign",
    "../MetaFDCore/src/rf60ghz_radar.jl",
    "Δ = s11 * s22 - s12 * s21",
    "Δ = s11 * s22 + s12 * s21",
    ["calderon_rf"],
))

push!(MUTATIONS, (
    "rf60_lna_neut_sign",
    "../MetaFDCore/src/rf60ghz_radar.jl",
    "y_gd_fb = im * ω * (tr.Cgd - C_neut)",
    "y_gd_fb = im * ω * (tr.Cgd + C_neut)",
    ["calderon_rf"],
))

push!(MUTATIONS, (
    "rf60_twmzm_walkoff_drop",
    "../MetaFDCore/src/rf60ghz_radar.jl",
    "u_p = ComplexF64(-α, -ω * (n_rf - n_opt) / C0_RF) * L_m",
    "u_p = ComplexF64(-α, -ω * (n_rf + n_opt) / C0_RF) * L_m",
    ["calderon_rf"],
))

push!(MUTATIONS, (
    "rf60_gdn_decay_gate",
    "../MetaFDCore/src/rf60ghz_radar.jl",
    "g = alpha[t, h] * (1.0 - beta[t, h])",
    "g = alpha[t, h] * (1.0 + beta[t, h])",
    ["calderon_rf"],
))
