# Mutations for the EUV mirror page (gui/server/euv_api.jl); killed by gui/test/t_euv.jl (and t_guide_euv.jl).
#   cd julia/MetaFD && julia --project=gui gui/test/mutation.jl euv
const EUVF = "gui/server/euv_api.jl"
const EUVT = ["euv", "guide_euv"]
append!(MUTATIONS, [
    ("euv: sign of β flipped (gain)", EUVF, "complex(1 - δ, β)", "complex(1 - δ, -β)", EUVT),
    ("euv: density units g/cm³ -> per m³ slip (1e-24)", EUVF, "* N_A * 1e-21", "* N_A * 1e-24", EUVT),
    ("euv: Névot–Croce without cos θ (k0 n instead of k_z)", EUVF, "roughfac(model, kz[i], kz[i+1], σ)",
     "roughfac(model, 2π / 13.5 * s.n[i], 2π / 13.5 * s.n[i+1], σ)", EUVT),
    ("euv: Bragg period off by a factor 2", EUVF, "2 * d * cosd(θ) * sqrt(", "d * cosd(θ) * sqrt(", EUVT),
    ("euv: Parratt phase e^{ik d} instead of e^{2ik d}", EUVF, "exp(2im * kz[i] * s.d[i-1])", "exp(im * kz[i] * s.d[i-1])", EUVT),
    ("euv: p-pol admittance k_z/n instead of k_z/n²", EUVF, "kz : kz / n^2", "kz : kz / n", EUVT),
    ("euv: absorption without 1/cos θ", EUVF, "I / real(kz[1] / k0)", "I", EUVT),
    ("euv: growing Bloch mode chosen", EUVF, "k = argmax(abs.(ev.values))", "k = argmin(abs.(ev.values))", EUVT),
])
