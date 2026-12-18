# Mutations for the user guide (server/guide_api.jl) and for the physics numbers the guide chapters quote
# (killed by gui/test/t_guide*.jl). Run: cd julia/MetaFD && julia --project=gui gui/test/mutation.jl guide
push!(MUTATIONS,
    ("guide: chapter id allows traversal", "gui/server/guide_api.jl",
     "const GUIDE_ID = r\"^(\\d{2})_[A-Za-z0-9][A-Za-z0-9_-]{0,63}\$\"", "const GUIDE_ID = r\"^(\\d{2})_.*\$\"", ["guide.jl"]),
    ("guide: title ignores the heading", "gui/server/guide_api.jl",
     "m === nothing || return String(m[1])", "m === nothing || return id", ["guide.jl"]),
    ("guide: list unsorted by number", "gui/server/guide_api.jl",
     "sort!(out; by = c -> (c[\"num\"], c[\"id\"]))", "reverse!(out)", ["guide.jl"]),
    ("guide: metalens diffraction limit uses λ/2NA", "gui/server/metalens_api.jl",
     "\"fwhm_dl_um\" => 0.886 * λd / (2NA)", "\"fwhm_dl_um\" => λd / (2NA)", ["guide_metalens"]),
    ("guide: squeezing dB uses 10 r / ln 10", "gui/server/spdc_api.jl",
     "\"squeezing_ideal_dB\" => 20r / log(10)", "\"squeezing_ideal_dB\" => 10r / log(10)", ["guide_spdc"]),
    ("guide: SHG enhancement against the wrong film", "gui/server/wave.jl",
     "\"enhancement\" => ηf > 0 ? η / ηf : nothing", "\"enhancement\" => ηf > 0 ? η / (2ηf) : nothing", ["guide_nonlinear"]),
)
