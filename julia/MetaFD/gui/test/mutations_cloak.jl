# Mutations for the Cloaking page (gui/server/cloak_api.jl and its physics add-on src/cloak.jl); killed by
# gui/test/t_cloak.jl and t_guide_cloak.jl. The core suite has its own set (test/mutations_cloak.jl).
#   cd julia/MetaFD && julia --project=gui gui/test/mutation.jl cloak
const CKF = "gui/server/cloak_api.jl"
const CKS = "src/cloak.jl"
const CKT = ["cloak", "guide_cloak"]
append!(MUTATIONS, [
    ("cloak: mantle Z_s = R + jX taken as R + iX (inductive ↔ capacitive)", CKF, "complex(sp[\"R\"], -X)", "complex(sp[\"R\"], X)", CKT),
    ("cloak: inductive sheet dispersion inverted (X ∝ λ)", CKF, "X0 * λ0 / λ : sp[\"disp\"]", "X0 * λ / λ0 : sp[\"disp\"]", CKT),
    ("cloak: shell tolerance scales the outer radius, not the thickness", CKF, "t = (sp[\"b\"] - sp[\"a\"]) * scale_shell",
     "t = sp[\"b\"] * scale_shell - sp[\"a\"]", CKT),
    ("cloak: bandwidth relative to the band width, not λ0", CKF, "\"frac_pct\" => 100 * (hi - lo) / λ0", "\"frac_pct\" => 100 * (hi - lo) / (λs[end] - λs[1])", CKT),
    ("cloak: second-kind Hankel function (incoming wave)", CKS, "besselj_seq(nmax, z) .+ im .* bessely_seq(nmax, z)\nend",
     "besselj_seq(nmax, z) .- im .* bessely_seq(nmax, z)\nend", CKT),
    ("cloak: σ_sca without the factor 2 for ±n", CKS, "ss = abs2(c[1]) + 2 * sum(abs2, @view c[2:end]; init = 0.0)",
     "ss = abs2(c[1]) + sum(abs2, @view c[2:end]; init = 0.0)", CKT),
    ("cloak: TM quasi-static shell sign (ε_s + 1)", CKS, "(εs - 1) * (εs + εc) / ((εs - εc) * (εs + 1)) : (εs - 1) / (εs - εc)",
     "(εs - 1) * (εs + εc) / ((εs - εc) * (εs + 1)) : (εs + 1) / (εs - εc)", CKT),
    ("cloak: reduced TO μ_r not squared", CKS, "mur(r) = (ideal ? (r - R1) / r : ((r - R1) / r)^2) * lf",
     "mur(r) = (ideal ? (r - R1) / r : ((r - R1) / r)) * lf", CKT),
])
