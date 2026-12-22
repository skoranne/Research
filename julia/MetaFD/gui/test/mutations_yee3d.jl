# NESL FDTD page and gallery comparison (see mutation.jl). Each must be killed by the named test files.
append!(MUTATIONS, [
    ("yee: CFL limit ignores the dimension", "gui/server/yee3d_api.jl", "yee_cfl_limit(dims, nmin) = nmin / sqrt(max(1, count(>(1), dims)))",
     "yee_cfl_limit(dims, nmin) = nmin", ["yee3d"]),
    ("yee: dispersion relation sin(x/2)^2 -> sin(x)^2/4", "gui/server/yee3d_api.jl", "q = S / n * sqrt(sum(x -> sin(x / 2)^2, kh))",
     "q = S / n * sqrt(sum(x -> sin(x)^2 / 4, kh))", ["yee3d"]),
    ("yee: reference kernel Hz sign", "gui/jobs/lib/yee3d_ref.jl", "hz[i, j, k] -= c * ((ey[ip, j, k]", "hz[i, j, k] += c * ((ey[ip, j, k]", ["yee3d"]),
    ("yee: reference kernel wraps the wrong way in z", "gui/jobs/lib/yee3d_ref.jl", "        km = wm(k, nz)", "        km = wp(k, nz)", ["yee3d"]),
    ("yee: plane-wave H half a step ahead instead of behind", "gui/jobs/lib/yee3d_ref.jl", "cos(kh * (i - 1 + 0.5) + w / 2)", "cos(kh * (i - 1 + 0.5) - w / 2)", ["yee3d"]),
    ("yee: defective build only warns", "gui/server/yee3d_api.jl", "b[\"status\"] == \"bad\" && add(\"build\", \"error\"", "b[\"status\"] == \"bad\" && add(\"build\", \"warn\"", ["yee3d"]),
    ("yee: blocked run is started anyway", "gui/server/yee3d_api.jl", "    pf[\"n_error\"] > 0 || return nothing\n", "    return nothing\n", ["yee3d"]),
    ("yee: memory guard left out of the memory check", "gui/server/yee3d_api.jl", "elseif mem > ma - guard", "elseif mem > ma", ["yee3d"]),
    ("yee: GPU threshold check off", "gui/server/yee3d_api.jl", "cells < node[\"gpu_threshold_elements\"]", "cells < 0", ["yee3d"]),
    ("yee: invalid rows used for the rate estimate", "gui/server/yee3d_api.jl", "c = filter(r -> r[\"valid\"] && startswith(r[\"runtime\"], pre)",
     "c = filter(r -> startswith(r[\"runtime\"], pre)", ["yee3d"]),
    ("gallery: quarter-wave phase halved", "gui/server/studies_api.jl", "δ = 2π * n * (λ0 / 4n) / λ", "δ = π * n * (λ0 / 4n) / λ", ["studies"]),
    ("gallery: R error halved", "gui/server/studies_api.jl", "\"max_dR\" => maximum(abs.(R .- Re))", "\"max_dR\" => maximum(abs.(R .- Re)) / 2", ["studies"]),
    ("gallery: invalid rate rows counted", "gui/server/studies_api.jl", "v = filter(r -> r[\"valid\"], rows)", "v = rows", ["studies"]),
])
