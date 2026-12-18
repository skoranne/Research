# MetaFD Studio: shared conventions

## Structure document (`"schema": "metafd-structure/1"`)

All lengths in µm, angles in degrees. Lab frame as in `src/spdc.jl`: x, y in plane, z = depth (+z from superstrate into
substrate). X-cut LiNbO3: crystal c-axis along lab **y** (`crystal.c_axis = "y"`); Z-cut: c-axis along lab z.

```json
{
  "schema": "metafd-structure/1",
  "name": "dimer quasi-BIC (recommended)",
  "source": {"lambda_um": 1.55, "pol": "y", "theta_deg": 0, "phi_deg": 0, "side": "top",
             "intensity_W_cm2": 1e6, "kind": "cw"},            // kind: cw | pulse (then "fwhm_ps")
  "superstrate": "air",
  "substrate": "SiO2",
  "layers": [                                                   // top (superstrate side) to bottom (substrate side)
    {"name": "LN film", "material": "LiNbO3", "thickness_um": 0.3, "patterned": true, "nonlinear": true}
  ],
  "pattern": {                                                  // geometry inside the first patterned layer
    "type": "dimer_grating",          // none | grating | dimer_grating | pillar_array | nanodisk_array | metalens | sheet
    "period_um": [0.9166, 0.9166],    // [Λx, Λy]; 1D gratings use Λx (lines along y)
    "etch_um": 0.3,                   // etch depth (= thickness for fully etched)
    "fill": 0.7, "alpha": 0.15,       // dimer: bars fΛ/2 and f(1-α)Λ/2 centred at Λ/4, 3Λ/4
    "shape": "circle", "w_um": 0.4, "d_um": 0.4, "rot_deg": 0,  // pillars / nanodisks (w=d=diameter for circle)
    "lens": {"D_um": 20, "f_um": 10, "widths_um": [], "harmonic": "SH"}   // metalens only
  },
  "sheets": [ {"z_index": 0, "kind": "graphene", "sigma_S": 6.08e-5} ],   // optional 2D conductive sheets at interfaces
  "crystal": {"c_axis": "y", "d33_pm_V": 25.2, "d31_pm_V": 4.4, "d22_pm_V": 2.1},
  "loss_Q": 2000                                                // optional material-loss cap Im ε = Re ε / Q
}
```

Materials (names understood by every adapter): `air`, `SiO2` (Malitson), `LiNbO3` (Zelmon, uniaxial, χ2 3m),
`Si`, `SiN`, `TiO2`, `Au` (Rakic / Drude-Lorentz), `ITO`, or `{"n": 2.0}` / `{"eps": [ex, ey, ez]}` constants.

## Job result (`result.json` written by a runner in `jobs/`)

```json
{"solver": "rcwa_jl", "ok": true, "timing_s": 12.3, "node": "local",
 "metrics": {"R": 0.12, "T": 0.80, "eta_shg_cm2_W": 1.1e-10, "lambda_res_um": 1.55, "Q": 2260},
 "spectra": {"x": [..], "xlabel": "λ (µm)", "series": {"R": [..], "T": [..], "eta_shg_cm2_W": [..]}},
 "fields": {"Ez_ff": {"nx": 128, "ny": 128, "x": [x0, x1], "y": [y0, y1], "re": [...], "im": [...]},
            "frames": {...}},                      // optional field maps / animation frames
 "invariants": {...},                              // optional, filled by solvers that output vacuum-region fields
 "notes": ["..."], "warnings": ["..."]}
```

Metric keys that mean the same thing must use the same name across solvers so Compare can line them up:
`R`, `T`, `A`, `eta_shg_cm2_W` (P_SH / (P_FF I_FF), all propagating SH channels), `eta_shg_top_cm2_W`,
`eta_shg_bottom_cm2_W`, `lambda_res_um`, `Q`, `pairs_per_s_mW`, `focal_um`, `fwhm_um`, `eff_focus`, `phase_rad`.
Spectra series use the same keys; x is λ in µm unless `xlabel` says otherwise.

## Server modules

`server/*.jl` are included in name order after `core.jl` (`00_physics.jl`, `01_jobs.jl` first); they call `route!`, `solver!`, `warmup!`.
Add-on physics modules from `../src` are included once in `server/00_physics.jl` (VacuumQED, VacuumCell, SPDC/RCWA)
and shared by name (`VQ`, `VC`, `SP`, `RC`) — do not include them a second time elsewhere.
