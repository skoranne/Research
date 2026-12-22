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

The `nesl_yee3d` runners add a `"yee"` object (read by the NESL FDTD page): `mode` (`verify` | `run` | `wave`), `backend`,
`nesl_home`, and per mode: `rows` (verify: `grid`, `prec`, `variant`, `medium`, `max_abs_err`, `tol`, `ok`); `verdict`
(`ok` | `WRONG` | `UNRESOLVED` | `UNVALIDATED`), `state_rel_err`, `tol`, `timer_rate_gcs`, `energy_drift`, `mem_drop_gb`, `wall_s`
(run; the rate itself is `metrics.rate_gcs`, G cell-steps/s); `w_measured`, `w_yee`, `w_exact`, `vp_error_measured`,
`vp_error_yee`, `max_abs_err` (wave). A run whose verdict is `WRONG` is a failed job.

Metric keys that mean the same thing must use the same name across solvers so Compare can line them up:
`R`, `T`, `A`, `eta_shg_cm2_W` (P_SH / (P_FF I_FF), all propagating SH channels), `eta_shg_top_cm2_W`,
`eta_shg_bottom_cm2_W`, `lambda_res_um`, `Q`, `pairs_per_s_mW`, `focal_um`, `fwhm_um`, `eff_focus`, `phase_rad`.
Spectra series use the same keys; x is λ in µm unless `xlabel` says otherwise.

## Server modules

`server/*.jl` are included in name order after `core.jl` (`00_physics.jl`, `01_jobs.jl` first); they call `route!`, `solver!`, `warmup!`.
Add-on physics modules from `../src` are included once in `server/00_physics.jl` (VacuumQED, VacuumCell, SPDC/RCWA)
and shared by name (`VQ`, `VC`, `SP`, `RC`) — do not include them a second time elsewhere.

## Cloaking page (`cloak`, `server/cloak_api.jl`)

The cloak designer does not use the structure document; its requests carry a **cloak spec** (lengths in µm, e^{-iωt},
impedances in Ω with the engineering convention Z_s = R + jX, X > 0 inductive):

```json
{"geometry": "cylinder", "pol": "TM", "kind": "shell",      // geometry: cylinder | sphere; pol (cylinder): TM = E ∥ axis | TE = H ∥ axis
 "lambda_um": 0.5, "band": [0.4, 0.7], "npts": 151, "eps_b": 1,  // kind: shell | mantle | to_reduced | none
 "core": {"eps": [4.0, 0.0], "radius_um": 0.05},             // eps: [re, im] or "pec"
 "shell": {"material": "Ag", "radius_um": 0.0615},           // Ag | Au (Rakić LD) | {"eps": [re, im]} | {"drude": [εinf, ωp_eV, γ_eV]}
 "mantle": {"radius_um": 0.055, "X_ohm": 487, "R_ohm": 0, "dispersion": "inductive"},   // inductive | capacitive | constant
 "to": {"R2_um": 0.2, "loss_tan": 0},                        // reduced Schurig/Cummer cloak around a PEC core
 "maps": true, "map_n": 101}
```

`POST /api/cloak/solve` returns `lambda_um`, `bare` / `cloak` {sca, abs, ext} (µm per unit length for the cylinder, µm²
for the sphere), `reduction_dB`, `metrics` (incl. `band10` = the contiguous ≥ 10 dB band around λ0), `orders`,
`farfield`, `maps`, `checks`, `tolerance`, `quasi_static`. `POST /api/cloak/design` adds `goal` (point | band) and
returns the same plus `design` {key, value, qs, objective}. The full-wave check is the job solver `meep_cloak`
(`jobs/run_cloak_meep.py`, spark) with `params.cloak` = the spec and optional `params.mie` = the Mie curves.

## User guide (`guide`, `server/guide_api.jl`, `static/views/guide.js`)

Chapters are `static/guide/NN_topic.md` (NN two digits; the id is the file name without `.md`, matching
`^\d{2}_[A-Za-z0-9][A-Za-z0-9_-]{0,63}$`). Images live in `static/guide/img/` and are referenced as `img/NAME.png`.
`GET /api/guide/list` returns `{chapters: [{id, num, title, file, bytes}]}` sorted by (num, id), with the title taken
from the first `# ` heading. `GET /api/guide/chapter?id=` returns `{id, num, title, text}` (400 for a malformed id,
404 for a missing chapter). The page renders a safe Markdown subset (headings, paragraphs, lists, tables, quotes,
fenced code, inline code/bold/italic, links, images) without `innerHTML`. Links: `#/<view>` (must be a registered
view), `NN_topic.md` (another chapter), `http(s)://` (new tab); anything else is shown as a broken link.
A fenced block ```` ```studio-structure <view> ```` holds a structure document; the page shows it as a card with a
button that calls `store.set(structure, 'guide')` and opens `<view>` (default `structure`). URL parameters:
`#/guide?ch=<id>`, `#/guide?ch=<id>&load=<k>` (load the k-th structure block and open its page),
`#/guide?selftest=1` (renders every chapter and writes a JSON report into `<pre id="guide-selftest">`).

## Superconducting qubits (`sqc`, `server/sqc_api.jl`, `static/views/sqc.js`, physics in `src/sqc.jl`)

Units: frequencies are E/h in GHz unless the key says MHz/kHz; capacitances fF; lengths µm (mm for `length_mm`).
All routes are POST with a JSON body except `GET /api/sqc/presets` (substrates, junction defaults, references).
Invalid or out-of-range input is a 400 (physics `ArgumentError`s are mapped to 400 too).

| route | body | returns (main keys) |
|---|---|---|
| `/api/sqc/junction` | `Tc, T_K, mode: EJ\|Ic\|Rn, value, Jc_uA_um2, cs_fF_um2, d` | `Delta0_ueV, Delta_ueV, IcRn_uV, Ic_nA, Rn_kOhm, EJ_GHz, LJ_nH, area_um2, side_nm, CJ_fF, ab_curve, squid, warnings` |
| `/api/sqc/transmon` | `EJ_GHz, EC_GHz \| C_fF, ng, N` | `levels_GHz, f01_GHz, f12_GHz, alpha_MHz, f01_asym_GHz, alpha_asym_MHz, n01, n12, n01_asym, dispersion_kHz, koch_dispersion_kHz, f01_dispersion_kHz, bands, convergence [{N, err_GHz}], mathieu {max_diff_GHz}, phase {phi, V_GHz, prob, levels_GHz, max_diff_GHz, cos_expect}, sweep, C_sigma_fF, N, warnings` |
| `/api/sqc/tunable` | `EJsum_GHz, d, EC_GHz, phi_bias, A_phi_uPhi0` | `phi, f01_GHz` (curve), `f_max_GHz, f_min_GHz, EJ_bias_GHz, f01_bias_GHz, dfdphi_GHz_per_Phi0, Tphi_flux_us` |
| `/api/sqc/readout` | `EJ_GHz, EC_GHz, fr_GHz, w_um, s_um, substrate \| eps_r, h_um, beta \| g_MHz, kappa_MHz` (0 = 2\|χ\|) | `length_mm, eeff, Z0_Ohm, Cr_fF, Vrms0_uV, beta, Cg_fF, g_MHz, Delta_GHz, chi_MHz, chi_exact_MHz, kappa_MHz, Qext, T1_purcell_us, n_crit, warnings` |
| `/api/sqc/pads` | `Lp_um, Wp_um, s_um, gp_um, wc_um, lc_um, sc_um, substrate \| eps_r, CJ_fF, Cm_fF?` (2×2 or 3×3 Maxwell matrix, fF; order pad1, pad2, coupler), `target_CS_fF?` | `analytic {Cm_fF, parts_fF, C_sigma_fF, EC_GHz, beta}`, `palace {…}` (if `Cm_fF`), `ratio_analytic_over_palace`, `Wp_for_target_um` |
| `/api/sqc/coupling` | `mode: direct\|bus, f1_GHz, f2_GHz, a1_MHz, a2_MHz, Cc_fF, C1_fF, C2_fF \| g1_MHz, g2_MHz, fr_GHz, Omega_MHz` | `J_MHz, zz_kHz, zz_exact_kHz, t_cz_ns, t_iswap_ns, t_cr_ns, warnings` |
| `/api/sqc/design` | spec (`f01_GHz, ratio, Jc_uA_um2, Tc, cs_fF_um2, fr_GHz, g_MHz, w_um, s_um, substrate, h_um, kappa_MHz, T1_us, T2_us, d, f_max_GHz`) | `spec, qubit, junction, pads_target, readout, coherence, tunable, warnings` |
| `/api/sqc/qasm` | `qasm \| example, native: cz\|iswap\|cr, J_MHz, T1_us, T2_us, t1q_ns, Omega_MHz, Delta_MHz, alpha_MHz, t_ro_ns, readout_error` | `counts, t2q_ns, duration_ns, duration_with_readout_ns, fidelity, fidelity_gates, fidelity_idle, fidelity_readout, per_gate_error, n_qubits, Tphi_us, warnings, notes` |

The QASM route parses with the Quantum computer page's `qc_parse` / `qc_compile_basis` (read-only use).
Job solver `sqc_palace` (`jobs/run_sqc_palace.py`, node spark → Palace on 10.0.0.102): `params.geometry` =
`transmon` (pads `Lp, Wp, s, gp, wc, lc, sc`, `CJ_fF`) or `cpw` (`w_cpw, s_cpw, L1, L2`); common `eps_r, hs, ha,
margin, h_min, h_max, grade, order, np, wait_min, palace_timeout_s` (µm). The result has `metrics` {`Cij_fF`,
`C_sigma_fF`, `beta`, `C12_mutual_fF`, `Ca_fF`, `Cb_fF`, `EC_GHz`} or {`Cl_pF_per_m`}, plus `maxwell_fF {names, C}`
and `palace_mesh`. The page URL accepts `#/sqc?tab=<design|junction|transmon|tunable|readout|pads|coupling|qasm>` and
`&palace=<job id>` (loads a finished job's matrix into the Pads tab).

## EUV mirror page (`server/euv_api.jl`, `static/views/euv.js`)

The EUV page does not use the structure document; it has its own **stack document** (nm, degrees, top → bottom):

```json
{"name": "Mo/Si ideal (Ru cap)", "lambda_nm": 13.5, "theta_deg": 6, "pol": "u",   // u = (Rs + Rp)/2
 "roughness": "nc", "sigma_nm": 0.0,                                              // nc = Névot–Croce, dw = Debye–Waller
 "cap":    [{"material": "Ru", "d_nm": 2.0}],
 "period": [{"material": "Si", "d_nm": 4.10, "role": "spacer"}, {"material": "Mo", "d_nm": 2.86, "role": "absorber"}],
 "N": 40, "substrate": "SiO2",
 "materials": {"myMoS2": {"formula": "MoS2", "density": 4.8}}}                    // optional stack-local materials
```

`material` is a library name (`GET /api/euv/materials`), `{"formula", "density"}` (Henke f1, f2; g/cm³) or `{"n": [re, im]}`
(Im ≥ 0). A layer's optional `sigma_nm` is the roughness of the interface at its top. `role` (absorber / spacer, one each)
marks the layers the (d, Γ) optimiser rescales; others are fixed interlayers. Reflection amplitudes: r_s of E_y, r_p of
H_y (the r_p convention of `src/euv_fdtd.jl`). The full-wave check is the job solver `euv_ml_fdtd` with the params of
`POST /api/euv/fdtd_params` (an empty structure document); its result has `metrics` (R_s_fdtd, R_p_fdtd, err_r_max,
order, err_r_richardson, parratt_vs_euvtmm) and `rows` (one per grid step h).
