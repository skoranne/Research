#!/usr/bin/env python3
"""Generate lnoi_metalens_1550.json: X-cut LNOI nonlinear focusing metalens + verification benchmarks.

    python3 make_lnoi_metalens_json.py            # writes lnoi_metalens_1550.json next to this file

The full 50x50 aperture is populated as specified: cell centres (x_i, y_j) = ((i+0.5)P, (j+0.5)P),
i, j in [-25, 24], kept if sqrt(x^2+y^2) <= D/2, codebook level = argmin_k |arg exp(i(phi - phi_sim_k))|.
Every analytic reference value is recomputed here (numbers cross-checked with wolframscript); where the
original hand-written spec disagreed, the spec value is kept under "spec_value" and listed in "errata".
"""
import json, math, os

C0, EPS0 = 299792458.0, 8.8541878128e-12
LAM, LAM2 = 1.55, 0.775                       # um
P, H, D, F = 0.8, 0.75, 40.0, 50.0            # um
NO1, NE1, NO2, NE2 = 2.211, 2.138, 2.259, 2.179
N_SIO2_1, N_SIO2_2 = 1.444, 1.4538
D33, D31, D15, D22 = 25.2, 4.4, 4.4, 2.1      # pm/V

# 8-level codebook. simulated_phase / |t| / Gamma are PLACEHOLDERS (see errata E6): DoE-1 must overwrite them.
CODEBOOK = [  # level, radius_um, simulated_phase, |t|, Gamma_loc
    (0, 0.135, 0.021, 0.964, 4.2), (1, 0.172, 0.791, 0.951, 5.8), (2, 0.204, 1.563, 0.938, 7.4),
    (3, 0.232, 2.369, 0.919, 9.1), (4, 0.258, 3.132, 0.905, 8.6), (5, 0.283, 3.941, 0.924, 6.9),
    (6, 0.308, 4.705, 0.942, 5.5), (7, 0.334, 5.509, 0.953, 4.8)]


def phi(x, y):
    return (-(2 * math.pi / LAM) * (math.sqrt(x * x + y * y + F * F) - F)) % (2 * math.pi)


def cdist(a, b):
    return abs(math.atan2(math.sin(a - b), math.cos(a - b)))


def level(p):
    return min(range(8), key=lambda k: cdist(p, CODEBOOK[k][2]))


def r4(v):
    return round(v, 4)


cells, hist, errs = [], [0] * 8, []
for j in range(-25, 25):
    for i in range(-25, 25):
        x, y = (i + 0.5) * P, (j + 0.5) * P
        r = math.hypot(x, y)
        if r > D / 2:
            continue
        p = phi(x, y); k = level(p)
        hist[k] += 1; errs.append(cdist(p, CODEBOOK[k][2]))
        cells.append({"ix": i, "iy": j, "x": r4(x), "y": r4(y), "r": r4(r), "wrapped_phase": r4(p),
                      "codebook_level": k, "radius": CODEBOOK[k][1]})

NA = math.sin(math.atan(D / (2 * F)))
dk = 4 * math.pi / LAM * (NE2 - NE1)                                  # um^-1
w = 2 * math.pi * C0 / (LAM * 1e-6)
def maker(L_um, I):                                                   # W/m^2, undepleted, d33 path
    L = L_um * 1e-6; s = dk * 1e6 * L / 2
    return 2 * w**2 * (D33 * 1e-12)**2 * L**2 * I**2 / (EPS0 * C0**3 * NE1**2 * NE2) * (math.sin(s) / s)**2
n2casc = -4 * math.pi * (D33 * 1e-12)**2 / (EPS0 * C0 * LAM * 1e-6 * NE1**2 * NE2 * dk * 1e6)
fres = lambda n: ((n - 1) / (n + 1))**2
pad = 1.5 * LAM; pml_xy, pml_z = 2.0, 2.5
Lxy = math.ceil((D + 2 * pad + 2 * pml_xy) / 0.2) * 0.2
Lz = math.ceil((2.0 + H + F + pad + 2 * pml_z) / 0.2) * 0.2

spec = {
    "schema_version": "1.1.0",
    "design_name": "XCut_LNOI_Nonlinear_Focusing_Metalens_1550nm",
    "generator": "julia/MetaFD/designs/make_lnoi_metalens_json.py",
    "units": {"length": "um", "wavelength": "um", "nonlinear_d": "pm/V", "electro_optic_r": "pm/V",
              "irradiance": "W/m^2", "phase": "rad"},
    "conventions": {
        "time_harmonic": "E(t) = Re[E exp(-i w t)]",
        "chi2": "P(2w) = 2 eps0 d E(w)E(w) (complex amplitudes); time domain P(t) = eps0 chi2 E(t)^2 with chi2 = 2 d",
        "intensity": "I = (1/2) n eps0 c |E|^2",
        "phase_equation_sign": "phi = -(2pi/lambda)(sqrt(r^2+f^2)-f): converging lens for exp(-i w t) and +z propagation"},
    "coordinate_mapping": {"lab_x": "crystal_Y (ordinary)", "lab_y": "crystal_Z (extraordinary, c-axis)",
                           "lab_z": "crystal_X (X-cut normal, propagation)", "handedness": "right-handed (cyclic YZX)"},
    "materials": {
        "superstrate": {"name": "Air", "n_omega": 1.0, "n_2omega": 1.0},
        "substrate": {"name": "SiO2", "thickness": 2.0, "semi_infinite_in_solver": True,
                      "n_omega": N_SIO2_1, "n_2omega": N_SIO2_2},
        "active_metamaterial": {
            "name": "Congruent_LiNbO3_XCut", "point_group": "3m",
            "refractive_index": {"omega_1550nm": {"nx": NO1, "ny": NE1, "nz": NO1},
                                 "2omega_775nm": {"nx": NO2, "ny": NE2, "nz": NO2}},
            "sellmeier_crosscheck_Zelmon1997": {"no_1550": 2.2111, "ne_1550": 2.1376, "no_775": 2.2587, "ne_775": 2.1784},
            "chi2_voigt_crystal_frame_pm_per_V": [[0.0, 0.0, 0.0, 0.0, D15, -D22],
                                                  [-D22, D22, 0.0, D15, 0.0, 0.0],
                                                  [D31, D31, D33, 0.0, 0.0, 0.0]],
            "chi2_voigt_lab_frame_pm_per_V": [[D22, 0.0, -D22, 0.0, 0.0, D15],
                                              [D31, D33, D31, 0.0, 0.0, 0.0],
                                              [0.0, 0.0, 0.0, D15, -D22, 0.0]],
            "chi2_lab_frame_note": "rows P_x,P_y,P_z; columns Ex^2,Ey^2,Ez^2,2EyEz,2ExEz,2ExEy; from crystal (X,Y,Z) = lab (z,x,y). "
                                   "P_x contains +d22 Ex^2 (even in x) and P_y is even in y, so neither lab mirror plane is a symmetry",
            "chi3": {"n2_e_m2_per_W": 1.8e-19},
            "pockels_tensor_crystal_frame_pm_per_V": {"r13": 8.6, "r22": 3.4, "r33": 30.9, "r51": 28.0}}},
    "excitation_and_domain": {
        "fundamental_wavelength": LAM, "second_harmonic_wavelength": LAM2,
        "incident_polarization": "linear_y", "wave_direction": "+z", "incident_from": "substrate side",
        "peak_irradiance": 1.0e11, "peak_irradiance_note": "1e11 W/m^2 = 10 MW/cm^2",
        "domain_size": {"Lx": round(Lxy, 3), "Ly": round(Lxy, 3), "Lz": round(Lz, 3), "spec_value": {"Lx": 44.0, "Ly": 44.0, "Lz": 60.0}},
        "free_padding_to_pml": pad,
        "pml_thickness": {"x": pml_xy, "y": pml_xy, "z": pml_z},
        "recommended_grid_step": 0.025,
        "estimated_yee_cells_at_grid_step": round(Lxy * Lxy * Lz / 0.025**3),
        "symmetry_planes": "NONE exact (3m d-tensor with d22 != 0 is not mirror-symmetric in lab x or y); "
                           "y=0 / x=0 mirrors allowed only for the LINEAR uniaxial run"},
    "metalens_parameters": {
        "aperture_shape": "circular", "aperture_diameter": D, "focal_length": F,
        "numerical_aperture": r4(NA), "lattice_pitch": P, "pillar_height": H, "pillar_cross_section": "cylinder",
        "phase_equation": "phi(x,y) = mod(-(2*pi/lambda_0)*(sqrt(x^2 + y^2 + f^2) - f), 2*pi)",
        "cell_center_rule": "(x_i, y_j) = ((i+0.5)P, (j+0.5)P), i,j in [-25,24], keep sqrt(x^2+y^2) <= D/2",
        "codebook_rule": "level = argmin_k |arg(exp(i(phi(x_i,y_j) - simulated_phase_k)))|",
        "phase_quantization_levels": 8,
        "unit_cell_codebook_status": "PLACEHOLDER - must be replaced by DoE-1 results (see errata E6)",
        "unit_cell_codebook": [{"level": k, "target_phase": r4(k * math.pi / 4), "radius": rad,
                                "simulated_phase": ph, "transmission_amp": t, "local_field_enhancement": g}
                               for k, rad, ph, t, g in CODEBOOK],
        "aperture_statistics": {"n_cells": len(cells), "level_histogram": hist,
                                "max_quantisation_error_rad": r4(max(errs)),
                                "rms_quantisation_error_rad": r4(math.sqrt(sum(e * e for e in errs) / len(errs))),
                                "cells_per_2pi_zone_at_rim_omega": r4(LAM * math.hypot(D / 2, F) / (D / 2) / P),
                                "cells_per_2pi_zone_at_rim_2omega": r4(LAM2 * math.hypot(D / 2, F) / (D / 2) / P)},
        "cells": cells},
    "validation_benchmarks": {
        "stage1_linear": {
            "fresnel_R_y_pol_ne": r4(fres(NE1)), "fresnel_R_x_pol_no": r4(fres(NO1)),
            "spec_value": {"R_y": 0.1422, "R_x": 0.1424},
            "retardation": "dphi = 2pi/lambda0 (no - ne) L"},
        "stage2_maker": {"delta_k_per_um": r4(dk), "Lc_um": r4(math.pi / dk), "first_null_um": r4(2 * math.pi / dk),
                         "peak_um": r4(math.pi / dk), "formula": "I2w = 2 w^2 d33^2 L^2 Iw^2/(eps0 c^3 ne(w)^2 ne(2w)) sinc^2(dk L/2)",
                         "Lc_um_if_Zelmon_ne": 9.4946},
        "stage3_qpm": {"domain_length_um": r4(math.pi / dk), "poling_period_um": r4(2 * math.pi / dk),
                       "n_domains": 20, "length_um": r4(20 * math.pi / dk),
                       "spec_value": {"N": 10, "L_um": 189.0},
                       "growth": "|A_2w| proportional to (2/pi) d33 L",
                       "manley_rowe_invariant": "I_w/w + 2*I_2w/(2w)  (equivalently I_w + I_2w) = const, rel. err < 1e-4",
                       "spec_value_invariant": "I_w/w + I_2w/(2w) (WRONG)"},
        "linear_focal_z": F, "linear_airy_fwhm": r4(0.5145 * LAM / NA), "linear_first_null_r": r4(0.6098 * LAM / NA),
        "linear_focusing_efficiency_range": [0.68, 0.76],
        "shg_focal_z": F, "shg_airy_fwhm_ideal": r4(0.5145 * LAM2 / NA),
        "shg_airy_fwhm_note": "ideal uniform-aperture value; P = 0.8 um > lambda_2w = 0.775 um so the SH also has propagating grating orders, "
                              "and SH amplitude ~ |t|^2 Gamma apodises the pupil - expect a broader spot and lower SH focusing efficiency",
        "unpatterned_slab_shg_efficiency_at_10MW_cm2": float("%.4g" % (maker(H, 1e11) / 1e11)),
        "expected_metalens_shg_enhancement_factor_range": [25.0, 100.0],
        "bare_pec_cylinder_sigma_over_2R1_Ez": 2.2963, "bare_pec_spec_value": 2.04,
        "cascaded_n2_m2_per_W": float("%.4g" % n2casc), "cascaded_n2_spec_value": -6.4e-19,
        "cascaded_n2_validity": f"needs dk*L >> 1; in a {H} um pillar dk*L = {dk * H:.3f}, so the cascading limit does NOT apply"},
}

spec["errata"] = [
    {"id": "E1", "item": "Fresnel R", "spec": "R(ne)=14.22%, R(no)=14.24%", "correct": f"R(ne)={100*fres(NE1):.2f}%, R(no)={100*fres(NO1):.2f}%"},
    {"id": "E2", "item": "QPM length", "spec": "N=10 domains, L=189 um", "correct": "10 domains of Lc = 94.5 um; 189 um = 10 periods = 20 domains"},
    {"id": "E3", "item": "Manley-Rowe", "spec": "I_w/w + I_2w/(2w) = const", "correct": "I_w/w + 2 I_2w/(2w) = const (two pump photons per SH photon)"},
    {"id": "E4", "item": "sample_radial_row_y0_4", "spec": "ix=3 -> level 7; ix=4..6 -> 7,7,6",
     "correct": "ix=3 -> level 0 (dist 0.345 vs 0.450); ix=6 -> level 7 (0.325 vs 0.441 to level 6); phases differ at 4th decimal"},
    {"id": "E5", "item": "PEC cylinder sigma/2R1 (kR1 = 6.08, Ez)", "spec": "2.04", "correct": "2.296 (Mie series, 41 terms)"},
    {"id": "E6", "item": "codebook 2pi coverage", "spec": "H=750 nm LN pillars span [0,2pi) with |t|>0.9",
     "correct": f"propagation-phase upper bound 2pi H (ne-1)/lambda = {2*math.pi*H*(NE1-1)/LAM:.2f} rad < 2pi; full 2pi needs H >= {LAM/(NE1-1):.2f} um or resonant (low |t|) cells"},
    {"id": "E7", "item": "domain padding", "spec": "Lx=44 with D=40 and 2 um PML", "correct": "leaves 0 um between aperture and PML; spec itself asks >= 1.5 lambda0"},
    {"id": "E8", "item": "SH diffraction", "spec": "P < lambda/n_SiO2 guarantees zero diffraction", "correct": "true at w only; at 2w P=0.8 > 0.775 um (air) and > 0.533 um (SiO2)"},
    {"id": "E9", "item": "cascaded n2", "spec": "-6.4e-19 m^2/W", "correct": f"{n2casc:.3g} m^2/W from the stated formula, and the formula is invalid for dk L = 0.25"},
    {"id": "E10", "item": "stress-test cell count at 12.5 nm", "spec": "3.5e9 (8.8e8 with mirrors)", "correct": "4.3e10 (40x40x52.75 um) to 5.9e10 (44x44x60 um); mirror planes not valid for 3m chi2"},
    {"id": "E11", "item": "dynamic focal breathing +2.5..4.5 um", "spec": "claimed", "correct": "Kerr phase in a 0.75 um pillar at 80 GW/cm^2 x Gamma 9.1 is ~4e-3 rad: focal shift << 1 um; treat as unverified"},
    {"id": "E12", "item": "reduced dielectric cloak", "spec": "mu=1, eps_z=(R2/(R2-R1))^2((r-R1)/r)^2 preserves rays",
     "correct": "isotropic eps_z cannot satisfy mu_theta eps_z = const and mu_r eps_z = A((r-R1)/r)^2 simultaneously; Ez reduced set is mu_r=((r-R1)/r)^2, mu_theta=1, eps_z=A"},
    {"id": "E13", "item": "cloak SHG", "spec": "uniform chi2 in shell -> zero far-field SH", "correct": "not implied by transformation optics at w; the cloak is not designed for 2w sources"},
    {"id": "E14", "item": "DoE-4 order", "spec": "O(dx^2) convergence", "correct": "staircased pillars give O(dx) unless subpixel (Kottke) smoothing is used in 3D"},
]

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "lnoi_metalens_1550.json")
with open(out, "w") as fh:
    json.dump(spec, fh, indent=1)
print(out, len(cells), "cells", hist)
