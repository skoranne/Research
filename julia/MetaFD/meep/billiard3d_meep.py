# Independent check of src/billiard_pic3d.jl with MEEP (Python because MEEP has no Julia interface): nitride film 0.50 um in oxide, 940 nm, E normal to the chip.
#   python billiard3d_meep.py guide RES | bend R RES | wall RES
# guide: index of the 0.38 um guide. bend: share of the guide mode behind a quarter circle. wall: share of the film mode reflected by 0.3 um of copper across everything.
# Results: guide 1.7116 at 40, 1.7127 at 60 points per um; bend of 2 um 2.054 dB at 20, 2.181 dB at 30, 2.202 dB at 40 (limit of the last two 2.23 dB; our code 2.263 and 2.282 dB at steps of 0.05 and 0.04 um).
# Film of 0.30 um and guide of 0.45 um (first design): guide 1.6068 at 60; bend of 3 um 3.493 dB at 20, 3.827 dB at 30. The copper cases (wall, angle), run for that film only, did not settle:
# 0.875 at 100 points, 0.937 and 0.896 at 60 and 120, around the 0.909 of mode matching; they are kept for the record and not used as a reference.
# Conventions of MEEP: f = 1/lambda, fields exp(-i w t); the mirror z = 0 has phase -1 for E along z.
import sys, meep as mp, numpy as np
mp.verbosity(0)
LAM, T, WG = 0.94, 0.50, 0.38
N1, N2, NCU = 2.0163732138185333, 1.452, 0.2438817667233469 + 6.029117710301326j      # bp_sin(0.94), bp_ox(), bl_metal_n(:Cu, 0.94)
KG = 1.71; f0 = 1 / LAM; sin, ox = mp.Medium(index=N1), mp.Medium(index=N2)
case = sys.argv[1]; sym = [mp.Mirror(mp.Z, phase=-1)]; H = 2 * (T / 2 + 1.0 + 0.9)
src = lambda c, size, dirn, kz=None: [mp.EigenModeSource(mp.GaussianSource(f0, fwidth=0.12 * f0), center=c, size=size, direction=mp.NO_DIRECTION, eig_kpoint=dirn, eig_band=1, eig_parity=mp.ODD_Z)]
if case == "guide":
    res = int(sys.argv[2]); sim = mp.Simulation(cell_size=mp.Vector3(0, 4, 4), resolution=res, default_material=ox, geometry=[mp.Block(size=mp.Vector3(mp.inf, WG, T), material=sin)])
    sim.init_sim(); m = sim.get_eigenmode(f0, mp.X, mp.Volume(center=mp.Vector3(), size=mp.Vector3(0, 4, 4)), 1, mp.Vector3(KG * f0), parity=mp.ODD_Z); print("guide res %d index %.5f" % (res, m.k.x / f0))
if case == "bend":
    R, res = float(sys.argv[2]), int(sys.argv[3]); L = R + 7.5; x0, y0 = 3.2 - L / 2, 4.0 - L / 2      # same places as bp_bend_geom
    geo = [mp.Block(center=mp.Vector3(x0, y0 - 10), size=mp.Vector3(WG, 20, T), material=sin), mp.Block(center=mp.Vector3(x0 + R + 10, y0 + R), size=mp.Vector3(20, WG, T), material=sin)]
    n = 160; a = np.linspace(np.pi / 2, np.pi, n); pts = [mp.Vector3(x0 + R + (R + WG / 2) * np.cos(t), y0 + (R + WG / 2) * np.sin(t)) for t in a] + [mp.Vector3(x0 + R + (R - WG / 2) * np.cos(t), y0 + (R - WG / 2) * np.sin(t)) for t in a[::-1]]
    geo.append(mp.Prism([mp.Vector3(p.x, p.y, -T / 2) for p in pts], height=T, material=sin))
    sim = mp.Simulation(cell_size=mp.Vector3(L, L, H), resolution=res, default_material=ox, geometry=geo, symmetries=sym, boundary_layers=[mp.PML(1.0, direction=mp.X), mp.PML(1.0, direction=mp.Y), mp.PML(0.8, direction=mp.Z)],
                        sources=src(mp.Vector3(x0, 1.9 - L / 2), mp.Vector3(3.2, 0, H - 1.6), mp.Vector3(0, KG * f0, 0)))
    a = sim.add_mode_monitor(f0, 0, 1, mp.ModeRegion(center=mp.Vector3(x0, 2.8 - L / 2), size=mp.Vector3(3.2, 0, H - 1.6))); b = sim.add_mode_monitor(f0, 0, 1, mp.ModeRegion(center=mp.Vector3(L / 2 - 2.2, y0 + R), size=mp.Vector3(0, 3.2, H - 1.6)))
    sim.run(until_after_sources=60)
    ca = sim.get_eigenmode_coefficients(a, [1], eig_parity=mp.ODD_Z, direction=mp.NO_DIRECTION, kpoint_func=lambda f, n: mp.Vector3(0, KG * f0, 0)).alpha[0, 0, 0]; cb = sim.get_eigenmode_coefficients(b, [1], eig_parity=mp.ODD_Z, direction=mp.NO_DIRECTION, kpoint_func=lambda f, n: mp.Vector3(KG * f0, 0, 0)).alpha[0, 0, 0]
    if mp.am_master(): print("bend R %.1f res %d through %.5f loss %.3f dB" % (R, res, abs(cb / ca) ** 2, -10 * np.log10(abs(cb / ca) ** 2)))
# The copper runs into the layer above the oxide, where a perfectly matched layer is unstable: an absorber is used there.
if case == "wall":                                                    # uniform along the wall: a plane cell, x along the light, y normal to the chip, Hz out of it
    res = int(sys.argv[2]); q = 1 / (1 - NCU ** 2); cu = mp.Medium(epsilon=1, E_susceptibilities=[mp.DrudeSusceptibility(frequency=f0, gamma=f0 * q.imag / q.real, sigma=1 / q.real)]); X = 10.0; par = mp.EVEN_Z + mp.ODD_Y; k = mp.Vector3(1.87 * f0)
    sim = mp.Simulation(cell_size=mp.Vector3(X, H + 1.6), resolution=res, Courant=0.3, eps_averaging=False, default_material=ox, geometry=[mp.Block(size=mp.Vector3(mp.inf, T, mp.inf), material=sin), mp.Block(center=mp.Vector3(6.15 - X / 2), size=mp.Vector3(0.3, mp.inf, mp.inf), material=cu)], symmetries=[mp.Mirror(mp.Y, phase=-1)],
                        boundary_layers=[mp.PML(1.0, direction=mp.X), mp.Absorber(1.6, direction=mp.Y)], sources=[mp.EigenModeSource(mp.GaussianSource(f0, fwidth=0.12 * f0), center=mp.Vector3(1.9 - X / 2), size=mp.Vector3(0, H - 1.6), eig_band=1, eig_parity=par, eig_kpoint=k, direction=mp.NO_DIRECTION)])
    a = sim.add_mode_monitor(f0, 0, 1, mp.ModeRegion(center=mp.Vector3(2.8 - X / 2), size=mp.Vector3(0, H - 1.6))); sim.run(until_after_sources=60)
    c = sim.get_eigenmode_coefficients(a, [1], eig_parity=par).alpha[0, 0]
    if mp.am_master(): print("wall res %d reflected %.5f" % (res, abs(c[1] / c[0]) ** 2))
if case == "angle":                                                   # film between two copper walls, waves exp(i kz z) along them: decay time of the resonance gives the reflectance at that angle
    deg, res, M = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); q = 1 / (1 - NCU ** 2); cu = mp.Medium(epsilon=1, E_susceptibilities=[mp.DrudeSusceptibility(frequency=f0, gamma=f0 * q.imag / q.real, sigma=1 / q.real)])
    from scipy.optimize import brentq
    def nf(f):                                                        # film mode, field normal to the film
        k = 2 * np.pi * f; g = lambda n: np.tan(k * np.sqrt(N1**2 - n**2) * T / 2) - (N1 / N2) ** 2 * np.sqrt((n**2 - N2**2) / (N1**2 - n**2)); return brentq(g, N2 + 1e-6, N1 - 1e-3)
    n = nf(f0); ng = (nf(1.001 * f0) * 1.001 - nf(0.999 * f0) * 0.999) / 0.002; c = np.cos(np.radians(deg)); D = M / (2 * f0 * n * c); X = D + 0.6
    sim = mp.Simulation(cell_size=mp.Vector3(X, H + 1.6), resolution=res, Courant=0.3, eps_averaging=False, default_material=ox, geometry=[mp.Block(size=mp.Vector3(mp.inf, T, mp.inf), material=sin)] + [mp.Block(center=mp.Vector3(s * (D / 2 + 0.25)), size=mp.Vector3(0.5, mp.inf, mp.inf), material=cu) for s in (-1, 1)], symmetries=[mp.Mirror(mp.Y, phase=-1)],
                        k_point=mp.Vector3(0, 0, f0 * n * np.sin(np.radians(deg))), kz_2d="complex", boundary_layers=[mp.Absorber(1.6, direction=mp.Y)], sources=[mp.Source(mp.GaussianSource(f0, fwidth=0.1 * f0), component=mp.Ey, center=mp.Vector3(0.137 * D))])
    h = mp.Harminv(mp.Ey, mp.Vector3(-0.211 * D), f0, 0.08 * f0); sim.run(mp.after_sources(h), until_after_sources=120)
    for m in h.modes: print("angle %.0f res %d walls %.3f um: f/f0 %.4f Q %.1f reflected %.4f amplitude %.2e" % (deg, res, D, m.freq / f0, m.Q, np.exp(-2 * np.pi * m.freq * D * ng / c / m.Q), abs(m.amp)))

# ------------------------------------------------------------------ extended cross-checks: dual-pol & temp, metal wall(T), 3D LER waveguide
def mat_sin(lam, T=25.0):
    return np.sqrt(1 + 3.0249 * lam**2 / (lam**2 - 0.1353406**2) + 40314 * lam**2 / (lam**2 - 1239.842**2)) + 2.45e-5 * (T - 25.0)
def mat_ox(lam, T=25.0):
    return (1.452 if lam < 1.1 else 1.444) + 0.95e-5 * (T - 25.0)
METALS_LD = {
    "Al": (14.98, 0.0043, ((0.523, 0.047, 0.0), (0.227, 0.333, 0.162), (0.050, 0.312, 1.544), (0.166, 1.351, 1.808), (0.030, 3.382, 3.473))),
    "Cu": (10.83, 0.0039, ((0.575, 0.030, 0.0), (0.061, 0.378, 0.291), (0.104, 1.056, 2.957), (0.723, 3.213, 5.300), (0.638, 4.305, 11.18))),
    "Ag": (9.01,  0.0038, ((0.845, 0.048, 0.0), (0.065, 3.886, 0.816), (0.124, 0.452, 4.481), (0.011, 0.065, 8.185), (0.840, 0.916, 9.083), (5.646, 2.419, 20.29))),
}
def metal_n(name, lam, T=25.0):
    wp, alpha, osc = METALS_LD[name]; E = 1.239841984 / lam; x = max(0.1, 1.0 + alpha * (T - 25.0))
    eps = 1.0 + sum(f * wp**2 / (w0**2 - E**2 - 1j * E * g * (x if k == 0 else 1.0)) for k, (f, g, w0) in enumerate(osc))
    return np.sqrt(eps)

if case == "guide_pol":                                               # guide_pol POL LAM T_FILM WG TEMP RES
    pol = sys.argv[2].upper(); lam = float(sys.argv[3]); tf = float(sys.argv[4]); wg = float(sys.argv[5]); temp = float(sys.argv[6]); res = int(sys.argv[7])
    n1, n2 = mat_sin(lam, temp), mat_ox(lam, temp); f = 1.0 / lam
    par = mp.ODD_Z if pol == "TM" else mp.EVEN_Z
    cell = max(4.0, 2.0 * wg + 3.0)
    sim = mp.Simulation(cell_size=mp.Vector3(0, cell, cell), resolution=res, default_material=mp.Medium(index=n2),
                        geometry=[mp.Block(size=mp.Vector3(mp.inf, wg, tf), material=mp.Medium(index=n1))])
    sim.init_sim()
    m = sim.get_eigenmode(f, mp.X, mp.Volume(center=mp.Vector3(), size=mp.Vector3(0, cell, cell)), 1, mp.Vector3(0.5 * (n1 + n2) * f), parity=par)
    if mp.am_master(): print("guide_pol %s lam %.3f t %.2f w %.2f T %.0f res %d index %.6f" % (pol, lam, tf, wg, temp, res, m.k.x / f))

if case == "wall_temp":                                               # wall_temp METAL LAM T_FILM TEMP RES [POL=TM]
    mname = sys.argv[2]; lam = float(sys.argv[3]); tf = float(sys.argv[4]); temp = float(sys.argv[5]); res = int(sys.argv[6])
    pol = sys.argv[7].upper() if len(sys.argv) > 7 else "TM"
    n1, n2, nm = mat_sin(lam, temp), mat_ox(lam, temp), metal_n(mname, lam, temp); f = 1.0 / lam
    q = 1.0 / (1.0 - nm**2)
    met = mp.Medium(epsilon=1, E_susceptibilities=[mp.DrudeSusceptibility(frequency=f, gamma=f * q.imag / q.real, sigma=1.0 / q.real)])
    H2 = 2 * (tf / 2 + 1.0 + 1.2); X = 7.5
    par = (mp.EVEN_Z + mp.ODD_Y) if pol == "TM" else (mp.ODD_Z + mp.EVEN_Y)
    sym_y = [mp.Mirror(mp.Y, phase=-1 if pol == "TM" else 1)]
    sim = mp.Simulation(cell_size=mp.Vector3(X, H2), resolution=res, Courant=0.35, eps_averaging=False,
                        default_material=mp.Medium(index=n2),
                        geometry=[mp.Block(size=mp.Vector3(mp.inf, tf, mp.inf), material=mp.Medium(index=n1)),
                                  mp.Block(center=mp.Vector3(4.65 - X / 2), size=mp.Vector3(0.3, mp.inf, mp.inf), material=met)],
                        symmetries=sym_y, boundary_layers=[mp.PML(1.0, direction=mp.X), mp.Absorber(1.2, direction=mp.Y)],
                        sources=[mp.EigenModeSource(mp.GaussianSource(f, fwidth=0.14 * f), center=mp.Vector3(1.6 - X / 2),
                                                    size=mp.Vector3(0, H2 - 2.4), eig_band=1, eig_parity=par,
                                                    eig_kpoint=mp.Vector3(0.5 * (n1 + n2) * f), direction=mp.NO_DIRECTION)])
    a = sim.add_mode_monitor(f, 0, 1, mp.ModeRegion(center=mp.Vector3(2.3 - X / 2), size=mp.Vector3(0, H2 - 2.4)))
    sim.run(until_after_sources=40)
    c = sim.get_eigenmode_coefficients(a, [1], eig_parity=par).alpha[0, 0]
    if mp.am_master(): print("wall_temp %s %s lam %.3f t %.2f T %.0f res %d reflected %.6f" % (mname, pol, lam, tf, temp, res, abs(c[1] / c[0])**2))

if case == "ler_guide":                                               # ler_guide POL AMP PER L_ROUGH RES
    pol = sys.argv[2].upper(); amp = float(sys.argv[3]); per = float(sys.argv[4]); Lr = float(sys.argv[5]); res = int(sys.argv[6])
    lam, tf, wg = 0.94, 0.50, 0.38; n1, n2 = mat_sin(lam, 25.0), mat_ox(lam, 25.0); f = 1.0 / lam
    par = mp.ODD_Z if pol == "TM" else mp.EVEN_Z; sym_z = [mp.Mirror(mp.Z, phase=-1 if pol == "TM" else 1)]
    Lx = max(5.0, wg + 4.4); y_a = 3.2; y_b = y_a + Lr; Ly = y_b + 3.2; Hz = 2 * (tf / 2 + 1.0 + 0.9)
    ns = 200; ys = np.linspace(y_a, y_b, ns)
    tap = np.minimum(ys - y_a, y_b - ys)
    tap = np.where(tap <= 0, 0.0, np.where(tap >= 0.4, 1.0, 0.5 * (1.0 - np.cos(np.pi * tap / 0.4))))
    dl = tap * amp * np.sin(2.0 * np.pi * (ys - y_a) / per); dr = -dl
    pts = ([mp.Vector3(-wg / 2 - dl[i], ys[i] - Ly / 2, -tf / 2) for i in range(ns)] +
           [mp.Vector3( wg / 2 + dr[i], ys[i] - Ly / 2, -tf / 2) for i in range(ns - 1, -1, -1)])
    geo = [mp.Block(center=mp.Vector3(0, (y_a - Ly) / 2), size=mp.Vector3(wg, y_a + 1.0, tf), material=mp.Medium(index=n1)),
           mp.Block(center=mp.Vector3(0, (Ly + y_b) / 2 - Ly / 2), size=mp.Vector3(wg, Ly - y_b + 1.0, tf), material=mp.Medium(index=n1)),
           mp.Prism(pts, height=tf, material=mp.Medium(index=n1))]
    kg = 1.71 if pol == "TM" else 1.74
    sim = mp.Simulation(cell_size=mp.Vector3(Lx, Ly, Hz), resolution=res, default_material=mp.Medium(index=n2), geometry=geo,
                        symmetries=sym_z, boundary_layers=[mp.PML(1.0, direction=mp.X), mp.PML(1.0, direction=mp.Y), mp.PML(0.8, direction=mp.Z)],
                        sources=[mp.EigenModeSource(mp.GaussianSource(f, fwidth=0.10 * f), center=mp.Vector3(0, 1.8 - Ly / 2),
                                                    size=mp.Vector3(3.0, 0, Hz - 1.6), direction=mp.NO_DIRECTION,
                                                    eig_kpoint=mp.Vector3(0, kg * f, 0), eig_band=1, eig_parity=par)])
    ma = sim.add_mode_monitor(f, 0, 1, mp.ModeRegion(center=mp.Vector3(0, 2.5 - Ly / 2), size=mp.Vector3(3.0, 0, Hz - 1.6)))
    mb = sim.add_mode_monitor(f, 0, 1, mp.ModeRegion(center=mp.Vector3(0, Ly / 2 - 2.2), size=mp.Vector3(3.0, 0, Hz - 1.6)))
    sim.run(until_after_sources=55)
    ca = sim.get_eigenmode_coefficients(ma, [1], eig_parity=par, direction=mp.NO_DIRECTION, kpoint_func=lambda fr, n: mp.Vector3(0, kg * f, 0)).alpha[0, 0]
    cb = sim.get_eigenmode_coefficients(mb, [1], eig_parity=par, direction=mp.NO_DIRECTION, kpoint_func=lambda fr, n: mp.Vector3(0, kg * f, 0)).alpha[0, 0]
    T = abs(cb[0] / ca[0])**2; R = abs(ca[1] / ca[0])**2
    if mp.am_master(): print("ler_guide %s amp %.4f per %.3f L %.1f res %d T %.6f R %.6f loss %.4f dB" % (pol, amp, per, Lr, res, T, R, -10 * np.log10(max(T, 1e-12))))
