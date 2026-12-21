#!/usr/bin/env python3
"""ph3tools.py -- MLIP (MACE) force constants + phono3py / phono3py-gpu lattice thermal conductivity.

Part of julia/MetaFD/phonon (LiNbO3 phonon / thermal-transport study, ln_phonon chapter of
LaTeX/ln_nonlinear_design.tex).  Runs on the GB10 host in ~/venvs/phono3py (phono3py 4.13, phono3py-gpu 1.1.0,
phono3py-wte 0.1.0, CuPy 14 / CUDA 13, mace-torch 0.3.17).

  python ph3tools.py fc     MATERIAL OUTDIR [--model medium] [--dist 0.03]
  python ph3tools.py kappa  OUTDIR --mesh 19 19 19 --tt GPU|WTE-GPU|cpu|wte [--T 300 ...] [--iso] [--lbte] [--tag TAG]

MATERIAL: si, ln (LiNbO3 R3c, 10-atom primitive), quartz (alpha-SiO2), or kSRME:<extxyz>:<index>.
Every step appends to OUTDIR/log.txt (incremental output) and writes JSON summaries.

References: Togo, Chaput, Tanaka, PRB 91, 094306 (2015) (phono3py); Li & Liu, arXiv:2612.25708 (phono3py-gpu);
Simoncelli, Marzari, Mauri, Nat. Phys. 15, 809 (2019) (WTE); Batatia et al., arXiv:2401.00096 (MACE-MP-0);
Pota, Ahlawat, Csanyi, Simoncelli, arXiv:2408.00755 (kSRME protocol: FIRE + symmetry, fmax 1e-4, 0.03 A).
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def log(outdir, *a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(os.path.join(outdir, "log.txt"), "a") as f:
        f.write(s + "\n")


# ----------------------------------------------------------------------------------------------- structures
def structure(name):
    from ase.build import bulk
    from ase.spacegroup import crystal
    if name == "si":
        at = bulk("Si", "diamond", a=5.43, cubic=True)
        return at, dict(sc=[2, 2, 2], psc=[4, 4, 4], prim="F", mesh=[19, 19, 19])
    if name == "ln":
        # LiNbO3 R3c (No. 161), hexagonal setting, Boysen & Altorfer, Acta Cryst. B 50, 405 (1994) / Abrahams et al. (1966):
        # a = 5.1483, c = 13.8631 A; Nb (0,0,0), Li (0,0,0.2829), O (0.0492, 0.3446, 0.0647).
        at = crystal(["Nb", "Li", "O"], basis=[(0, 0, 0), (0, 0, 0.2829), (0.0492, 0.3446, 0.0647)],
                     spacegroup=161, cellpar=[5.1483, 5.1483, 13.8631, 90, 90, 120])
        prim = primitive_of(at)
        return prim, dict(sc=[2, 2, 2], psc=[3, 3, 3], prim=None, mesh=[12, 12, 12])
    if name == "quartz":
        # alpha-quartz P3_221 (No. 154), Le Page & Donnay, Acta Cryst. B 32, 2456 (1976): a = 4.9137, c = 5.4047 A,
        # Si 3a (0.4697, 0, 2/3), O 6c (0.4135, 0.2669, 0.1191 + 2/3) (ITA origin; Si-O 1.604 A, 9 atoms)
        at = crystal(["Si", "O"], basis=[(0.4697, 0, 2 / 3), (0.4135, 0.2669, 0.1191 + 2 / 3)], spacegroup=154,
                     cellpar=[4.9137, 4.9137, 5.4047, 90, 90, 120])
        return at, dict(sc=[2, 2, 2], psc=[3, 3, 3], prim=None, mesh=[12, 12, 10])
    if name.startswith("bulk:"):
        # bulk:<formula>:<rocksalt|zincblende>:<a>  conventional cubic cell (8 atoms), fc3 2x2x2, fc2 4x4x4, mesh 19^3
        _, f, cs, a = name.split(":")
        at = bulk(f, cs, a=float(a), cubic=True)
        return at, dict(sc=[2, 2, 2], psc=[4, 4, 4], prim="F", mesh=[19, 19, 19])
    if name.startswith("kSRME:"):
        from ase.io import read
        _, path, idx = name.split(":")
        at = read(path, index=int(idx))
        info = at.info
        return at, dict(sc=np.array(info["fc3_supercell"]).tolist(), psc=np.array(info["fc2_supercell"]).tolist(),
                        prim=None, mesh=np.array(info["q_point_mesh"]).tolist())
    raise ValueError(name)


def primitive_of(at):
    import spglib
    from ase import Atoms
    cell = (at.cell[:], at.get_scaled_positions(), at.numbers)
    lat, pos, num = spglib.standardize_cell(cell, to_primitive=True, symprec=1e-3)
    return Atoms(numbers=num, cell=lat, scaled_positions=pos, pbc=True)


def calculator(model="medium", device=None):
    device = device or os.environ.get("PH3_DEVICE", "cuda")
    from mace.calculators import mace_mp
    return mace_mp(model=model, device=device, default_dtype="float64")


def relax(at, calc, fmax=1e-4, steps=600):
    """kSRME-style relaxation: symmetry-constrained FIRE on cell + positions (FrechetCellFilter)."""
    from ase.constraints import FixSymmetry
    from ase.filters import FrechetCellFilter
    from ase.optimize import FIRE
    a = at.copy()
    a.calc = calc
    a.set_constraint(FixSymmetry(a))
    FIRE(FrechetCellFilter(a), logfile=None).run(fmax=fmax, steps=steps)
    a.set_constraint()
    return a


def to_ph(at):
    from phonopy.structure.atoms import PhonopyAtoms
    return PhonopyAtoms(symbols=at.get_chemical_symbols(), cell=np.array(at.cell[:]),
                        scaled_positions=at.get_scaled_positions())


def to_ase(pa):
    from ase import Atoms
    return Atoms(symbols=pa.symbols, cell=pa.cell, scaled_positions=pa.scaled_positions, pbc=True)


def forces_of(cells, calc, f0):
    out = []
    for c in cells:
        if c is None:
            out.append(np.zeros_like(f0))
            continue
        a = to_ase(c)
        a.calc = calc
        out.append(a.get_forces() - f0)
    return np.array(out)


# ----------------------------------------------------------------------------------------------- force constants
def run_fc(material, outdir, model="medium", dist=0.03, cutoff=None, device="cuda"):
    from phono3py import Phono3py
    from phono3py.file_IO import write_fc2_to_hdf5, write_fc3_to_hdf5
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    at, s = structure(material)
    calc = calculator(model, device)
    log(outdir, f"# fc: material={material} model=MACE-MP-0 {model} dist={dist} A sc={s['sc']} psc={s['psc']}")
    a0 = at.copy()
    at = relax(at, calc)
    e0 = at.get_potential_energy()
    log(outdir, f"  relaxed: cell lengths {np.round(at.cell.lengths(), 5).tolist()} angles {np.round(at.cell.angles(), 4).tolist()}"
                f" (start {np.round(a0.cell.lengths(), 5).tolist()}), E={e0:.6f} eV, max|F|={np.abs(at.get_forces()).max():.2e}, "
                f"vol/atom {at.get_volume() / len(at):.4f} A^3 ({time.time() - t0:.1f} s)")
    ph3 = Phono3py(to_ph(at), supercell_matrix=s["sc"], phonon_supercell_matrix=s["psc"],
                   primitive_matrix=("auto" if s["prim"] is None else s["prim"]))
    ph3.generate_displacements(distance=dist, cutoff_pair_distance=cutoff)
    ph3.generate_fc2_displacements(distance=dist)
    nd3 = len(ph3.supercells_with_displacements)
    nd2 = len(ph3.phonon_supercells_with_displacements)
    log(outdir, f"  displacements: fc3 {nd3} supercells x {len(ph3.supercell)} atoms, fc2 {nd2} x {len(ph3.phonon_supercell)} atoms")
    t1 = time.time()
    sc = to_ase(ph3.supercell); sc.calc = calc; f0 = sc.get_forces()
    ph3.forces = forces_of(ph3.supercells_with_displacements, calc, f0)
    t2 = time.time()
    psc = to_ase(ph3.phonon_supercell); psc.calc = calc; f0p = psc.get_forces()
    ph3.phonon_forces = forces_of(ph3.phonon_supercells_with_displacements, calc, f0p)
    t3 = time.time()
    log(outdir, f"  MLIP forces: fc3 {t2 - t1:.1f} s ({(t2 - t1) / nd3 * 1e3:.1f} ms/cell), fc2 {t3 - t2:.1f} s; residual |F0| "
                f"{np.abs(f0).max():.1e} / {np.abs(f0p).max():.1e} eV/A (subtracted)")
    ph3.produce_fc3(symmetrize_fc3r=True)
    ph3.produce_fc2(symmetrize_fc2=True)
    write_fc3_to_hdf5(ph3.fc3, filename=os.path.join(outdir, "fc3.hdf5"), p2s_map=ph3.primitive.p2s_map)
    write_fc2_to_hdf5(ph3.fc2, filename=os.path.join(outdir, "fc2.hdf5"), p2s_map=ph3.phonon_primitive.p2s_map)
    ph3.save(os.path.join(outdir, "phono3py_params.yaml"))
    ac = at.copy(); ac.calc = None; ac.write(os.path.join(outdir, "relaxed.extxyz"))
    meta = dict(material=material, model=model, dist=dist, sc=s["sc"], psc=s["psc"], mesh=s["mesh"], nd3=nd3, nd2=nd2,
                t_relax=t1 - t0, t_fc3_forces=t2 - t1, t_fc2_forces=t3 - t2, t_total=time.time() - t0,
                cell=np.array(at.cell[:]).tolist(), natoms=len(at))
    json.dump(meta, open(os.path.join(outdir, "fc_meta.json"), "w"), indent=1)
    log(outdir, f"  fc done in {time.time() - t0:.1f} s")
    return ph3


# ----------------------------------------------------------------------------------------------- nac
def set_nac(ph3, nacfile):
    """NAC parameters from a JSON {born: [[3x3] per primitive atom], dielectric: 3x3, factor?}."""
    d = json.load(open(nacfile))
    from phonopy.physical_units import get_physical_units
    nac = dict(born=np.array(d["born"], dtype=float), dielectric=np.array(d["dielectric"], dtype=float))
    nac["factor"] = d.get("factor", get_physical_units().Hartree * get_physical_units().Bohr)
    ph3.nac_params = nac
    return nac


def load(outdir, nac=None, mesh=None):
    import phono3py
    ph3 = phono3py.load(os.path.join(outdir, "phono3py_params.yaml"), fc2_filename=os.path.join(outdir, "fc2.hdf5"),
                        fc3_filename=os.path.join(outdir, "fc3.hdf5"), produce_fc=False, log_level=0)
    if nac:
        set_nac(ph3, nac)
    if mesh is not None:
        ph3.mesh_numbers = mesh
    return ph3


# ----------------------------------------------------------------------------------------------- kappa
def run_kappa(outdir, mesh, tt, temps, iso=False, lbte=False, tag=None, nac=None, mass_variances=None, boundary_mfp=None):
    """tt: 'GPU' / 'WTE-GPU' (phono3py-gpu) or 'cpu' (phono3py BTE) / 'wte' (phono3py-wte, CPU)."""
    ph3 = load(outdir, nac, mesh)
    t0 = time.time()
    ph3.init_phph_interaction()
    t1 = time.time()
    tt_arg = None if tt == "cpu" else ("WTE" if tt == "wte" else tt)
    ph3.run_thermal_conductivity(temperatures=temps, is_isotope=iso, is_LBTE=lbte, transport_type=tt_arg,
                                 mass_variances=mass_variances, boundary_mfp=boundary_mfp, write_kappa=False)
    t2 = time.time()
    tc = ph3.thermal_conductivity
    res = dict(tt=tt, lbte=lbte, iso=iso, mesh=list(mesh), T=list(map(float, temps)), t_init=t1 - t0, t_kappa=t2 - t1,
               omp=os.environ.get("OMP_NUM_THREADS"), boundary_mfp=boundary_mfp)
    for nm in ("kappa", "kappa_RTA", "kappa_P_RTA", "kappa_P_exact", "kappa_C", "kappa_TOT_RTA", "kappa_TOT_exact"):
        v = getattr(tc, nm, None)
        if v is not None:
            v = np.asarray(v)
            res[nm] = v[0].tolist() if v.ndim == 3 else v.tolist()
    tag = tag or f"{tt}{'_lbte' if lbte else ''}{'_iso' if iso else ''}_m{'x'.join(map(str, mesh))}"
    json.dump(res, open(os.path.join(outdir, f"kappa_{tag}.json"), "w"), indent=1)
    k = np.asarray(res.get("kappa", res.get("kappa_P_RTA")))
    for i, T in enumerate(temps):
        extra = ""
        if "kappa_C" in res:
            kc = np.asarray(res["kappa_C"])[i]
            kp = np.asarray(res.get("kappa_P_RTA", res.get("kappa_P_exact")))[i]
            extra = f" | P xx,zz {kp[0]:.4f} {kp[2]:.4f}  C xx,zz {kc[0]:.4f} {kc[2]:.4f}"
        log(outdir, f"  kappa[{tag}] T={T:6.1f} K: xx {k[i][0]:.4f} yy {k[i][1]:.4f} zz {k[i][2]:.4f} W/mK{extra}")
    log(outdir, f"  kappa[{tag}] timing: init {t1 - t0:.1f} s, conductivity {t2 - t1:.1f} s")
    return res


# ----------------------------------------------------------------------------------------------- CLI
def main():
    p = argparse.ArgumentParser()
    p.add_argument("cmd")
    p.add_argument("args", nargs="*")
    p.add_argument("--model", default="medium")
    p.add_argument("--dist", type=float, default=0.03)
    p.add_argument("--cutoff", type=float, default=None)
    p.add_argument("--mesh", type=int, nargs=3)
    p.add_argument("--tt", default="GPU")
    p.add_argument("--T", type=float, nargs="+", default=[300.0])
    p.add_argument("--iso", action="store_true")
    p.add_argument("--lbte", action="store_true")
    p.add_argument("--tag", default=None)
    p.add_argument("--nac", default=None)
    p.add_argument("--bmfp", type=float, default=None, help="boundary mean free path (um)")
    o = p.parse_args()
    if o.cmd == "fc":
        run_fc(o.args[0], o.args[1], model=o.model, dist=o.dist, cutoff=o.cutoff)
    elif o.cmd == "kappa":
        run_kappa(o.args[0], o.mesh, o.tt, o.T, iso=o.iso, lbte=o.lbte, tag=o.tag, nac=o.nac, boundary_mfp=o.bmfp)
    else:
        sys.exit(f"unknown command {o.cmd}")


if __name__ == "__main__":
    main()
