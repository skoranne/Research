"""Restartable i-PI MD driver for the FlashMD water reproduction (arXiv 2612.20905).

Integrators
  S, XS      : PET-MAD-S / PET-MAD-XS v1.5 MLIP, conservative forces, i-PI native
               velocity Verlet at --dt (0.5 fs) [reference]
  fm<tau>    : FlashMD pet-mad-s-v1.5 model with stride tau fs, flashmd.ipi steppers
               (random_rotation=True, rescale_energy=False unless --rescale)
Ensembles
  nve, langevin (--tau-t fs), gle (smart GLE Ns=6, wmax/wmin=1e3, t_opt=64 ps,
  optimised to 521 cm^-1: the matrix shipped in the FlashMD cookbook and the paper).

The run is split into blocks; after each block, the positions (A) and velocities (A/fs)
recorded every --save-every steps are written to RUNDIR/traj_<step>.npz together with a
restart state (state.npz), and the wall time of the block is appended to timing.csv.
Re-running the same command continues until --ps of simulated time is reached or
--wall seconds have elapsed (keeps each GPU job < 25 min).

Usage: python run_md.py RUNDIR --model fm4 --ens nve --ps 50 --init state_or_xyz
       [--save-every 1] [--wall 1300] [--block 500] [--seed 1] [--rescale]
"""
import argparse, os, sys, time, glob, io
import numpy as np
import ase.io

AU_LEN = 0.52917721  # A per bohr
AU_T = 0.024188843   # fs per a.u. time
KB_AU = 3.166811563e-6  # Hartree / K

GLE_A = """4.791405833477e-05, 6.122883323059e-04, 6.203243525001e-05, 8.986301572220e-05, 3.048479273950e-05, -1.188829173698e-06, -1.892028453773e-05,
 1.851240184585e-05, 2.523214918926e-03, -1.833160752246e-03, 2.876632110396e-04, 2.099862983459e-04, -4.957370483803e-05, 9.378944160993e-05,
 8.984847572395e-05, 1.833160752246e-03, 8.437708529862e-04, 7.938734423950e-04, -2.845461820687e-05, 1.808612584565e-04, -3.749131504461e-04,
 -9.191713021060e-05, -2.876632110396e-04, -7.938734423950e-04, 8.317677929192e-06, -2.363006210163e-06, 2.156272498685e-05, 2.902054596044e-05,
 -3.050285458717e-05, -2.099862983459e-04, 2.845461820687e-05, 2.363006210163e-06, 4.383023993854e-08, -7.140358249162e-06, -2.472964528807e-06,
 1.187412414216e-06, 4.957370483803e-05, -1.808612584565e-04, -2.156272498685e-05, 7.140358249162e-06, 1.398978666146e-08, 1.637973111990e-05,
 1.892105552841e-05, -9.378944160993e-05, 3.749131504461e-04, -2.902054596044e-05, 2.472964528807e-06, -1.637973111990e-05, 9.874853166720e-13"""

ap = argparse.ArgumentParser()
ap.add_argument("rundir")
ap.add_argument("--model", required=True)
ap.add_argument("--ens", default="nve", choices=["nve", "langevin", "gle"])
ap.add_argument("--ps", type=float, required=True)
ap.add_argument("--init", required=True)
ap.add_argument("--dt", type=float, default=0.5, help="time step for MLIP runs (fs)")
ap.add_argument("--temp", type=float, default=300.0)
ap.add_argument("--tau-t", type=float, default=100.0)
ap.add_argument("--save-every", type=int, default=1)
ap.add_argument("--prop-every", type=int, default=0, help="potential/conserved output stride (0: auto)")
ap.add_argument("--wall", type=float, default=1300.0)
ap.add_argument("--block", type=int, default=0)
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--rescale", action="store_true")
ap.add_argument("--thermalize", action="store_true", help="draw fresh MB momenta at start")
ap.add_argument("--models", default="/scratch1/skoranne/flashmd_runs/models")
ap.add_argument("--device", default="cuda")
a = ap.parse_args()
t_start = time.time()

import torch
from metatomic.torch import load_atomistic_model
from ipi.scripting import InteractiveSimulation
from flashmd.ipi import get_nve_stepper, get_nvt_stepper

a.init = os.path.abspath(a.init)
os.makedirs(a.rundir, exist_ok=True)
os.chdir(a.rundir)
flash = a.model.startswith("fm")
tau = float(a.model[2:]) if flash else a.dt
mlip = {"S": "pet-mad-s-v1.5.pt", "XS": "pet-mad-xs-v1.5.pt"}.get(a.model, "pet-mad-s-v1.5.pt")
mlip = os.path.join(a.models, mlip)

# ---- initial / restart state ------------------------------------------------
state_f = "state.npz"
if os.path.exists(state_f):
    st = np.load(state_f)
    q0, p0, step0 = st["q"], st["p"], int(st["step"])
    fresh_p = False
else:
    if a.init.endswith(".npz"):
        st = np.load(a.init)
        q0, p0 = st["q"], st["p"]
        fresh_p = a.thermalize
    else:
        at = ase.io.read(a.init)
        q0, p0 = at.positions.flatten() / AU_LEN, None
        fresh_p = True
    step0 = 0
nsteps_total = int(round(a.ps * 1000.0 / tau))
if step0 >= nsteps_total:
    print(f"[run_md] already done: {step0}/{nsteps_total}")
    sys.exit(0)

template = os.path.abspath("template.xyz")
if not os.path.exists(template):
    at = ase.io.read(a.init) if not a.init.endswith(".npz") else None
    if at is None:
        st = np.load(a.init)
        at = ase.Atoms(symbols=str(st["symbols"]), positions=st["q"].reshape(-1, 3) * AU_LEN,
                       cell=st["cell"] * AU_LEN, pbc=True)
    ase.io.write(template, at)

if a.ens == "nve":
    thermo = ""
    dmode = "nve"
elif a.ens == "langevin":
    thermo = f"<thermostat mode='langevin'><tau units='femtosecond'>{a.tau_t}</tau></thermostat>"
    dmode = "nvt"
else:
    thermo = f"<thermostat mode='gle'><A shape='(7,7)'>[ {GLE_A} ]</A></thermostat>"
    dmode = "nvt"
pe = a.prop_every or (int(round(25.0 / tau)) if not flash else max(1, int(round(2000.0 / tau))))
props_md = "[ step, time{picosecond}, temperature{kelvin}, kinetic_md{electronvolt} ]"
props_pot = "[ step, time{picosecond}, potential{electronvolt}, kinetic_md{electronvolt}, conserved{electronvolt} ]"
xml = f"""<simulation verbosity='quiet' safe_stride='100000'>
  <total_steps>100000000</total_steps>
  <output prefix='sim'>
    <properties stride='{max(1, int(round(10.0 / tau)))}' filename='md'> {props_md} </properties>
    <properties stride='{pe}' filename='pot'> {props_pot} </properties>
    <checkpoint stride='100000000'/>
  </output>
  <prng><seed>{a.seed + 1000 * step0}</seed></prng>
  <ffdirect name='driver' pbc='false'>
    <pes>metatomic</pes>
    <parameters>{{template:{template},model:{mlip},device:{a.device},non_conservative:False}}</parameters>
  </ffdirect>
  <system>
    <forces><force forcefield='driver'/></forces>
    <initialize nbeads='1'>
      <file mode='ase'> {template} </file>
      <velocities mode='thermal' units='kelvin'> {a.temp} </velocities>
    </initialize>
    <motion mode='dynamics'>
      <dynamics mode='{dmode}'>
        <timestep units='femtosecond'> {tau} </timestep>
        {thermo}
      </dynamics>
    </motion>
    <ensemble><temperature units='kelvin'> {a.temp} </temperature></ensemble>
  </system>
</simulation>"""
open("input.xml", "w").write(xml)
sim = InteractiveSimulation(io.StringIO(xml))
s = sim.syslist[0]
s.beads.q[0] = q0
if fresh_p:
    sim.thermalize_momenta(a.temp)
else:
    s.beads.p[0] = p0
m = np.asarray(s.beads.m).copy()
names = list(s.beads.names)

rec = {"q": [], "v": [], "step": []}
counter = {"n": step0}


def record(motion):
    counter["n"] += 1
    if counter["n"] % a.save_every == 0:
        q = np.asarray(motion.beads.q[0]).reshape(-1, 3) * AU_LEN
        p = np.asarray(motion.beads.p[0]).reshape(-1, 3)
        rec["q"].append(q.astype(np.float32))
        rec["v"].append((p / m[:, None] * AU_LEN / AU_T).astype(np.float32))
        rec["step"].append(counter["n"])


if flash:
    model = load_atomistic_model(os.path.join(a.models, f"flashmd_{int(tau)}fs.pt"))
    mk = get_nve_stepper if a.ens == "nve" else get_nvt_stepper
    inner = mk(sim, model, a.device, rescale_energy=a.rescale, random_rotation=True)
else:
    inner_native = sim.get_motion_step()

    def inner(motion, step=None, **kw):
        return inner_native(step)


def wrapped(self, step=None, **kw):
    inner(self, step)
    record(self)


sim.set_motion_step(wrapped)
block = a.block or max(50, int(round(500.0 / tau)) if flash else 2000)
print(f"[run_md] model={a.model} ens={a.ens} tau={tau} fs from step {step0} to {nsteps_total}, block={block}, setup {time.time()-t_start:.1f}s", flush=True)
tf = open("timing.csv", "a")
if os.path.getsize("timing.csv") == 0:
    tf.write("start_step,nsteps,wall_s,sim_ps,first\n")
first = 1
while counter["n"] < nsteps_total and time.time() - t_start < a.wall:
    n = min(block, nsteps_total - counter["n"])
    s0 = counter["n"]
    if torch.cuda.is_available():
        torch.cuda.synchronize()
    t0 = time.time()
    sim.run(n)
    if torch.cuda.is_available():
        torch.cuda.synchronize()
    dtw = time.time() - t0
    tf.write(f"{s0},{counter['n']-s0},{dtw:.4f},{(counter['n']-s0)*tau/1000:.6f},{first}\n"); tf.flush()
    first = 0
    if rec["q"]:
        np.savez(f"traj_{s0:09d}.npz", q=np.array(rec["q"]), v=np.array(rec["v"]),
                 step=np.array(rec["step"]), tau_fs=tau, names=np.array(names),
                 cell=np.diag(np.asarray(s.cell.h)) * AU_LEN)
    rec = {"q": [], "v": [], "step": []}
    np.savez("state_tmp.npz", q=np.asarray(s.beads.q[0]).copy(), p=np.asarray(s.beads.p[0]).copy(),
             step=counter["n"], cell=np.asarray(s.cell.h).T.copy(), symbols="".join(names), m=m)
    os.replace("state_tmp.npz", state_f)
    T = (np.asarray(s.beads.p[0]).reshape(-1, 3) ** 2 / m[:, None]).sum() / (3 * len(m) - 3) / KB_AU
    print(f"[run_md] step {counter['n']}/{nsteps_total}  t={counter['n']*tau/1000:.2f} ps  "
          f"block {dtw:.1f}s  {n*tau*1e-6/(dtw/86400):.2f} ns/day  T={T:.1f} K", flush=True)
tf.close()
print("[run_md] done" if counter["n"] >= nsteps_total else "[run_md] wall limit, resubmit", flush=True)
