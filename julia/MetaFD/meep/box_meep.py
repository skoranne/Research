"""MEEP 1.36 time-stepping rate on a periodic box, for the throughput table of nesl/results/yee3d_summary.txt.

N x N x N pixels, periodic on all faces (k_point = 0), no PML, uniform permittivity EPS (1 = vacuum), one
short Gaussian dipole so the fields are not identically zero. The rate is cells * steps / (time MEEP
reports for mp.Stepping), so set-up and the source are not counted. MEEP steps in double precision on
the CPU; this conda build has no MPI, so the rate is for one process with OMP_NUM_THREADS threads.
Output: one CSV row  code,prec,eps,nx,ny,nz,cells,steps,t_step_s,Gcell_steps_per_s,threads

usage: OMP_NUM_THREADS=1 python box_meep.py N STEPS EPS      (e.g. 128 64 1)
"""
import os
import sys
import meep as mp

n = int(sys.argv[1]); steps = int(sys.argv[2]); eps = float(sys.argv[3])
res = 20
L = n / res
mp.verbosity(0)
sim = mp.Simulation(cell_size=mp.Vector3(L, L, L), resolution=res, k_point=mp.Vector3(),
                    default_material=mp.Medium(epsilon=eps),
                    sources=[mp.Source(mp.GaussianSource(1.0, fwidth=0.5), component=mp.Ey, center=mp.Vector3())])
sim.init_sim()
dt = sim.fields.dt
sim.run(until=steps * dt)
done = sim.timestep()
t = float(sum(sim.time_spent_on(mp.Stepping)))
cells = n ** 3
print("meep,fp64,%s,%d,%d,%d,%d,%d,%.6g,%.6g,%s" % ("vacuum" if eps == 1 else "eps", n, n, n, cells, done, t,
                                                    cells * done / t / 1e9, os.environ.get("OMP_NUM_THREADS", "?")))
