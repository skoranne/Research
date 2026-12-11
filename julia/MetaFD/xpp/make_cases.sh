#!/bin/bash
# Generate XPPAUT batch cases from Simulation/aut_optics.ode (RHS unchanged).
# Each case: v, E0, W0, total.  Options: rk4 (XPP default), dt=0.001, total via
# "@ total=..." with no spaces (the original "@ total = 2, dt=0.001" line is not
# parsed by XPPAUT 8.0 -> default total=20 is used; see README).
set -e
cd "$(dirname "$0")"
mkdir -p cases
while read name v E0 W0 total; do
cat > cases/$name.ode <<ODE
# Nonlinear OPTICS ODE (copy of Simulation/aut_optics.ode, case $name)
param v=$v
dE/dt = W
dW/dt = (2*E*v^2*W^2 + v^2*W^2 - ((1/v^2-2.33)*E - 0.58*E^2 - E^3/3))/(1-v^2-0.58*E-v^2*E^2)
E(0)=$E0
W(0)=$W0
@ total=$total,dt=0.001,maxstor=1000000,bounds=1e6
done
ODE
done <<CASES
orig     0.5659 0.0 0.01 20
v040     0.4    0.0 0.01 20
v050     0.5    0.0 0.01 20
v060     0.6    0.0 0.01 20
v0665a   0.665  0.0 0.001 40
v0665c   0.665  0.0 0.007232 40
v050e    0.5    2.18 0.0 20
v070e    0.7    1.5  0.0 20
CASES
ls cases
