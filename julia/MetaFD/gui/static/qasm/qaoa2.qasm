// QAOA p=1 on one edge (MaxCut), gamma = pi/4, beta = pi/8: every angle on the 2pi/8 grid
OPENQASM 2.0;
include "qelib1.inc";
qreg q[2];
creg c[2];
h q[0];
h q[1];
cx q[0],q[1];
rz(pi/2) q[1];
cx q[0],q[1];
rx(pi/4) q[0];
rx(pi/4) q[1];
measure q -> c;
