// CHSH test, one pair of settings: Bell pair (|00>+|11>)/sqrt2, each qubit turned about y so that it is read along its measurement axis. E = P(same) - P(different); CHSH = E00 + E01 + E10 - E11, ideal 2 sqrt 2.
OPENQASM 2.0;
include "qelib1.inc";
qreg q[2];
creg c[2];
h q[0];
cx q[0],q[1];
ry(-pi/2) q[0];
ry(-pi/4) q[1];
measure q[0] -> c[0];
measure q[1] -> c[1];
