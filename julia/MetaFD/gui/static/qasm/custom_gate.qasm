// user-defined gate + rotations (tests the parser and the rz grid)
OPENQASM 2.0;
include "qelib1.inc";
gate mybell a, b { h a; cx a, b; }
gate rot(theta) a { rz(theta/2) a; ry(theta) a; }
qreg q[3];
mybell q[0], q[1];
rot(pi/3) q[2];
ccx q[0], q[1], q[2];
