// 2-qubit Clifford+T circuit with one CZ (and some cancellable gates for the peephole pass)
OPENQASM 2.0;
include "qelib1.inc";
qreg q[2];
creg c[2];
h q[0];
t q[0];
h q[1];
s q[1];
s q[1];
cz q[0],q[1];
tdg q[1];
t q[1];
t q[1];
h q[0];
x q[1];
x q[1];
measure q -> c;
