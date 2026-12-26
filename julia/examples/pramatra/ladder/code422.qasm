// [[4,2,2]] error-detecting code: two logical qubits in |00>_L = (|0000>+|1111>)/sqrt2 , then the checks XXXX and ZZZZ are measured with two ancillas. Without errors both checks read 0; an error flips one of them.
// Readout c = (data 0..3, ZZZZ, XXXX). Kept runs: both checks 0. Logical result: parity of data 0,1 and of data 0,2 (both 0 ideally).
OPENQASM 2.0;
include "qelib1.inc";
qreg d[4];
qreg z[1];
qreg x[1];
creg c[6];
h d[0];
cx d[0],d[1];
cx d[0],d[2];
cx d[0],d[3];
cx d[0],z[0];
cx d[1],z[0];
cx d[2],z[0];
cx d[3],z[0];
h x[0];
cx x[0],d[0];
cx x[0],d[1];
cx x[0],d[2];
cx x[0],d[3];
h x[0];
measure d[0] -> c[0];
measure d[1] -> c[1];
measure d[2] -> c[2];
measure d[3] -> c[3];
measure z[0] -> c[4];
measure x[0] -> c[5];
