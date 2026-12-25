# Quantum algorithms with a known answer, as OpenQASM 2.0 text; used by scripts/99_qpuclock.jl, the tests, and the QPU page of the studio (gui/static/qpu).
module QPUPrograms
export programs, decode_shor, cbits_to_int
const HEAD = "OPENQASM 2.0;\ninclude \"qelib1.inc\";\n"
cbits_to_int(b) = sum(big(x) << (i - 1) for (i, x) in enumerate(b); init = big(0))
"Bernstein-Vazirani: one call of the oracle gives the whole secret (BigInt, n bits)."
function bv(n, secret)
    io = IOBuffer(); print(io, HEAD, "qreg q[$(n+1)];\ncreg c[$n];\nx q[$n];\n"); foreach(i -> println(io, "h q[$i];"), 0:n)
    for i in 0:n-1; (secret >> i) & 1 == 1 && println(io, "cx q[$i],q[$n];"); end; foreach(i -> println(io, "h q[$i];"), 0:n-1); foreach(i -> println(io, "measure q[$i] -> c[$i];"), 0:n-1); String(take!(io))
end
"Grover search for `marked` among 2^n, n >= 3, with n - 2 helper qubits, r iterations."
function grover(n, marked, r = floor(Int, π / 4 * sqrt(2.0^n)))
    io = IOBuffer(); print(io, HEAD, "qreg q[$n];\nqreg w[$(n-2)];\ncreg c[$n];\nh q;\n")
    function flipall()        # sign on |1..1>
        up = ["ccx q[0],q[1],w[0];"; ["ccx q[$(i)],w[$(i-2)],w[$(i-1)];" for i in 2:n-2]]; foreach(x -> println(io, x), up); println(io, "cz w[$(n-3)],q[$(n-1)];"); foreach(x -> println(io, x), reverse(up))
    end
    for _ in 1:r
        xs = [i for i in 0:n-1 if (marked >> i) & 1 == 0]; foreach(i -> println(io, "x q[$i];"), xs); flipall(); foreach(i -> println(io, "x q[$i];"), xs); println(io, "h q;\nx q;"); flipall(); println(io, "x q;\nh q;")
    end
    println(io, "measure q -> c;"); String(take!(io))
end
"Phase estimation of the gate u1(2 pi f) with t counting qubits."
function qpe(t, f)
    io = IOBuffer(); print(io, HEAD, "qreg q[$(t+1)];\ncreg c[$t];\nx q[$t];\n"); foreach(i -> println(io, "h q[$i];"), 0:t-1); foreach(i -> println(io, "cu1(", 2π * mod(f * 2^i, 1), ") q[$i],q[$t];"), 0:t-1)
    iqft_bits(io, t); foreach(i -> println(io, "measure q[$i] -> c[$(t-1-i)];"), 0:t-1); String(take!(io))
end
"Counting qubit i has the phase 2 pi 2^i f: qubit t-1 holds the lowest bit of the answer alone and is turned back first."
function iqft_bits(io, t); for i in t-1:-1:0; for j in t-1:-1:i+1; println(io, "cu1(-pi/", 1 << (j - i), ") q[$j],q[$i];"); end; println(io, "h q[$i];"); end; end
"The same with one counting qubit, measured, reset and used again; later rotations depend on the earlier bits (`if`)."
function qpe_iterative(t, f)
    io = IOBuffer(); print(io, HEAD, "qreg q[2];\n"); foreach(k -> println(io, "creg c$k[1];"), 0:t-1); println(io, "x q[1];")
    for k in 0:t-1                                                                      # bit k of the answer
        k > 0 && println(io, "reset q[0];"); println(io, "h q[0];\ncu1(", 2π * mod(f * 2^(t - 1 - k), 1), ") q[0],q[1];"); for j in 0:k-1; println(io, "if(c$j==1) u1(-pi/", 1 << (k - j), ") q[0];"); end; println(io, "h q[0];\nmeasure q[0] -> c$k[0];")
    end
    String(take!(io))
end
"Order finding for 7 modulo 15 (Shor): 4 counting qubits, 4 qubits hold 7^k mod 15."
function shor15()
    io = IOBuffer(); print(io, HEAD, "qreg q[4];\nqreg y[4];\ncreg c[4];\nx y[0];\nh q;\n")
    for (a, b) in ((0, 1), (1, 2), (2, 3)); println(io, "cswap q[0],y[$a],y[$b];"); end; foreach(i -> println(io, "cx q[0],y[$i];"), 0:3)      # times 7 = 15 - 8 y
    for (a, b) in ((0, 2), (1, 3)); println(io, "cswap q[1],y[$a],y[$b];"); end                                                            # times 4; 7^4 = 1: nothing for q[2], q[3]
    iqft_bits(io, 4); foreach(i -> println(io, "measure q[$i] -> c[$(3-i)];"), 0:3); String(take!(io))
end
"Factors of 15 from a readout m of `shor15`, nothing if this readout gives none."
function decode_shor(m; N = 15, a = 7, Q = 16)
    r = denominator(rationalize(m / Q; tol = 1 / 2Q)); (isodd(r) || powermod(a, r, N) != 1) && return nothing; h = powermod(a, r ÷ 2, N); f = (gcd(h - 1, N), gcd(h + 1, N)); 1 < f[1] < N ? minmax(f...) : nothing
end
"Ripple-carry adder (Cuccaro): b := a + b, n bits and carry."
function adder(n, a, b)
    io = IOBuffer(); print(io, HEAD, "gate maj x,y,z { cx z,y; cx z,x; ccx x,y,z; }\ngate uma x,y,z { ccx x,y,z; cx z,x; cx x,y; }\nqreg k[1];\nqreg b[$n];\nqreg a[$n];\nqreg z[1];\ncreg s[$(n+1)];\n")
    for i in 0:n-1; (a >> i) & 1 == 1 && println(io, "x a[$i];"); (b >> i) & 1 == 1 && println(io, "x b[$i];"); end
    println(io, "maj k[0],b[0],a[0];"); foreach(i -> println(io, "maj a[$(i-1)],b[$i],a[$i];"), 1:n-1); println(io, "cx a[$(n-1)],z[0];"); foreach(i -> println(io, "uma a[$(i-1)],b[$i],a[$i];"), n-1:-1:1); println(io, "uma k[0],b[0],a[0];")
    foreach(i -> println(io, "measure b[$i] -> s[$i];"), 0:n-1); println(io, "measure z[0] -> s[$n];"); String(take!(io))
end
const SECRET = parse(BigInt, "b5a3c96e1f0d7842e6b91c35a"; base = 16); const TERMS = (3_141_592_653, 2_718_281_828)
"(name, what it does, QASM, good(m) -> whether readout m answers the question)"
programs() = [
    ("bv100", "Bernstein-Vazirani, 100-bit secret", bv(100, SECRET), m -> m == SECRET),
    ("grover5", "Grover search, 1 of 32 (22 marked)", grover(5, 22), m -> m == 22),
    ("shor15", "Shor: order of 7 modulo 15, factors 3 and 5", shor15(), m -> decode_shor(Int(m)) == (3, 5)),
    ("qpe5", "Phase estimation of 0.3, 5 bits (nearest: 10/32)", qpe(5, 0.3), m -> m == 10),
    ("qpe5_iterative", "The same, one counting qubit used 5 times", qpe_iterative(5, 0.3), m -> m == 10),
    ("adder32", "Adder, 32 + 32 bits", adder(32, TERMS...), m -> m == sum(TERMS)),
]
end
