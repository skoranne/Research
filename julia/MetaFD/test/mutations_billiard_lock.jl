# Mutations of src/billiard_lock.jl and of billiard_pic/{asic,rtl}, killed by test/t_billiard_lock.jl and test/t_billiard_asic.jl.
for (n, a, b) in (("chip does not expand", "* (1 + alpha * (T - 25)) / n0", "/ n0"),
                  ("copper growth without the side stress", "(1 + nu) / (1 - nu)", "1.0"),
                  ("odd mode with the even gap", "odd ? coth(q * s / 2) : tanh(q * s / 2)", "odd ? tanh(q * s / 2) : tanh(q * s / 2)"),
                  ("circle approaches on one side only", "(x == 0 ? 1 : 2) * c * ds", "c * ds"),
                  ("ring line of one bus", "x = t2 * a; fw", "x = sqrt(t2) * a; fw"),
                  ("shot noise of half the size", "(2 * BP_Q * i + 4", "(BP_Q * i + 4"),
                  ("oven without the silicon", "ze[j+1] <= 1e-9 ? k_si : k_ox", "ze[j+1] <= -1e9 ? k_si : k_ox"),
                  ("oven heats without storing", "x = F \\ (C ./ dt .* x .+ b)", "x = T"),
                  ("index change of half the size", ".* (im * om^3 * G.h^2)", ".* (im * om^3 * G.h^2 / 2)"),
                  ("grid too narrow for the whole key", "erfcinv(fail / (2n * m - n - m))", "erfcinv(fail * (2n * m - n - m))"),
                  ("min-entropy of a wider grid", "erf(q / (2sqrt(2) * s))", "erf(q / (sqrt(2) * s))"),
                  ("power of the laser counts", "b .* (norm(C.H0) / norm(b)) .- C.H0) ./ C.q", "b .- C.H0) ./ C.q"),
                  ("misfit without rounding", "mean(abs2, x .- n)", "mean(abs2, x)"),
                  ("checked bits: spread of the chips ignored", "sqrt.(r .+ min.(m, d))", "sqrt.(r .+ m)"), ("checked bits: more than the model counted", "sqrt.(r .+ min.(m, d))", "sqrt.(r .+ max.(m, d))"),
                  ("offsets not taken off", "bk_coord(C, H) .- w", "bk_coord(C, H)"),
                  ("loop runs away from the flank", "e = d - t + trim; if", "e = t - d + trim; if"),
                  ("dark loop moves", "s.good = 0; s.locked = false; return s.acc >> 8; end", "s.good = 0; s.locked = false; end"))
    push!(MUTATIONS, ("billiard lock: " * n, "src/billiard_lock.jl", a, b, ["billiard_lock.jl"]))
end
const BKA = joinpath("..", "..", "billiard_pic")
for (n, f, a, b) in (("loop gain off by two", "rtl/bk_lock.v", ">>> shift", ">>> (shift + 1)"), ("no upper stop", "rtl/bk_lock.v", "next > 26'sd16777215 ? 24'hffffff : next[23:0]", "next[23:0]"), ("lock kept without light", "rtl/bk_lock.v", "begin good <= 0; locked <= 0; end                    // no", "begin end                    // no"),
                     ("read moves the FIFO twice", "rtl/bk_spi.v", "n == 0 && !wr) re <= 1;", "(n == 0 || n == 9) && !wr) re <= 1;"), ("bad fit accepted", "rtl/bk_top.v", "if (bad_fit && enr) st <= FINISH;", "if (0) st <= FINISH;"), ("tamper keeps the key", "rtl/bk_top.v", "zeroize = (op_stb && op == 15) || tamper;", "zeroize = op_stb && op == 15;"),
                     ("frozen settings still written", "asic/gen_regs.jl", "ac == \"rwl\" ? \" && !lockdown_cfg\" : \"\"", "\"\""), ("driver takes any chip", "asic/billiard_key.c", "if (v != BK_ID_ID_RST) return BK_E_ID;", ""), ("driver hides a bad fit", "asic/billiard_key.c", "if (e & BK_ERR_MISFIT_MSK) return BK_E_MISFIT;", ""), ("driver sends bytes backwards", "asic/billiard_key.c", "w |= (uint32_t)p[i + k] << (8 * k);", "w |= (uint32_t)p[i + k] << (24 - 8 * k);"))
    push!(MUTATIONS, ("billiard asic: " * n, joinpath(BKA, f), a, b, ["billiard_asic.jl"]))
end
