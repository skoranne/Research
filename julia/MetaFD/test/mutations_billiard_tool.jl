# Mutations of the driver and of the command line of the billiard device key, killed by test/t_billiard_asic.jl and test/t_billiard_tool.jl.
for (n, f, a, b, t) in (("failed calibration passes as success", "asic/billiard_key.c", "if (e & BK_ERR_CAL_MSK) return BK_E_CAL;\n    return e ? BK_E_BUS : BK_OK;", "return BK_OK;", "asic"),
                        ("old bytes mixed with the next input", "asic/billiard_key.c", "    TRY(fifo_empty(d));\n", "", "asic"),
                        ("field written without its neighbours", "tool/bk.c", "(v & ~(m << f->lo)) | ", "", "tool"), ("other flags cleared as well", "tool/bk.c", "\"w1c\")) v = 0;", "\"w1c\")) v = v;", "tool"),
                        ("frozen setting reported as written", "tool/bk.c", "part(back, f) == x ? BK_OK : BK_E_DENIED", "BK_OK", "tool"), ("a line that must fail may succeed", "tool/bk.c", "(r != BK_OK) != must_fail || !known", "(r != BK_OK && !must_fail) || !known", "tool"),
                        ("bits of a field shifted", "tool/bk.c", "(v >> f->lo) &", "(v >> f->hi) &", "tool"), ("trace shows what was not sent", "tool/bk.c", "printf(\" %02x\", tx[i]);", "printf(\" %02x\", rx[i]);", "tool"))
    push!(MUTATIONS, ("billiard tool: " * n, joinpath("..", "..", "billiard_pic", f), a, b, ["billiard_$t.jl"]))
end
