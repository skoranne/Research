# Summary of run_rx.sh: delays and the pulse stretch (fall delay - rise delay) that the link has to accept (-40 .. +90 ns).
rows = [split(l) for l in eachline(ARGS[1]) if startswith(l, "RX")]; val(r, k) = (i = findfirst(x -> startswith(x, k * "="), r); i === nothing ? NaN : parse(Float64, split(r[i], "=")[2]))
st = [(1e9 * (val(r, "f1") - val(r, "r1")), 1e9 * (val(r, "f2") - val(r, "r2")), 1e9 * val(r, "r1"), 1e9 * val(r, "f1"), val(r, "vin_max"), join(r[2:7], " ")) for r in rows]
println(length(rows), " cases, missing edges ", count(s -> any(isnan, s[1:4]), st)); s1 = [s for x in st for s in x[1:2]]
for (n, f) in (("stretch ns", x -> x[1]), ("rise delay ns", x -> x[3]), ("fall delay ns", x -> x[4]), ("largest input V", x -> x[5])); a, b = extrema(f, st); println(rpad(n, 18), round(a, digits = 2), " (", st[argmin(f.(st))][6], ")  ..  ", round(b, digits = 2), " (", st[argmax(f.(st))][6], ")"); end
