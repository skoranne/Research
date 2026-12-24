# Kernels of the compute tiles (tile_rtl.jl): ordinary Julia functions, typed by MealyXLS from the signals bound to them.
at(x, c)        = x == c
ne(a, b)        = a != b
lt(a, c)        = a < c
inv(a)          = !a
both(a, b)      = a && b
and3(a, b, c)   = a && b && c
either(a, b)    = a || b
xor2(a, b)      = a != b
mux_sel(g, d, acc) = g ? d : acc
latch(en, d, q)    = en ? d : q
set_clr(set, clr, q) = set ? true : (clr ? false : q)
inc(x)          = x + 1
rd(tbl, i)      = tbl[i]
# endpoint: 0 wait for a word, 1 start the block, 2 wait for done, 3 send the answer
ep_next(st, accept, again, go, fin, sent) = again ? 3 : (accept ? 1 : (go ? 2 : (fin ? 3 : (sent ? 0 : st))))
