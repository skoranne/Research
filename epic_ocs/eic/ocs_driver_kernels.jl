# Kernels of the control core of the driver die (see ocs_driver_core.jl): ordinary Julia functions.
# MealyXLS gives each one its types from the signals bound to it.

at(x, c)        = x == c
ne(a, b)        = a != b
lt(a, c)        = a < c
both(a, b)      = a && b
and3(a, b, c)   = a && b && c
either(a, b)    = a || b
mux_sel(g, d, acc) = g ? d : acc                 # one stage of a multiplexer chain
latch(en, d, q)    = en ? d : q
set_clr(set, clr, q) = set ? true : (clr ? false : q)
inc_if(en, x)      = en ? x + 1 : x

# residues modulo n = q^2 + q + 1
sub_mod(a, b, n) = a >= b ? a - b : a + n - b
