# Mutations of src/pic_trans.jl, killed by test/t_pictrans.jl.
push!(MUTATIONS, ("pictrans: lateral step of the effective-index method with the wrong polarisation", "src/pic_trans.jl",
    "ne = pic_slab_mode(ns, n_clad, w, lam; pol = :H).neff", "ne = pic_slab_mode(ns, n_clad, w, lam; pol = :E).neff", ["pictrans"]))
push!(MUTATIONS, ("pictrans: section phase without the section length", "src/pic_trans.jl",
    "a .*= cis.(-k0 .* m.neff .* dy)", "a .*= cis.(-k0 .* m.neff)", ["pictrans"]))
push!(MUTATIONS, ("pictrans: exit monitor decomposed with the phase step of the entry guide", "src/pic_trans.jl",
    "Pi, Ri, _ = pic_power(sim.mons[1]); Po, _, _ = pic_power(sim.mons[2])", "Pi, Ri, th = pic_power(sim.mons[1]); Po, _, _ = pic_power(sim.mons[2]; theta = th)", ["pictrans"]))
push!(MUTATIONS, ("pictrans: Gaussian radius taken as the diameter", "src/pic_trans.jl",
    "w0 = mfd / 2; w1 = mfd_y / 2", "w0 = mfd; w1 = mfd_y", ["pictrans"]))
push!(MUTATIONS, ("pictrans: stack permittivity without the cell average", "src/pic_trans.jl",
    "ov > 0 && (eps[i] += ov / dx * (n^2 - n_clad^2))", "ov > 0 && (eps[i] += (n^2 - n_clad^2) / 2)", ["pictrans"]))
