# Quantum-computer (QC) compiler mutations (see mutation.jl): each must be killed by gui/test/t_qc.jl / t_tools.jl.
#   julia --project=gui gui/test/mutation.jl qc
append!(MUTATIONS, [
    ("qc: grid rounds gadget-internal (Knill mesh) phases again", "gui/server/qc_photonic.jl",
     "if M > 0 && (!internal || round_gadgets)", "if M > 0", ["qc", "tools"]),
    ("qc: support-preserving clamp dropped (would-be-0 phase rounds to 0)", "gui/server/qc_photonic.jl",
     "k == 0 && (k = x > 0 ? 1 : -1)", "k == 0 && (k = 0)", ["qc"]),
])
