# QPU timeline mutations (see mutation.jl): each must be killed by gui/test/t_qpu.jl.   julia --project=gui gui/test/mutation.jl qpu
append!(MUTATIONS, [
    ("qpu: clock of the request ignored", "gui/server/qpu_api.jl", "seed, trace = true, limit = QPU_SECONDS)", "seed, trace = true, limit = QPU_SECONDS); c = QPUClock.Clock()", ["qpu"]),
    ("qpu: check uses the standard clock", "gui/server/qpu_api.jl", "c = qpu_clock(Dict(\"clock\" => m))", "c = QPUClock.Clock()", ["qpu"]),
    ("qpu: damaged events reach the replay", "gui/server/qpu_api.jl", "|| throw(ApiError(400, \"the file holds impossible events\"))", "|| error(\"impossible events\")", ["qpu"]),
    ("qpu: replayed readout not compared", "gui/server/qpu_api.jl", "out[\"replay_ok\"] = false; out[\"replay_error\"]", "out[\"replay_ok\"] = true; out[\"replay_error\"]", ["qpu"]),
    ("qpu: every shot has the same seed", "gui/server/qpu_api.jl", "seed = seed + done + k", "seed = seed", ["qpu"]),
    ("qpu: too much entanglement is a server error", "gui/server/qpu_api.jl", "e isa QPUClock.TooEntangled && throw", "false && throw", ["qpu"]),
    ("qpu: page and server name events differently", "gui/static/views/qpu.js", "'READZ', 'CLICKZ', 'BIT'", "'CLICKZ', 'READZ', 'BIT'", ["qpu"]),
])
