# The self-test solver (no physics): checks the job pipeline end to end, locally or on an ssh node.
solver!("selftest"; label = "Self-test (job pipeline only)", lang = :julia, script = "run_selftest.jl",
        nodes = ["local", "spark"], kinds = ["any"], outputs = ["R", "T"], timeout_s = 300,
        description = "No physics: echoes λ and fixed R/T, to test job spawning, ssh sync and result collection.")
