# API contract: no route may answer 500 (an uncaught exception) to empty, missing or garbage input; errors must be
# ApiErrors (4xx) with a message. Every successful answer must survive the JSON wire format.
const NO_CALL = Set([   # routes with side effects that are exercised by their own tests instead
    ("POST", "/api/compute"), ("POST", "/api/jobs"), ("POST", "/api/job/cancel"), ("GET", "/api/compute/test"),
    ("POST", "/api/yee3d/start"), ("GET", "/api/yee3d/node"),      # start a job on spark / ssh to it: t_yee3d.jl
])
const GARBAGE = Dict("name" => "../x", "id" => "'; rm -rf /", "lambda_um" => "NaN", "n" => "-1", "M" => "1e9",
                     "q" => "", "node" => "nowhere", "z" => "abc", "x" => "Inf")
@testset "contract $(m) $(p)" for (m, p) in sort!(collect(keys(ROUTES)))
    (m, p) in NO_CALL && continue
    for q in (Dict{String,String}(), GARBAGE)
        st = status_of(() -> m == "GET" ? call(m, p; q = q) : call(m, p; q = q, body = nothing))
        st == 500 && @info "500 from $(m) $(p) with q=$(q)"
        @test st != 500
        if m == "POST"
            for b in (Dict(), Dict("structure" => Dict()), Dict("x" => "garbage"))
                st2 = status_of(() -> call(m, p; body = b))
                st2 == 500 && @info "500 from POST $(p) with body=$(b)"
                @test st2 != 500
            end
        end
    end
end
