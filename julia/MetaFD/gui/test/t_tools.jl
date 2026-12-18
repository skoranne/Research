# Headless QC compiler (gui/tools/qc_compile.jl): the library entry used by QUEST Studio must give exactly the
# hand-off files the GUI route writes.
include(joinpath(GUI_ROOT, "tools", "qc_compile.jl"))
@testset "headless qc_compile = /api/qc/minspm/send" begin
    src = read(joinpath(GUI_ROOT, "static", "qasm", "bell.qasm"), String)
    for kind in ("auto", "ralph", "knill"), M in (0, 8)
        r = metafd_qc_compile(src; cz_kind = kind, M, name = "bell_t")
        d = mktempdir()
        withenv("MS_MINSPM_DIR" => d) do
            qc_minspm_write(Dict{String,Any}("qasm" => src, "cz_kind" => kind, "M" => M, "name" => "bell_t"))
        end
        @test read(joinpath(d, "in", "bell_t.after.qasm"), String) == r.after_qasm
        @test read(joinpath(d, "in", "bell_t.photonic.json"), String) == r.photonic_json
        @test read(joinpath(d, "in", "bell_t.noise.json"), String) == r.noise_json
        @test r.summary["equivalence"]["equivalent"] == true
    end
    @test_throws ApiError metafd_qc_compile("OPENQASM 2.0; qreg q[1]; foo q[0];")
    @test_throws ApiError metafd_qc_compile("OPENQASM 2.0; qreg q[2]; cz q[0],q[1];"; cz_kind = "bogus")
end
