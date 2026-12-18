# Headless QC compiler (gui/tools/qc_compile.jl): the library entry used by QUEST Studio must give exactly the
# hand-off files the GUI route writes.
include(joinpath(GUI_ROOT, "tools", "qc_compile.jl"))
@testset "headless qc_compile = /api/qc/minspm/send" begin
    src = read(joinpath(GUI_ROOT, "static", "qasm", "bell.qasm"), String)
    for kind in ("auto", "ralph", "knill"), M in (0, 8), rg in (false, true)
        r = metafd_qc_compile(src; cz_kind = kind, M, name = "bell_t", round_gadgets = rg)
        @test r.summary["round_gadgets"] === rg
        d = mktempdir()
        withenv("MS_MINSPM_DIR" => d) do
            qc_minspm_write(Dict{String,Any}("qasm" => src, "cz_kind" => kind, "M" => M, "name" => "bell_t", "round_gadgets" => rg))
        end
        @test read(joinpath(d, "in", "bell_t.after.qasm"), String) == r.after_qasm
        @test read(joinpath(d, "in", "bell_t.photonic.json"), String) == r.photonic_json
        @test read(joinpath(d, "in", "bell_t.noise.json"), String) == r.noise_json
        @test r.summary["equivalence"]["equivalent"] == true
    end
    # default keeps the Knill mesh exact at M = 8; round_gadgets = true rounds it (old behaviour)
    a = metafd_qc_compile(src; cz_kind = "knill", M = 8); b = metafd_qc_compile(src; cz_kind = "knill", M = 8, round_gadgets = true)
    kn(js) = filter(c -> get(c, "gate", "") == "cz:knill-mesh", JSON.parse(js)["components"])
    @test !isempty(kn(a.photonic_json)) && !any(c -> haskey(c, "rounded"), kn(a.photonic_json)) && all(c -> c["rounded"] === true, kn(b.photonic_json))
    @test a.photonic_json != b.photonic_json && isempty(a.summary["netlist_warnings"]) && !isempty(b.summary["netlist_warnings"])
    # CLI flag
    d = mktempdir(); f = joinpath(d, "bell.qasm"); write(f, src)
    out = read(`$(Base.julia_cmd()) --project=$(GUI_ROOT) $(joinpath(GUI_ROOT, "tools", "qc_compile.jl")) $f --cz-kind knill --M 8 --round-gadgets --out $d`, String)
    @test JSON.parse(out)["round_gadgets"] === true
    @test read(joinpath(d, "bell.photonic.json"), String) == metafd_qc_compile(src; cz_kind = "knill", M = 8, name = "bell", round_gadgets = true).photonic_json
    @test_throws ApiError metafd_qc_compile("OPENQASM 2.0; qreg q[1]; foo q[0];")
    @test_throws ApiError metafd_qc_compile("OPENQASM 2.0; qreg q[2]; cz q[0],q[1];"; cz_kind = "bogus")
end
