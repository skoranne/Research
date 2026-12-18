# 2D FDTD: TM_z (src/fdtd2d.jl) and the TE_z dispersive scattered-field add-on (src/fdtd2d_te.jl), CPU backend.
# References: results/convergence/summary.txt (c) (2D plane wave, Yoshida-6, GPU Float64):
#   compact4 4.41e-04 2.76e-05 1.72e-06 1.08e-07, yee2 4.03e-02 1.01e-02 2.52e-03 6.31e-04 (N = 16..128);
# README "Operator" (CFL 1/(√2 ρ), ρ = 1.2), analytic Mie series for the TE cylinder.
addon("fdtd2d_te.jl")
include(joinpath(@__DIR__, "lib_ka.jl"))
include(joinpath(@__DIR__, "lib_fdtd2d.jl"))
const FD2 = ka_cached("lib_ka2d.jl", :ka2d_all, tier_on(:full))["fd2"]

@testset "fdtd2d: plane-wave convergence order (Yoshida-6 in time) and summary values" begin
    ns = FD2["pw_ns"]; hs = 1 ./ ns
    e4 = FD2["pw_compact4"]; e2 = FD2["pw_yee2"]
    # the summary used Courant 0.08; at 0.3 the Yoshida-6 time error is still negligible, so the values agree
    @test e4[1:3] ≈ [4.41e-04, 2.76e-05, 1.72e-06] rtol = 1e-2
    @test e2[1:3] ≈ [4.03e-02, 1.01e-02, 2.52e-03] rtol = 1e-2
    @test conv_order(hs, e4) ≥ 3.95
    @test conv_order(hs, e2) ≈ 2 atol = 0.05
    golden("fdtd2d", "pw_compact4_n32" => e4[2], "pw_yee2_n32" => e2[2]; rtol = 1e-6)
    if tier_on(:full)
        @test e4[4] ≈ 1.08e-7 rtol = 1e-2
        @test conv_order(hs, FD2["pw_exp4"]) ≥ 3.95
        @test conv_order(hs[1:3], FD2["pw_compact6"][1:3]) ≥ 5.9
    end
    # threaded == serial: the kernels are element-wise, so the -t auto run in this process is bit-identical
    @test fd2_plane_wave_error(16, :yee2) == e2[1]
end

@testset "fdtd2d: discrete energy, CFL 1/(√2ρ), CPML, symmetry, batching" begin
    for key in (:compact4, :yee2)
        @test FD2["energy_$(key)"] < 1e-13                         # leapfrog energy exactly conserved (lossless)
        @test FD2["cfl_lo_$(key)"] < 10                             # 0.98 x CFL: bounded
        @test FD2["cfl_hi_$(key)"] > 1e6                            # 1.03 x CFL: blow-up detected
        @test FD2["sym_$(key)"] < 1e-12                             # mirror-symmetric ε + source -> symmetric Ez
    end
    @test FD2["pml40"] < FD2["pml20"] < 1e-3                        # thicker CPML reflects less
    @test FD2["pml40"] < 1e-4
    @test FD2["batch_vs_solo"] == 0                                 # batch members are independent
    @test FD2["members_differ"] > 1e-3
    @test FD2["f32_vs_f64"] < 1e-4
    golden("fdtd2d", "pml20" => FD2["pml20"], "pml40" => FD2["pml40"]; rtol = 1e-4)
    # wall reflection (no CPML): image solution, O(h^2) from the explicit boundary closure rows
    pw = FD2["pec_wall"]
    @test pw[2] < 5e-3
    @test conv_order([0.04, 0.02, 0.01], pw) ≥ 1.7
    golden("fdtd2d", "pec_wall_err_h0.02" => pw[2]; rtol = 1e-6)
    # API guards
    st = FDTD2D(CPU(), Float64, ones(8, 30, 1), 0.05; npml_y = 5)
    @test_throws ErrorException step_composed!(st, YOSHIDA4, st.dt)  # composition with CPML is refused
    @test st.dt ≈ 0.95 / (sqrt(2) * 1.2) * 0.9 * 0.05 rtol = 1e-6
    @test sum(YOSHIDA4) ≈ 1 && sum(YOSHIDA6) ≈ 1
    @test sum(YOSHIDA4 .^ 3) ≈ 0 atol = 1e-14                       # 3rd-order condition of the 4th-order composition
    @test_throws Exception FDTD2D(CPU(), Float64, ones(8, 30, 1), 0.05; scheme = :nope)
end

@testset "fdtd2d TE: dispersive cylinder vs Mie, passivity, lossless absorption -> 0" begin
    λs = [0.5, 0.6, 0.7, 0.8]
    d = FD2["te_diel_h0.02"]; l = FD2["te_lossy_h0.02"]
    for k in eachindex(λs)
        Qe, Qs, Qa = d["mie"][k]
        @test d["Qe"][k] ≈ Qe rtol = 0.025                         # h = 20 nm (r = 7.5 h): 0.1–2 %
        @test abs(d["Qa"][k]) < 0.003 * d["Qs"][k]                   # lossless: no absorption (7e-3 → O(h^2))
        Qe, Qs, Qa = l["mie"][k]
        @test l["Qa"][k] > 0                                         # passive Lorentz rod absorbs
        @test l["Qe"][k] ≈ Qe rtol = 0.05
        @test l["Qa"][k] ≈ Qa rtol = 0.07
    end
    u = FD2["te_uniform"]
    @test u["maxE"] == 0 && u["Qs"][1] == 0                          # no scatterer -> scattered field stays exactly 0
    golden("fdtd2d", "te_diel_Qe_0.6" => d["Qe"][2], "te_lossy_Qa_0.6" => l["Qa"][2], "te_lossy_Qe_0.5" => l["Qe"][1]; rtol = 1e-6)
    if tier_on(:full)
        d1 = FD2["te_diel_h0.01"]
        @test all(abs.(d1["Qa"]) .< abs.(d["Qa"]) ./ 3)            # O(h^2) decay of the spurious absorption
        @test all(abs.(d1["Qe"] .- first.(d1["mie"])) .< 0.012 .* first.(d1["mie"]))
    end
end
