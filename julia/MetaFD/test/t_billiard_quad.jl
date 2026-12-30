# Four cavities on one chip: phase settings, fit, calibration, heat, key bits (src/billiard_quad.jl), and the units of the control chip against the floating-point model (billiard_pic/rtl). References: closed
# forms, SHA.jl, floating point. The whole device with its driver is in t_billiard_device.jl. Skips what needs iverilog if there is none. Golden: test/golden/billiard_quad.toml.
isdefined(@__MODULE__, :QPAR) || include("billiard_quad_common.jl")
@testset "quad: settings of the phase heaters" begin
    p = bk_patterns(); g = Xoshiro(1); H = complex.(randn(g, 10, 6), randn(g, 10, 6)); c = 50 .* complex.(randn(g, 10), randn(g, 10)); y = H * transpose(p.X) .+ c; @test maximum(abs, y * p.W .- H) < 1e-12; @test all(≈(21.0), sum(p.steps; dims = 2)); @test maximum(p.steps) < 7 && minimum(p.steps) >= 0
    @test abs.(p.X) ≈ ones(7, 6) && maximum(abs, sum(p.W; dims = 1)) < 1e-14; @test sum(abs2, p.W[:, 1]) ≈ (6 * 1.16 + 2 * 0.4 * (-1) + 1.96) / 49                            # noise of one column; without the unknown constant 1/7 = 0.143
end

@testset "quad: phases and calibration" begin
    g = Xoshiro(2); e = [bk_place(QCODE, H) for H in QH[2:9]]; @test maximum(abs(d) for i in 1:8 for _ in 1:20 for d in bk_place(QCODE, qturn(g, 3.0 .* QH[i+1])) .- e[i]) < 0.05; @test maximum(abs, bk_place(QCODE, qturn(g, QH[1]))) < 1e-6                 # any start, any power; the design itself sits at zero
    @test maximum(abs, bk_fit(QH[1], qturn(g, QH[1])) .- cis(angle(dot(QH[1], bk_fit(QH[1], qturn(g, QH[1]))))) .* QH[1]) < 0.05; x = maximum(abs, bk_coord(QCODE, QH[2]) .- e[1]); @test x < 0.6
    y = QHARD; f = [bk_place(QCODE, qturn(g, y)) for _ in 1:150]; @test maximum(maximum(abs, a .- f[1]) for a in f) < 0.01                                               # this chip has two solutions; the start must have converged
    for r in (-0.05, -0.003, 0.0, 0.01, 0.05); a = complex.(randn(g, 10), randn(g, 10)); k = 3 .* complex.(randn(g, 10), randn(g, 10)); y(t) = k .+ a .* cispi(2t * (1 + r)); @test abs(bk_cal(y(0.0), y(0.5), y(1.0)) - r) < 4r^2 + 1e-12; end
    f = BKFlaws(; heater = 0.04 .* randn(g, 6), row = 0.02 .* randn(g, 10), out = 6 .* rand(g, 10), in = 6 .* rand(g, 6), rest = 0.2 .* complex.(randn(g, 10), randn(g, 10))); good = cis.(f.out) .* QH[3] .* transpose(cis.(f.in)) .* (1 .+ f.row); er(cal) = norm(bk_burst(QH[3], f; rng = g, cal) .- good) / norm(good)
    @test er(true) < 0.02 && er(false) > 0.05; f2 = BKFlaws(; noise = 0.02); d = reduce(hcat, [bk_burst(QH[3], f2; rng = Xoshiro(k), cal = false) .- QH[3] for k in 1:40]); @test 0.93 < sqrt(mean(abs2, d) / 2) / (0.02 * norm(QH[3]) / sqrt(60) * sqrt(sum(abs2, bk_patterns().W[:, 1]))) < 1.07
end

@testset "quad: the misfit as an oracle" begin
    g = Xoshiro(21); X = 6 .* randn(g, 12, 3); r = bk_oracle(X; rng = Xoshiro(22), noise = 0.005); m1(v) = v .- round.(v); @test length(r.offsets) == 3 && r.requests < 5000 && r.error < 0.03; @test all(maximum(abs, m1(w .- X[:, j])) < 0.08 for (j, w) in r.offsets)      # offsets of every position from the misfit alone
    @test all(all(isinteger, 256 .* w) for w in values(r.offsets)); @test bk_oracle(X; rng = Xoshiro(22), noise = 0.005, limit = 10).requests < 80                                                                                  # as fine as helper data are; the limit of requests holds
end

@testset "quad: heat and key bits" begin
    w = bk_warming(; h = 1.0, dt = 2e-5, t_end = 2.5e-3, Rmax = 2500.0); @test abs(w.phase(2.5e-3)) < 0.1abs(w.phase(1e-3)) && w.phase(2e-5) > w.phase(5e-4) > w.phase(1e-3) > 0; i = findall(<(31.0), w.r); re = [0.0; cumsum(2 .* diff([0.0; w.r]))]; A = w.r[i]; @test abs(sum(A .* w.final[i]) / sum(A) - 1) < 0.02
    j = argmin(abs.(w.r .- 640)); t = bk_warming(; h = 1.0, dt = 2e-5, t_end = 1e-3, Rmax = 2500.0, t_si = 150.0); @test t.phase(1e-3) < 0.05w.phase(1e-3); golden("billiard_quad", "phase_1ms" => 1e4w.phase(1e-3); rtol = 1e-6); golden("billiard_quad", "neighbour" => 1e4w.final[j]; rtol = 1e-6); golden("billiard_quad", "oven_mW_K" => 1e3w.power; rtol = 1e-6)
    r = 0.02 .* complex.(randn(Xoshiro(5), 60, 30), randn(Xoshiro(6), 60, 30)) .* norm(QH[1]) ./ 8; b = bk_quad_bits(QH[1], 5.0 .* QJ, r, 5e-5, 4); @test b.independent ≈ 4b.one && b.common ≈ b.one + 3b.rough && b.rough < b.one; c = bk_quad_bits(QH[1], 5.0 .* QJ, r, 5e-5, 4; chips = zeros(120, 3)); @test c.one ≈ c.rough rtol = 0.25; @test c.rough == b.rough && c.independent ≈ 4c.one && c.one < b.one;     # chips whose shape does not vary: only the roughness counts golden("billiard_quad", "bits_common" => b.common; rtol = 1e-6)
end

"Runs the test bench `tb` (text) with the files of the control chip in a folder that holds `files`; returns the lines it prints."
function quad_run(tb, files = Dict{String, String}(); src = filter(endswith(".v"), readdir(QR)), extra = String[])
    d = mktempdir(); cp(joinpath(QR, "rom"), joinpath(d, "rom")); foreach(p -> write(joinpath(d, p[1]), p[2]), files); write(joinpath(d, "bench.v"), tb); cd(d) do; run(`iverilog -g2005 -I $(abspath(QR)) -o t bench.v $(abspath.(joinpath.(QR, filter(!=("tb.v"), src)))) $extra`); readlines(`vvp t`); end
end

quad_tool("iverilog") && @testset "quad: Verilog of hash and arithmetic" begin
    g = Xoshiro(3); L = [0, 1, 3, 55, 56, 57, 63, 64, 65, 119, 120, 128, 182, 300]; M = [rand(g, UInt8, n) for n in L]
    o = quad_run("""module t; reg clk = 0, rst_n = 0, init = 0, v = 0, fin = 0; reg [7:0] d = 0; wire r, dn; wire [255:0] h; always #1 clk = !clk; bk_sha256 u (.clk(clk), .rst_n(rst_n), .clear(1'b0), .init(init), .valid(v), .data(d), .fin(fin), .ready(r), .done(dn), .digest(h)); integer f, n, k, x;
initial begin f = \$fopen("m.txt", "r"); #5 rst_n = 1; while (\$fscanf(f, "%d", n) == 1) begin @(negedge clk) init = 1; @(negedge clk) init = 0; for (k = 0; k < n; k = k + 1) begin x = \$fscanf(f, "%h", d); while (!r) @(negedge clk); v = 1; @(negedge clk) v = 0; end while (!r) @(negedge clk); fin = 1; @(negedge clk) fin = 0; while (!dn) @(negedge clk); \$display("%064x", h); end \$finish; end endmodule""", Dict("m.txt" => join(["$(length(m)) " * join(string.(m; base = 16), " ") for m in M], "\n") * "\n"); src = ["bk_sha256.v"]); @test o == [bytes2hex(sha256(m)) for m in M]
    V = [(rand(g, 0:(Int64(1) << rand(g, 1:47))), rand(g, 1:(Int64(1) << rand(g, 1:43))), rand(g, 0:(Int64(1) << rand(g, 1:39))), rand(g, -260000:260000), rand(g, -260000:260000), rand(g, 0:262143)) for _ in 1:300]
    o = quad_run("""module t; reg clk = 0, rst_n = 0, s = 0; always #1 clk = !clk; reg [47:0] a; reg [43:0] b; reg [39:0] c; reg signed [19:0] x, y; reg [17:0] z; wire [47:0] q; wire [19:0] r; wire [17:0] an, an2; wire signed [15:0] cx, cy, c2, c3; wire d1, d2, d3, d4; integer f, k; bk_div u1 (clk, rst_n, s, a, b, q, d1); bk_sqrt u2 (clk, rst_n, s, c, r, d2);
bk_cordic u3 (clk, rst_n, s, 1'b0, x, y, 18'd0, an, c2, c3, d3); bk_cordic u4 (clk, rst_n, s, 1'b1, x, y, z, an2, cx, cy, d4); initial begin f = \$fopen("m.txt", "r"); #5 rst_n = 1; while (\$fscanf(f, "%d %d %d %d %d %d", a, b, c, x, y, z) == 6) begin @(negedge clk) s = 1; @(negedge clk) s = 0; repeat (60) @(negedge clk); \$display("%0d %0d %0d %0d %0d", q, r, an, cx, cy); end \$finish; end endmodule""", Dict("m.txt" => join(join.(V, " "), "\n") * "\n"); src = ["bk_math.v"])
    R = [parse.(Int64, split(l)) for l in o]; @test length(R) == 300 && all(r[1] == v[1] ÷ v[2] && r[2] == isqrt(v[3]) for (r, v) in zip(R, V)); tn = 2.0^18; @test all(abs(rem(r[3] / tn - atan(v[5], v[4]) / 2π, 1, RoundNearest)) < 4e-5 for (r, v) in zip(R, V) if hypot(v[4], v[5]) > 1e4)
    @test all(abs(r[4] / 16384 - cospi(2v[6] / tn)) < 1.2e-3 && abs(r[5] / 16384 - sinpi(2v[6] / tn)) < 1.2e-3 for (r, v) in zip(R, V))
end

@testset "quad: light that changes guides at the crossings" begin
    X = [["c1.F2", "c1.R4b"], ["c1.R4b", "c1.R0a"], ["c2.R0a", "m12.1"], ["m12.2", "m.1"], ["c3.R4b", "c4.R0a"], ["c1.F2", "c2.R0a"]]; rows = ["R4b", "R0a"]; feeds = ["F2"]; L(c) = sort([(l.feed, l.from, l.to, l.power) for l in bk_leaks(X, rows, feeds, c)])
    @test L(1) == sort([(true, 1, 1, 1.0), (false, 1, 2, 1.0), (false, 2, 1, 1.0), (false, 1, 2, 0.5), (false, 2, 1, 2.0), (false, 1, 2, 0.5), (true, 1, 2, 1.0)])          # by hand; light of cavity 1 only
    @test L(3) == [(false, 1, 2, 0.5), (false, 1, 2, 1.0)]; @test_throws ErrorException bk_leaks([["laser", "c1.F2"]], rows, feeds, 1)
    H = ones(ComplexF64, 10, 6); one(l) = bk_crosstalk(H, [l], 1e-4, 0.01; rng = Xoshiro(1)) .- H; d = one((feed = true, from = 3, to = 7, power = 1.0)); @test count(!iszero, d) == 1 && abs(d[7, 3]) ≈ 0.1                    # 1e-2 of the guide, whose light is ten times a reading
    d = one((feed = false, from = 3, to = 7, power = 0.25)); @test all(iszero, d[[1:6; 8:10], :]) && all(abs.(d[7, :]) .≈ 0.005)
    g = Xoshiro(6); M = [(feed = i <= 15, from = i <= 15 ? mod1(i, 6) : mod1(i, 10), to = i <= 15 ? mod1(i, 10) : mod1(3i + 1, 10), power = 1.0) for i in 1:105]
    bad(dB) = sum(1:8) do i; a = bk_place(QCODE, bk_crosstalk(QH[i+1], M, 10^(-dB / 10), 0.0224; rng = g)); m = round.(Int, a); b = bk_place(QCODE, bk_crosstalk(QH[i+1], M, 10^(-dB / 10), 0.0224; rng = g)) .- (a .- m); count(round.(Int, b) .!= m); end
    @test bad(47) > 10; @test bad(62) == 0; R = joinpath(@__DIR__, "..", "results", "billiard", "keys_pic_quad.toml"); isfile(R) && (J = TOML.parsefile(R); @test J["leak_dB"][1] > 60 && J["leak"][1][1] == 0)                      # a crossing of 47 dB spoils the key, that of the layout does not
end

@testset "quad: tables of the control chip" begin
    h = qhex("h0.hex", 16); r = qhex("ratio.hex", 16); u = qhex("u.hex", 12); K = QPAR["BK_K"]; z(v) = complex.(first.(v), last.(v)); H0 = vec(QH[1]); m = maximum(abs, [real(H0); imag(H0)]); @test maximum(abs, z(h) .* (m / 32767) .- conj.(H0)) < 2.5e-5m; @test std(z(r) .* H0) < 1e-3abs(mean(z(r) .* H0)); @test length(u) == 60K && QPAR["BK_RK"] == round(Int, 65536 / K)
    U = [reshape(first.(u), 60, K); reshape(last.(u), 60, K)]; G = U'U; d = mean(diag(G)); @test maximum(abs, G ./ d - I) < 2e-3; @test maximum(abs, U' * bk_vec(QH[1])) / sqrt(d) < 1e-3norm(H0); c = bk_roms(QCODE); @test length(c.u) == 120 * length(QCODE.s) && 2^12 < c.cq < 2^14; x = bk_place(QCODE, QH[2]); y = c.u' * bk_vec(bk_fit(QH[1], QH[2])) .* (c.cq / 2.0^c.cs / norm(QH[2]) / 256); @test maximum(abs, x .- y) < 0.03
end

quad_tool("iverilog") && @testset "quad: Verilog of the fit and of the readings" begin
    g = Xoshiro(4); K = QPAR["BK_K"]; T = 12; b33(v) = string(mod(v, Int64(1) << 33); base = 2, pad = 33); H = [(t == 11 ? qturn(Xoshiro(19), QHARD) : qturn(g, QH[mod1(t, 8)+1])) .* 2.0^(t == T ? 12 : 21 + t / 2) for t in 1:T]; @test maximum(abs, bk_place(QCODE, H[11]; n1 = 8) .- bk_place(QCODE, H[11])) > 0.25; X = [qcoord(h) for h in H]; rows = [b33(round(Int, real(z))) * b33(round(Int, imag(z))) for h in H for z in h]
    o = quad_run("""module t; reg clk = 0, rst_n = 0, s = 0, en = 1; always #1 clk = !clk; reg [65:0] m [0:$(60T-1)]; reg signed [7:0] w [0:127]; wire [5:0] ra; wire ld, b, dn, we; wire [15:0] mis; wire [6:0] l, wl; wire signed [7:0] n, wo; integer t, e;
bk_fit u (.clk(clk), .rst_n(rst_n), .clear(1'b0), .start(s), .enrol(en), .ra(ra), .rd(m[60*t+ra]), .loaded(ld), .busy(b), .done(dn), .misfit(mis), .l(l), .w_in(w[l]), .we(we), .wl(wl), .n_out(n), .w_out(wo)); always @(posedge clk) if (we) begin \$display("%0d %0d", n, wo); if (en) w[wl] <= wo; end
initial begin \$readmemb("m.txt", m); t = 0; #5 rst_n = 1; for (e = 0; e < 2; e = e + 1) begin en = !e; for (t = 0; t < $T; t = t + (e ? 8 : 1)) begin if (e && t == 0) t = 0; @(negedge clk) s = 1; @(negedge clk) s = 0; while (!dn) @(negedge clk); \$display("m %0d", mis); end end \$finish; end endmodule""", Dict("m.txt" => join(rows, "\n") * "\n"); src = ["bk_fit.v", "bk_math.v"])
    ms = [parse(Int, l[3:end]) for l in o if startswith(l, "m")]; v = [parse.(Int, split(l)) for l in o if !startswith(l, "m")]; x = [[a[1] + a[2] / 256 for a in v[K*(t-1)+1:K*t]] for t in 1:T]; @test maximum(maximum(abs, x[t] .- X[t]) for t in 1:T-1) < 0.07; @test all(-128 <= a[2] <= 127 for a in v); @test ms[1:T-1] == zeros(T - 1) && ms[T] == 65535                       # no light: refused
    w = last.(v[K*(T-1)+1:K*T]) ./ 256; for (i, t) in ((1, 1), (2, 9)); y = X[t] .- w; n = round.(Int, y); q = v[K*(T+i-1)+1:K*(T+i)]; @test count(first.(q) .!= n) <= 1 && abs(ms[T+i] / 65536 - mean(abs2, y .- n)) < 0.012; end                 # numbers and misfit with offsets of another matrix
    g = Xoshiro(14); A = round.(10 .* complex.(randn(g, 10, 6), randn(g, 10, 6))); @test maximum(y -> max(abs(real(y)), abs(imag(y))), A * transpose(bk_patterns().X)) < 115; gain = [0.97, 1.02, 1.0, 0.99, 1.05, 1.01]; P = bk_patterns(); str(M) = join([string(Int(v)) for z in M for v in (real(z), imag(z))], " ")
    o = quad_run("""module t; reg clk = 0, rst_n = 0, s = 0, cal = 1; always #1 clk = !clk; real a [0:119], gn [0:5], y [0:19], p, z; wire [83:0] heat; wire ae, b, dn, bad; reg av = 0; reg [159:0] adc = 0; wire [15:0] wo; reg [5:0] ra = 0; wire [65:0] rd; integer f, i, j, k, e, pw;
bk_burst u (.clk(clk), .rst_n(rst_n), .clear(1'b0), .start(s), .cal(cal), .nominal(1'b0), .frames(10'd300), .settle(8'd2), .heat(heat), .adc_en(ae), .adc_valid(av), .adc(adc), .busy(b), .done(dn), .bad(bad), .worst(wo), .ra(ra), .rd(rd));
always @(posedge clk) begin av <= ae; if (ae) begin for (i = 0; i < 20; i = i + 1) y[i] = 7 - i; for (j = 0; j < 6; j = j + 1) begin p = 6.283185307 * heat[14*j +: 14] / 12600.0 * gn[j]; for (i = 0; i < 10; i = i + 1) begin y[2*i] = y[2*i] + a[20*j+2*i] * \$cos(p) - a[20*j+2*i+1] * \$sin(p); y[2*i+1] = y[2*i+1] + a[20*j+2*i] * \$sin(p) + a[20*j+2*i+1] * \$cos(p); end end
 for (i = 0; i < 20; i = i + 1) begin z = \$floor(y[i] + (\$random % 1000) / 1000.0 + 0.5); adc[8*i +: 8] <= \$rtoi(z); end end end always @(posedge u.adc_en) if (!cal) begin pw = 0; for (j = 0; j < 6; j = j + 1) pw = pw + heat[14*j +: 14]; \$display("p %0d", pw); end
initial begin f = \$fopen("a.txt", "r"); for (i = 0; i < 120; i = i + 1) k = \$fscanf(f, "%f", a[i]); for (i = 0; i < 6; i = i + 1) k = \$fscanf(f, "%f", gn[i]); #5 rst_n = 1; for (e = 0; e < 2; e = e + 1) begin cal = !e; @(negedge clk) s = 1; @(negedge clk) s = 0; while (!dn) @(negedge clk); end \$display("c %0d %0d", bad, wo); for (i = 0; i < 60; i = i + 1) begin ra = i; #1 \$display("r %0d %0d", \$signed(rd[65:33]), \$signed(rd[32:0])); end \$finish; end endmodule""",
        Dict("a.txt" => str(A) * "\n" * join(gain, " ") * "\n"); src = ["bk_burst.v", "bk_math.v"]); val(c) = [parse.(Int, split(l)[2:end]) for l in o if startswith(l, c)]; B = reshape([complex(a, b) for (a, b) in val("r")], 10, 6) ./ (300 * 7168); @test maximum(abs, B .- A) < 0.35 && norm(B .- A) < 0.012norm(A); pw = first.(val("p")); @test maximum(pw) - minimum(pw) < 0.02maximum(pw) && length(pw) == 7      # all six columns, constant light gone, same heat in all settings but for the corrections of the heaters
    c = val("c")[1]; @test c[1] == 0 && abs(c[2] / 65536 - 0.05) < 0.006
end
