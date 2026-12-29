// Behaviour of the photonic chip, its heaters and converters, in real numbers, for simulation only. Fields: finite-difference runs of single cavities (results/billiard/copies/lock_*.toml), written to
// chip_*.txt by julia/MetaFD/scripts/98_billiard_pic.jl roms. Everything marked A is an assumption, not a simulation or a measurement. NOT modelled: heat from one phase heater to the next guide, speckle, wavelength noise.
`timescale 1ns/1ps
module photonics (
    input clk, input [3:0] oven_on, input laser_on, input tap_on, input gain, input [1:0] cavity, input [15:0] laser_code, input [11:0] oven_temp, input [11:0] ring_temp, input signed [12:0] ring_off, input [83:0] heat, input adc_en,
    output reg pd_valid, output reg [11:0] pd_drop, output reg [11:0] pd_thru, output reg [11:0] t_oven, output reg [11:0] t_ring, output reg adc_valid, output reg [159:0] adc);
    real F [0:8], H [0:4*9*120-1], un [0:479], par [0:15], fld [0:119]; real Ta, x1 [0:3], x2 [0:3], ph [0:23], tg [0:23], pin [0:23], pink [0:23], pout [0:39], poutk [0:39], dr [0:23], hg [0:23], rg [0:9], od [0:19], y [0:19], off, energy, tl, th;
    integer c, i, j, k, a, b, fd, seed, ns, n, en; real pi, d, w, s, z, fl, zr, zi, hr, hi, cr, ci, ar, ai, sg, T, wt [0:8]; reg on;
    // par: 0 ring k2, 1 ring a, 2 ring FSR (GHz), 3 lock point beside the line (GHz), 4 ring GHz/K, 5 cavity GHz/K, 6 oven mW/K, 7 relative index change per K, 8 temperature of cavity and ring (C)
    function real unif(input real lo, input real hi); unif = lo + (hi - lo) * ($dist_uniform(seed, 0, 1000000) / 1.0e6); endfunction
    function real gauss(input real s); gauss = s * $dist_normal(ns, 0, 100000) / 1.0e5; endfunction
    task load(input integer chip); begin                                                                                         // 0: chip A, 1: chip B
        fd = $fopen(chip == 0 ? "chip_A.txt" : "chip_B.txt", "r"); for (i = 0; i < 9; i = i + 1) k = $fscanf(fd, "%f", par[i]); for (i = 0; i < 9; i = i + 1) k = $fscanf(fd, "%f", F[i]);
        for (i = 0; i < 4320; i = i + 1) k = $fscanf(fd, "%f", H[i]); for (i = 0; i < 480; i = i + 1) k = $fscanf(fd, "%f", un[i]); $fclose(fd); seed = 100 + chip;
        for (i = 0; i < 24; i = i + 1) begin pin[i] = unif(0, 2 * pi); pink[i] = unif(-0.3, 0.3); hg[i] = unif(-0.04, 0.04); dr[i] = unif(0.0, 0.4); end                                   // A: phase and phase per K of the guides, heaters 4 %, phase still to come from the silicon
        for (i = 0; i < 40; i = i + 1) begin pout[i] = unif(0, 2 * pi); poutk[i] = unif(-0.3, 0.3); end for (i = 0; i < 10; i = i + 1) rg[i] = 1 + unif(-0.03, 0.03); for (i = 0; i < 20; i = i + 1) od[i] = unif(-3, 3); end endtask   // A: receivers 3 %, offsets
    task cool; begin for (i = 0; i < 4; i = i + 1) begin x1[i] = 1; x2[i] = 1; end for (i = 0; i < 24; i = i + 1) begin ph[i] = 0; tg[i] = 0; end off = 0; end endtask
    initial begin pi = 3.14159265358979; Ta = 25; ns = 7; pd_valid = 0; adc_valid = 0; adc = 0; pd_drop = 0; pd_thru = 0; t_oven = 0; t_ring = 0; n = 0; on = 0; energy = 0; tl = 0; th = 0; cool; load(0); end
    task phases; begin w = $exp(-($realtime - th) / 6000.0); th = $realtime; for (j = 0; j < 24; j = j + 1) ph[j] = tg[j] + (ph[j] - tg[j]) * w; end endtask                                  // heaters: 6 us
    always @(heat or cavity) begin phases; for (j = 0; j < 24; j = j + 1) tg[j] = j / 6 == cavity ? 2 * pi * (heat[14*(j%6) +: 14] / 12600.0) * (1 + hg[j] + 1e-4 * (Ta - 25)) : 0.0; end      // A: gain of the heaters moves by 0.01 % per K
    // every 64 clocks: heat, ring, photodiodes
    always @(posedge clk) begin n = n + 1; pd_valid <= 0; if (n % 64 == 0) begin
        for (i = 0; i < 4; i = i + 1) if (oven_on[i]) begin x1[i] = x1[i] * 0.8799; x2[i] = x2[i] * 0.99645; energy = energy + par[6] * (par[8] - Ta) * 1.28e-6; end                          // 10 us and 0.36 ms; energy in mJ
            else begin x1[i] = 1 - (1 - x1[i]) * 0.8799; x2[i] = 1 - (1 - x2[i]) * 0.99645; end
        off = off + (0.1 * ring_off - off) * 0.192; fl = (laser_code - 32768.0) * 600 / 65536 + 25 + 0.2 * (Ta - 25);                                                                          // A: free laser 0.2 GHz/K
        d = fl - off - par[4] * ((ring_temp / 16.0 - 40) - par[8]) - 0.1 * (Ta - 25); s = $sin(pi * d / par[2]); z = (1 - par[0]) * par[1]; z = (1 - z) * (1 - z) + 4 * z * s * s;              // A: ring against cavity 0.1 GHz/K
        zr = 3600 * par[0] * par[0] * par[1] / z; zi = 3600 * (1 - par[0]) * ((1 - par[1]) * (1 - par[1]) + 4 * par[1] * s * s) / z; if (!laser_on) begin zr = 0; zi = 0; end
        zr = zr + gauss(2.0) + 3; zi = zi + gauss(2.0) + 3; pd_drop <= zr > 4095 ? 4095 : zr < 0 ? 0 : zr; pd_thru <= zi > 4095 ? 4095 : zi < 0 ? 0 : zi; pd_valid <= 1; t_ring <= ring_temp;
        t_oven <= 16 * (40 + Ta); for (i = 0; i < 4; i = i + 1) if (oven_on[i]) t_oven <= 16 * (40 + Ta + (oven_temp / 16.0 - 40 - Ta) * (1 - 0.988 * x1[i] - 0.012 * x2[i])); end end
    // field of one cavity at its present detuning: polynomial through nine frequencies
    task field(input integer c); begin
        T = Ta + (oven_temp / 16.0 - 40 - Ta) * (1 - 0.988 * x1[c] - 0.012 * x2[c]); d = fl - par[3] - par[5] * (T - par[8]); if (d > 60) d = 60; if (d < -60) d = -60;
        for (a = 0; a < 9; a = a + 1) begin wt[a] = 1; for (b = 0; b < 9; b = b + 1) if (b != a) wt[a] = wt[a] * (d - F[b]) / (F[a] - F[b]); end
        for (i = 0; i < 120; i = i + 1) begin fld[i] = par[7] * (25 - Ta) * un[120*c+i]; for (a = 0; a < 9; a = a + 1) fld[i] = fld[i] + wt[a] * H[(9*c+a)*120+i]; end end endtask
    task light; begin phases; for (i = 0; i < 20; i = i + 1) y[i] = 0; for (c = 0; c < 4; c = c + 1) begin field(c);
        for (j = 0; j < 6; j = j + 1) begin z = ph[6*c+j] + pin[6*c+j] + pink[6*c+j] * (Ta - 25) + dr[6*c+j] * x2[c]; cr = $cos(z); ci = $sin(z);
            for (i = 0; i < 10; i = i + 1) begin hr = fld[10*j+i]; hi = fld[60+10*j+i]; z = pout[10*c+i] + poutk[10*c+i] * (Ta - 25); ar = $cos(z); ai = $sin(z); zr = hr * cr - hi * ci; zi = hr * ci + hi * cr; y[2*i] = y[2*i] + zr * ar - zi * ai; y[2*i+1] = y[2*i+1] + zr * ai + zi * ar; end end end end endtask
    // converters: 1 frame per clock while adc_en; noise 0.5 steps when a key is read, 32 steps (light without signal) for random numbers
    always @(posedge clk) begin on <= adc_en; adc_valid <= on && adc_en; if (adc_en && !on && !gain) light; if (on && adc_en) for (en = 0; en < 20; en = en + 1) begin
        z = gain ? od[en] * 3 + gauss(laser_on ? 32.0 : 0.3) : 71 * rg[en/2] * (tap_on && laser_on ? y[en] : 0.0) + od[en] + gauss(0.5); z = $floor(z + 0.5); adc[8*en +: 8] <= z > 127 ? 127 : z < -128 ? -128 : $rtoi(z); end end
endmodule
