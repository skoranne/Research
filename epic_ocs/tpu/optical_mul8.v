`timescale 1ns/1ps
// Behavioural model of the photonic mantissa multiplier: 8 x 8 bits as four 4 x 4 bit products, each one interference of two light amplitudes
// (balanced detection, b and -b in the two halves of the clock). TAB[16 a + b] is the detected product in units of one, from the FDTD S-matrix
// (tpu_optics.jl), NOISE the rms error of one reading in the same units. Clock 1: DAC, 2: light, 3: ADC, 4: shift and add. Exact while every reading rounds correctly.
module optical_mul8 (input wire clk, input wire rst_n, input wire [7:0] a, input wire [7:0] b, output reg [15:0] mp);
  real tab [0:255]; real noise; reg [31:0] seed; initial begin $readmemh("optical_seed.hex", s0); seed = s0[0]; end reg [31:0] s0 [0:0];
  integer fd, i, rc; initial begin fd = $fopen("optical_table.txt", "r"); rc = $fscanf(fd, "%f", noise); for (i = 0; i < 256; i = i + 1) rc = $fscanf(fd, "%f", tab[i]); $fclose(fd); end
  reg [7:0] a1, b1; real r [0:3]; reg [7:0] code [0:3]; integer k, v;
  function real nib(input [3:0] x, input [3:0] y); nib = tab[{x, y}]; endfunction
  always @(posedge clk) begin
    a1 <= a; b1 <= b;
    r[0] <= nib(a1[3:0], b1[3:0]) + noise * $dist_normal(seed, 0, 1000) / 1000.0; r[1] <= nib(a1[7:4], b1[3:0]) + noise * $dist_normal(seed, 0, 1000) / 1000.0;
    r[2] <= nib(a1[3:0], b1[7:4]) + noise * $dist_normal(seed, 0, 1000) / 1000.0; r[3] <= nib(a1[7:4], b1[7:4]) + noise * $dist_normal(seed, 0, 1000) / 1000.0;
    for (k = 0; k < 4; k = k + 1) begin v = $rtoi(r[k] + 1000.5) - 1000; code[k] <= v < 0 ? 0 : v > 225 ? 225 : v; end
    mp <= code[0] + ((code[1] + code[2]) << 4) + (code[3] << 8);
  end
endmodule
