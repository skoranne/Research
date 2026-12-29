// The whole device (control chip and photonic chip) behind two named pipes. Lines in cmd.pipe, one answer line in rsp.pipe for each:
//   S n b0 b1 ...  one SPI frame of n bytes (hex), answer: the n bytes that came back     W us  wait     A t  ambient temperature in C     C k  put in chip k (0: A, 1: B), power off and on     P  power off and on
//   T v  tamper pin     V  answer: time in us, energy of the ovens in mJ, clocks of the last BUSY     Q  end
//   K  answer, for tests only: the key inside the chip (hex) and the grid numbers of the first cavity
`timescale 1ns/1ps
`include "bk_params.vh"
module chip_sim; reg clk = 0, rst_n = 0, sclk = 0, cs_n = 1, mosi = 0, tamper_n = 1; always #10 clk = !clk;
    wire miso, oe, irq_n, ready, laser, tap, gain, pv, ae, av; wire [3:0] ov; wire [1:0] cav; wire [15:0] code; wire [11:0] ot, rt, dr, th, to, tr; wire signed [12:0] off; wire [83:0] heat; wire [159:0] adc;
    bk_top chip (.clk(clk), .rst_n(rst_n), .sclk(sclk), .cs_n(cs_n), .mosi(mosi), .miso(miso), .miso_oe(oe), .irq_n(irq_n), .ready(ready), .tamper_n(tamper_n), .pd_valid(pv), .pd_drop(dr), .pd_thru(th), .t_oven(to), .t_ring(tr),
        .oven_on(ov), .laser_on(laser), .tap_on(tap), .gain(gain), .cavity(cav), .laser_code(code), .oven_temp(ot), .ring_temp(rt), .ring_off(off), .heat(heat), .adc_en(ae), .adc_valid(av), .adc(adc));
    photonics pic (.clk(clk), .oven_on(ov), .laser_on(laser), .tap_on(tap), .gain(gain), .cavity(cav), .laser_code(code), .oven_temp(ot), .ring_temp(rt), .ring_off(off), .heat(heat), .adc_en(ae), .pd_valid(pv), .pd_drop(dr), .pd_thru(th), .t_oven(to), .t_ring(tr), .adc_valid(av), .adc(adc));
    integer fi, fo, n, k, b, r, busy = 0, last = 0; real x; reg [7:0] c, tx, rx; always @(posedge clk) if (!ready) begin busy = busy + 1; last = busy; end else busy = 0;
    task power; begin rst_n = 0; pic.cool; #1000 rst_n = 1; #1000; end endtask
    initial begin fi = $fopen("cmd.pipe", "r"); fo = $fopen("rsp.pipe", "w"); power; c = 0; while (c != "Q") begin r = $fscanf(fi, " %c", c); if (r != 1) c = "Q"; case (c)
        "S": begin r = $fscanf(fi, "%d", n); cs_n = 0; #100; for (k = 0; k < n; k = k + 1) begin r = $fscanf(fi, "%h", tx); for (b = 7; b >= 0; b = b - 1) begin mosi = tx[b]; #100 rx[b] = miso; sclk = 1; #100 sclk = 0; end $fwrite(fo, "%02x ", rx); end #100 cs_n = 1; #200; end
        "W": begin r = $fscanf(fi, "%d", n); #(1000.0 * n); end "A": begin r = $fscanf(fi, "%f", x); pic.Ta = x; pic.cool; end "C": begin r = $fscanf(fi, "%d", n); pic.load(n); power; end "P": power; "T": begin r = $fscanf(fi, "%d", n); tamper_n = n; #200; end
        "K": begin $fwrite(fo, "%064x", chip.crypt.key); for (k = 0; k < `BK_K; k = k + 1) $fwrite(fo, " %0d", $signed(chip.crypt.nmem[{2'd0, chip.crypt.sel[0], k[6:0]}])); end
        "V": $fwrite(fo, "%0.1f %0.4f %0d", $realtime / 1000, pic.energy, last); default: ; endcase $fwrite(fo, "\n"); $fflush(fo); end $finish; end
endmodule
