`timescale 1ns/1ps
module tb; parameter N = 20000; reg clk = 0, rst = 1, valid = 0; reg signed [7:0] i, q; reg [15:0] v [0:N-1]; reg [17:0] r2; reg [9:0] cr, cp; wire [3:0] sym; wire sv, alarm; integer k, f;
    billiard_channel dut(clk, rst, valid, i, q, r2, cr, cp, sym, sv, alarm); always #1 clk = ~clk;
    initial begin
        $readmemh("in.hex", v); void_arg; f = $fopen("out.txt", "w"); repeat (3) @(negedge clk); rst = 0;
        for (k = 0; k < N; k = k + 1) begin {i, q} = v[k]; valid = 1; @(negedge clk); $fwrite(f, "%0d %0d\n", sym, alarm); end
        valid = 0; @(negedge clk); $fwrite(f, "end %0d\n", alarm); $fclose(f); $finish; end
    task void_arg; begin if (!$value$plusargs("r2=%d", r2)) r2 = 0; if (!$value$plusargs("cr=%d", cr)) cr = 0; if (!$value$plusargs("cp=%d", cp)) cp = 0; end endtask
endmodule
