`timescale 1ns/1ps
// Behavioural host of the test benches: runs a program (one 72-bit word per step) over one optical port and the command
// port of the driver core. Its receiver and CRC are written independently of tile_rtl.jl (whole frame collected, then divided).
module link_host #(parameter PROG = "host.hex", parameter NP = 1, parameter TIMEOUT = 40000, parameter STOP = 1) (
  input wire clk, output reg tx, input wire rx, output reg sen, output reg sdi, input wire sdo, input wire busy,
  output reg [13:0] dead, output reg done);
  reg [71:0] prog [0:NP-1]; integer pc, i, tries, nrx, crcbad, nretry, nto; reg ok;
  reg [45:0] rq [0:15]; reg [9:0] ans;
  initial begin tx = 0; sen = 0; sdi = 0; dead = 0; done = 0; nrx = 0; crcbad = 0; nretry = 0; nto = 0; end
  function [7:0] crcf(input [37:0] p);                    // long division of (p with its first 8 bits inverted) * x^8 by x^8 + x^2 + x + 1
    reg [45:0] r; integer k; begin r = {p ^ {8'hff, 30'd0}, 8'd0}; for (k = 45; k >= 8; k = k - 1) if (r[k]) r = r ^ (46'h107 << (k - 8)); crcf = r[7:0]; end
  endfunction
  task frame(input [1:0] k, input [3:0] t, input [31:0] d, input [45:0] flip);
    reg [48:0] f; integer b; begin
      f = {1'b1, {k, t, d, crcf({k, t, d})} ^ flip, 2'b00};
      for (b = 48; b >= 0; b = b - 1) begin tx <= f[b]; repeat (4) @(posedge clk); end end
  endtask
  task command(input [8:0] c);                            // 10 bits, the first is ignored; the answer to the previous command comes out meanwhile
    integer b; begin
      for (b = 9; b >= 0; b = b - 1) begin sen <= 1; sdi <= (b == 9) ? 1'b0 : c[b]; @(negedge clk); ans[b] = sdo; @(posedge clk); end
      sen <= 0; sdi <= 0; repeat (3) @(posedge clk); while (busy) @(posedge clk); repeat (3) @(posedge clk); end
  endtask
  // receiver: line looked at once per clock (a quarter of a bit), sampled two clocks after the first clock that sees light, then every fourth clock
  reg [45:0] sh; integer rs;
  initial begin : receiver
    forever begin
      @(posedge clk);
      if (rx === 1'b1) begin
        repeat (2) @(posedge clk);
        for (rs = 45; rs >= 0; rs = rs - 1) begin repeat (4) @(posedge clk); sh[rs] = rx; end
        if (sh[7:0] === crcf(sh[45:8])) begin if (nrx < 16) rq[nrx] = sh; nrx = nrx + 1; end else crcbad = crcbad + 1;
        while (rx !== 1'b0) @(posedge clk);
      end
    end
  end
  task collect(input integer n);                          // wait for n frames or the time-out
    integer c; begin c = 0; while (nrx < n && c < TIMEOUT) begin @(posedge clk); c = c + 1; end ok = (nrx >= n); end
  endtask
  initial begin
    $readmemh(PROG, prog); @(posedge clk); repeat (20) @(posedge clk);
    for (pc = 0; pc < NP; pc = pc + 1) case (prog[pc][71:68])
      4'd1: frame(prog[pc][37:36], prog[pc][35:32], prog[pc][31:0], 46'd0);
      4'd2: begin command(prog[pc][8:0]); command(9'b11_111_111_0); $display("ANSWER %0d %b", pc, ans); end      // then an empty repair: reads the answer
      4'd4: repeat (prog[pc][31:0]) @(posedge clk);
      4'd5: frame(prog[pc][37:36], prog[pc][35:32], prog[pc][31:0], 46'd1 << prog[pc][45:40]);                    // one bit of the frame wrong
      4'd6: dead = prog[pc][13:0];                                                                                 // the light of these hubs is gone
      4'd7: begin                                                                                                  // transaction: ask, want n answers, repeat
          ok = 0; for (tries = 0; tries < prog[pc][43:40] && !ok; tries = tries + 1) begin
            nrx = 0; frame(prog[pc][37:36], prog[pc][35:32], prog[pc][31:0], 46'd0); collect(prog[pc][47:44]); if (!ok) nto = nto + 1; end
          nretry = nretry + tries - 1;
          if (!ok) $display("LOST %0d after %0d tries", pc, tries);
          else for (i = 0; i < prog[pc][47:44]; i = i + 1) $display("R %0d %0d %0d %h", pc, rq[i][45:44], rq[i][43:40], rq[i][39:8]);
        end
      default: ;
    endcase
    repeat (400) @(posedge clk);
    $display("STAT retries=%0d timeouts=%0d crcbad=%0d time_ns=%0t", nretry, nto, crcbad, $time / 1000); done = 1;
    if (STOP) begin $display("HOST_DONE"); $finish; end
  end
endmodule
// light path with unequal delays of the two edges (modulator driver and receiver), transport delay
module light_path #(parameter RISE = 20, parameter FALL = 60) (input wire a, output reg y);
  initial y = 0; always @(a) y <= #(a ? RISE : FALL) a;
endmodule
