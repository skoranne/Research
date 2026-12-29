// SHA-256 of a byte stream, one round per clock. init, then bytes while ready is high, then fin once; done goes high with the digest and stays until the next init. Padding is added here.
module bk_sha256 (input clk, input rst_n, input clear, input init, input valid, input [7:0] data, input fin, output ready, output reg done, output [255:0] digest);
    reg [31:0] h [0:7], w [0:15]; reg [31:0] a, b, c, d, e, f, g, hh; reg [5:0] n; reg [6:0] t; reg [15:0] len; reg [1:0] st; reg pad, one, lst; integer i;       // st: 0 fill, 1 rounds, 2 add
    assign digest = {h[0], h[1], h[2], h[3], h[4], h[5], h[6], h[7]}; assign ready = st == 0 && !pad && !done;
    function [31:0] rr(input [31:0] x, input [4:0] s); rr = (x >> s) | (x << (6'd32 - s)); endfunction
    function [31:0] k(input [5:0] i); case (i)
        0: k = 32'h428a2f98; 1: k = 32'h71374491; 2: k = 32'hb5c0fbcf; 3: k = 32'he9b5dba5; 4: k = 32'h3956c25b; 5: k = 32'h59f111f1; 6: k = 32'h923f82a4; 7: k = 32'hab1c5ed5;
        8: k = 32'hd807aa98; 9: k = 32'h12835b01; 10: k = 32'h243185be; 11: k = 32'h550c7dc3; 12: k = 32'h72be5d74; 13: k = 32'h80deb1fe; 14: k = 32'h9bdc06a7; 15: k = 32'hc19bf174;
        16: k = 32'he49b69c1; 17: k = 32'hefbe4786; 18: k = 32'h0fc19dc6; 19: k = 32'h240ca1cc; 20: k = 32'h2de92c6f; 21: k = 32'h4a7484aa; 22: k = 32'h5cb0a9dc; 23: k = 32'h76f988da;
        24: k = 32'h983e5152; 25: k = 32'ha831c66d; 26: k = 32'hb00327c8; 27: k = 32'hbf597fc7; 28: k = 32'hc6e00bf3; 29: k = 32'hd5a79147; 30: k = 32'h06ca6351; 31: k = 32'h14292967;
        32: k = 32'h27b70a85; 33: k = 32'h2e1b2138; 34: k = 32'h4d2c6dfc; 35: k = 32'h53380d13; 36: k = 32'h650a7354; 37: k = 32'h766a0abb; 38: k = 32'h81c2c92e; 39: k = 32'h92722c85;
        40: k = 32'ha2bfe8a1; 41: k = 32'ha81a664b; 42: k = 32'hc24b8b70; 43: k = 32'hc76c51a3; 44: k = 32'hd192e819; 45: k = 32'hd6990624; 46: k = 32'hf40e3585; 47: k = 32'h106aa070;
        48: k = 32'h19a4c116; 49: k = 32'h1e376c08; 50: k = 32'h2748774c; 51: k = 32'h34b0bcb5; 52: k = 32'h391c0cb3; 53: k = 32'h4ed8aa4a; 54: k = 32'h5b9cca4f; 55: k = 32'h682e6ff3;
        56: k = 32'h748f82ee; 57: k = 32'h78a5636f; 58: k = 32'h84c87814; 59: k = 32'h8cc70208; 60: k = 32'h90befffa; 61: k = 32'ha4506ceb; 62: k = 32'hbef9a3f7; 63: k = 32'hc67178f2; endcase endfunction
    wire [31:0] s0 = rr(w[1], 7) ^ rr(w[1], 18) ^ (w[1] >> 3), s1 = rr(w[14], 17) ^ rr(w[14], 19) ^ (w[14] >> 10), wn = w[0] + s0 + w[9] + s1;
    wire [31:0] t1 = hh + (rr(e, 6) ^ rr(e, 11) ^ rr(e, 25)) + ((e & f) ^ (~e & g)) + k(t[5:0]) + w[0], t2 = (rr(a, 2) ^ rr(a, 13) ^ rr(a, 22)) + ((a & b) ^ (a & c) ^ (b & c));
    wire [7:0] p = !one ? 8'h80 : lst && n == 62 ? len[12:5] : lst && n == 63 ? {len[4:0], 3'b0} : lst && n == 61 ? {5'b0, len[15:13]} : 8'h00;                    // 80, zeros, length in bits
    wire put = st == 0 && ((valid && ready) || pad); wire [7:0] x = pad ? p : data;
    always @(posedge clk or negedge rst_n) if (!rst_n) begin st <= 0; n <= 0; t <= 0; len <= 0; pad <= 0; one <= 0; lst <= 0; done <= 0; {a, b, c, d, e, f, g, hh} <= 0; for (i = 0; i < 8; i = i + 1) h[i] <= 0; for (i = 0; i < 16; i = i + 1) w[i] <= 0; end
    else if (init || clear) begin
        st <= 0; n <= 0; len <= 0; pad <= 0; one <= 0; lst <= 0; done <= 0; for (i = 0; i < 16; i = i + 1) w[i] <= 0; {a, b, c, d, e, f, g, hh} <= 0;
        h[0] <= 32'h6a09e667; h[1] <= 32'hbb67ae85; h[2] <= 32'h3c6ef372; h[3] <= 32'ha54ff53a; h[4] <= 32'h510e527f; h[5] <= 32'h9b05688c; h[6] <= 32'h1f83d9ab; h[7] <= 32'h5be0cd19;
    end else begin
        if (fin) begin pad <= 1; one <= 0; lst <= n < 56; end                                  // the length fits into this block if fewer than 56 bytes are in it
        if (put) begin
            w[n[5:2]] <= {w[n[5:2]][23:0], x}; n <= n + 1'b1; if (!pad) len <= len + 1'b1; else one <= 1;
            if (n == 63) begin st <= 1; t <= 0; {a, b, c, d, e, f, g, hh} <= digest; end
        end
        if (st == 1) begin
            {a, b, c, d, e, f, g, hh} <= {t1 + t2, a, b, c, d + t1, e, f, g}; for (i = 0; i < 15; i = i + 1) w[i] <= w[i+1]; w[15] <= wn; t <= t + 1'b1; if (t == 63) st <= 2;
        end
        if (st == 2) begin
            h[0] <= h[0] + a; h[1] <= h[1] + b; h[2] <= h[2] + c; h[3] <= h[3] + d; h[4] <= h[4] + e; h[5] <= h[5] + f; h[6] <= h[6] + g; h[7] <= h[7] + hh; st <= 0;
            if (pad) begin if (lst) begin pad <= 0; done <= 1; end lst <= 1; end
        end
    end
endmodule
