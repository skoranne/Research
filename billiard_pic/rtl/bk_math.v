// Small arithmetic units of the key engine: serial divider and square root, CORDIC (angles as fractions of a turn, 2^18 = one turn).
module bk_div #(parameter N = 48, parameter D = 44) (input clk, input rst_n, input start, input [N-1:0] num, input [D-1:0] den, output reg [N-1:0] q, output reg done);
    reg [D:0] r; reg [N-1:0] a; reg [6:0] n; reg run; wire [D+1:0] s = {r, a[N-1]}, d = s - {2'b0, den};
    always @(posedge clk or negedge rst_n) if (!rst_n) begin r <= 0; a <= 0; n <= 0; run <= 0; q <= 0; done <= 0; end
    else begin done <= 0; if (start) begin r <= 0; a <= num; n <= N; run <= 1; q <= 0; end
        else if (run) begin a <= a << 1; r <= d[D+1] ? s[D:0] : d[D:0]; q <= {q[N-2:0], !d[D+1]}; n <= n - 1'b1; if (n == 1) begin run <= 0; done <= 1; end end end
endmodule
module bk_sqrt #(parameter H = 20) (input clk, input rst_n, input start, input [2*H-1:0] x, output reg [H-1:0] q, output reg done);
    reg [H+1:0] r; reg [2*H-1:0] a; reg [5:0] n; reg run; wire [H+3:0] s = {r, a[2*H-1:2*H-2]}, d = s - {2'b0, q, 2'b01};
    always @(posedge clk or negedge rst_n) if (!rst_n) begin r <= 0; a <= 0; n <= 0; run <= 0; q <= 0; done <= 0; end
    else begin done <= 0; if (start) begin r <= 0; a <= x; n <= H; run <= 1; q <= 0; end
        else if (run) begin a <= a << 2; r <= d[H+3] ? s[H+1:0] : d[H+1:0]; q <= {q[H-2:0], !d[H+3]}; n <= n - 1'b1; if (n == 1) begin run <= 0; done <= 1; end end end
endmodule
// mode 0: ang = angle of (x, y). mode 1: (cx, cy) = 2^14 (cos, sin) of the angle z. Two steps per clock.
module bk_cordic (input clk, input rst_n, input start, input mode, input signed [19:0] x, input signed [19:0] y, input [17:0] z, output reg [17:0] ang, output reg signed [15:0] cx, output reg signed [15:0] cy, output reg done);
    reg signed [21:0] a, b; reg signed [18:0] t; reg [4:0] n; reg run, md, flip;
    function signed [18:0] at(input [4:0] i); case (i)
        0: at = 32768; 1: at = 19344; 2: at = 10221; 3: at = 5188; 4: at = 2604; 5: at = 1303; 6: at = 652; 7: at = 326; 8: at = 163; 9: at = 81; 10: at = 41; 11: at = 20; 12: at = 10; 13: at = 5; 14: at = 3; default: at = 1; endcase endfunction
    reg signed [21:0] p, q; reg signed [18:0] u; reg up; integer k; reg [4:0] m; reg signed [21:0] pn;
    always @* begin p = a; q = b; u = t; for (k = 0; k < 2; k = k + 1) begin m = n + k; up = md ? u >= 0 : q < 0; pn = up ? p - (q >>> m) : p + (q >>> m); q = up ? q + (p >>> m) : q - (p >>> m); p = pn; u = up ? u - at(m) : u + at(m); end end
    wire signed [17:0] zs = z; wire back = zs[17] != zs[16];                                       // more than a quarter of a turn: start from the other side
    always @(posedge clk or negedge rst_n) if (!rst_n) begin a <= 0; b <= 0; t <= 0; n <= 0; run <= 0; md <= 0; flip <= 0; ang <= 0; cx <= 0; cy <= 0; done <= 0; end
    else begin done <= 0;
        if (start) begin run <= 1; n <= 0; md <= mode;
            if (mode) begin flip <= back; t <= back ? {zs[17], zs} + (zs[17] ? 19'sd131072 : -19'sd131072) : {zs[17], zs}; a <= 22'sd9949; b <= 0; end
            else begin flip <= x < 0; a <= x < 0 ? -x : x; b <= x < 0 ? -y : y; t <= 0; end end
        else if (run) begin a <= p; b <= q; t <= u; n <= n + 5'd2; if (n == 14) begin run <= 0; done <= 1; if (md) begin cx <= flip ? -p[15:0] : p[15:0]; cy <= flip ? -q[15:0] : q[15:0]; end else ang <= u[17:0] + (flip ? 18'd131072 : 18'd0); end end end
endmodule
