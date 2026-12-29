// Reads one cavity: sets its six phase shifters, waits, sums frames of the ten receivers. Two uses.
//   cal = 0: seven settings; column k of the matrix is the sum over the settings of (reading x weight). Setting p > 0 gives shifter j the phase 2 pi p j / 7, setting 0 gives all of them half a turn.
//   cal = 1: each shifter alone at zero, half a turn and a full turn; the full turn must repeat the first reading, and what is left of it corrects the shifter's `unit`.
// Floating-point model: bk_patterns, bk_cal, bk_burst in julia/MetaFD/src/billiard_quad.jl.
module bk_burst (
    input clk, input rst_n, input clear, input start, input cal, input nominal, input [9:0] frames, input [7:0] settle,          // nominal: forget the corrections (new cavity); settle in units of 64 clocks
    output reg [83:0] heat, output adc_en, input adc_valid, input [159:0] adc,                                                    // six codes of 14 bits, proportional to the heater power; adc: {Q9, I9, ... Q0, I0}
    output busy, output reg done, output reg bad, output reg [15:0] worst,                                                        // worst: largest correction, units of 2^-16
    input [5:0] ra, output [65:0] rd);
    localparam IDLE = 0, SET = 1, WAIT = 2, SUM = 3, MAC = 4, DIV = 5, FIX = 6; localparam [15:0] UNIT = 16'd57600;               // half a seventh of a turn: 900 codes, 6 fraction bits
    reg [2:0] st; reg md; reg [2:0] p, col; reg [1:0] look; reg [3:0] row; reg [9:0] n; reg [13:0] t; reg [15:0] unit [0:5]; integer i;
    reg signed [17:0] yi [0:9], yq [0:9], ai [0:9], aq [0:9], bi [0:9], bq [0:9]; reg [65:0] mem [0:59];                        // sums; first two looks of a calibration; matrix (memory)
    assign busy = st != IDLE; assign adc_en = st == SUM && n < frames; assign rd = mem[ra];
    // half sevenths of a turn for shifter j (0 to 5)
    function [3:0] half(input c, input [2:0] p, input [2:0] col, input [1:0] look, input [2:0] j); reg [5:0] m; begin m = p * (j + 3'd1); m = m % 7; half = c ? (j == col ? look * 4'd7 : 4'd0) : p == 0 ? 4'd7 : {m[2:0], 1'b0}; end endfunction
    // weights: exp(-2 pi i p j / 7) + 0.4, or -1.4 for setting 0; 1.0 = 1024
    function signed [23:0] weight(input [2:0] p, input [2:0] j); reg [5:0] m; begin m = p * (j + 3'd1); m = m % 7; case (p == 0 ? 3'd0 : m[2:0])
        1: weight = {12'sd1048, -12'sd801}; 2: weight = {12'sd182, -12'sd998}; 3: weight = {-12'sd513, -12'sd444}; 4: weight = {-12'sd513, 12'sd444}; 5: weight = {12'sd182, 12'sd998}; 6: weight = {12'sd1048, 12'sd801}; default: weight = {-12'sd1434, 12'sd0}; endcase end endfunction
    wire signed [23:0] w = weight(p, col); wire signed [11:0] wr = w[23:12], wi = w[11:0]; wire [5:0] a = col * 6'd10 + row;
    wire signed [32:0] pr = yi[row] * wr - yq[row] * wi, pi = yi[row] * wi + yq[row] * wr;
    wire [65:0] mo = mem[a]; wire signed [32:0] mr = p == 0 ? 33'sd0 : mo[65:33], mi = p == 0 ? 33'sd0 : mo[32:0], nr = mr + pr, ni = mi + pi; always @(posedge clk) if (st == MAC && !md) mem[a] <= {nr, ni};
    // calibration: num = Im sum conj(A) D, den = sum |A|^2, A = first - second, D = third - first; error = num / (pi den)
    wire signed [18:0] Ar = ai[row] - bi[row], Ai = aq[row] - bq[row], Dr = yi[row] - ai[row], Di = yq[row] - aq[row]; reg signed [42:0] num, den; reg go; wire dd; wire [62:0] qt;
    wire [42:0] mag = num < 0 ? -num : num; bk_div #(.N(63), .D(43)) dv (.clk(clk), .rst_n(rst_n), .start(go), .num({mag, 20'b0}), .den(den), .q(qt), .done(dd));
    wire over = |qt[62:19]; wire [34:0] ex = qt[18:0] * 16'd20861; wire [18:0] eps = ex[34:16]; wire [34:0] du = unit[col] * eps; wire [16:0] un = num < 0 ? unit[col] + du[34:20] : unit[col] - du[34:20];   // eps in 2^-20
    reg [3:0] hs; reg [19:0] cd;
    always @(posedge clk or negedge rst_n) if (!rst_n) begin st <= IDLE; md <= 0; p <= 0; col <= 0; look <= 0; row <= 0; n <= 0; t <= 0; heat <= 0; done <= 0; bad <= 0; worst <= 0; num <= 0; den <= 0; go <= 0; for (i = 0; i < 6; i = i + 1) unit[i] <= UNIT; end
    else if (clear) begin st <= IDLE; heat <= 0; done <= 0; go <= 0; end
    else begin
        done <= 0; go <= 0; if (nominal) begin bad <= 0; worst <= 0; for (i = 0; i < 6; i = i + 1) unit[i] <= UNIT; end
        case (st)
            IDLE: if (start) begin md <= cal; p <= 0; col <= 0; look <= 0; st <= SET; end
            SET: begin for (i = 0; i < 6; i = i + 1) begin hs = half(md, p, col, look, i); cd = hs * unit[i] + 20'd32; heat[14*i +: 14] <= cd[19:6]; end t <= 0; st <= WAIT; end
            WAIT: begin t <= t + 1'b1; n <= 0; if (t[13:6] >= settle) begin st <= SUM; for (i = 0; i < 10; i = i + 1) begin yi[i] <= 0; yq[i] <= 0; end end end
            SUM: begin if (adc_valid) begin n <= n + 1'b1; for (i = 0; i < 10; i = i + 1) begin yi[i] <= yi[i] + $signed(adc[16*i +: 8]); yq[i] <= yq[i] + $signed(adc[16*i+8 +: 8]); end end
                       if (n == frames) begin st <= MAC; row <= 0; num <= 0; den <= 0; if (!md) col <= 0; end end
            MAC: begin row <= row == 9 ? 4'd0 : row + 1'b1;
                if (!md) begin if (row == 9) begin col <= col + 1'b1; if (col == 5) begin p <= p + 1'b1; if (p == 6) begin st <= IDLE; done <= 1; end else st <= SET; end end end
                else begin if (look == 0) begin ai[row] <= yi[row]; aq[row] <= yq[row]; end if (look == 1) begin bi[row] <= yi[row]; bq[row] <= yq[row]; end
                    if (look == 2) begin num <= num + Ar * Di - Ai * Dr; den <= den + Ar * Ar + Ai * Ai; end
                    if (row == 9) begin look <= look + 1'b1; if (look == 2) begin st <= DIV; go <= 1; end else st <= SET; end end end
            DIV: if (dd) st <= FIX;
            FIX: begin if (over || eps > 19'd125829 || den == 0) bad <= 1; else begin unit[col] <= un[16] ? 16'hffff : un[15:0]; if (eps[18:4] > worst) worst <= eps[18:4]; end                 // 12 percent
                look <= 0; col <= col + 1'b1; if (col == 5) begin st <= IDLE; done <= 1; heat <= 0; end else st <= SET; end
            default: st <= IDLE;
        endcase
    end
endmodule
