// From the measured matrix to grid numbers: removes the phases of rows and columns, scales, projects on the stored directions, rounds. Floating-point model: bk_fit, bk_place in
// julia/MetaFD/src/billiard_quad.jl. ROMs and constants belong to the design of the cavity (not to a chip) and are written by scripts/98_billiard_pic.jl roms.
//   enrol = 1: n = nearest integer of each coordinate, w = the rest in 1/256 (helper data).   enrol = 0: w comes from outside and is taken off first; misfit = mean square of what is left, 2^-16.
// Without light the matrix is noise: then the misfit is set to its largest value, else helper data of zeros would give a known key.
`include "bk_params.vh"
`ifndef BK_ROM
`define BK_ROM "rom/"
`endif
module bk_fit (
    input clk, input rst_n, input clear, input start, input enrol, output [5:0] ra, input [65:0] rd, output reg loaded, output busy, output reg done, output reg [15:0] misfit,
    output [6:0] l, input signed [7:0] w_in, output reg we, output reg [6:0] wl, output reg signed [7:0] n_out, output reg signed [7:0] w_out);
    localparam IDLE = 0, MAX = 1, COPY = 2, RATIO = 3, PROW = 4, PCOL = 5, PNRM = 6, PANG = 7, HERM = 8, CIS = 9, ROW = 10, COL = 11, ANG = 12, UPD = 13, TURN1 = 14, TURN2 = 15, POW = 16, ROOT = 17, DIV = 18, DOT = 19, OUT = 20, END = 21, ERASE = 22;
    reg [4:0] st; reg [3:0] i; reg [2:0] k; reg [4:0] it; reg en, col, wt, weak; reg [6:0] kk; wire [5:0] a = k * 6'd10 + i; assign busy = st != IDLE; assign ra = a; assign l = kk;
    reg [31:0] h0 [0:59], ratio [0:59], M [0:59], T [0:59]; reg [23:0] U [0:60*`BK_K-1]; initial begin $readmemh({`BK_ROM, "h0.hex"}, h0); $readmemh({`BK_ROM, "ratio.hex"}, ratio); $readmemh({`BK_ROM, "u.hex"}, U); end
    wire mwe = st == COPY || st == TURN1 || st == TURN2 || st == ERASE, twe = st == RATIO || st == HERM || st == ERASE; wire [31:0] mwd, twd; always @(posedge clk) begin if (mwe) M[a] <= mwd; if (twe) T[a] <= twd; end
    reg [31:0] u [0:9], v [0:5], ca [0:9], cb [0:5]; reg signed [37:0] tr [0:9], ti [0:9]; reg [17:0] pa [0:9], pb [0:5];                  // vectors, wide sums, cosines and sines, phases
    // one complex multiplier
    reg [31:0] x, y; always @* case (st)
        RATIO: begin x = M[a]; y = ratio[a]; end HERM: begin x = M[a]; y = h0[a]; end PROW: begin x = T[a]; y = v[k]; end PCOL: begin x = T[a]; y = u[i]; end
        ROW: begin x = T[a]; y = cb[k]; end COL: begin x = T[a]; y = ca[i]; end TURN1: begin x = M[a]; y = ca[i]; end TURN2: begin x = M[a]; y = cb[k]; end default: begin x = M[a]; y = {M[a][31:16], -M[a][15:0]}; end endcase                                       // POW: times its conjugate; DOT uses x only
    wire signed [15:0] xr = x[31:16], xi = x[15:0], yr = y[31:16], yi = y[15:0]; wire signed [32:0] pr = xr * yr - xi * yi, pi = xr * yi + xi * yr; reg signed [37:0] sr, si;
    wire signed [37:0] nr = sr + pr, ni = si + pi; wire signed [32:0] tr14 = (pr + 33'sd8192) >>> 14, ti14 = (pi + 33'sd8192) >>> 14;
    function [37:0] ab(input signed [37:0] z); ab = z < 0 ? ~z : z; endfunction
    function [5:0] top(input [37:0] z); integer j; begin top = 0; for (j = 0; j < 38; j = j + 1) if (z[j]) top = j + 1; end endfunction   // bits in use
    function [15:0] cut(input signed [37:0] z, input [5:0] n, input [5:0] keep); cut = n > keep ? z >>> (n - keep) : z <<< (keep - n); endfunction
    function [19:0] cut20(input signed [37:0] z, input [5:0] n); cut20 = n > 18 ? z >>> (n - 6'd18) : z <<< (6'd18 - n); endfunction
    reg [37:0] big; wire [5:0] nb = top(big), ns = top(ab(sr) | ab(si)); wire signed [32:0] mr = rd[65:33], mi = rd[32:0];
    assign mwd = st == ERASE ? 32'd0 : st == COPY ? {cut(mr, nb, 14), cut(mi, nb, 14)} : {tr14[15:0], ti14[15:0]}, twd = st == ERASE ? 32'd0 : {pr[31:16], pi[31:16]};                  // 15 bits with sign: room for the turn
    // phases
    reg cs, cm; reg signed [19:0] cx, cy; reg [17:0] cz; wire cd; wire [17:0] an; wire signed [15:0] co, sn; bk_cordic cor (.clk(clk), .rst_n(rst_n), .start(cs), .mode(cm), .x(cx), .y(cy), .z(cz), .ang(an), .cx(co), .cy(sn), .done(cd));
    wire [17:0] old = col ? pb[k] : pa[i]; wire signed [17:0] df = an + old, dh = df >>> 1; wire [17:0] nw = it == 0 && !col ? old - df : old - df - dh;
    // power, scale, projection
    reg [35:0] pw; reg rs, ds; wire rdn, ddn; wire [21:0] root; wire [47:0] gq; bk_sqrt #(.H(22)) sq (.clk(clk), .rst_n(rst_n), .start(rs), .x({pw, 8'b0}), .q(root), .done(rdn));
    bk_div #(.N(48), .D(22)) dg (.clk(clk), .rst_n(rst_n), .start(ds), .num(48'd`BK_CQ << 23), .den(root), .q(gq), .done(ddn)); reg [19:0] g;
    reg [12:0] ua; wire [23:0] uw = U[ua]; wire signed [11:0] ur = uw[23:12], ui = uw[11:0]; reg signed [35:0] dot; wire signed [57:0] sc = (dot * $signed({1'b0, g}) + (58'sd1 <<< (`BK_CS + 18))) >>> (`BK_CS + 19);
    wire signed [16:0] q = sc[16:0] - (en ? 17'sd0 : {{9{w_in[7]}}, w_in}), qn = (q + 17'sd128) >>> 8; wire signed [16:0] r = q - (qn <<< 8); wire signed [16:0] r2 = r * r; reg [21:0] ms; wire [38:0] mm = ms * 17'd`BK_RK;
    wire rl = i == 9, kl = k == 5; integer j;
    always @(posedge clk or negedge rst_n) if (!rst_n) begin st <= IDLE; i <= 0; k <= 0; it <= 0; en <= 0; col <= 0; wt <= 0; weak <= 0; kk <= 0; loaded <= 0; done <= 0; misfit <= 0; we <= 0; wl <= 0; n_out <= 0; w_out <= 0; cs <= 0; rs <= 0; ds <= 0; big <= 0; sr <= 0; si <= 0; end
    else if (clear) begin st <= ERASE; i <= 0; k <= 0; loaded <= 0; done <= 0; we <= 0; cs <= 0; dot <= 0; end
    else begin
        loaded <= 0; done <= 0; we <= 0; cs <= 0; rs <= 0; ds <= 0;
        case (st)
            IDLE: if (start) begin st <= MAX; en <= enrol; i <= 0; k <= 0; it <= 0; big <= 0; end
            MAX, COPY, RATIO, HERM, TURN1, TURN2, POW, ERASE: begin                                                                                  // element by element
                i <= rl ? 4'd0 : i + 1'b1; if (rl) k <= kl ? 3'd0 : k + 1'b1;
                if (st == MAX) big <= big | ab(mr) | ab(mi);
                if (st == POW) pw <= (a == 0 ? 36'd0 : pw) + pr;
                if (rl && kl) case (st) ERASE: st <= IDLE; MAX: st <= COPY; COPY: begin st <= RATIO; loaded <= 1; weak <= nb < 20; end RATIO: begin st <= PROW; big <= 0; sr <= 0; si <= 0; for (j = 0; j < 6; j = j + 1) v[j] <= {16'sd16384, 16'd0}; end
                    HERM: begin st <= CIS; it <= 0; col <= 0; wt <= 0; end TURN1: st <= TURN2; TURN2: st <= POW; default: begin st <= ROOT; rs <= 1; end endcase end
            // power iteration on the ratio to the design: u = conj(R v), v = conj(R' u)
            PROW: begin k <= kl ? 3'd0 : k + 1'b1; if (kl) begin tr[i] <= nr; ti[i] <= -ni; big <= big | ab(nr) | ab(ni); sr <= 0; si <= 0; i <= rl ? 4'd0 : i + 1'b1; if (rl) begin st <= PNRM; col <= 0; end end else begin sr <= nr; si <= ni; end end
            PCOL: begin i <= rl ? 4'd0 : i + 1'b1; if (rl) begin tr[k] <= nr; ti[k] <= -ni; big <= big | ab(nr) | ab(ni); sr <= 0; si <= 0; k <= kl ? 3'd0 : k + 1'b1; if (kl) begin st <= PNRM; col <= 1; end end else begin sr <= nr; si <= ni; end end
            PNRM: if (!col) begin u[i] <= {cut(tr[i], nb, 15), cut(ti[i], nb, 15)}; i <= rl ? 4'd0 : i + 1'b1; if (rl) begin st <= PCOL; big <= 0; end end
                  else begin v[k] <= {cut(tr[k], nb, 15), cut(ti[k], nb, 15)}; k <= kl ? 3'd0 : k + 1'b1; if (kl) begin big <= 0; it <= it + 1'b1; st <= it == 23 ? PANG : PROW; wt <= 0; end end
            PANG: if (!wt) begin cs <= 1; cm <= 0; cx <= $signed(v[k][31:16]) <<< 3; cy <= $signed(v[k][15:0]) <<< 3; wt <= 1; end else if (cd) begin pb[k] <= an; wt <= 0; k <= kl ? 3'd0 : k + 1'b1; if (kl) st <= HERM; end
            // sweeps with phases only: rows, then columns; each step 1.5 times
            CIS: if (!wt) begin cs <= 1; cm <= 1; cz <= pb[k]; wt <= 1; end else if (cd) begin cb[k] <= {co, sn}; wt <= 0; k <= kl ? 3'd0 : k + 1'b1; if (kl) begin st <= ROW; for (j = 0; j < 10; j = j + 1) pa[j] <= 0; sr <= 0; si <= 0; end end
            ROW: begin sr <= nr; si <= ni; k <= kl ? 3'd0 : k + 1'b1; if (kl) st <= ANG; end
            COL: begin sr <= nr; si <= ni; i <= rl ? 4'd0 : i + 1'b1; if (rl) st <= ANG; end
            ANG: if (!wt) begin cs <= 1; cm <= 0; cx <= cut20(sr, ns); cy <= cut20(si, ns); wt <= 1; end
                 else if (cd) begin if (col) pb[k] <= nw; else pa[i] <= nw; cs <= 1; cm <= 1; cz <= nw; st <= UPD; end
            UPD: if (cd) begin wt <= 0; sr <= 0; si <= 0;
                    if (!col) begin ca[i] <= {co, sn}; i <= rl ? 4'd0 : i + 1'b1; if (rl) begin col <= 1; st <= COL; end else st <= ROW; end
                    else begin cb[k] <= {co, sn}; k <= kl ? 3'd0 : k + 1'b1; if (kl) begin col <= 0; it <= it + 1'b1; st <= it == 15 ? TURN1 : ROW; end else st <= COL; end end
            ROOT: if (rdn) begin st <= DIV; ds <= 1; end
            DIV: if (ddn) begin g <= |gq[47:20] ? 20'hfffff : gq[19:0]; st <= DOT; kk <= 0; ua <= 0; dot <= 0; ms <= 0; end
            DOT: begin dot <= dot + xr * ur + xi * ui; ua <= ua + 1'b1; i <= rl ? 4'd0 : i + 1'b1; if (rl) k <= kl ? 3'd0 : k + 1'b1; if (rl && kl) st <= OUT; end
            OUT: begin we <= 1; wl <= kk; n_out <= qn[7:0]; w_out <= r[7:0]; ms <= ms + {5'b0, r2}; dot <= 0; kk <= kk + 1'b1; st <= kk == `BK_K - 1 ? END : DOT; end
            END: begin misfit <= weak || (|mm[38:32] && !en) ? 16'hffff : en ? 16'd0 : mm[31:16]; done <= 1; st <= IDLE; end
            default: st <= IDLE;
        endcase
    end
endmodule
