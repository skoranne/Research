// Everything behind the readings: data buffers, helper data, key memory, hash, random numbers. Model: asic/model.jl.
//   key    = SHA-256("billiard key 2", grid numbers of all cavities)          never leaves this module
//   check  = HMAC(key, "check", helper data without its last 32 bytes)       DERIVE, AUTH = HMAC(key, "derive" or "auth", data)       RANDOM = SHA-256 of 16 frames of ten 4-bit symbols
// Helper data: "BKH2", number of cavities, numbers per cavity, 0, 0, offsets (one byte each), zeros up to a multiple of 4, check value.
`include "bk_params.vh"
module bk_crypt (
    input clk, input rst_n, input zeroize, input drop, input begin_op, input start, input [3:0] op, input [2:0] ncav, input [8:0] len, input unfit, output reg done, output reg key_ok, output reg [1:0] err, output head_ok,       // err: 1 check or unfit, 2 health
    input fifo_we, input fifo_re, input [31:0] fifo_w, output [31:0] fifo_r, output reg [9:0] fifo_in, output reg [9:0] fifo_out,
    input [1:0] cav, input [6:0] l, output signed [7:0] w_in, input we, input [6:0] wl, input signed [7:0] n, input signed [7:0] w, input keep,                                                          // keep: the numbers just written are the best so far
    output adc_en, input adc_valid, input [159:0] adc, input [17:0] r2, input [9:0] h_rep, input [9:0] h_prop);
    localparam IDLE = 0, HEAD = 1, KEY = 2, INNER = 3, OUTER = 4, TAG = 5, ABC = 6, WARM = 7, RAW = 8, WAITD = 9;
    reg [31:0] hin [0:127], hout [0:127]; reg [7:0] nmem [0:1023]; reg [3:0] sel; reg [255:0] key, tmp; reg [3:0] st; reg [3:0] o; reg [6:0] rp; reg [9:0] p; reg [2:0] tc; reg [3:0] bc; reg fed, bad;
    wire [9:0] nb = ncav * `BK_K, body = (10'd11 + nb) & 10'h3fc; reg [31:0] h0, h1; wire [31:0] head1 = {16'd0, 8'd`BK_K, 5'd0, ncav}; assign head_ok = h0 == 32'h32484B42 && h1 == head1 && fifo_in == body + 10'd32;                      // body: helper data without the check value
    // three memories, each with one write port; after a reset and after ZEROIZE a counter goes through them and writes zeros (ec), before each command also through the output buffer (hc)
    reg [10:0] ec; reg [7:0] hc; wire [6:0] ha, oa; wire [31:0] hi = hin[ha], ho = hout[oa]; assign fifo_r = ho;
    wire [9:0] wa = 10'd8 + cav * `BK_K + l; assign w_in = hi[8*wa[1:0] +: 8];
    // hash and its input
    reg h_init, h_fin; wire h_rdy, h_done; wire [255:0] dg; wire hv; reg [7:0] hd; bk_sha256 sha (.clk(clk), .rst_n(rst_n), .clear(zeroize), .init(h_init), .valid(hv), .data(hd), .fin(h_fin), .ready(h_rdy), .done(h_done), .digest(dg));
    wire hm = o == 1 || o == 2; wire [3:0] nl = hm ? 4'd5 : o == 3 ? 4'd6 : 4'd4; wire [9:0] nd = hm ? body : {1'b0, len}, total = st == KEY ? 10'd14 + nb : st == INNER ? 10'd64 + nl + nd : st == OUTER ? 10'd96 : st == ABC ? 10'd3 : 10'd80;
    wire [111:0] lk = "billiard key 2"; wire [47:0] lb = hm ? {"check", 8'd0} : o == 3 ? "derive" : {"auth", 16'd0}; wire [9:0] q = p - 10'd64 - nl; reg [2:0] nc; reg [6:0] ni;                               // nc, ni: cavity and number now hashed
    wire [31:0] dw = o == 1 ? ho : hi; assign ha = st == TAG ? body[8:2] + tc : st == INNER ? q[8:2] : wa[8:2], oa = st == INNER ? q[8:2] : rp; wire [7:0] nm = nmem[{nc[1:0], sel[nc[1:0]], ni}]; reg [39:0] raw; reg [2:0] rn; wire run = st == KEY || st == INNER || st == OUTER || st == ABC || st == RAW; assign hv = run && h_rdy && !h_init && p < total && (st != RAW || rn != 0);
    always @* case (st)
        KEY: hd = p < 14 ? lk[8*(13-p) +: 8] : nm;
        INNER, OUTER: hd = p < 32 ? key[8*(31-p) +: 8] ^ (st == INNER ? 8'h36 : 8'h5c) : p < 64 ? (st == INNER ? 8'h36 : 8'h5c) : st == OUTER ? tmp[8*(95-p) +: 8] : p < 64 + nl ? lb[8*(10'd69-p) +: 8] : dw[8*q[1:0] +: 8];
        ABC: hd = p == 0 ? "a" : p == 1 ? "b" : "c"; default: hd = raw[7:0]; endcase
    // random source: ten readings without their mean, symbols, health tests
    wire src = st == WARM || st == RAW || (st == TAG && o == 5); assign adc_en = src; reg [13:0] wc; reg hrst; wire [9:0] al; wire [39:0] sy; wire [9:0] sv; genvar c;
    generate for (c = 0; c < 10; c = c + 1) begin : ch
        reg signed [19:0] mi, mq; wire signed [7:0] xi = adc[16*c +: 8], xq = adc[16*c+8 +: 8]; wire signed [19:0] fi = {{2{xi[7]}}, xi, 10'd0} - mi, fq = {{2{xq[7]}}, xq, 10'd0} - mq; wire signed [9:0] yi = (fi + 20'sd512) >>> 10, yq = (fq + 20'sd512) >>> 10;
        function signed [7:0] sat(input signed [9:0] v); sat = v > 127 ? 8'sd127 : v < -128 ? -8'sd128 : v[7:0]; endfunction
        always @(posedge clk or negedge rst_n) if (!rst_n) begin mi <= 0; mq <= 0; end else if (src && adc_valid) begin mi <= mi + (fi >>> 10); mq <= mq + (fq >>> 10); end
        billiard_channel b (.clk(clk), .rst(hrst), .valid(src && adc_valid), .i(sat(yi)), .q(sat(yq)), .r2(r2), .c_rep(h_rep), .c_prop(h_prop), .sym(sy[4*c +: 4]), .sym_valid(sv[c]), .alarm(al[c]));
    end endgenerate
    wire [9:0] tag = o == 1 ? body : {1'b0, bc, 5'd0}; wire [31:0] dwd = tmp[32*(3'd7-tc) +: 32]; wire [31:0] be = {dwd[7:0], dwd[15:8], dwd[23:16], dwd[31:24]};                                                   // first byte of the hash in bits 7:0
    wire fin_we = fifo_we && !fifo_in[9], byte_we = we && op == 1; always @(posedge clk) begin
        if (!ec[10]) nmem[ec[9:0]] <= 8'd0; else if (we) nmem[{cav, !sel[cav], wl}] <= n;
        if (fin_we || ec < 128) hin[fin_we ? fifo_in[8:2] : ec[6:0]] <= fin_we ? fifo_w : 32'd0;
    end
    wire [6:0] wo = !hc[7] ? hc[6:0] : byte_we ? wa[8:2] : st == HEAD ? {6'd0, tc[0]} : tag[8:2] + tc; wire [3:0] wb = byte_we && hc[7] ? 4'd1 << wa[1:0] : 4'hf; wire [31:0] wd = !hc[7] ? 32'd0 : byte_we ? {4{w}} : st == HEAD ? (tc[0] ? head1 : 32'h32484B42) : be;
    always @(posedge clk) if (!hc[7] || byte_we || st == HEAD || (st == TAG && o != 2)) begin if (wb[0]) hout[wo][7:0] <= wd[7:0]; if (wb[1]) hout[wo][15:8] <= wd[15:8]; if (wb[2]) hout[wo][23:16] <= wd[23:16]; if (wb[3]) hout[wo][31:24] <= wd[31:24]; end
    always @(posedge clk or negedge rst_n) if (!rst_n) begin ec <= 0; hc <= 0; h0 <= 0; h1 <= 0; st <= IDLE; o <= 0; done <= 0; key_ok <= 0; err <= 0; fifo_in <= 0; fifo_out <= 0; rp <= 0; p <= 0; tc <= 0; bc <= 0; sel <= 0; key <= 0; tmp <= 0; fed <= 0; bad <= 0; h_init <= 0; h_fin <= 0; nc <= 0; ni <= 0; raw <= 0; rn <= 0; wc <= 0; hrst <= 1; end
    else begin
        done <= 0; h_init <= 0; h_fin <= 0; if (keep) sel[cav] <= !sel[cav];
        if (!ec[10]) ec <= ec + 1'b1; if (!hc[7]) hc <= hc + 1'b1;
        if (fifo_we && !fifo_in[9]) begin if (fifo_in == 0) h0 <= fifo_w; if (fifo_in == 4) h1 <= fifo_w; fifo_in <= fifo_in + 10'd4; end
        if (fifo_re && fifo_out != 0) begin rp <= rp + 1'b1; fifo_out <= fifo_out < 4 ? 10'd0 : fifo_out - 10'd4; end
        if (drop) fifo_in <= 0; if (begin_op) begin rp <= 0; fifo_out <= 0; err <= 0; hc <= 0; if (op == 1 || op == 2) begin key <= 0; key_ok <= 0; end end
        if (hv) begin p <= p + 1'b1; if (st == RAW) begin raw <= raw >> 8; rn <= rn - 1'b1; end if (st == KEY && p >= 14) begin if (ni == `BK_K - 1) begin ni <= 0; nc <= nc + 1'b1; end else ni <= ni + 1'b1; end end
        if (run && p == total && h_rdy && !fed && !h_init) begin h_fin <= 1; fed <= 1; end
        case (st)
            IDLE: if (start) begin o <= op; p <= 0; fed <= 0; nc <= 0; ni <= 0; tc <= 0; bc <= 0; bad <= 0; rn <= 0; h_init <= 1; wc <= 0; hrst <= 1; st <= op == 1 ? HEAD : op == 2 ? KEY : op == 5 ? WARM : op == 7 ? ABC : INNER; end
            HEAD: begin tc <= tc + 1'b1; if (tc == 1) st <= KEY; end
            KEY: if (h_done && fed) begin key <= dg; st <= INNER; p <= 0; fed <= 0; h_init <= 1; end
            INNER: if (h_done && fed) begin tmp <= dg; st <= OUTER; p <= 0; fed <= 0; h_init <= 1; end
            OUTER: if (h_done && fed) begin tmp <= dg; st <= TAG; tc <= 0; end
            TAG: begin tc <= tc + 1'b1;
                if (o == 2) bad <= bad | (hi != be);
                if (tc == 7) begin if (o == 5 && {bc, 5'd0} + 10'd32 < len) begin bc <= bc + 1'b1; st <= RAW; h_init <= 1; p <= 0; fed <= 0; rn <= 0; end else st <= WAITD; if (o == 1) key_ok <= 1; if (o != 2) fifo_out <= tag + 10'd32; end end
            WAITD: begin st <= IDLE; done <= 1; fifo_in <= 0; tmp <= 0; if (o == 2) begin if (bad || unfit) begin key <= 0; err[0] <= 1; end else key_ok <= 1; end end                            // unfit: a cavity did not fit the helper data; no key, whatever the check value says
            ABC: if (h_done && fed) begin if (dg != 256'hba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad) err[1] <= 1; st <= WARM; wc <= 0; end
            WARM: begin if (adc_valid) wc <= wc + 1'b1; hrst <= wc < 8192; if (wc >= 8192 && |al && !hrst) begin err[1] <= 1; st <= WAITD; end                                                             // means settle, then 1024 frames for the health tests alone
                else if (wc == 9216) begin if (o == 7) st <= WAITD; else begin st <= RAW; h_init <= 1; p <= 0; fed <= 0; rn <= 0; end end end
            RAW: begin if (rn == 0 && sv[0] && p < 80) begin raw <= sy; rn <= 5; end
                if (|al) begin err[1] <= 1; fifo_out <= 0; st <= WAITD; hc <= 0; end
                else if (h_done && fed) begin tmp <= dg; tc <= 0; st <= TAG; end end
            default: st <= IDLE;
        endcase
        if (zeroize) begin key <= 0; key_ok <= 0; tmp <= 0; st <= IDLE; p <= 0; fed <= 0; fifo_in <= 0; fifo_out <= 0; ec <= 0; hc <= 0; end
    end
endmodule
