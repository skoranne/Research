// One reading of the billiard chip: two converter codes to a 4-bit symbol (2 rings x 8 sectors), with the repetition count test and the adaptive proportion test
// of NIST SP 800-90B, section 4.4. Integer model and checks: julia/MetaFD/scripts/98_billiard_pic.jl rtl.
module billiard_channel #(parameter W = 8, parameter LOGWIN = 9) (
    input clk, input rst, input valid, input signed [W-1:0] i, input signed [W-1:0] q,
    input [2*W+1:0] r2,                                      // ring limit on (2i+1)^2 + (2q+1)^2
    input [LOGWIN:0] c_rep, input [LOGWIN:0] c_prop,         // alarm limits
    output reg [3:0] sym, output reg sym_valid, output reg alarm);
    wire signed [W+1:0] a = {i[W-1], i, 1'b1}, b = {q[W-1], q, 1'b1};
    wire [W+1:0] ma = a[W+1] ? -a : a, mb = b[W+1] ? -b : b;
    wire [2*W+3:0] e = ma * ma + mb * mb;
    wire big = mb >= ma, small_a = ma < mb;                  // a tie goes to the odd sector
    wire [2:0] s = !b[W+1] ? (!a[W+1] ? {2'b00, big} : {2'b01, !small_a}) : (a[W+1] ? {2'b10, big} : {2'b11, !small_a});
    reg [3:0] last, ref_s; reg [LOGWIN:0] rep, prop; reg [LOGWIN-1:0] pos; reg seen;
    wire [LOGWIN:0] rep_n = (seen && sym == last) ? rep + 1'b1 : 1, prop_n = (pos == 0) ? 1 : prop + (sym == ref_s);
    always @(posedge clk) if (rst) begin sym <= 0; sym_valid <= 0; alarm <= 0; last <= 0; ref_s <= 0; rep <= 0; prop <= 0; pos <= 0; seen <= 0; end
    else begin
        sym_valid <= valid; if (valid) sym <= {e >= r2, s};
        if (sym_valid) begin
            last <= sym; seen <= 1; rep <= rep_n; pos <= pos + 1'b1; prop <= prop_n; if (pos == 0) ref_s <= sym;
            if (rep_n >= c_rep || prop_n >= c_prop) alarm <= 1;
        end
    end
endmodule
