// Lock of the laser to the flank of the ring: integral control on the drop minus the through diode. The integer model is bk_loop_step in julia/MetaFD/src/billiard_lock.jl.
module bk_lock (
    input clk, input rst_n, input start, input run, input valid, input [11:0] drop, input [11:0] thru,
    input signed [12:0] trim, input [12:0] pmin, input [3:0] shift, input [7:0] window, input [7:0] count, input [15:0] code0,
    output [15:0] code, output reg locked);
    reg [23:0] acc; reg [7:0] good;
    wire [12:0] sum = drop + thru;
    wire signed [14:0] e = $signed({3'b0, drop}) - $signed({3'b0, thru}) + {{2{trim[12]}}, trim};
    wire [14:0] ea = e[14] ? -e : e;
    wire signed [22:0] step = $signed({e, 8'b0}) >>> shift;
    wire signed [25:0] next = $signed({2'b0, acc}) + {{3{step[22]}}, step};
    wire in = {ea, 8'b0} <= window * sum;                                   // |e| / sum <= window / 256
    wire [7:0] good_n = !in ? 8'd0 : good >= count ? count : good + 8'd1;
    assign code = acc[23:8];
    always @(posedge clk or negedge rst_n) if (!rst_n) begin acc <= 0; good <= 0; locked <= 0; end
    else if (start) begin acc <= {code0, 8'b0}; good <= 0; locked <= 0; end
    else if (run && valid) begin
        if (sum < pmin) begin good <= 0; locked <= 0; end                    // no light: hold
        else begin acc <= next < 0 ? 24'd0 : next > 26'sd16777215 ? 24'hffffff : next[23:0]; good <= good_n; locked <= good_n == count; end
    end
endmodule
