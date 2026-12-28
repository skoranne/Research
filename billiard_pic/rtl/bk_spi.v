// SPI slave, mode 0, most significant bit first: {write, address[6:0]}, then 32 bits of data, then further words at the same address (FIFO) while CS_N stays low.
// One dummy byte sits between address and data of a read. SCLK is sampled by clk and must stay below clk / 8.
module bk_spi (
    input clk, input rst_n, input sclk, input cs_n, input mosi, output miso, output miso_oe,
    output reg we, output reg re, output reg [6:0] addr, output reg [31:0] wdata, input [31:0] rdata);
    reg [2:0] sck, cs, mo; reg [31:0] sh, so; reg [5:0] n; reg [1:0] ph; reg wr;     // ph: 0 command, 1 dummy, 2 data
    wire up = sck[2:1] == 2'b01, dn = sck[2:1] == 2'b10; wire [31:0] nx = {sh[30:0], mo[2]};
    assign miso = so[31], miso_oe = !cs[1];
    always @(posedge clk or negedge rst_n) if (!rst_n) begin sck <= 0; cs <= 3'b111; mo <= 0; sh <= 0; so <= 0; n <= 0; ph <= 0; wr <= 0; we <= 0; re <= 0; addr <= 0; wdata <= 0; end
    else begin
        sck <= {sck[1:0], sclk}; cs <= {cs[1:0], cs_n}; mo <= {mo[1:0], mosi}; we <= 0; re <= 0;
        if (cs[1]) begin n <= 0; ph <= 0; so <= 0; end
        else if (up) begin
            sh <= nx; n <= n + 1'b1;
            if (ph == 0 && n == 7) begin wr <= nx[7]; addr <= nx[6:0]; n <= 0; ph <= nx[7] ? 2'd2 : 2'd1; end
            if (ph == 1 && n == 7) begin n <= 0; ph <= 2; end
            if (ph == 2 && n == 0 && !wr) re <= 1;                         // the word is in so: the FIFO may move on
            if (ph == 2 && n == 31) begin n <= 0; if (wr) begin wdata <= nx; we <= 1; end end
        end else if (dn && ph == 2 && !wr) so <= n == 0 ? rdata : {so[30:0], 1'b0};
    end
endmodule
