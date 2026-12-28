// Control part of the device key chip: SPI, registers, laser lock, command sequencer. PROPOSED. The key engine (helper data, hash, key memory, random generator) and the converters are
// outside of this module and not designed; the sequencer talks to the engine through eng_*.
module bk_top (
    input clk, input rst_n, input sclk, input cs_n, input mosi, output miso, output miso_oe, output irq_n, output ready, input tamper_n,
    input pd_valid, input [11:0] pd_drop, input [11:0] pd_thru, input [11:0] t_oven, input [11:0] t_ring,
    output oven_on, output laser_on, output [15:0] laser_code, output [11:0] oven_temp, output [11:0] ring_temp, output reg signed [12:0] ring_off,
    output reg meas_start, input meas_done, input [15:0] meas_misfit,
    output reg eng_start, output reg [3:0] eng_op, input eng_done, input eng_key, input [1:0] eng_err, output zeroize, output [9:0] frames, output [8:0] len, output [9:0] h_rep, output [9:0] h_prop,
    output fifo_we, output fifo_re, output [31:0] fifo_w, input [31:0] fifo_r, input [9:0] fifo_in, input [9:0] fifo_out);
    localparam IDLE = 0, OVEN = 1, LOCK = 2, SCAN = 3, ENGINE = 4, FINISH = 5;
    wire we, re; wire [6:0] addr; wire [31:0] wdata, rdata; reg [2:0] st; reg key, oven_ok, waiting; reg [21:0] t; reg [15:0] steps; reg [5:0] k; reg [4:0] best; reg [15:0] best_m; reg [1:0] tam; reg was;
    wire c_oven, c_laser, c_lock, op_stb, l_cfg, l_enr; wire [3:0] op, shift; wire [15:0] ow, code0, tmo, mmax; wire [7:0] window, count, sstep; wire [12:0] trim, pmin; wire [4:0] half; wire locked; wire [2:0] irq_en; wire i_done, i_err, i_unl;
    wire busy = st != IDLE, light = op_q == 1 || op_q == 2 || op_q == 6; reg [3:0] op_q;
    wire known = (op >= 1 && op <= 7) || op == 15; wire tamper = !tam[1];
    wire e_busy = op_stb && busy && op != 15, go = op_stb && !busy, e_op = go && !known, e_nokey = go && (op == 3 || op == 4) && !key, e_den = go && op == 1 && l_enr;
    wire e_tmo = st == LOCK && !locked && steps == tmo; wire e_mis = st == SCAN && k == 2 * half + 1 && best_m > mmax; wire e_chk = st == ENGINE && eng_done && eng_err[0], e_hea = st == ENGINE && eng_done && eng_err[1];
    wire any = e_busy | e_op | e_nokey | e_den | e_tmo | e_mis | e_chk | e_hea | (tamper & key);
    wire lock_run = laser_on && ((busy && light) || c_lock);
    assign zeroize = (op_stb && op == 15) || tamper; assign ready = !busy; assign irq_n = !((i_done & irq_en[0]) | (i_err & irq_en[1]) | (i_unl & irq_en[2]));
    assign oven_on = c_oven | (busy & light), laser_on = c_laser | (busy & (light | op_q == 5 | op_q == 7));
    bk_spi spi (.clk(clk), .rst_n(rst_n), .sclk(sclk), .cs_n(cs_n), .mosi(mosi), .miso(miso), .miso_oe(miso_oe), .we(we), .re(re), .addr(addr), .wdata(wdata), .rdata(rdata));
    bk_lock lock (.clk(clk), .rst_n(rst_n), .start(st == OVEN), .run(lock_run), .valid(pd_valid), .drop(pd_drop), .thru(pd_thru), .trim(trim), .pmin(pmin), .shift(shift), .window(window), .count(count), .code0(code0), .code(laser_code), .locked(locked));
    bk_regs regs (.clk(clk), .rst_n(rst_n), .we(we), .re(re), .addr(addr), .wdata(wdata), .rdata(rdata), .ctrl_oven(c_oven), .ctrl_laser(c_laser), .ctrl_lock(c_lock), .cmd_op(op), .cmd_op_stb(op_stb),
        .status_ready(ready), .status_busy(busy), .status_oven_ok(oven_ok), .status_locked(locked), .status_key_valid(key), .status_state(st),
        .err_busy(), .err_busy_set(e_busy), .err_opcode(), .err_opcode_set(e_op), .err_lock_tmo(), .err_lock_tmo_set(e_tmo), .err_misfit(), .err_misfit_set(e_mis), .err_keycheck(), .err_keycheck_set(e_chk), .err_health(), .err_health_set(e_hea),
        .err_nokey(), .err_nokey_set(e_nokey), .err_tamper(), .err_tamper_set(tamper & key), .err_denied(), .err_denied_set(e_den),
        .irq_done(i_done), .irq_done_set(st == FINISH), .irq_err(i_err), .irq_err_set(any), .irq_unlock(i_unl), .irq_unlock_set(was & !locked & lock_run & st != OVEN), .irq_en_en(irq_en),
        .oven_set_temp(oven_temp), .oven_set_wait(ow), .ring_set_temp(ring_temp), .temp_mon_oven(t_oven), .temp_mon_ring(t_ring), .lock_cfg_shift(shift), .lock_cfg_window(window), .lock_cfg_count(count), .lock_trim_trim(trim), .lock_trim_pmin(pmin),
        .lock_start_code(code0), .lock_start_tmo(tmo), .lock_mon_code(laser_code), .pd_mon_drop(pd_drop), .pd_mon_thru(pd_thru), .scan_step(sstep), .scan_half(half), .scan_max(mmax), .scan_mon_best(best), .scan_mon_misfit(best_m), .frames_n(frames), .len_n(len),
        .fifo_data(fifo_r), .fifo_data_we(fifo_we), .fifo_data_re(fifo_re), .fifo_data_w(fifo_w), .fifo_stat_in(fifo_in), .fifo_stat_out(fifo_out), .health_cfg_rep(h_rep), .health_cfg_prop(h_prop), .lockdown_cfg(l_cfg), .lockdown_enroll(l_enr));
    wire signed [14:0] pos = $signed({9'b0, k}) - $signed({10'b0, half}), posb = $signed({10'b0, best}) - $signed({10'b0, half});       // setting counted from the middle
    wire signed [22:0] off = pos * $signed({1'b0, sstep}), offb = posb * $signed({1'b0, sstep});
    always @(posedge clk or negedge rst_n) if (!rst_n) begin st <= IDLE; key <= 0; oven_ok <= 0; waiting <= 0; t <= 0; steps <= 0; k <= 0; best <= 0; best_m <= 16'hffff; tam <= 2'b11; was <= 0; op_q <= 0; ring_off <= 0; meas_start <= 0; eng_start <= 0; eng_op <= 0; end
    else begin
        tam <= {tam[0], tamper_n}; was <= locked; meas_start <= 0; eng_start <= 0;
        if (!oven_on) begin t <= 0; oven_ok <= 0; end else if (!oven_ok) begin t <= t + 1'b1; oven_ok <= t[21:6] >= ow; end
        case (st)
            IDLE: if (go && known && !e_nokey && !e_den && op != 15) begin op_q <= op; steps <= 0; k <= 0; best <= 0; best_m <= 16'hffff; ring_off <= 0; waiting <= 0; st <= (op == 1 || op == 2 || op == 6) ? OVEN : ENGINE; end
            OVEN: if (oven_ok) st <= LOCK;
            LOCK: if (locked) st <= op_q == 2 ? SCAN : op_q == 1 ? ENGINE : FINISH; else if (steps == tmo) st <= FINISH; else if (pd_valid) steps <= steps + 1'b1;
            SCAN: if (k == 2 * half + 1) begin ring_off <= offb[12:0]; st <= best_m > mmax ? FINISH : ENGINE; end
                  else if (!waiting) begin ring_off <= off[12:0]; meas_start <= 1; waiting <= 1; end
                  else if (meas_done) begin waiting <= 0; k <= k + 1'b1; if (meas_misfit < best_m) begin best_m <= meas_misfit; best <= k[4:0]; end end
            ENGINE: if (!waiting) begin eng_start <= 1; eng_op <= op_q; waiting <= 1; end else if (eng_done) begin waiting <= 0; if (op_q == 1 || op_q == 2) key <= eng_key && eng_err == 0; st <= FINISH; end
            default: st <= IDLE;
        endcase
        if (zeroize) begin key <= 0; if (busy) st <= FINISH; end
    end
endmodule
