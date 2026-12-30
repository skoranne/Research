// Control chip of the device key: SPI, registers, laser lock, sequencer, reading of the cavities, fit, key memory, random source. PROPOSED, no chip exists. Converters and drivers are outside.
//   ENROLL, KEYGEN   for each cavity: oven on, wait, laser lock (first cavity), calibration of six phase heaters, fine steps of the ring with one reading each; then hash and check
//   A reading is taken while the one before it is still being worked out (bk_burst and bk_fit run side by side).
//   Misfit: a cavity whose best misfit is above SCAN.MAX or above the fixed limit BK_MISFIT_MAX gives no key. The register can only lower the limit: a reading without light has the largest misfit, and with an
//   open limit helper data of zeros would give a key that everybody can calculate. KEYGEN does not stop at such a cavity. It goes on to the end and fails there, so that time and steps do not tell which
//   offsets fit. After LOCKDOWN.CFG the failure is reported as a failed key check, SCAN_MON shows nothing unless a key was made, and LOCK_MON and PD_MON show nothing while a command runs: otherwise
//   the misfit of chosen helper data would tell the secret numbers bit by bit. Before the lock-down the host is trusted and sees all of it.
`include "bk_params.vh"
module bk_top (
    input clk, input rst_n, input sclk, input cs_n, input mosi, output miso, output miso_oe, output irq_n, output ready, input tamper_n,
    input pd_valid, input [11:0] pd_drop, input [11:0] pd_thru, input [11:0] t_oven, input [11:0] t_ring,                         // photodiodes of the ring, thermometers
    output [3:0] oven_on, output laser_on, output tap_on, output gain, output [1:0] cavity, output [15:0] laser_code, output [11:0] oven_temp, output [11:0] ring_temp, output reg signed [12:0] ring_off,
    output [83:0] heat, output adc_en, input adc_valid, input [159:0] adc);                                                       // tap_on: light to the cavities; gain: 1 for the random source; heat: phase heaters of `cavity`
    localparam IDLE = 0, OVEN = 1, LOCK = 2, CAL = 3, SCAN = 4, ENGINE = 5, FINISH = 6; localparam SET = 0, STEADY = 1, READ = 2, HAND = 3, LAST = 4;
    wire we, re; wire [6:0] addr; wire [31:0] wdata, rdata; reg [2:0] st, sb; reg oven_ok, waiting; reg [21:0] t; reg [15:0] steps; reg [5:0] k, kf; reg [4:0] best, best0; reg [15:0] best_m, worst_m; reg [1:0] tam, cav; reg was, unfit; reg [13:0] tr; reg signed [12:0] mid; reg [3:0] op_q;
    wire c_oven, c_laser, c_lock, op_stb, l_cfg, l_enr, cal_on; wire [3:0] op, shift; wire [15:0] ow, code0, tmo, mmax; wire [7:0] window, count, sstep, s_ph, s_ri; wire [12:0] trim, pmin; wire [4:0] half0, half1; wire locked; wire [2:0] irq_en, ncr; wire i_done, i_err, i_unl; wire [9:0] frames, h_rep, h_prop, fifo_in, fifo_out; wire [8:0] len; wire [17:0] r2; wire fifo_we, fifo_re; wire [31:0] fifo_w, fifo_r;
    wire b_done, b_bad, b_busy, f_load, f_done, f_busy, f_we, c_done, key, head_ok, b_en, c_en; wire [1:0] c_err; wire [15:0] b_worst, f_mis; wire [5:0] ra; wire [65:0] rd; wire [6:0] fl, fwl; wire signed [7:0] fw, fn, fwo; reg b_start, b_nom, f_start, c_start;
    wire busy = st != IDLE, light = op_q == 1 || op_q == 2 || op_q == 6, enr = op_q == 1; wire [2:0] nc = ncr == 0 ? 3'd1 : ncr > 4 ? 3'd4 : ncr; wire [4:0] half = enr ? 5'd0 : cav == 0 ? half0 : half1; wire [5:0] last = {half, 1'b0};
    wire known = (op >= 1 && op <= 7) || op == 15; wire tamper = !tam[1]; wire hot = st >= OVEN && st <= SCAN;
    wire e_busy = op_stb && busy && op != 15, go = op_stb && !busy, e_op = go && !known, e_nokey = go && (op == 3 || op == 4) && !key, e_den = go && op == 1 && l_enr, e_head = go && op == 2 && !head_ok;
    wire late = steps == tmo && pd_valid; wire e_tmo = ((st == LOCK && !locked) || (st == SCAN && sb == STEADY && !locked)) && late; wire scanned = st == SCAN && sb == LAST && !f_busy && !f_start && !f_done; wire bad_fit = best_m > mmax || best_m > 16'd`BK_MISFIT_MAX; wire e_cal = st == CAL && b_done && b_bad;
    wire c_bad = st == ENGINE && c_done && c_err[0], e_mis = (scanned && bad_fit && enr) | (c_bad && unfit && !l_cfg), show = !l_cfg || (key && !busy), quiet = l_cfg && busy;     // enrolment may stop at once: its misfit says only whether there is light
    wire e_chk = (c_bad && !(unfit && !l_cfg)) | e_head, e_hea = st == ENGINE && c_done && c_err[1], refuse = e_nokey | e_den | e_head | e_op;
    wire any = e_busy | e_op | e_nokey | e_den | e_tmo | e_mis | e_cal | e_chk | e_hea | (tamper & key); wire lock_run = laser_on && ((busy && light) || c_lock); wire better = f_done && (enr || f_mis < best_m);
    wire zeroize = (op_stb && op == 15) || tamper; assign ready = !busy; assign irq_n = !((i_done & irq_en[0]) | (i_err & irq_en[1]) | (i_unl & irq_en[2]));
    assign oven_on = (hot ? 4'd1 << cav : 4'd0) | {3'd0, c_oven && !hot}, laser_on = c_laser | busy, tap_on = busy & light, gain = st == ENGINE, cavity = cav, adc_en = b_en | c_en;
    bk_spi spi (.clk(clk), .rst_n(rst_n), .sclk(sclk), .cs_n(cs_n), .mosi(mosi), .miso(miso), .miso_oe(miso_oe), .we(we), .re(re), .addr(addr), .wdata(wdata), .rdata(rdata));
    bk_lock lock (.clk(clk), .rst_n(rst_n), .start(st == OVEN && cav == 0), .run(lock_run), .valid(pd_valid), .drop(pd_drop), .thru(pd_thru), .trim(trim), .pmin(pmin), .shift(shift), .window(window), .count(count), .code0(code0), .code(laser_code), .locked(locked));
    bk_burst burst (.clk(clk), .rst_n(rst_n), .clear(zeroize), .start(b_start), .cal(st == CAL), .nominal(b_nom), .frames(frames), .settle(s_ph), .heat(heat), .adc_en(b_en), .adc_valid(adc_valid), .adc(adc), .busy(b_busy), .done(b_done), .bad(b_bad), .worst(b_worst), .ra(ra), .rd(rd));
    bk_fit fit (.clk(clk), .rst_n(rst_n), .clear(zeroize), .start(f_start), .enrol(enr), .ra(ra), .rd(rd), .loaded(f_load), .busy(f_busy), .done(f_done), .misfit(f_mis), .l(fl), .w_in(fw), .we(f_we), .wl(fwl), .n_out(fn), .w_out(fwo));
    bk_crypt crypt (.clk(clk), .rst_n(rst_n), .zeroize(zeroize), .drop(refuse || st == FINISH), .begin_op(go && (!refuse || e_head)), .start(c_start), .op(busy ? op_q : op), .ncav(nc), .len(len), .unfit(unfit), .done(c_done), .key_ok(key), .err(c_err), .head_ok(head_ok), .fifo_we(fifo_we), .fifo_re(fifo_re), .fifo_w(fifo_w), .fifo_r(fifo_r), .fifo_in(fifo_in), .fifo_out(fifo_out),
        .cav(cav), .l(f_we ? fwl : fl), .w_in(fw), .we(f_we), .wl(fwl), .n(fn), .w(fwo), .keep(better), .adc_en(c_en), .adc_valid(adc_valid && gain), .adc(adc), .r2(r2), .h_rep(h_rep), .h_prop(h_prop));
    bk_regs regs (.clk(clk), .rst_n(rst_n), .we(we), .re(re), .addr(addr), .wdata(wdata), .rdata(rdata), .ctrl_oven(c_oven), .ctrl_laser(c_laser), .ctrl_lock(c_lock), .cmd_op(op), .cmd_op_stb(op_stb),
        .status_ready(ready), .status_busy(busy), .status_oven_ok(oven_ok), .status_locked(locked), .status_key_valid(key), .status_state(st), .status_cav(cav),
        .err_busy(), .err_busy_set(e_busy), .err_opcode(), .err_opcode_set(e_op), .err_lock_tmo(), .err_lock_tmo_set(e_tmo), .err_misfit(), .err_misfit_set(e_mis), .err_keycheck(), .err_keycheck_set(e_chk), .err_health(), .err_health_set(e_hea),
        .err_nokey(), .err_nokey_set(e_nokey), .err_tamper(), .err_tamper_set(tamper & key), .err_denied(), .err_denied_set(e_den), .err_cal(), .err_cal_set(e_cal),
        .irq_done(i_done), .irq_done_set(st == FINISH), .irq_err(i_err), .irq_err_set(any), .irq_unlock(i_unl), .irq_unlock_set(was & !locked & lock_run & !hot), .irq_en_en(irq_en),
        .oven_set_temp(oven_temp), .oven_set_wait(ow), .ring_set_temp(ring_temp), .temp_mon_oven(t_oven), .temp_mon_ring(t_ring), .lock_cfg_shift(shift), .lock_cfg_window(window), .lock_cfg_count(count), .lock_trim_trim(trim), .lock_trim_pmin(pmin),
        .lock_start_code(code0), .lock_start_tmo(tmo), .lock_mon_code(quiet ? 16'd0 : laser_code), .pd_mon_drop(quiet ? 12'd0 : pd_drop), .pd_mon_thru(quiet ? 12'd0 : pd_thru), .scan_step(sstep), .scan_half(half0), .scan_max(mmax), .scan_mon_best(show ? best0 : 5'd0), .scan_mon_misfit(show ? worst_m : 16'd0), .frames_n(frames), .len_n(len),
        .fifo_data(fifo_r), .fifo_data_we(fifo_we), .fifo_data_re(fifo_re), .fifo_data_w(fifo_w), .fifo_stat_in(fifo_in), .fifo_stat_out(fifo_out), .cavity_n(ncr), .cavity_half(half1), .cavity_cal(cal_on), .health_cfg_rep(h_rep), .health_cfg_prop(h_prop),
        .settle_phase(s_ph), .settle_ring(s_ri), .sym_cfg_r2(r2), .cal_mon_worst(b_worst), .lockdown_cfg(l_cfg), .lockdown_enroll(l_enr));
    function signed [12:0] place(input [5:0] k, input [4:0] h, input [7:0] s, input signed [12:0] m); reg signed [22:0] x; begin x = ($signed({9'b0, k}) - $signed({10'b0, h})) * $signed({1'b0, s}) + m; place = x[12:0]; end endfunction      // offset of setting k
    always @(posedge clk or negedge rst_n) if (!rst_n) begin st <= IDLE; sb <= SET; oven_ok <= 0; waiting <= 0; t <= 0; tr <= 0; steps <= 0; k <= 0; kf <= 0; best <= 0; best0 <= 0; best_m <= 16'hffff; worst_m <= 0; tam <= 2'b11; was <= 0; unfit <= 0; op_q <= 0; ring_off <= 0; mid <= 0; cav <= 0; b_start <= 0; b_nom <= 0; f_start <= 0; c_start <= 0; end
    else begin
        tam <= {tam[0], tamper_n}; was <= locked; b_start <= 0; b_nom <= 0; f_start <= 0; c_start <= 0;
        if (oven_on == 0) begin t <= 0; oven_ok <= 0; end else if (!oven_ok) begin t <= t + 1'b1; oven_ok <= t[21:6] >= ow; end
        case (st)
            IDLE: if (go && !refuse && op != 15) begin op_q <= op; cav <= 0; steps <= 0; ring_off <= 0; mid <= 0; waiting <= 0; worst_m <= 0; best0 <= 0; unfit <= 0; st <= (op == 1 || op == 2 || op == 6) ? OVEN : ENGINE; end
            OVEN: begin steps <= 0; if (oven_ok) st <= LOCK; end
            LOCK: if (locked) begin st <= op_q == 6 ? FINISH : cal_on ? CAL : SCAN; sb <= SET; waiting <= 0; k <= 0; best <= 0; best_m <= 16'hffff; b_nom <= 1; end else if (late) st <= FINISH; else if (pd_valid) steps <= steps + 1'b1;
            CAL: if (!waiting) begin b_start <= 1; waiting <= 1; end else if (b_done) begin waiting <= 0; st <= b_bad ? FINISH : SCAN; end
            SCAN: case (sb)
                SET: begin ring_off <= place(k, half, sstep, mid); tr <= 0; steps <= 0; sb <= STEADY; end
                STEADY: begin if (tr[13:6] < s_ri) tr <= tr + 1'b1; else if (locked) begin b_start <= 1; sb <= READ; end if (pd_valid && !locked) begin steps <= steps + 1'b1; if (late) st <= FINISH; end end
                READ: if (b_done) sb <= HAND;
                HAND: if (!waiting) begin if (!f_busy && !f_done) begin f_start <= 1; waiting <= 1; kf <= k; end end else if (f_load) begin waiting <= 0; k <= k + 1'b1; sb <= k == last ? LAST : SET; end
                default: if (scanned) begin
                    if (best_m > worst_m) worst_m <= best_m; if (cav == 0) best0 <= best; ring_off <= place({1'b0, best}, half, sstep, mid); if (cav == 0) mid <= place({1'b0, best}, half, sstep, mid); waiting <= 0; best_m <= 16'hffff;
                    if (bad_fit && !enr) unfit <= 1;
                    if (bad_fit && enr) st <= FINISH; else if (cav + 3'd1 == nc) st <= ENGINE; else begin cav <= cav + 1'b1; st <= OVEN; t <= 0; oven_ok <= 0; end end
            endcase
            ENGINE: if (!waiting) begin c_start <= 1; waiting <= 1; end else if (c_done) begin waiting <= 0; st <= FINISH; end
            default: begin st <= IDLE; ring_off <= 0; mid <= 0; end                                                                       // the laser does not stay where the helper data fitted best
        endcase
        if (better) begin best_m <= f_mis; best <= kf[4:0]; end
        if (zeroize && busy) st <= FINISH;
    end
endmodule
