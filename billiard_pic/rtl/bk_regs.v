// Written by billiard_pic/asic/gen_regs.jl from regs.toml; do not edit.
module bk_regs (
    input clk, input rst_n, input we, input re, input [6:0] addr, input [31:0] wdata, output reg [31:0] rdata,
    output reg ctrl_lock,
    output reg ctrl_laser,
    output reg ctrl_oven,
    output reg [3:0] cmd_op,
    output reg cmd_op_stb,
    input [1:0] status_cav,
    input [2:0] status_state,
    input status_key_valid,
    input status_locked,
    input status_oven_ok,
    input status_busy,
    input status_ready,
    output reg err_cal,
    input err_cal_set,
    output reg err_denied,
    input err_denied_set,
    output reg err_tamper,
    input err_tamper_set,
    output reg err_nokey,
    input err_nokey_set,
    output reg err_health,
    input err_health_set,
    output reg err_keycheck,
    input err_keycheck_set,
    output reg err_misfit,
    input err_misfit_set,
    output reg err_lock_tmo,
    input err_lock_tmo_set,
    output reg err_opcode,
    input err_opcode_set,
    output reg err_busy,
    input err_busy_set,
    output reg irq_unlock,
    input irq_unlock_set,
    output reg irq_err,
    input irq_err_set,
    output reg irq_done,
    input irq_done_set,
    output reg [2:0] irq_en_en,
    output reg [15:0] oven_set_wait,
    output reg [11:0] oven_set_temp,
    output reg [11:0] ring_set_temp,
    input [11:0] temp_mon_ring,
    input [11:0] temp_mon_oven,
    output reg [7:0] lock_cfg_count,
    output reg [7:0] lock_cfg_window,
    output reg [3:0] lock_cfg_shift,
    output reg [12:0] lock_trim_pmin,
    output reg [12:0] lock_trim_trim,
    output reg [15:0] lock_start_tmo,
    output reg [15:0] lock_start_code,
    input [15:0] lock_mon_code,
    input [11:0] pd_mon_thru,
    input [11:0] pd_mon_drop,
    output reg [15:0] scan_max,
    output reg [4:0] scan_half,
    output reg [7:0] scan_step,
    input [15:0] scan_mon_misfit,
    input [4:0] scan_mon_best,
    output reg [9:0] frames_n,
    output reg [8:0] len_n,
    input [31:0] fifo_data,
    output fifo_data_we,
    output fifo_data_re,
    output [31:0] fifo_data_w,
    input [9:0] fifo_stat_out,
    input [9:0] fifo_stat_in,
    output reg cavity_cal,
    output reg [4:0] cavity_half,
    output reg [2:0] cavity_n,
    output reg [9:0] health_cfg_prop,
    output reg [9:0] health_cfg_rep,
    output reg [7:0] settle_ring,
    output reg [7:0] settle_phase,
    output reg [17:0] sym_cfg_r2,
    input [15:0] cal_mon_worst,
    output reg lockdown_enroll,
    output reg lockdown_cfg);
    wire [31:0] r_id = {32'd1112223794};
    wire [31:0] r_ctrl = {29'd0, ctrl_lock, ctrl_laser, ctrl_oven};
    wire [31:0] r_cmd = {28'd0, 4'd0};
    wire [31:0] r_status = {18'd0, status_cav, 1'd0, status_state, 3'd0, status_key_valid, status_locked, status_oven_ok, status_busy, status_ready};
    wire [31:0] r_err = {22'd0, err_cal, err_denied, err_tamper, err_nokey, err_health, err_keycheck, err_misfit, err_lock_tmo, err_opcode, err_busy};
    wire [31:0] r_irq = {29'd0, irq_unlock, irq_err, irq_done};
    wire [31:0] r_irq_en = {29'd0, irq_en_en};
    wire [31:0] r_oven_set = {oven_set_wait, 4'd0, oven_set_temp};
    wire [31:0] r_ring_set = {20'd0, ring_set_temp};
    wire [31:0] r_temp_mon = {4'd0, temp_mon_ring, 4'd0, temp_mon_oven};
    wire [31:0] r_lock_cfg = {8'd0, lock_cfg_count, lock_cfg_window, 4'd0, lock_cfg_shift};
    wire [31:0] r_lock_trim = {3'd0, lock_trim_pmin, 3'd0, lock_trim_trim};
    wire [31:0] r_lock_start = {lock_start_tmo, lock_start_code};
    wire [31:0] r_lock_mon = {16'd0, lock_mon_code};
    wire [31:0] r_pd_mon = {4'd0, pd_mon_thru, 4'd0, pd_mon_drop};
    wire [31:0] r_scan = {scan_max, 3'd0, scan_half, scan_step};
    wire [31:0] r_scan_mon = {scan_mon_misfit, 11'd0, scan_mon_best};
    wire [31:0] r_frames = {22'd0, frames_n};
    wire [31:0] r_len = {23'd0, len_n};
    assign fifo_data_we = we && addr == 7'h15, fifo_data_re = re && addr == 7'h15, fifo_data_w = wdata;
    wire [31:0] r_fifo = {fifo_data};
    wire [31:0] r_fifo_stat = {6'd0, fifo_stat_out, 6'd0, fifo_stat_in};
    wire [31:0] r_cavity = {15'd0, cavity_cal, 3'd0, cavity_half, 5'd0, cavity_n};
    wire [31:0] r_health_cfg = {6'd0, health_cfg_prop, 6'd0, health_cfg_rep};
    wire [31:0] r_settle = {16'd0, settle_ring, settle_phase};
    wire [31:0] r_sym_cfg = {14'd0, sym_cfg_r2};
    wire [31:0] r_cal_mon = {16'd0, cal_mon_worst};
    wire [31:0] r_lockdown = {30'd0, lockdown_enroll, lockdown_cfg};
    always @* case (addr)
        7'h00: rdata = r_id;
        7'h01: rdata = r_ctrl;
        7'h02: rdata = r_cmd;
        7'h03: rdata = r_status;
        7'h04: rdata = r_err;
        7'h05: rdata = r_irq;
        7'h06: rdata = r_irq_en;
        7'h08: rdata = r_oven_set;
        7'h09: rdata = r_ring_set;
        7'h0a: rdata = r_temp_mon;
        7'h0c: rdata = r_lock_cfg;
        7'h0d: rdata = r_lock_trim;
        7'h0e: rdata = r_lock_start;
        7'h0f: rdata = r_lock_mon;
        7'h10: rdata = r_pd_mon;
        7'h11: rdata = r_scan;
        7'h12: rdata = r_scan_mon;
        7'h13: rdata = r_frames;
        7'h14: rdata = r_len;
        7'h15: rdata = r_fifo;
        7'h16: rdata = r_fifo_stat;
        7'h17: rdata = r_cavity;
        7'h18: rdata = r_health_cfg;
        7'h19: rdata = r_settle;
        7'h1a: rdata = r_sym_cfg;
        7'h1b: rdata = r_cal_mon;
        7'h1c: rdata = r_lockdown;
        default: rdata = 32'd0;
    endcase
    always @(posedge clk or negedge rst_n) if (!rst_n) begin
        ctrl_lock <= 1'd0;
        ctrl_laser <= 1'd0;
        ctrl_oven <= 1'd0;
        cmd_op <= 4'd0;
        cmd_op_stb <= 1'b0;
        err_cal <= 1'd0;
        err_denied <= 1'd0;
        err_tamper <= 1'd0;
        err_nokey <= 1'd0;
        err_health <= 1'd0;
        err_keycheck <= 1'd0;
        err_misfit <= 1'd0;
        err_lock_tmo <= 1'd0;
        err_opcode <= 1'd0;
        err_busy <= 1'd0;
        irq_unlock <= 1'd0;
        irq_err <= 1'd0;
        irq_done <= 1'd0;
        irq_en_en <= 3'd0;
        oven_set_wait <= 16'd1172;
        oven_set_temp <= 12'd2720;
        ring_set_temp <= 12'd2720;
        lock_cfg_count <= 8'd64;
        lock_cfg_window <= 8'd26;
        lock_cfg_shift <= 4'd4;
        lock_trim_pmin <= 13'd64;
        lock_trim_trim <= 13'd0;
        lock_start_tmo <= 16'd4096;
        lock_start_code <= 16'd32768;
        scan_max <= 16'd1966;
        scan_half <= 5'd10;
        scan_step <= 8'd40;
        frames_n <= 10'd400;
        len_n <= 9'd32;
        cavity_cal <= 1'd1;
        cavity_half <= 5'd2;
        cavity_n <= 3'd4;
        health_cfg_prop <= 10'd177;
        health_cfg_rep <= 10'd11;
        settle_ring <= 8'd24;
        settle_phase <= 8'd33;
        sym_cfg_r2 <= 18'd5678;
        lockdown_enroll <= 1'd0;
        lockdown_cfg <= 1'd0;
    end else begin
        if (we && addr == 7'h01) ctrl_lock <= wdata[2];
        if (we && addr == 7'h01) ctrl_laser <= wdata[1];
        if (we && addr == 7'h01) ctrl_oven <= wdata[0];
        cmd_op_stb <= we && addr == 7'h02; if (we && addr == 7'h02) cmd_op <= wdata[3:0];
        err_cal <= (err_cal & ~((we && addr == 7'h04) ? wdata[9] : 1'd0)) | err_cal_set;
        err_denied <= (err_denied & ~((we && addr == 7'h04) ? wdata[8] : 1'd0)) | err_denied_set;
        err_tamper <= (err_tamper & ~((we && addr == 7'h04) ? wdata[7] : 1'd0)) | err_tamper_set;
        err_nokey <= (err_nokey & ~((we && addr == 7'h04) ? wdata[6] : 1'd0)) | err_nokey_set;
        err_health <= (err_health & ~((we && addr == 7'h04) ? wdata[5] : 1'd0)) | err_health_set;
        err_keycheck <= (err_keycheck & ~((we && addr == 7'h04) ? wdata[4] : 1'd0)) | err_keycheck_set;
        err_misfit <= (err_misfit & ~((we && addr == 7'h04) ? wdata[3] : 1'd0)) | err_misfit_set;
        err_lock_tmo <= (err_lock_tmo & ~((we && addr == 7'h04) ? wdata[2] : 1'd0)) | err_lock_tmo_set;
        err_opcode <= (err_opcode & ~((we && addr == 7'h04) ? wdata[1] : 1'd0)) | err_opcode_set;
        err_busy <= (err_busy & ~((we && addr == 7'h04) ? wdata[0] : 1'd0)) | err_busy_set;
        irq_unlock <= (irq_unlock & ~((we && addr == 7'h05) ? wdata[2] : 1'd0)) | irq_unlock_set;
        irq_err <= (irq_err & ~((we && addr == 7'h05) ? wdata[1] : 1'd0)) | irq_err_set;
        irq_done <= (irq_done & ~((we && addr == 7'h05) ? wdata[0] : 1'd0)) | irq_done_set;
        if (we && addr == 7'h06) irq_en_en <= wdata[2:0];
        if (we && addr == 7'h08 && !lockdown_cfg) oven_set_wait <= wdata[31:16];
        if (we && addr == 7'h08 && !lockdown_cfg) oven_set_temp <= wdata[11:0];
        if (we && addr == 7'h09 && !lockdown_cfg) ring_set_temp <= wdata[11:0];
        if (we && addr == 7'h0c && !lockdown_cfg) lock_cfg_count <= wdata[23:16];
        if (we && addr == 7'h0c && !lockdown_cfg) lock_cfg_window <= wdata[15:8];
        if (we && addr == 7'h0c && !lockdown_cfg) lock_cfg_shift <= wdata[3:0];
        if (we && addr == 7'h0d && !lockdown_cfg) lock_trim_pmin <= wdata[28:16];
        if (we && addr == 7'h0d && !lockdown_cfg) lock_trim_trim <= wdata[12:0];
        if (we && addr == 7'h0e && !lockdown_cfg) lock_start_tmo <= wdata[31:16];
        if (we && addr == 7'h0e && !lockdown_cfg) lock_start_code <= wdata[15:0];
        if (we && addr == 7'h11 && !lockdown_cfg) scan_max <= wdata[31:16];
        if (we && addr == 7'h11 && !lockdown_cfg) scan_half <= wdata[12:8];
        if (we && addr == 7'h11 && !lockdown_cfg) scan_step <= wdata[7:0];
        if (we && addr == 7'h13 && !lockdown_cfg) frames_n <= wdata[9:0];
        if (we && addr == 7'h14) len_n <= wdata[8:0];
        if (we && addr == 7'h17 && !lockdown_cfg) cavity_cal <= wdata[16];
        if (we && addr == 7'h17 && !lockdown_cfg) cavity_half <= wdata[12:8];
        if (we && addr == 7'h17 && !lockdown_cfg) cavity_n <= wdata[2:0];
        if (we && addr == 7'h18 && !lockdown_cfg) health_cfg_prop <= wdata[25:16];
        if (we && addr == 7'h18 && !lockdown_cfg) health_cfg_rep <= wdata[9:0];
        if (we && addr == 7'h19 && !lockdown_cfg) settle_ring <= wdata[15:8];
        if (we && addr == 7'h19 && !lockdown_cfg) settle_phase <= wdata[7:0];
        if (we && addr == 7'h1a && !lockdown_cfg) sym_cfg_r2 <= wdata[17:0];
        if (we && addr == 7'h1c) lockdown_enroll <= lockdown_enroll | wdata[1];
        if (we && addr == 7'h1c) lockdown_cfg <= lockdown_cfg | wdata[0];
    end
endmodule
