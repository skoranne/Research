/* Written by billiard_pic/asic/gen_regs.jl from regs.toml; do not edit. Proposed register map, no chip exists. */
#ifndef BILLIARD_KEY_REGS_H
#define BILLIARD_KEY_REGS_H

/* Identification */
#define BK_ID 0x00u
#define BK_ID_ID_POS 0u
#define BK_ID_ID_MSK 0xffffffffu
#define BK_ID_ID_RST 0x424b3032u

/* Switches of the analog parts; the sequencer turns them on by itself during a command */
#define BK_CTRL 0x01u
#define BK_CTRL_OVEN_POS 0u
#define BK_CTRL_OVEN_MSK 0x00000001u
#define BK_CTRL_OVEN_RST 0x0u
#define BK_CTRL_LASER_POS 1u
#define BK_CTRL_LASER_MSK 0x00000002u
#define BK_CTRL_LASER_RST 0x0u
#define BK_CTRL_LOCK_POS 2u
#define BK_CTRL_LOCK_MSK 0x00000004u
#define BK_CTRL_LOCK_RST 0x0u

/* Starts a command; ignored with ERR.BUSY while STATUS.BUSY is set */
#define BK_CMD 0x02u
#define BK_CMD_OP_POS 0u
#define BK_CMD_OP_MSK 0x0000000fu
#define BK_CMD_OP_RST 0x0u

/* State */
#define BK_STATUS 0x03u
#define BK_STATUS_READY_POS 0u
#define BK_STATUS_READY_MSK 0x00000001u
#define BK_STATUS_READY_RST 0x0u
#define BK_STATUS_BUSY_POS 1u
#define BK_STATUS_BUSY_MSK 0x00000002u
#define BK_STATUS_BUSY_RST 0x0u
#define BK_STATUS_OVEN_OK_POS 2u
#define BK_STATUS_OVEN_OK_MSK 0x00000004u
#define BK_STATUS_OVEN_OK_RST 0x0u
#define BK_STATUS_LOCKED_POS 3u
#define BK_STATUS_LOCKED_MSK 0x00000008u
#define BK_STATUS_LOCKED_RST 0x0u
#define BK_STATUS_KEY_VALID_POS 4u
#define BK_STATUS_KEY_VALID_MSK 0x00000010u
#define BK_STATUS_KEY_VALID_RST 0x0u
#define BK_STATUS_STATE_POS 8u
#define BK_STATUS_STATE_MSK 0x00000700u
#define BK_STATUS_STATE_RST 0x0u
#define BK_STATUS_CAV_POS 12u
#define BK_STATUS_CAV_MSK 0x00003000u
#define BK_STATUS_CAV_RST 0x0u

/* Errors; any bit also sets IRQ.ERR */
#define BK_ERR 0x04u
#define BK_ERR_BUSY_POS 0u
#define BK_ERR_BUSY_MSK 0x00000001u
#define BK_ERR_BUSY_RST 0x0u
#define BK_ERR_OPCODE_POS 1u
#define BK_ERR_OPCODE_MSK 0x00000002u
#define BK_ERR_OPCODE_RST 0x0u
#define BK_ERR_LOCK_TMO_POS 2u
#define BK_ERR_LOCK_TMO_MSK 0x00000004u
#define BK_ERR_LOCK_TMO_RST 0x0u
#define BK_ERR_MISFIT_POS 3u
#define BK_ERR_MISFIT_MSK 0x00000008u
#define BK_ERR_MISFIT_RST 0x0u
#define BK_ERR_KEYCHECK_POS 4u
#define BK_ERR_KEYCHECK_MSK 0x00000010u
#define BK_ERR_KEYCHECK_RST 0x0u
#define BK_ERR_HEALTH_POS 5u
#define BK_ERR_HEALTH_MSK 0x00000020u
#define BK_ERR_HEALTH_RST 0x0u
#define BK_ERR_NOKEY_POS 6u
#define BK_ERR_NOKEY_MSK 0x00000040u
#define BK_ERR_NOKEY_RST 0x0u
#define BK_ERR_TAMPER_POS 7u
#define BK_ERR_TAMPER_MSK 0x00000080u
#define BK_ERR_TAMPER_RST 0x0u
#define BK_ERR_DENIED_POS 8u
#define BK_ERR_DENIED_MSK 0x00000100u
#define BK_ERR_DENIED_RST 0x0u
#define BK_ERR_CAL_POS 9u
#define BK_ERR_CAL_MSK 0x00000200u
#define BK_ERR_CAL_RST 0x0u

/* Interrupt flags; IRQ_N is low while a flag and its enable bit are set */
#define BK_IRQ 0x05u
#define BK_IRQ_DONE_POS 0u
#define BK_IRQ_DONE_MSK 0x00000001u
#define BK_IRQ_DONE_RST 0x0u
#define BK_IRQ_ERR_POS 1u
#define BK_IRQ_ERR_MSK 0x00000002u
#define BK_IRQ_ERR_RST 0x0u
#define BK_IRQ_UNLOCK_POS 2u
#define BK_IRQ_UNLOCK_MSK 0x00000004u
#define BK_IRQ_UNLOCK_RST 0x0u

/* Interrupt enable */
#define BK_IRQ_EN 0x06u
#define BK_IRQ_EN_EN_POS 0u
#define BK_IRQ_EN_EN_MSK 0x00000007u
#define BK_IRQ_EN_EN_RST 0x0u

/* Temperature of the cavity while a key is read */
#define BK_OVEN_SET 0x08u
#define BK_OVEN_SET_TEMP_POS 0u
#define BK_OVEN_SET_TEMP_MSK 0x00000fffu
#define BK_OVEN_SET_TEMP_RST 0xaa0u
#define BK_OVEN_SET_WAIT_POS 16u
#define BK_OVEN_SET_WAIT_MSK 0xffff0000u
#define BK_OVEN_SET_WAIT_RST 0x494u

/* Temperature of the reference ring */
#define BK_RING_SET 0x09u
#define BK_RING_SET_TEMP_POS 0u
#define BK_RING_SET_TEMP_MSK 0x00000fffu
#define BK_RING_SET_TEMP_RST 0xaa0u

/* Measured temperatures */
#define BK_TEMP_MON 0x0au
#define BK_TEMP_MON_OVEN_POS 0u
#define BK_TEMP_MON_OVEN_MSK 0x00000fffu
#define BK_TEMP_MON_OVEN_RST 0x0u
#define BK_TEMP_MON_RING_POS 16u
#define BK_TEMP_MON_RING_MSK 0x0fff0000u
#define BK_TEMP_MON_RING_RST 0x0u

/* Laser lock */
#define BK_LOCK_CFG 0x0cu
#define BK_LOCK_CFG_SHIFT_POS 0u
#define BK_LOCK_CFG_SHIFT_MSK 0x0000000fu
#define BK_LOCK_CFG_SHIFT_RST 0x4u
#define BK_LOCK_CFG_WINDOW_POS 8u
#define BK_LOCK_CFG_WINDOW_MSK 0x0000ff00u
#define BK_LOCK_CFG_WINDOW_RST 0x1au
#define BK_LOCK_CFG_COUNT_POS 16u
#define BK_LOCK_CFG_COUNT_MSK 0x00ff0000u
#define BK_LOCK_CFG_COUNT_RST 0x40u

/* Offset of the lock point and least light */
#define BK_LOCK_TRIM 0x0du
#define BK_LOCK_TRIM_TRIM_POS 0u
#define BK_LOCK_TRIM_TRIM_MSK 0x00001fffu
#define BK_LOCK_TRIM_TRIM_RST 0x0u
#define BK_LOCK_TRIM_PMIN_POS 16u
#define BK_LOCK_TRIM_PMIN_MSK 0x1fff0000u
#define BK_LOCK_TRIM_PMIN_RST 0x40u

/* Tuning at the start of a lock, and time limit */
#define BK_LOCK_START 0x0eu
#define BK_LOCK_START_CODE_POS 0u
#define BK_LOCK_START_CODE_MSK 0x0000ffffu
#define BK_LOCK_START_CODE_RST 0x8000u
#define BK_LOCK_START_TMO_POS 16u
#define BK_LOCK_START_TMO_MSK 0xffff0000u
#define BK_LOCK_START_TMO_RST 0x1000u

/* Loop monitor; reads 0 while a command runs after LOCKDOWN.CFG */
#define BK_LOCK_MON 0x0fu
#define BK_LOCK_MON_CODE_POS 0u
#define BK_LOCK_MON_CODE_MSK 0x0000ffffu
#define BK_LOCK_MON_CODE_RST 0x0u

/* Diodes of the ring; read 0 while a command runs after LOCKDOWN.CFG */
#define BK_PD_MON 0x10u
#define BK_PD_MON_DROP_POS 0u
#define BK_PD_MON_DROP_MSK 0x00000fffu
#define BK_PD_MON_DROP_RST 0x0u
#define BK_PD_MON_THRU_POS 16u
#define BK_PD_MON_THRU_MSK 0x0fff0000u
#define BK_PD_MON_THRU_RST 0x0u

/* Fine step of the laser; it goes through 2 HALF + 1 settings around the lock point and stays where the misfit to the helper data is smallest */
#define BK_SCAN 0x11u
#define BK_SCAN_STEP_POS 0u
#define BK_SCAN_STEP_MSK 0x000000ffu
#define BK_SCAN_STEP_RST 0x28u
#define BK_SCAN_HALF_POS 8u
#define BK_SCAN_HALF_MSK 0x00001f00u
#define BK_SCAN_HALF_RST 0xau
#define BK_SCAN_MAX_POS 16u
#define BK_SCAN_MAX_MSK 0xffff0000u
#define BK_SCAN_MAX_RST 0x7aeu

/* Result of KEYGEN, set back to 0 by the next command; shows how well the chip fits, not the key. After LOCKDOWN.CFG it reads 0 unless KEYGEN made a key */
#define BK_SCAN_MON 0x12u
#define BK_SCAN_MON_BEST_POS 0u
#define BK_SCAN_MON_BEST_MSK 0x0000001fu
#define BK_SCAN_MON_BEST_RST 0x0u
#define BK_SCAN_MON_MISFIT_POS 16u
#define BK_SCAN_MON_MISFIT_MSK 0xffff0000u
#define BK_SCAN_MON_MISFIT_RST 0x0u

/* Averaging */
#define BK_FRAMES 0x13u
#define BK_FRAMES_N_POS 0u
#define BK_FRAMES_N_MSK 0x000003ffu
#define BK_FRAMES_N_RST 0x190u

/* Bytes for RANDOM; bytes of context or challenge in the FIFO for DERIVE and AUTH */
#define BK_LEN 0x14u
#define BK_LEN_N_POS 0u
#define BK_LEN_N_MSK 0x000001ffu
#define BK_LEN_N_RST 0x20u

/* Data port, 4 bytes per access, first byte in bits 7:0. Never carries readings, grid numbers or the key */
#define BK_FIFO 0x15u
#define BK_FIFO_DATA_POS 0u
#define BK_FIFO_DATA_MSK 0xffffffffu
#define BK_FIFO_DATA_RST 0x0u

/* Bytes in the FIFO */
#define BK_FIFO_STAT 0x16u
#define BK_FIFO_STAT_IN_POS 0u
#define BK_FIFO_STAT_IN_MSK 0x000003ffu
#define BK_FIFO_STAT_IN_RST 0x0u
#define BK_FIFO_STAT_OUT_POS 16u
#define BK_FIFO_STAT_OUT_MSK 0x03ff0000u
#define BK_FIFO_STAT_OUT_RST 0x0u

/* Cavities that make the key */
#define BK_CAVITY 0x17u
#define BK_CAVITY_N_POS 0u
#define BK_CAVITY_N_MSK 0x00000007u
#define BK_CAVITY_N_RST 0x4u
#define BK_CAVITY_HALF_POS 8u
#define BK_CAVITY_HALF_MSK 0x00001f00u
#define BK_CAVITY_HALF_RST 0x2u
#define BK_CAVITY_CAL_POS 16u
#define BK_CAVITY_CAL_MSK 0x00010000u
#define BK_CAVITY_CAL_RST 0x1u

/* Limits of the SP 800-90B health tests, for all ten readings */
#define BK_HEALTH_CFG 0x18u
#define BK_HEALTH_CFG_REP_POS 0u
#define BK_HEALTH_CFG_REP_MSK 0x000003ffu
#define BK_HEALTH_CFG_REP_RST 0xbu
#define BK_HEALTH_CFG_PROP_POS 16u
#define BK_HEALTH_CFG_PROP_MSK 0x03ff0000u
#define BK_HEALTH_CFG_PROP_RST 0xb1u

/* Waiting times, units of 64 clocks */
#define BK_SETTLE 0x19u
#define BK_SETTLE_PHASE_POS 0u
#define BK_SETTLE_PHASE_MSK 0x000000ffu
#define BK_SETTLE_PHASE_RST 0x21u
#define BK_SETTLE_RING_POS 8u
#define BK_SETTLE_RING_MSK 0x0000ff00u
#define BK_SETTLE_RING_RST 0x18u

/* Symbols of the random source */
#define BK_SYM_CFG 0x1au
#define BK_SYM_CFG_R2_POS 0u
#define BK_SYM_CFG_R2_MSK 0x0003ffffu
#define BK_SYM_CFG_R2_RST 0x162eu

/* Result of the last heater calibration */
#define BK_CAL_MON 0x1bu
#define BK_CAL_MON_WORST_POS 0u
#define BK_CAL_MON_WORST_MSK 0x0000ffffu
#define BK_CAL_MON_WORST_RST 0x0u

/* One-way switches, cleared by a reset only */
#define BK_LOCKDOWN 0x1cu
#define BK_LOCKDOWN_CFG_POS 0u
#define BK_LOCKDOWN_CFG_MSK 0x00000001u
#define BK_LOCKDOWN_CFG_RST 0x0u
#define BK_LOCKDOWN_ENROLL_POS 1u
#define BK_LOCKDOWN_ENROLL_MSK 0x00000002u
#define BK_LOCKDOWN_ENROLL_RST 0x0u

#endif
