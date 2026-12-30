/* Programming interface of the billiard device key chip over SPI. PROPOSED: no chip exists; tested against the Julia model in model.jl (julia/MetaFD/test/t_billiard_asic.jl).
 * C99, no allocation, no global state. The key never leaves the chip: callers get helper data, derived keys, authentication codes and random bytes. */
#ifndef BILLIARD_KEY_H
#define BILLIARD_KEY_H
#include <stddef.h>
#include <stdint.h>
#include "billiard_key_regs.h"
#ifdef __cplusplus
extern "C" {
#endif

#define BK_HELPER_MAX 512u /* bytes of helper data, always a multiple of 4 */
#define BK_DATA_MAX 256u   /* bytes of context, challenge or random data per call */

typedef enum {
    BK_OK = 0, BK_E_ARG = -1, BK_E_BUS = -2, BK_E_ID = -3, BK_E_TIMEOUT = -4, BK_E_BUSY = -5, BK_E_OPCODE = -6, BK_E_LOCK = -7, BK_E_MISFIT = -8,
    BK_E_KEYCHECK = -9, BK_E_HEALTH = -10, BK_E_NOKEY = -11, BK_E_TAMPER = -12, BK_E_DENIED = -13, BK_E_LENGTH = -14,
    BK_E_CAL = -15
} bk_result;

typedef enum { BK_OP_ENROLL = 1, BK_OP_KEYGEN = 2, BK_OP_DERIVE = 3, BK_OP_AUTH = 4, BK_OP_RANDOM = 5, BK_OP_LOCK = 6, BK_OP_SELFTEST = 7, BK_OP_ZEROIZE = 15 } bk_op;

typedef struct {
    int (*transfer)(void *ctx, const uint8_t *tx, uint8_t *rx, size_t n); /* one SPI frame, mode 0, CS_N low for n bytes; 0 = success */
    void (*wait)(void *ctx, uint32_t us);                                 /* sleep, or wait for IRQ_N, at most us microseconds */
    void *ctx;
    uint32_t timeout_us;                                                  /* per command; 0 = 100000 */
} bk_dev;

bk_result bk_open(bk_dev *d);                                                          /* checks ID, clears old flags */
bk_result bk_enroll(bk_dev *d, uint8_t helper[BK_HELPER_MAX], size_t *n);              /* once per chip; store the helper data anywhere, it is public */
bk_result bk_keygen(bk_dev *d, const uint8_t *helper, size_t n);                       /* after each power-up: the key is made again inside the chip. Once bk_lockdown has frozen
                                                                                           the settings, a reading that does not fit gives BK_E_KEYCHECK, not BK_E_MISFIT, and
                                                                                           SCAN_MON stays 0: the misfit of helper data that gave no key is not told */
bk_result bk_derive(bk_dev *d, const uint8_t *context, size_t n, uint8_t key[32]);     /* HMAC-SHA-256 of a context, for use outside */
bk_result bk_auth(bk_dev *d, const uint8_t *challenge, size_t n, uint8_t tag[32]);     /* answer to a challenge */
bk_result bk_random(bk_dev *d, uint8_t *out, size_t n);
bk_result bk_selftest(bk_dev *d);
bk_result bk_zeroize(bk_dev *d);                                                       /* erases the key; the helper data stay valid */
bk_result bk_lockdown(bk_dev *d, int freeze_settings, int forbid_enroll);              /* until the next reset */
bk_result bk_read(bk_dev *d, uint8_t reg, uint32_t *v);
bk_result bk_write(bk_dev *d, uint8_t reg, uint32_t v);
bk_result bk_run(bk_dev *d, bk_op op);                                                 /* starts a command, waits, turns ERR into a result */
const char *bk_text(bk_result r);

/* Names of all registers and fields, for tools and logs; optional, in billiard_key_map.c (written by gen_regs.jl). */
typedef struct { const char *reg, *field, *access, *desc; uint8_t addr, hi, lo; uint32_t reset; } bk_field;
extern const bk_field bk_map[];
extern const size_t bk_map_len;
#ifdef __cplusplus
}
#endif
#endif
