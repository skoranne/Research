/* See billiard_key.h. */
#include "billiard_key.h"
#include <string.h>

#define FIELD(v, f) (((v) & f##_MSK) >> f##_POS)
#define TRY(x) do { bk_result r_ = (x); if (r_ != BK_OK) return r_; } while (0)

static void put32(uint8_t *p, uint32_t v) { p[0] = (uint8_t)(v >> 24); p[1] = (uint8_t)(v >> 16); p[2] = (uint8_t)(v >> 8); p[3] = (uint8_t)v; }
static uint32_t get32(const uint8_t *p) { return ((uint32_t)p[0] << 24) | ((uint32_t)p[1] << 16) | ((uint32_t)p[2] << 8) | p[3]; }

bk_result bk_write(bk_dev *d, uint8_t reg, uint32_t v) {
    uint8_t tx[5], rx[5];
    if (!d || !d->transfer || reg > 127) return BK_E_ARG;
    tx[0] = (uint8_t)(0x80u | reg); put32(tx + 1, v);
    return d->transfer(d->ctx, tx, rx, sizeof tx) ? BK_E_BUS : BK_OK;
}

bk_result bk_read(bk_dev *d, uint8_t reg, uint32_t *v) {
    uint8_t tx[6] = {0}, rx[6] = {0};
    if (!d || !d->transfer || !v || reg > 127) return BK_E_ARG;
    tx[0] = reg;
    if (d->transfer(d->ctx, tx, rx, sizeof tx)) return BK_E_BUS;
    *v = get32(rx + 2);
    return BK_OK;
}

/* Bytes left by a transfer that broke off would be hashed together with the next input: drop them. Command 0 does not exist; the chip refuses it and empties its input. */
static bk_result fifo_empty(bk_dev *d) {
    uint32_t w;
    TRY(bk_read(d, BK_FIFO_STAT, &w));
    if (FIELD(w, BK_FIFO_STAT_IN) == 0) return BK_OK;
    TRY(bk_write(d, BK_CMD, 0));
    TRY(bk_write(d, BK_ERR, 0xffffffffu));
    TRY(bk_write(d, BK_IRQ, 0xffffffffu));
    TRY(bk_read(d, BK_FIFO_STAT, &w));
    return FIELD(w, BK_FIFO_STAT_IN) == 0 ? BK_OK : BK_E_BUSY;
}

static bk_result fifo_put(bk_dev *d, const uint8_t *p, size_t n) {
    uint32_t in;
    TRY(fifo_empty(d));
    for (size_t i = 0; i < n; i += 4) {
        uint32_t w = 0;
        for (size_t k = 0; k < 4 && i + k < n; k++) w |= (uint32_t)p[i + k] << (8 * k);
        TRY(bk_write(d, BK_FIFO, w));
    }
    TRY(bk_read(d, BK_FIFO_STAT, &in));
    return FIELD(in, BK_FIFO_STAT_IN) == ((n + 3) & ~(size_t)3) ? BK_OK : BK_E_BUS;
}

static bk_result fifo_get(bk_dev *d, uint8_t *p, size_t n) {
    uint32_t w;
    TRY(bk_read(d, BK_FIFO_STAT, &w));
    if (FIELD(w, BK_FIFO_STAT_OUT) < n) return BK_E_LENGTH;
    for (size_t i = 0; i < n; i += 4) {
        TRY(bk_read(d, BK_FIFO, &w));
        for (size_t k = 0; k < 4 && i + k < n; k++) p[i + k] = (uint8_t)(w >> (8 * k));
    }
    return BK_OK;
}

static bk_result error_of(uint32_t e) {
    if (e & BK_ERR_TAMPER_MSK) return BK_E_TAMPER;
    if (e & BK_ERR_DENIED_MSK) return BK_E_DENIED;
    if (e & BK_ERR_BUSY_MSK) return BK_E_BUSY;
    if (e & BK_ERR_OPCODE_MSK) return BK_E_OPCODE;
    if (e & BK_ERR_NOKEY_MSK) return BK_E_NOKEY;
    if (e & BK_ERR_LOCK_TMO_MSK) return BK_E_LOCK;
    if (e & BK_ERR_MISFIT_MSK) return BK_E_MISFIT;
    if (e & BK_ERR_KEYCHECK_MSK) return BK_E_KEYCHECK;
    if (e & BK_ERR_HEALTH_MSK) return BK_E_HEALTH;
    if (e & BK_ERR_CAL_MSK) return BK_E_CAL;
    return e ? BK_E_BUS : BK_OK; /* bits this driver does not know */
}

bk_result bk_run(bk_dev *d, bk_op op) {
    uint32_t s, e, i, waited = 0, limit;
    if (!d) return BK_E_ARG;
    limit = d->timeout_us ? d->timeout_us : 100000u;
    TRY(bk_write(d, BK_ERR, 0xffffffffu));
    TRY(bk_write(d, BK_IRQ, 0xffffffffu));
    TRY(bk_write(d, BK_CMD, (uint32_t)op));
    for (;;) {
        TRY(bk_read(d, BK_IRQ, &i));
        TRY(bk_read(d, BK_STATUS, &s));
        if (!(s & BK_STATUS_BUSY_MSK) && ((i & (BK_IRQ_DONE_MSK | BK_IRQ_ERR_MSK)) || op == BK_OP_ZEROIZE)) break;
        if (waited >= limit) return BK_E_TIMEOUT;
        if (d->wait) d->wait(d->ctx, 100);
        waited += 100;
    }
    TRY(bk_read(d, BK_ERR, &e));
    return error_of(e);
}

bk_result bk_open(bk_dev *d) {
    uint32_t v;
    TRY(bk_read(d, BK_ID, &v));
    if (v != BK_ID_ID_RST) return BK_E_ID;
    TRY(bk_write(d, BK_ERR, 0xffffffffu));
    return bk_write(d, BK_IRQ, 0xffffffffu);
}

bk_result bk_enroll(bk_dev *d, uint8_t helper[BK_HELPER_MAX], size_t *n) {
    uint32_t w;
    if (!helper || !n) return BK_E_ARG;
    TRY(bk_run(d, BK_OP_ENROLL));
    TRY(bk_read(d, BK_FIFO_STAT, &w));
    w = FIELD(w, BK_FIFO_STAT_OUT);
    if (w == 0 || w > BK_HELPER_MAX) return BK_E_LENGTH;
    *n = w;
    return fifo_get(d, helper, w);
}

bk_result bk_keygen(bk_dev *d, const uint8_t *helper, size_t n) {
    uint32_t s;
    if (!helper || n == 0 || n > BK_HELPER_MAX || n % 4) return BK_E_ARG;
    TRY(fifo_put(d, helper, n));
    TRY(bk_run(d, BK_OP_KEYGEN));
    TRY(bk_read(d, BK_STATUS, &s));
    return s & BK_STATUS_KEY_VALID_MSK ? BK_OK : BK_E_NOKEY;
}

static bk_result mac(bk_dev *d, bk_op op, const uint8_t *p, size_t n, uint8_t out[32]) {
    if (!p || !out || n == 0 || n > BK_DATA_MAX) return BK_E_ARG;
    TRY(bk_write(d, BK_LEN, (uint32_t)n));
    TRY(fifo_put(d, p, n));
    TRY(bk_run(d, op));
    return fifo_get(d, out, 32);
}
bk_result bk_derive(bk_dev *d, const uint8_t *context, size_t n, uint8_t key[32]) { return mac(d, BK_OP_DERIVE, context, n, key); }
bk_result bk_auth(bk_dev *d, const uint8_t *challenge, size_t n, uint8_t tag[32]) { return mac(d, BK_OP_AUTH, challenge, n, tag); }

bk_result bk_random(bk_dev *d, uint8_t *out, size_t n) {
    if (!out || n == 0 || n > BK_DATA_MAX) return BK_E_ARG;
    TRY(bk_write(d, BK_LEN, (uint32_t)n));
    TRY(bk_run(d, BK_OP_RANDOM));
    return fifo_get(d, out, n);
}

bk_result bk_selftest(bk_dev *d) { return bk_run(d, BK_OP_SELFTEST); }

bk_result bk_zeroize(bk_dev *d) {
    uint32_t s;
    TRY(bk_run(d, BK_OP_ZEROIZE));
    TRY(bk_read(d, BK_STATUS, &s));
    return s & BK_STATUS_KEY_VALID_MSK ? BK_E_TIMEOUT : BK_OK;
}

bk_result bk_lockdown(bk_dev *d, int freeze_settings, int forbid_enroll) {
    uint32_t want = (freeze_settings ? BK_LOCKDOWN_CFG_MSK : 0u) | (forbid_enroll ? BK_LOCKDOWN_ENROLL_MSK : 0u), v;
    TRY(bk_write(d, BK_LOCKDOWN, want));
    TRY(bk_read(d, BK_LOCKDOWN, &v));
    return (v & want) == want ? BK_OK : BK_E_BUS;
}

const char *bk_text(bk_result r) {
    static const char *const t[] = {"ok", "bad argument", "bus error", "wrong chip identification", "timeout", "busy", "unknown command", "laser did not lock", "reading does not fit the helper data",
        "key check failed", "random source failed its health test", "no key", "tamper alarm, key erased", "refused", "unexpected length", "phase heater not calibrated or no light"};
    return (r <= 0 && r >= BK_E_CAL) ? t[-r] : "?";
}
