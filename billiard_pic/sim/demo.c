/* Example program for billiard_key.h, run against the simulated device: a lock (this program, the "host") and the key chip in a tool or cartridge.
 *   demo CMD_PIPE RSP_PIPE [full]     exit code 0 if every step gave the expected result; without `full` fewer steps with one cavity
 * The host knows the answers of the chip to a few challenges from the day of enrolment and never sees the key. */
#include "../asic/billiard_key.h"
#include "pipe_spi.h"
#include <string.h>
static pipe_spi bus; static bk_dev dev = {pipe_transfer, pipe_wait, &bus, 0}; static int bad = 0;
static void note(const char *what, bk_result got, bk_result want, int extra) {
    double us, mj; long clk; static double mj0 = 0; uint32_t m = 0, k = 0, e = 0; int ok = got == want && extra;
    bk_read(&dev, BK_SCAN_MON, &m); bk_read(&dev, BK_CAL_MON, &k); bk_read(&dev, BK_ERR, &e); if (pipe_meter(&bus, &us, &mj, &clk)) { bad++; return; }
    printf("%-44s %-4s %s | %.3f ms, %.2f mJ | setting %u, misfit %.4f, heater %.2f %%, ERR %03x\n", what, ok ? "ok" : "BAD", bk_text(got), clk / 5e4, mj - mj0, (unsigned)(m & 31u), (m >> 16) / 65536.0, (k & 0xffffu) / 655.36, (unsigned)e); fflush(stdout); mj0 = mj; bad += !ok;
}
static void setup(int full) { /* after each reset; the short run reads one cavity in seven settings */
    if (!full) { bk_write(&dev, BK_CAVITY, (1u << BK_CAVITY_N_POS) | (1u << BK_CAVITY_CAL_POS)); bk_write(&dev, BK_SCAN, 40u | (3u << BK_SCAN_HALF_POS) | (1966u << BK_SCAN_MAX_POS)); }
}
int main(int argc, char **argv) {
    uint8_t helper[BK_HELPER_MAX], broken[BK_HELPER_MAX], tag[32], again[32], secret[32], rnd[64]; size_t n = 0, m = 0; bk_result r; const uint8_t challenge[] = "open door 7, 2026-12-28 16:00"; int full = argc > 3;
    if (argc < 3 || pipe_open(&bus, argv[1], argv[2])) return 2;
    note("open", bk_open(&dev), BK_OK, 1);
    setup(full); note("self-test", bk_selftest(&dev), BK_OK, 1);
    r = bk_enroll(&dev, helper, &n); note("enrol at 25 C", r, BK_OK, n > 40); printf("helper data: %u bytes\n", (unsigned)n);
    r = bk_auth(&dev, challenge, sizeof challenge - 1, tag); note("answer of the day of enrolment", r, BK_OK, 1);
    r = bk_derive(&dev, (const uint8_t *)"disk", 4, secret); note("derived key", r, BK_OK, memcmp(secret, tag, 32) != 0);
    pipe_do(&bus, "P"); bk_open(&dev); setup(full); note("answer after power-up without the key", bk_auth(&dev, challenge, sizeof challenge - 1, again), BK_E_NOKEY, 1);
    pipe_do(&bus, "A 85"); r = bk_keygen(&dev, helper, n); note("key again at 85 C", r, BK_OK, 1);
    r = bk_auth(&dev, challenge, sizeof challenge - 1, again); note("same answer", r, BK_OK, memcmp(tag, again, 32) == 0);
    if (full) {
        pipe_do(&bus, "A -40"); pipe_do(&bus, "P"); r = bk_keygen(&dev, helper, n); note("key again at -40 C", r, BK_OK, 1);
        r = bk_auth(&dev, challenge, sizeof challenge - 1, again); note("same answer", r, BK_OK, memcmp(tag, again, 32) == 0);
        pipe_do(&bus, "A 25"); memcpy(broken, helper, n); broken[20] ^= 1; note("helper data changed by one bit", bk_keygen(&dev, broken, n), BK_E_KEYCHECK, 1);
        r = bk_random(&dev, rnd, sizeof rnd); note("64 random bytes", r, BK_OK, memcmp(rnd, rnd + 32, 32) != 0);
        note("settings frozen, enrolment closed", bk_lockdown(&dev, 1, 1), BK_OK, 1); note("enrol again", bk_enroll(&dev, broken, &m), BK_E_DENIED, 1); }
    r = bk_auth(&dev, challenge, sizeof challenge - 1, again); if (!full) { pipe_do(&bus, "T 0"); pipe_do(&bus, "T 1"); note("tamper pin: key gone", bk_auth(&dev, challenge, sizeof challenge - 1, again), BK_E_NOKEY, r == BK_OK); }
    pipe_do(&bus, "C 1"); pipe_do(&bus, "A 25"); bk_open(&dev); setup(full); r = bk_keygen(&dev, helper, n); note("another chip with these helper data", r, BK_E_MISFIT, 1);
    printf("%s\n", bad ? "FAILED" : "all steps as expected"); pipe_do(&bus, "Q"); return bad != 0;
}
