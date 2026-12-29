/* Command line for the billiard device key: every call of billiard_key.h and every register by name.
 *   bk -sim CMD_PIPE RSP_PIPE       simulated device; started by bk_sim.jl
 *   bk -spi /dev/spidev0.0 [HZ]     Linux SPI port
 * Reads one command per line from standard input, `help` lists them. A line that starts with ! must fail. Exit code: number of lines that did not do what they should, at most 99. */
#include "../asic/billiard_key.h"
#include "../sim/pipe_spi.h"
#include "bk_spidev.h"
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static bk_dev dev, bus;      /* dev: used by the driver, prints the frames if asked to; bus: the real one */
static pipe_spi pipes; static bk_spidev spi;
static int sim, trace, shown; static unsigned long polls;

static int traced(void *ctx, const uint8_t *tx, uint8_t *rx, size_t n) {
    int bad = bus.transfer(ctx, tx, rx, n); size_t i; const char *name = "?"; int wr = tx[0] >> 7;
    if (!trace) return bad;
    if (!wr && ((tx[0] & 127) == BK_IRQ || (tx[0] & 127) == BK_STATUS) && shown) { polls++; return bad; }      /* the waiting loop is shown once, then counted */
    if (polls) { printf("    ... %lu more frames while waiting\n", polls); polls = 0; }
    shown = !wr && (tx[0] & 127) == BK_STATUS;
    for (i = 0; i < bk_map_len; i++) if (bk_map[i].addr == (tx[0] & 127)) { name = bk_map[i].reg; break; }
    printf("    MOSI"); for (i = 0; i < n; i++) printf(" %02x", tx[i]);
    if (!wr) { printf("  MISO"); for (i = 2; i < n; i++) printf(" %02x", rx[i]); }
    printf("  %s %s\n", wr ? "write" : "read", name); return bad;
}
static void waiting(void *ctx, uint32_t us) { bus.wait(ctx, us); }

static int same(const char *a, const char *b) { while (*a && toupper((unsigned char)*a) == toupper((unsigned char)*b)) { a++; b++; } return !*a && !*b; }
static uint32_t part(uint32_t v, const bk_field *f) { return (v >> f->lo) & (0xffffffffu >> (31 - (f->hi - f->lo))); }
/* NAME, NAME.FIELD or a number. Returns the address or -1; *f is the field or NULL. */
static int find(char *s, const bk_field **f) {
    char *dot = strchr(s, '.'), *end; size_t i; long a; *f = NULL;
    if (isdigit((unsigned char)*s)) { a = strtol(s, &end, 0); return *end || a > 127 ? -1 : (int)a; }
    if (dot) *dot++ = 0;
    for (i = 0; i < bk_map_len; i++) if (same(bk_map[i].reg, s) && (!dot || same(bk_map[i].field, dot))) { if (dot) *f = &bk_map[i]; return bk_map[i].addr; }
    return -1;
}
static bk_result show(int a, const bk_field *only) {
    uint32_t v; size_t i; int head = 0; bk_result r;
    if (a == BK_FIFO) { puts("0x15 FIFO       not read here: reading takes data out"); return BK_OK; }
    if ((r = bk_read(&dev, (uint8_t)a, &v)) != BK_OK) return r;
    for (i = 0; i < bk_map_len; i++) if (bk_map[i].addr == a && (!only || only == &bk_map[i])) {
        const bk_field *f = &bk_map[i];
        if (!head++) printf("0x%02x %-10s 0x%08x\n", (unsigned)a, f->reg, (unsigned)v);
        printf("     %2u:%-2u %-9s %-4s %10lu  %s\n", f->hi, f->lo, f->field, f->access, (unsigned long)part(v, f), f->desc);
    }
    if (!head) printf("0x%02x            0x%08x\n", (unsigned)a, (unsigned)v);
    return BK_OK;
}
static bk_result set(int a, const bk_field *f, const char *val) {
    char *end; unsigned long x = strtoul(val, &end, 0); uint32_t v = 0, back, m; bk_result r; size_t i;
    if (*end || end == val || x > 0xffffffffuL) return BK_E_ARG;
    if (!f) return bk_write(&dev, (uint8_t)a, (uint32_t)x);
    m = 0xffffffffu >> (31 - (f->hi - f->lo)); if (x > m) return BK_E_ARG;
    if ((r = bk_read(&dev, (uint8_t)a, &v)) != BK_OK) return r;
    for (i = 0; i < bk_map_len; i++) if (bk_map[i].addr == a && !strcmp(bk_map[i].access, "w1c")) v = 0;           /* writing back a 1 would clear the other flags */
    if ((r = bk_write(&dev, (uint8_t)a, (v & ~(m << f->lo)) | ((uint32_t)x << f->lo))) != BK_OK) return r;
    if (f->access[0] == 'r' && f->access[1] == 'o') return BK_E_DENIED;
    if (f->access[0] != 'r') return BK_OK;
    if ((r = bk_read(&dev, (uint8_t)a, &back)) != BK_OK) return r;
    return part(back, f) == x ? BK_OK : BK_E_DENIED;                                                                 /* frozen by LOCKDOWN.CFG */
}
static void hex(const uint8_t *p, size_t n) { size_t i; for (i = 0; i < n; i++) printf("%02x%s", p[i], i % 32 == 31 || i == n - 1 ? "\n" : ""); }
static bk_result store(const char *file, const uint8_t *p, size_t n) { FILE *f = fopen(file, "wb"); size_t k; if (!f) { perror(file); return BK_E_ARG; } k = fwrite(p, 1, n, f); return fclose(f) || k != n ? BK_E_ARG : BK_OK; }
static bk_result load(const char *file, uint8_t *p, size_t *n) { FILE *f = fopen(file, "rb"); if (!f) { perror(file); return BK_E_ARG; } *n = fread(p, 1, BK_HELPER_MAX, f); fclose(f); return BK_OK; }

static void help(void) {
    puts("enroll FILE         first use: make the key, write the public helper data to FILE\n"
         "keygen FILE         after each power-up: make the key again from FILE\n"
         "auth TEXT           answer to a challenge, 32 bytes\n"
         "derive TEXT         secret for a purpose, 32 bytes; it is printed\n"
         "random N            N random bytes, 1 to 256\n"
         "selftest  lock  zeroize  lockdown\n"
         "regs [NAME]         all registers, or one, with the meaning of each field\n"
         "get NAME[.FIELD]    set NAME[.FIELD] VALUE     for example: set SCAN.HALF 5\n"
         "trace on|off        print every SPI frame\n"
         "quit");
    if (sim) puts("simulated device only:\n"
         "ambient C           temperature outside, -40 to 85\n"
         "power               power off and on: the key is gone, registers are reset\n"
         "chip A|B            put in another chip\n"
         "tamper 0|1          level of the pin TAMPER_N\n"
         "quick               one cavity and seven laser settings: faster to simulate, key too short");
}
/* One command. *known = 0 if there is no such command. */
static bk_result command(char *line, int *known) {
    char *c = strtok(line, " \t"), *a = strtok(NULL, ""), *b; uint8_t buf[BK_HELPER_MAX]; size_t n = 0; bk_result r; const bk_field *f; int k; char cmd[32];
    if (a) { while (*a == ' ' || *a == '\t') a++; if (!*a) a = NULL; }
    *known = 1;
    if (same(c, "help")) { help(); return BK_OK; }
    if (same(c, "selftest")) return bk_selftest(&dev);
    if (same(c, "zeroize")) return bk_zeroize(&dev);
    if (same(c, "lockdown")) return bk_lockdown(&dev, 1, 1);
    if (same(c, "lock")) return bk_run(&dev, BK_OP_LOCK);
    if (same(c, "enroll")) { if (!a) return BK_E_ARG; if ((r = bk_enroll(&dev, buf, &n)) != BK_OK) return r; printf("%u bytes of helper data in %s\n", (unsigned)n, a); return store(a, buf, n); }
    if (same(c, "keygen")) { if (!a) return BK_E_ARG; if ((r = load(a, buf, &n)) != BK_OK) return r; return bk_keygen(&dev, buf, n); }
    if (same(c, "auth") || same(c, "derive")) { if (!a) return BK_E_ARG; r = (same(c, "auth") ? bk_auth : bk_derive)(&dev, (const uint8_t *)a, strlen(a), buf); if (r == BK_OK) hex(buf, 32); return r; }
    if (same(c, "random")) { n = a ? strtoul(a, NULL, 0) : 32; if ((r = bk_random(&dev, buf, n)) == BK_OK) hex(buf, n); return r; }
    if (same(c, "regs")) {
        if (a) { k = find(a, &f); return k < 0 ? BK_E_ARG : show(k, NULL); }
        for (n = 0; n < bk_map_len; n++) if (n == 0 || bk_map[n].addr != bk_map[n - 1].addr) if ((r = show(bk_map[n].addr, NULL)) != BK_OK) return r;
        return BK_OK;
    }
    if (same(c, "get")) { k = a ? find(a, &f) : -1; return k < 0 ? BK_E_ARG : show(k, f); }
    if (same(c, "set")) { a = a ? strtok(a, " \t") : NULL; b = a ? strtok(NULL, " \t") : NULL; k = b ? find(a, &f) : -1; return k < 0 ? BK_E_ARG : set(k, f, b); }
    if (same(c, "trace")) { trace = a && same(a, "on"); return a ? BK_OK : BK_E_ARG; }
    if (sim) {
        if (same(c, "ambient")) { char *end; double t = a ? strtod(a, &end) : 0; if (!a || *end || !(t >= -40 && t <= 125)) return BK_E_ARG; snprintf(cmd, sizeof cmd, "A %g", t); return pipe_do(&pipes, cmd) ? BK_E_BUS : BK_OK; }
        if (same(c, "power")) return pipe_do(&pipes, "P") ? BK_E_BUS : bk_open(&dev);
        if (same(c, "chip")) { if (!a || !(same(a, "A") || same(a, "B"))) return BK_E_ARG; return pipe_do(&pipes, same(a, "A") ? "C 0" : "C 1") ? BK_E_BUS : bk_open(&dev); }
        if (same(c, "tamper")) { if (!a || !(same(a, "0") || same(a, "1"))) return BK_E_ARG; return pipe_do(&pipes, *a == '0' ? "T 0" : "T 1") ? BK_E_BUS : BK_OK; }
        if (same(c, "quick")) { if ((r = bk_write(&dev, BK_CAVITY, 1u << BK_CAVITY_N_POS | 1u << BK_CAVITY_CAL_POS)) != BK_OK) return r; return bk_write(&dev, BK_SCAN, 40u | 3u << BK_SCAN_HALF_POS | 1966u << BK_SCAN_MAX_POS); }
    }
    *known = 0; return BK_E_ARG;
}
int main(int argc, char **argv) {
    char line[512], *s; int bad = 0, tty = isatty(0), known, must_fail; bk_result r; size_t n; double us, mj; long clk;
    if (argc == 4 && !strcmp(argv[1], "-sim")) { sim = 1; bus.transfer = pipe_transfer; bus.wait = pipe_wait; bus.ctx = &pipes; if (pipe_open(&pipes, argv[2], argv[3])) { perror("pipes"); return 100; } }
    else if ((argc == 3 || argc == 4) && !strcmp(argv[1], "-spi")) { bus.transfer = bk_spidev_transfer; bus.wait = bk_spidev_wait; bus.ctx = &spi; if (bk_spidev_open(&spi, argv[2], argc == 4 ? (uint32_t)strtoul(argv[3], NULL, 0) : 0)) { fprintf(stderr, "%s: cannot be opened as an SPI port\n", argv[2]); return 100; } }
    else { fputs("bk -sim CMD_PIPE RSP_PIPE | bk -spi /dev/spidevB.C [HZ]\n", stderr); return 100; }
    dev = bus; dev.transfer = traced; dev.wait = waiting;
    if ((r = bk_open(&dev)) != BK_OK) { fprintf(stderr, "no billiard device key: %s\n", bk_text(r)); if (sim) (void)pipe_do(&pipes, "Q"); return 100; }
    if (tty) puts(sim ? "Simulated billiard device key. `help` lists the commands." : "Billiard device key. `help` lists the commands.");
    for (;;) {
        if (tty) { fputs("bk> ", stdout); fflush(stdout); }
        if (!fgets(line, sizeof line, stdin)) break;
        n = strcspn(line, "\r\n"); if (!line[n] && !feof(stdin)) { fputs("line too long\n", stderr); bad++; while ((known = getchar()) != '\n' && known != EOF) {} continue; }
        line[n] = 0; s = line + strspn(line, " \t"); if (!*s || *s == '#') continue;
        if (!tty) printf("bk> %s\n", s);
        must_fail = *s == '!'; if (must_fail) s += 1 + strspn(s + 1, " \t"); if (!*s) continue;
        if (same(s, "quit") || same(s, "exit")) break;
        r = command(s, &known); if (polls) { printf("    ... %lu more frames while waiting\n", polls); polls = 0; } shown = 0;
        if (!known) printf("unknown command; `help` lists them\n"); else printf("%s", bk_text(r));
        if (known && sim && !pipe_meter(&pipes, &us, &mj, &clk)) printf("  [%.3f ms, %.2f mJ since the start]", us / 1000, mj);
        if (known) putchar('\n');
        fflush(stdout); bad += (r != BK_OK) != must_fail || !known;
    }
    if (tty) putchar('\n');
    if (sim) (void)pipe_do(&pipes, "Q");
    return bad > 99 ? 99 : bad;
}
