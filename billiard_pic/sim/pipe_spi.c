/* Transport of billiard_key.h to the simulated device of chip_sim.v through two named pipes. A board would have its SPI driver here instead. */
#include "pipe_spi.h"
static int line(pipe_spi *p, char *s, int n) { return fflush(p->cmd) || !fgets(s, n, p->rsp); }
int pipe_open(pipe_spi *p, const char *cmd, const char *rsp) { p->cmd = fopen(cmd, "w"); p->rsp = p->cmd ? fopen(rsp, "r") : NULL; return !p->rsp; }
int pipe_transfer(void *ctx, const uint8_t *tx, uint8_t *rx, size_t n) {
    pipe_spi *p = ctx; char s[4096]; size_t k; int used; unsigned v; const char *q = s;
    if (n > 1000) return 1;
    fprintf(p->cmd, "S %u", (unsigned)n); for (k = 0; k < n; k++) fprintf(p->cmd, " %02x", tx[k]); fputc('\n', p->cmd);
    if (line(p, s, sizeof s)) return 1;
    for (k = 0; k < n; k++) { if (sscanf(q, "%x%n", &v, &used) != 1) return 1; rx[k] = (uint8_t)v; q += used; }
    return 0;
}
void pipe_wait(void *ctx, uint32_t us) { char s[16]; pipe_spi *p = ctx; fprintf(p->cmd, "W %u\n", (unsigned)us); (void)line(p, s, sizeof s); }
int pipe_do(pipe_spi *p, const char *text) { char s[16]; fprintf(p->cmd, "%s\n", text); return line(p, s, sizeof s); }
int pipe_meter(pipe_spi *p, double *us, double *mj, long *clocks) { char s[128]; fputs("V\n", p->cmd); return line(p, s, sizeof s) || sscanf(s, "%lf %lf %ld", us, mj, clocks) != 3; }
