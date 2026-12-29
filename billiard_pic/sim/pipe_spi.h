#ifndef PIPE_SPI_H
#define PIPE_SPI_H
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
typedef struct { FILE *cmd, *rsp; } pipe_spi;
int pipe_open(pipe_spi *p, const char *cmd, const char *rsp);
int pipe_transfer(void *ctx, const uint8_t *tx, uint8_t *rx, size_t n);
void pipe_wait(void *ctx, uint32_t us);
int pipe_do(pipe_spi *p, const char *text);                            /* A, C, P, T commands of chip_sim.v */
int pipe_meter(pipe_spi *p, double *us, double *mj, long *clocks);     /* simulated time, energy of the ovens, clocks of the last command */
#endif
