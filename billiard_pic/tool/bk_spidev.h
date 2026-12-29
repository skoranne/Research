/* Bus of billiard_key.h on Linux: /dev/spidevB.C, mode 0. Compiled, never run with a chip: none exists. Other systems: write the same two functions with their SPI driver. */
#ifndef BK_SPIDEV_H
#define BK_SPIDEV_H
#include <stddef.h>
#include <stdint.h>
typedef struct { int fd; uint32_t hz; } bk_spidev;
int bk_spidev_open(bk_spidev *s, const char *path, uint32_t hz);        /* hz: at most CLKIN / 8, so 6250000 at 50 MHz; 0 = 5000000; result 0 = success */
int bk_spidev_transfer(void *ctx, const uint8_t *tx, uint8_t *rx, size_t n);
void bk_spidev_wait(void *ctx, uint32_t us);
#endif
