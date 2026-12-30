#define _POSIX_C_SOURCE 200809L
#include "bk_spidev.h"
#ifdef __linux__
#include <fcntl.h>
#include <linux/spi/spidev.h>
#include <string.h>
#include <sys/ioctl.h>
#include <time.h>
#include <unistd.h>
int bk_spidev_open(bk_spidev *s, const char *path, uint32_t hz) {
    uint8_t mode = SPI_MODE_0, bits = 8;
    s->hz = hz ? hz : 5000000u;
    s->fd = open(path, O_RDWR);
    if (s->fd < 0) return 1;
    if (ioctl(s->fd, SPI_IOC_WR_MODE, &mode) < 0 || ioctl(s->fd, SPI_IOC_WR_BITS_PER_WORD, &bits) < 0 || ioctl(s->fd, SPI_IOC_WR_MAX_SPEED_HZ, &s->hz) < 0) { close(s->fd); s->fd = -1; return 1; }
    return 0;
}
int bk_spidev_transfer(void *ctx, const uint8_t *tx, uint8_t *rx, size_t n) {
    bk_spidev *s = ctx;
    struct spi_ioc_transfer t;
    memset(&t, 0, sizeof t);
    t.tx_buf = (uintptr_t)tx; t.rx_buf = (uintptr_t)rx; t.len = (uint32_t)n; t.speed_hz = s->hz; t.bits_per_word = 8;
    return ioctl(s->fd, SPI_IOC_MESSAGE(1), &t) != (int)n;
}
void bk_spidev_wait(void *ctx, uint32_t us) {
    struct timespec t = {us / 1000000u, (long)(us % 1000000u) * 1000L};
    (void)ctx; nanosleep(&t, NULL);
}
#else
int bk_spidev_open(bk_spidev *s, const char *path, uint32_t hz) { (void)path; s->fd = -1; s->hz = hz; return 1; }
int bk_spidev_transfer(void *ctx, const uint8_t *tx, uint8_t *rx, size_t n) { (void)ctx; (void)tx; (void)rx; (void)n; return 1; }
void bk_spidev_wait(void *ctx, uint32_t us) { (void)ctx; (void)us; }
#endif
