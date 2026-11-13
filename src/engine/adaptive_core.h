#ifndef ADAPTIVE_CORE_H
#define ADAPTIVE_CORE_H
/* The arithmetic of adaptive antialiasing, kept apart from the engine so that
 * a test can reach it without a fractal behind it.
 *
 * A pixel the first pass finds busy is sampled again, point by point, on a
 * grid of g x g cells inside its square (g is 4, 8 or 16: up to 16, 64 or
 * 256 samples). The samples come in rounds -- 16, then 64, then 256 -- and
 * each round keeps the ones before it: a round of s x s samples puts one in
 * every block of g/s x g/s cells, and the block that already holds a sample
 * from the round before gets no other. So every round is stratified on its
 * own, and stopping after any of them leaves a pixel sampled evenly.
 *
 * Inside its block a sample takes a cell and a point in that cell from a hash
 * of where it is, not from a random generator: the same picture comes out of
 * every run, whatever the number of threads. */

#include <cmath>
#include <cstdint>

/* The first round and the step between rounds, per side. */
#define ADAPTIVE_FIRST_SIDE 4

/* splitmix64's finaliser: a well-mixed 64-bit value out of any input. */
static inline uint64_t adaptive_hash(uint64_t v)
{
    v += 0x9e3779b97f4a7c15ULL;
    v = (v ^ (v >> 30)) * 0xbf58476d1ce4e5b9ULL;
    v = (v ^ (v >> 27)) * 0x94d049bb133111ebULL;
    return v ^ (v >> 31);
}

/* A number in [0, 1) from the pixel, the round, the block and a salt. */
static inline double adaptive_unit(int px, int py, int side, int bx, int by,
                                   int salt)
{
    uint64_t key = (uint64_t)(uint32_t)px;
    key = adaptive_hash(key ^ ((uint64_t)(uint32_t)py << 32));
    key = adaptive_hash(key ^ ((uint64_t)(uint32_t)side << 40) ^
                        ((uint64_t)(uint32_t)bx << 20) ^ (uint64_t)(uint32_t)by);
    key = adaptive_hash(key ^ (uint64_t)(uint32_t)salt);
    return (double)(key >> 11) * (1.0 / 9007199254740992.0);
}

/* The cell, in a grid of g per side, that the sample of block (bx, by) of the
 * round with `side` blocks per side stands in. A block that contains the cell
 * its parent block chose in the round before keeps that one: the sample is
 * already there. */
static inline void adaptive_cell(int px, int py, int g, int side, int bx,
                                 int by, int *cx, int *cy)
{
    int b = g / side;
    if (side > ADAPTIVE_FIRST_SIDE) {
        int pcx, pcy;
        adaptive_cell(px, py, g, side / 2, bx / 2, by / 2, &pcx, &pcy);
        if (pcx / b == bx && pcy / b == by) {
            *cx = pcx;
            *cy = pcy;
            return;
        }
    }
    *cx = bx * b + (int)(adaptive_unit(px, py, side, bx, by, 0) * b);
    *cy = by * b + (int)(adaptive_unit(px, py, side, bx, by, 1) * b);
}

/* Whether block (bx, by) of a round gets a new sample, or already has the one
 * of the round before. The first round fills every block. */
static inline int adaptive_is_new(int px, int py, int g, int side, int bx,
                                  int by)
{
    if (side <= ADAPTIVE_FIRST_SIDE)
        return 1;
    int cx, cy, pcx, pcy, b = g / side;
    adaptive_cell(px, py, g, side, bx, by, &cx, &cy);
    adaptive_cell(px, py, g, side / 2, bx / 2, by / 2, &pcx, &pcy);
    return !(pcx / b == bx && pcy / b == by);
}

/* Where in the pixel, as fractions of its side in [0, 1), the sample of block
 * (bx, by) stands: its cell, and a point inside the cell. */
static inline void adaptive_position(int px, int py, int g, int side, int bx,
                                     int by, double *fx, double *fy)
{
    int cx, cy;
    adaptive_cell(px, py, g, side, bx, by, &cx, &cy);
    *fx = (cx + adaptive_unit(px, py, g, cx, cy, 2)) / g;
    *fy = (cy + adaptive_unit(px, py, g, cx, cy, 3)) / g;
}

/* What is added up for one pixel. Up to four bytes, as the image stores
 * them; `lin` in linear light (16 bit a sample, so 256 samples still fit),
 * `sum` and `sq` in the codes themselves, for the spread. */
struct adaptive_acc {
    unsigned int lin[4];
    double sum[4], sq[4];
    int n;
};

static inline void adaptive_acc_clear(struct adaptive_acc *a)
{
    for (int b = 0; b < 4; b++)
        a->lin[b] = 0, a->sum[b] = 0, a->sq[b] = 0;
    a->n = 0;
}

static inline void adaptive_acc_add(struct adaptive_acc *a,
                                    const unsigned char *bytes, int nbytes,
                                    const unsigned short *to_linear)
{
    for (int b = 0; b < nbytes; b++) {
        a->lin[b] += to_linear[bytes[b]];
        a->sum[b] += bytes[b];
        a->sq[b] += (double)bytes[b] * bytes[b];
    }
    a->n++;
}

/* The standard error of the mean, in codes, of the channel that wanders
 * most: how far the pixel could still move if it were sampled for ever. */
static inline double adaptive_acc_error(const struct adaptive_acc *a,
                                        int nbytes)
{
    double worst = 0;
    if (a->n < 2)
        return 0;
    for (int b = 0; b < nbytes; b++) {
        double mean = a->sum[b] / a->n;
        double var = (a->sq[b] - a->n * mean * mean) / (a->n - 1);
        if (var > 0) {
            double se = std::sqrt(var / a->n);
            if (se > worst)
                worst = se;
        }
    }
    return worst;
}

/* The pixel the samples add up to: their mean taken in linear light, or of
 * the codes as they stand, the way the antialiasing filter takes it. */
static inline void adaptive_acc_mean(const struct adaptive_acc *a, int nbytes,
                                     int linear,
                                     const unsigned char *from_linear,
                                     unsigned char *out)
{
    for (int b = 0; b < nbytes; b++) {
        if (linear)
            out[b] = from_linear[a->lin[b] / (unsigned int)a->n];
        else
            out[b] = (unsigned char)((a->sum[b] + a->n / 2) / a->n);
    }
}

/* Whether the pixel at (x, y) of the picture needs more samples, judged on
 * the first pass: an image twice the size each way, two by two samples to a
 * pixel. It does when, in the four by four samples around it -- its own and
 * the nearest of its neighbours' -- some byte spreads over more than
 * `threshold` codes. Looking past the pixel's own four catches an edge that
 * runs just outside them. */
static inline int adaptive_busy(const unsigned char *const *lines, int width2,
                                int height2, int bytesperpixel, int x, int y,
                                int threshold)
{
    int x0 = 2 * x - 1, x1 = 2 * x + 2, y0 = 2 * y - 1, y1 = 2 * y + 2;
    if (x0 < 0)
        x0 = 0;
    if (y0 < 0)
        y0 = 0;
    if (x1 > width2 - 1)
        x1 = width2 - 1;
    if (y1 > height2 - 1)
        y1 = height2 - 1;
    for (int b = 0; b < bytesperpixel; b++) {
        int lo = 255, hi = 0;
        for (int yy = y0; yy <= y1; yy++) {
            const unsigned char *p = lines[yy] + x0 * bytesperpixel + b;
            for (int xx = x0; xx <= x1; xx++, p += bytesperpixel) {
                if (*p < lo)
                    lo = *p;
                if (*p > hi)
                    hi = *p;
            }
        }
        if (hi - lo > threshold)
            return 1;
    }
    return 0;
}

#endif
