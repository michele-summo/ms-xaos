/* The arithmetic of adaptive antialiasing (src/engine/adaptive_core.h).
 *
 * What has to hold, whatever the fractal behind it:
 *
 *  - the rounds nest: 16 samples, then 64, then 256, each round keeping the
 *    ones before it, and every round on its own puts exactly one sample in
 *    every block of its size -- so stopping after any round leaves the pixel
 *    sampled evenly, not crowded into the part the first round happened to
 *    pick;
 *  - the samples fall inside the pixel and inside their own cells, no two in
 *    the same cell;
 *  - the same pixel gets the same samples every time, which is what makes two
 *    renders of a position the same picture, and neighbouring pixels get
 *    different ones, which is what keeps a pattern from showing;
 *  - the sums give back the colour of identical samples untouched, and black
 *    and white half and half come out as half the light (188), not as half
 *    the code (128), when averaged in linear light;
 *  - a pixel is busy exactly when a byte spreads over more than the threshold
 *    among the first pass's samples around it, and not because of a sample
 *    one step further out. */

#include <cmath>
#include <cstdio>
#include <cstring>

#include "adaptive_core.h"

static int failures = 0;

static void check(int ok, const char *what)
{
    printf("%-6s %s\n", ok ? "ok" : "FAIL", what);
    if (!ok)
        failures++;
}

/* The antialiasing filter's tables (anti.cpp), made the same way. */
static unsigned short to_linear[256];
static unsigned char from_linear[65536];

static void make_tables(void)
{
    for (int i = 0; i < 256; i++) {
        double c = i / 255.0;
        c = c <= 0.04045 ? c / 12.92 : pow((c + 0.055) / 1.055, 2.4);
        to_linear[i] = (unsigned short)(c * 65535.0 + 0.5);
    }
    for (int i = 0; i < 65536; i++) {
        double c = i / 65535.0;
        c = c <= 0.0031308 ? c * 12.92 : 1.055 * pow(c, 1.0 / 2.4) - 0.055;
        from_linear[i] = (unsigned char)(c * 255.0 + 0.5);
    }
}

/* Every round of every grid, over a spread of pixels. */
static void rounds(void)
{
    int nested = 1, stratified = 1, inside = 1, distinct = 1, counted = 1;
    for (int g = 4; g <= 16; g *= 2)
        for (int p = 0; p < 40; p++) {
            int px = p * 37 - 200, py = p * 101 + 3;
            static int owner[16][16];
            memset(owner, 0, sizeof(owner));
            int total = 0;
            for (int side = ADAPTIVE_FIRST_SIDE; side <= g; side *= 2) {
                int b = g / side, added = 0;
                for (int by = 0; by < side; by++)
                    for (int bx = 0; bx < side; bx++) {
                        int cx, cy;
                        adaptive_cell(px, py, g, side, bx, by, &cx, &cy);
                        if (cx / b != bx || cy / b != by)
                            stratified = 0;
                        if (!adaptive_is_new(px, py, g, side, bx, by)) {
                            /* Kept from the round before: it must be there. */
                            if (!owner[cy][cx])
                                nested = 0;
                            continue;
                        }
                        if (owner[cy][cx])
                            distinct = 0;
                        owner[cy][cx] = side;
                        added++;
                        double fx, fy;
                        adaptive_position(px, py, g, side, bx, by, &fx, &fy);
                        if (!(fx >= 0 && fx < 1 && fy >= 0 && fy < 1) ||
                            (int)(fx * g) != cx || (int)(fy * g) != cy)
                            inside = 0;
                    }
                total += added;
                if (total != side * side)
                    counted = 0;
                /* One sample, no more, in every block of this round. */
                for (int by = 0; by < side; by++)
                    for (int bx = 0; bx < side; bx++) {
                        int n = 0;
                        for (int y = by * b; y < (by + 1) * b; y++)
                            for (int x = bx * b; x < (bx + 1) * b; x++)
                                n += owner[y][x] != 0;
                        if (n != 1)
                            stratified = 0;
                    }
            }
        }
    check(counted, "rounds add up to 16, 64 and 256 samples");
    check(nested, "a block without a new sample has the round before's");
    check(stratified, "every round has exactly one sample in every block");
    check(distinct, "no two samples share a cell");
    check(inside, "every sample lies inside the pixel and its own cell");
}

static void repeatable(void)
{
    double a, b, c, d;
    adaptive_position(10, 20, 8, 8, 3, 5, &a, &b);
    adaptive_position(10, 20, 8, 8, 3, 5, &c, &d);
    check(a == c && b == d, "the same pixel gets the same samples");

    /* Over many pixels, the first sample's place should be spread over the
     * whole of its block rather than repeat. */
    int same = 0;
    double x0, y0;
    adaptive_position(0, 0, 4, 4, 0, 0, &x0, &y0);
    for (int p = 1; p < 200; p++) {
        double x, y;
        adaptive_position(p, 0, 4, 4, 0, 0, &x, &y);
        same += (x == x0 && y == y0);
    }
    check(same == 0, "neighbouring pixels get different samples");
}

static void sums(void)
{
    struct adaptive_acc acc;
    unsigned char px[4] = {12, 200, 77, 255}, out[4];

    adaptive_acc_clear(&acc);
    for (int i = 0; i < 64; i++)
        adaptive_acc_add(&acc, px, 4, to_linear);
    adaptive_acc_mean(&acc, 4, 1, from_linear, out);
    check(!memcmp(out, px, 4), "identical samples keep their colour (linear)");
    adaptive_acc_mean(&acc, 4, 0, from_linear, out);
    check(!memcmp(out, px, 4), "identical samples keep their colour (codes)");
    check(adaptive_acc_error(&acc, 4) == 0, "identical samples have no spread");

    unsigned char black[3] = {0, 0, 0}, white[3] = {255, 255, 255};
    adaptive_acc_clear(&acc);
    for (int i = 0; i < 8; i++) {
        adaptive_acc_add(&acc, black, 3, to_linear);
        adaptive_acc_add(&acc, white, 3, to_linear);
    }
    adaptive_acc_mean(&acc, 3, 1, from_linear, out);
    check(out[0] == 188 && out[1] == 188 && out[2] == 188,
          "half black, half white is half the light in linear light");
    adaptive_acc_mean(&acc, 3, 0, from_linear, out);
    check(out[0] == 128, "and half the code averaged as codes");
    /* sd of 0 and 255 half and half, over 16: 255/2 * sqrt(16/15) / 4. */
    double se = adaptive_acc_error(&acc, 3);
    check(fabs(se - 127.5 * sqrt(16.0 / 15.0) / 4) < 1e-9,
          "the spread is the standard error of the mean");
}

/* A first-pass image, 2x2 samples to a pixel, of 4 x 4 pixels. */
static unsigned char base[8][8 * 3];
static const unsigned char *lines[8];

static void busy(void)
{
    for (int y = 0; y < 8; y++)
        lines[y] = base[y];
    memset(base, 100, sizeof(base));
    int any = 0;
    for (int y = 0; y < 4; y++)
        for (int x = 0; x < 4; x++)
            any |= adaptive_busy(lines, 8, 8, 3, x, y, 8);
    check(!any, "a flat image has no busy pixel");

    /* One sample of pixel (1, 1) brighter by 9: it, and the neighbours whose
     * window reaches it, are busy at a threshold of 8, and not at 9. */
    base[2][2 * 3 + 1] = 109;
    check(adaptive_busy(lines, 8, 8, 3, 1, 1, 8), "a spread over the threshold is busy");
    check(!adaptive_busy(lines, 8, 8, 3, 1, 1, 9), "a spread equal to it is not");
    check(adaptive_busy(lines, 8, 8, 3, 0, 0, 8),
          "the neighbour whose window reaches the sample is busy");
    check(!adaptive_busy(lines, 8, 8, 3, 3, 3, 8),
          "a pixel whose window does not reach it is not");
    /* Sample (2, 2) is in the window of pixels 0..1 across (columns 0..3
     * and 1..4); pixel 2 looks at columns 3..6 and must not see it. */
    check(!adaptive_busy(lines, 8, 8, 3, 2, 1, 8),
          "a sample one step outside the window is not seen");
}

int main(void)
{
    make_tables();
    rounds();
    repeatable();
    sums();
    busy();
    if (failures)
        printf("%d check(s) failed\n", failures);
    return failures != 0;
}
