/* Adaptive antialiasing: more samples where the picture needs them.
 *
 * The antialiasing filter takes the same number of samples in every pixel,
 * and how many it can take is set by memory: 4x4 only while the enlarged
 * image stays under 15 MB, so 2x2 for anything the size of a screen. Edges,
 * filaments and highlights stay rough at 2x2, while the smooth parts of a
 * picture would be the same at one.
 *
 * Here the filter's 2x2 pass is the first pass. Its enlarged image, still
 * there behind the filter, says which pixels are busy (adaptive_busy), and
 * those are computed again point by point, without the zoom engine, in
 * stratified rounds of 16, 64 and 256 samples (adaptive_core.h), until a
 * round leaves the pixel settled or the samples asked for are spent. The
 * pixels around them keep what the first pass gave. Memory does not grow
 * with the samples: one pixel's sums at a time per thread.
 *
 * Each sample goes through calculate(), the function the zoom engine itself
 * calls for a pixel, so it gets the same rotation, plane, formula and
 * colouring. Periodicity checking is off for the samples: it decides that a
 * point is inside within a tolerance worked out for the pixel size, which is
 * coarser than the samples are apart. */

#include <atomic>
#include <cstdlib>
#include <cstring>
#include <cmath>

#include "config.h"
#include "filter.h"
#include "fractal.h"
#include "plane.h"
#include "xthread.h"
#include "calculate.h"
#include "adaptive_core.h"

/* A round settles the pixel when the standard error of its mean is under a
 * code: more samples would move it by less than the image can show. */
#define ADAPTIVE_SETTLED 1.0

struct adaptive_job {
    struct image *base, *out;
    const unsigned char *busy;
    int grid, linear, bytes;
    number_t x0, y0, dx, dy;
    const unsigned short *to_linear;
    const unsigned char *from_linear;
    std::atomic<int> next, done;
    adaptive_progress progress;
    void *progressdata;
    int lastpercent;
};

/* The bytes calculate()'s value takes in the image, written as the engine
 * writes them (p_set in truecolor.h and true24.h). */
static inline void adaptive_bytes(pixel32_t v, int bytes, unsigned char *b)
{
    if (bytes == 4) {
        pixel32_t w = v;
        memcpy(b, &w, 4);
    } else {
        pixel16_t lo = (pixel16_t)v;
        memcpy(b, &lo, 2);
        b[2] = (unsigned char)(v >> 16);
    }
}

static void adaptive_pixel(struct adaptive_job *j, int px, int py)
{
    struct adaptive_acc acc;
    unsigned char b[4];
    adaptive_acc_clear(&acc);
    for (int side = ADAPTIVE_FIRST_SIDE; side <= j->grid; side *= 2) {
        for (int by = 0; by < side; by++)
            for (int bx = 0; bx < side; bx++) {
                double fx, fy;
                if (!adaptive_is_new(px, py, j->grid, side, bx, by))
                    continue;
                adaptive_position(px, py, j->grid, side, bx, by, &fx, &fy);
                pixel32_t v = calculate(j->x0 + ((number_t)px + fx) * j->dx,
                                        j->y0 + ((number_t)py + fy) * j->dy,
                                        0);
                adaptive_bytes(v, j->bytes, b);
                adaptive_acc_add(&acc, b, j->bytes, j->to_linear);
            }
        if (adaptive_acc_error(&acc, j->bytes) < ADAPTIVE_SETTLED)
            break;
    }
    adaptive_acc_mean(&acc, j->bytes, j->linear, j->from_linear,
                      (unsigned char *)j->out->currlines[py] + px * j->bytes);
}

/* Rows are handed out one at a time rather than split evenly beforehand: a
 * row of edges costs many times a row of sky. */
static void adaptive_rows(void *data, struct taskinfo *task, int /*r1*/,
                          int /*r2*/)
{
    struct adaptive_job *j = (struct adaptive_job *)data;
    int width = j->out->width, height = j->out->height, y;
    while ((y = j->next++) < height) {
        const unsigned char *busy = j->busy + (size_t)y * width;
        for (int x = 0; x < width; x++)
            if (busy[x])
                adaptive_pixel(j, x, y);
        int done = ++j->done;
        if (xth_nthread(task) == 0 && j->progress != NULL) {
            int percent = (int)(100.0 * done / height);
            if (percent != j->lastpercent) {
                j->lastpercent = percent;
                j->progress(j->progressdata, (float)(100.0 * done / height));
            }
        }
    }
}

int adaptive_antialias(struct filter *engine, struct image *out,
                       int maxsamples, int threshold, int linear,
                       adaptive_progress progress, void *progressdata)
{
    struct image *base = engine->image;
    int grid;
    switch (maxsamples) {
        case 16: grid = 4; break;
        case 64: grid = 8; break;
        case 256: grid = 16; break;
        default: return -1;
    }
    if (base == NULL || out == NULL || base->width != 2 * out->width ||
        base->height != 2 * out->height ||
        base->bytesperpixel != out->bytesperpixel ||
        (out->bytesperpixel != 3 && out->bytesperpixel != 4) ||
        !(base->palette->type & (TRUECOLOR | TRUECOLOR24)) ||
        !base->palette->info.truec.byteexact)
        return -1;

    int width = out->width, height = out->height;
    unsigned char *busy = (unsigned char *)malloc((size_t)width * height);
    if (busy == NULL)
        return -1;
    int nbusy = 0;
    for (int y = 0; y < height; y++)
        for (int x = 0; x < width; x++)
            nbusy += busy[(size_t)y * width + x] = (unsigned char)adaptive_busy(
                (const unsigned char *const *)base->currlines, base->width,
                base->height, base->bytesperpixel, x, y, threshold);

    /* The view the engine has just drawn, set up as it sets it up. A pixel of
     * the picture spans [nc + x dx, nc + (x+1) dx) across and the same down
     * from ni: the engine's own points for it fall inside that square. */
    set_fractalc(engine->fractalc, base);
    layers_exact();
    struct adaptive_job j;
    j.base = base;
    j.out = out;
    j.busy = busy;
    j.grid = grid;
    j.linear = linear;
    j.bytes = out->bytesperpixel;
    j.x0 = cfractalc.rs.nc;
    j.y0 = cfractalc.rs.ni;
    j.dx = (cfractalc.rs.mc - cfractalc.rs.nc) / (number_t)width;
    j.dy = (cfractalc.rs.mi - cfractalc.rs.ni) / (number_t)height;
    antialias_curves(&j.to_linear, &j.from_linear);
    j.next = 0;
    j.done = 0;
    j.progress = progress;
    j.progressdata = progressdata;
    j.lastpercent = -1;

    xth_function(adaptive_rows, &j, nthreads > 1 ? nthreads : 1);
    xth_sync();
    /* Only the first thread reports, and the last row may be another's. */
    if (progress != NULL && j.lastpercent != 100)
        progress(progressdata, 100);
    free(busy);
    return nbusy;
}
