/* The Julia set of a point, for the window beside the picture.
 *
 * Nothing of it goes through the filters of the picture or into its image:
 * it is a small picture of its own, worked out from start to end while the
 * other is at rest. */

#include <atomic>

#include "config.h"
#include "filter.h"
#include "fractal.h"
#include "plane.h"
#include "xthread.h"
#include "calculate.h"
#include "juliaview.h"

#ifdef USE_SFFE
#include "sffe.h"
#endif

struct julia_job {
    struct image *image;
    number_t x0, y0, dx, dy;
    int slot; /* of the user formula; see sffe_select */
    int end;
    std::atomic<int> next;
};

static void julia_rows(void *data, struct taskinfo * /*task*/, int /*r1*/,
                       int /*r2*/)
{
    struct julia_job *j = (struct julia_job *)data;
    const int width = j->image->width;
    int y;
#ifdef USE_SFFE
    /* A first layer with a calculation of its own has a user formula of its
     * own, with the passes it reaches back into: calculate() goes by the one
     * in use, which is the picture's. */
    sffe_select(j->slot);
#endif
    while ((y = j->next++) < j->end) {
        pixel32_t *line = (pixel32_t *)j->image->currlines[y];
        for (int x = 0; x < width; x++)
            line[x] = calculate(j->x0 + (x + (number_t)0.5) * j->dx,
                                j->y0 + (y + (number_t)0.5) * j->dy, 0);
    }
#ifdef USE_SFFE
    sffe_select(0);
#endif
}

void julia_draw(const struct fractal_context *edited, number_t pre,
                number_t pim, struct image *image, int first, int end)
{
    struct fractal_context c = *edited;
    if (edited->layers != NULL && edited->layers->count > 1)
        layer_context(edited, 0, &c);
    c.layers = NULL;
    c.mandelbrot = 0;
    c.pre = pre;
    c.pim = pim;
    c.angle = 0;
    c.windowwidth = image->width * image->pixelwidth;
    c.windowheight = image->height * image->pixelheight;
    c.s = c.currentformula->v;
    if (c.currentformula->juliacentred) {
        c.s.cr = c.s.ci = 0;
        c.s.rr = c.s.ri = 4;
    }
    set_fractalc(&c, image);
    layers_exact();
    struct julia_job j;
    j.image = image;
    j.x0 = cfractalc.rs.nc;
    j.y0 = cfractalc.rs.ni;
    j.dx = (cfractalc.rs.mc - cfractalc.rs.nc) / image->width;
    j.dy = (cfractalc.rs.mi - cfractalc.rs.ni) / image->height;
    j.slot = c.sffeslot;
    j.end = end < image->height ? end : image->height;
    j.next = first;
    xth_function(julia_rows, &j, nthreads > 1 ? nthreads : 1);
    xth_sync();
}
