/* The layers, and the pictures that need more of an orbit than a colour.
 *
 * Every pixel of such a picture is worked out here, on its own: each
 * calculation once, however many layers are coloured from it, and the layers
 * laid one over another there and then. So the zoom engine, the antialiasing
 * and everything else that asks calculate() for a pixel gets one, as ever, and
 * knows nothing of layers.
 *
 * What a picture costs is its calculations, and not its layers: a colouring is
 * a small part of a pixel. A layer hidden under an opaque one costs nothing,
 * since the pixel is looked at from the top down and no further than it can be
 * seen. */

#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

#include "config.h"
#include "number_math.h"
#include "filter.h"
#include "fractal.h"
#include "plane.h"
#include "layers.h"
#ifdef USE_SFFE
#include "sffe.h"
#include "sffe_cmplx_gsl.h"
#endif

/* Marked for the panel, which shows them translated; a position names them as
 * they stand here. */
const char *const layer_blends[] = {
    QT_TRANSLATE_NOOP("Dialog", "normal"),
    QT_TRANSLATE_NOOP("Dialog", "multiply"),
    QT_TRANSLATE_NOOP("Dialog", "screened"),
    QT_TRANSLATE_NOOP("Dialog", "overlay"),
    QT_TRANSLATE_NOOP("Dialog", "add"),
    QT_TRANSLATE_NOOP("Dialog", "difference"),
    QT_TRANSLATE_NOOP("Dialog", "lighten"),
    QT_TRANSLATE_NOOP("Dialog", "darken"),
    QT_TRANSLATE_NOOP("Dialog", "subtract"),
    QT_TRANSLATE_NOOP("Dialog", "hard-light"),
    QT_TRANSLATE_NOOP("Dialog", "soft-light"),
    QT_TRANSLATE_NOOP("Dialog", "pin-light"),
    QT_TRANSLATE_NOOP("Dialog", "color-dodge"),
    QT_TRANSLATE_NOOP("Dialog", "color-burn"),
    QT_TRANSLATE_NOOP("Dialog", "exclusion"),
    QT_TRANSLATE_NOOP("Dialog", "hue"),
    QT_TRANSLATE_NOOP("Dialog", "saturation"),
    QT_TRANSLATE_NOOP("Dialog", "color"),
    QT_TRANSLATE_NOOP("Dialog", "luminosity"),
    QT_TRANSLATE_NOOP("Dialog", "shift-palette-up"),
    QT_TRANSLATE_NOOP("Dialog", "shift-palette-down"), NULL};

/* One calculation, and who is watching its orbit. */
struct plan_group {
    struct fractal_context context;
    int smooth, periodic, ntraps;
    struct trap_set traps[TRAPS_MAX];
};

struct plan_layer {
    struct fractal_context context;
    struct palette palette;
    int group;
    int trap[2]; /* which of the group's, outside and inside, or -1 */
    int smooth, bottom, blend;
    float opacity;
    /* half the thickness of its edges outside and inside, in places of the
     * lattice; nought paints that side whole. And a number no other layer of
     * the plan has */
    number_t reach[2];
    /* and how much of the palette, in 256ths of an entry, there is from one
     * edge to the next */
    double least[2];
    int id;
    /* its palette as light, while the colours are kept so */
    struct light_table light;
};

/* A layer that is not painted, and what it does instead: moves the palette of
 * another, which is painted or, if painted is nought, one of these too. */
struct plan_shifter {
    struct plan_layer layer;
    int painted, at; /* at is -1 when what it moves is not to be seen */
    number_t by;     /* in 256ths of an entry, where it is white */
};

/* Written by layers_prepare between two pictures, and read by every thread
 * while one is drawn, as cfractalc is. */
static struct {
    int nlayers, nshifters, ngroups, transparent;
    float background[3];
    struct layer_light light;
    struct plan_layer layers[LAYERS_MAX];
    struct plan_shifter shifters[LAYERS_MAX];
    struct plan_group groups[LAYERS_MAX];
} plan;
/* Where the edges are looked for: see "the edges". A picture has its points at
 * the even places. */
#define EDGE_REACH (EDGE_MOST * 4)
#define EDGE_FURTHEST ((1 << 20) - 4 * EDGE_REACH)
struct edge_kept {
    std::atomic<uint64_t> check, colour, place;
};
static struct {
    number_t x, y, dx, dy;
    int exact; /* no lattice: a point is looked around where it stands */
    /* how many times the size of the picture's own pixels the edges go by is */
    number_t scale;
    unsigned int picture;
    /* what is kept lies as the picture does, in rows that take the place of
     * those far enough above them, so that what is near is near in memory;
     * the sizes are powers of two */
    int across, down;
    std::vector<struct edge_kept> kept;
} lattice;
/* The tables of the palettes as light, a place each. */
static std::vector<float> lights[LAYERS_MAX];

static int truecolour(const struct palette *palette)
{
    return (palette->type & (TRUECOLOR | TRUECOLOR24 | TRUECOLOR16)) != 0;
}

void layer_copy_calc(struct fractal_context *to,
                     const struct fractal_context *from)
{
    to->pre = from->pre;
    to->pim = from->pim;
    to->bre = from->bre;
    to->bim = from->bim;
    to->currentformula = from->currentformula;
#ifdef USE_SFFE
    to->userformula = from->userformula;
    to->userinitial = from->userinitial;
#endif
    to->periodicity = from->periodicity;
    to->maxiter = from->maxiter;
    to->bailout = from->bailout;
    to->bailoutmode = from->bailoutmode;
    to->pndefault = from->pndefault;
    to->newtonmodesffe = from->newtonmodesffe;
    to->newtonconvergence = from->newtonconvergence;
    to->mandelbrot = from->mandelbrot;
    to->plane = from->plane;
    to->sffeslot = from->sffeslot;
}

void layer_copy_view(struct fractal_context *to,
                     const struct fractal_context *from)
{
    to->s = from->s;
    to->rs = from->rs;
    to->angle = from->angle;
    to->sin = from->sin;
    to->cos = from->cos;
    to->windowwidth = from->windowwidth;
    to->windowheight = from->windowheight;
    to->range = from->range;
    to->slowmode = from->slowmode;
}

void layer_context(const struct fractal_context *edited, int i,
                   struct fractal_context *context)
{
    const struct fractal_layers *l = edited->layers;
    const struct fractal_context *calc = edited;
    *context = i == l->active ? *edited : *l->layer[i].context;
    if (!l->layer[i].own) {
        /* while the edited one has a calculation of its own, the shared one
         * is with the lowest that has none */
        if (l->layer[l->active].own)
            for (int k = l->count - 1; k >= 0; k--)
                if (!l->layer[k].own)
                    calc = l->layer[k].context;
        layer_copy_calc(context, calc);
    }
    layer_copy_view(context, edited);
    context->layers = NULL;
}

/* Which modes look at the trap, and whether it is the one with a picture:
 * nought for neither, one for a shape, two for a picture. A side each; where
 * one side has the shape and the other the picture both are watched. */
static int trap_inside(const struct fractal_context *c)
{
    return c->incoloringmode == INCOLORING_TRAP         ? 1
           : c->incoloringmode == INCOLORING_TRAP_IMAGE ? 2
                                                        : 0;
}
static int trap_outside(const struct fractal_context *c)
{
    return c->coloringmode == OutColormodeType::ColOut_trap         ? 1
           : c->coloringmode == OutColormodeType::ColOut_trap_image ? 2
                                                                    : 0;
}

static int edged(const struct fractal_context *c)
{
    return c->inedge > 0 || c->outedge > 0;
}

/* Whether any layer that is seen draws edges. */
static int edges_any(const struct fractal_context *context)
{
    const struct fractal_layers *layers = context->layers;
    int any = edged(context);
    if (layers != NULL)
        for (int i = 0; i < layers->count; i++)
            any |= i != layers->active && layers->layer[i].visible &&
                   edged(layers->layer[i].context);
    return any;
}

number_t layers_edged(const struct fractal_context *context,
                      const struct image *img)
{
    return edges_any(context)
               ? (context->rs.mc - context->rs.nc) * img->samples / img->width
               : (number_t)0;
}

int layers_needed(const struct fractal_context *context,
                  const struct palette *palette)
{
    if (trap_inside(context) || trap_outside(context))
        return 1;
    /* The old loops go by the picture's own user formula. */
    if (context->sffeslot != 0)
        return 1;
    const struct fractal_layers *layers = context->layers;
    if (edged(context))
        return 1;
    if (!truecolour(palette))
        return 0;
    if (context->alphacount > 0)
        return 1;
    if (layers == NULL)
        return 0;
    return layers->count > 1 || !layers->layer[0].visible ||
           layers->layer[0].opacity != 100 || layers->light.on;
}

void trap_prepare(const struct fractal_context *context, int image,
                  struct trap_set *trap)
{
    const number_t turn = context->traprotation * N_PI / 180;
    trap->shape = context->trapshape;
    trap->which = context->trapwhich;
    trap->skip = context->trapskip > 0 ? (unsigned int)context->trapskip : 0;
    trap->x = context->trapx;
    trap->y = context->trapy;
    trap->size = context->trapsize;
    trap->width = context->trapwidth;
    /* a turn of nought is none, to the bit */
    trap->cos = context->traprotation == 0 ? (number_t)1 : ncos(turn);
    trap->sin = context->traprotation == 0 ? (number_t)0 : nsin(turn);
    trap->image = NULL;
    trap->halfw = trap->halfh = 0;
    if (!image)
        return;
    trap->image =
        trapimage_pixels(context->trapimage, context->trapresolution);
    if (trap->image != NULL && context->trapsize > 0) {
        trap->halfw = context->trapsize / 2;
        trap->halfh = trap->halfw * trap->image->down / trap->image->across;
    } else
        /* a picture mode with no picture catches nothing, whatever the shape */
        trap->which = -1;
}

/* A calculation's own numbers, held to what the loops can take, and what they
 * go by worked out, as set_fractalc does for the picture's. */
static int add_group(const struct fractal_context *calc,
                     const struct fractal_context *view, struct image *img)
{
    struct plan_group *g = &plan.groups[plan.ngroups];
    g->context = *calc;
    layer_copy_view(&g->context, view);
    if (g->context.maxiter < 1)
        g->context.maxiter = 1;
    if (g->context.bailout < 0)
        g->context.bailout = 0;
    prepare_bailout(&g->context);
    /* a period may end a calculation while nobody reads where the orbit
     * stands inside, or what it passed: until a layer says it does */
    g->context.incoloringmode = 0;
    prepare_periodicity(&g->context, img);
    g->periodic = g->context.periodicity != 0;
    g->smooth = g->ntraps = 0;
    return plan.ngroups++;
}

static int add_trap(struct plan_group *g, const struct fractal_context *c,
                    int kind)
{
    if (!kind)
        return -1;
    trap_prepare(c, kind == 2, &g->traps[g->ntraps]);
    return g->ntraps++;
}

/* How far off the edges of a thickness are looked for, in points, of which
 * antialiasing has several to a pixel. In a small picture a line would be lost
 * for being in proportion, and stays a pixel wide if it was ever that. */
static number_t edge_reach(number_t thickness, const struct image *img)
{
    const int longer = img->width > img->height ? img->width : img->height;
    const number_t least = (thickness < 1 ? thickness : 1) * img->samples;
    const number_t reach = thickness * longer / EDGE_FULL_SIZE;
    return reach < least        ? least
           : reach > EDGE_REACH ? (number_t)EDGE_REACH
                                : reach;
}

static void add_layer(struct plan_layer *l, const struct fractal_context *from,
                      const struct fractal_context *view,
                      const struct palette *palette, int group, int bottom,
                      int blend, int opacity,
                      const struct image *img, int id)
{
    struct plan_group *g = &plan.groups[group];
    l->context = *from;
    l->context.layers = NULL;
    layer_copy_view(&l->context, view);
    layer_copy_calc(&l->context, &g->context);
    color_change_prepare(&l->context);
    prepare_bailout(&l->context);
    l->palette = *palette;
    l->light.rgb = NULL;
    l->light.remember = 0;
    l->group = group;
    l->bottom = bottom;
    l->blend = blend;
    l->opacity = opacity / (float)100;
    /* a point is on an edge when there is one within half its thickness: as
     * wide a line is drawn along it */
    l->reach[0] = edge_reach(l->context.outedge, img);
    l->reach[1] = edge_reach(l->context.inedge, img);
    l->least[0] = (double)l->context.outedgeleast * 256;
    l->least[1] = (double)l->context.inedgeleast * 256;
    l->id = id;
    l->smooth = wants_smooth(&l->context, palette) &&
                g->context.currentformula->smooth_calculate != NULL;
    g->smooth |= l->smooth;
    l->trap[0] = add_trap(g, &l->context, trap_outside(&l->context));
    l->trap[1] = add_trap(g, &l->context, trap_inside(&l->context));
    if (l->context.incoloringmode || g->ntraps)
        g->periodic = 0;
}

static void edges_prepare(const struct fractal_context *context,
                          const struct image *img)
{
    lattice.exact = 0;
    lattice.scale = 1;
    const number_t pixel = layers_edged(context, img);
    if (pixel > 0 && context->edgepixel > 0 &&
        nfabs(context->edgepixel - pixel) > pixel * (number_t)1e-6) {
        lattice.exact = 1;
        lattice.scale = context->edgepixel / pixel;
    }
    /* Not by the pixel: in a view too deep for the numbers to tell its sides
     * apart it is nought, and the edges are drawn all the same. */
    if (!edges_any(context)) {
        if (!lattice.kept.empty())
            std::vector<struct edge_kept>().swap(lattice.kept);
        return;
    }
    lattice.x = context->rs.nc;
    lattice.y = context->rs.ni;
    lattice.dx = (context->rs.mc - context->rs.nc) / img->width / 2;
    lattice.dy = (context->rs.mi - context->rs.ni) / img->height / 2;
    /* All of a small picture, and of a large one the rows around the one being
     * drawn, in 48 megabytes. */
    lattice.across = 64;
    while (lattice.across < 2 * img->width)
        lattice.across *= 2;
    lattice.down = 64;
    while (lattice.down < 2 * img->height &&
           (size_t)lattice.down * lattice.across < (size_t)1 << 21)
        lattice.down *= 2;
    const size_t places = (size_t)lattice.down * lattice.across;
    /* What was kept for another picture is told by its number; only when the
     * numbers run out is it cleared. */
    lattice.picture = (lattice.picture + 1) & ((1U << 19) - 1);
    if (lattice.kept.size() != places || lattice.picture == 0) {
        std::vector<struct edge_kept>(places).swap(lattice.kept);
        lattice.picture = 1;
    }
}

static void plan_layers(struct fractal_context *context, struct image *img)
{
    const struct fractal_layers *layers = context->layers;
    plan.nlayers = plan.nshifters = plan.ngroups = 0;
    edges_prepare(context, img);
    plan.transparent = 0;
    plan.light = {};
    plan.background[0] = plan.background[1] = plan.background[2] = 0;
    if (layers == NULL || !truecolour(img->palette)) {
        /* One layer by itself: a picture of palette entries has nothing to
         * lay one over another with, and shows the one being edited. */
        add_layer(&plan.layers[plan.nlayers++], context, context, img->palette,
                  add_group(context, context, img), 1, BLEND_NORMAL, 100,
                  img, 0);
        return;
    }
    plan.light = layers->light;
    /* The shared calculation is kept by the lowest layer that has none of
     * its own; while the one edited shares it, that is where the commands
     * write it. */
    const struct fractal_context *shared = context;
    if (layers->layer[layers->active].own)
        for (int i = layers->count - 1; i >= 0; i--)
            if (!layers->layer[i].own)
                shared = layers->layer[i].context;
    int sharedgroup = -1;
    /* where each went: among the painted, or, from -1 down, the shifters */
    int went[LAYERS_MAX];
    for (int i = 0; i < layers->count; i++) {
        const struct fractal_layer *l = &layers->layer[i];
        const int edited = i == layers->active;
        went[i] = LAYERS_MAX;
        if (!l->visible || l->opacity <= 0)
            continue;
        const int shifts = blend_shifts(l->blend);
        const struct fractal_context *c = edited ? context : l->context;
        int group;
        if (l->own)
            group = add_group(c, context, img);
        else {
            if (sharedgroup < 0)
                sharedgroup = add_group(shared, context, img);
            group = sharedgroup;
        }
        went[i] = shifts ? -1 - plan.nshifters : plan.nlayers;
        struct plan_layer *made = shifts
                                      ? &plan.shifters[plan.nshifters++].layer
                                      : &plan.layers[plan.nlayers++];
        /* A trap that caught nothing moves nothing; and with no background
         * the lowest layer's leaves nothing there, where it would draw the
         * count for want of anything under it. */
        add_layer(made, c, context, edited ? img->palette : l->palette, group,
                  i == 0 && !shifts && !layers->transparent, l->blend,
                  l->opacity, img, i);
        if (plan.light.on) {
            lights[i].resize(3 * (size_t)made->palette.size);
            light_palette(made->palette, plan.light.remember,
                          lights[i].data());
            made->light.rgb = lights[i].data();
            made->light.remember = plan.light.remember;
        }
    }
    for (int i = 0; i < layers->count; i++) {
        const struct fractal_layer *l = &layers->layer[i];
        if (went[i] >= 0)
            continue;
        const int own = -1 - went[i];
        const int target = l->target > 0 ? l->target - 1 : i - 1;
        struct plan_shifter *s = &plan.shifters[own];
        s->at = -1;
        if (target < 0 || target >= layers->count || target == i ||
            went[target] == LAYERS_MAX)
            continue;
        s->painted = went[target] >= 0;
        s->at = s->painted ? went[target] : -1 - went[target];
        /* they are looked at from the top down: one moves the ones after it,
         * and two that would move each other do so once */
        if (!s->painted && s->at > own)
            s->at = -1;
        s->by = l->multiplier * SHIFT_ENTRIES * 256;
        if (l->blend == BLEND_SHIFT_DOWN)
            s->by = -s->by;
    }
    plan.transparent = layers->transparent;
    for (int k = 0; k < 3; k++)
        plan.background[k] = layers->background[k] / (float)255;
    if (plan.light.on)
        light_colour(plan.background, 0);
}

void layers_prepare(struct fractal_context *context, struct image *img)
{
    /* and the drawings that only the plan before looked at go */
    plan_layers(context, img);
    trapimage_sweep();
}

/* A calculation of one point; where the pixel stands is put where the
 * colouring and the user formula look for it. */
static void follow(const struct plan_group &g, number_t x, number_t y,
                   struct orbit &orbit)
{
    const struct fractal_context &c = g.context;
    if (c.plane)
        recalculate(c.plane, &x, &y);
    orbit.px = x;
    orbit.py = y;
#ifdef USE_SFFE
    cmplxset(sffe_position, x, y);
    if (c.currentformula->flags & SFFE_FRACTAL)
        sffe_select(c.sffeslot);
#endif
    orbit.smooth = g.smooth;
    orbit.periodic = g.periodic;
    orbit.ntraps = g.ntraps;
    orbit.traps = g.traps;
    const orbitfunc go = c.currentformula->orbit;
    if (!c.mandelbrot)
        go(x, y, c.pre, c.pim, c, orbit);
    else if (c.currentformula->flags & STARTZERO)
        go(c.bre, c.bim, x, y, c, orbit);
    else
        go(x + c.bre, y + c.bim, x, y, c, orbit);
}

static void paint(const struct plan_layer &l, const struct orbit &orbit,
                  const struct palette &palette, struct layer_paint *p,
                  number_t shift, int smooth)
{
    const int trap = l.trap[orbit.inside];
    color_px = orbit.px;
    color_py = orbit.py;
    orbit_paint(orbit, trap >= 0 ? &orbit.hits[trap] : NULL, l.context,
                palette, smooth, l.bottom, p, shift,
                l.light.rgb != NULL ? &l.light : NULL);
}

static void paint_rgb(const struct plan_layer &l, const struct layer_paint &p,
                      float rgb[3])
{
    if (p.own)
        rgb[0] = p.rgb[0], rgb[1] = p.rgb[1], rgb[2] = p.rgb[2];
    else
        palette_rgb(l.palette, p.pixel, rgb);
}

static float luma(const float rgb[3])
{
    return 0.299f * rgb[0] + 0.587f * rgb[1] + 0.114f * rgb[2];
}

/* --- the edges ------------------------------------------------------------
 *
 * A layer that draws its edges is looked at around each point as well as at
 * it, on opposite sides at half the thickness. What is compared is not the
 * colours, which may happen to be the same either side of an edge, but where on
 * the palette they were read, before that was wrapped round it: after the
 * colouring speed, the function and the shift, and with nothing said of how the
 * mode came by it. There is an edge at every so many entries, as a map has its
 * contours, whether the place gets there by degrees or at once: they are the
 * outlines the picture would have with so many entries made one. At one, iter
 * has all its bands; with the palette going by at half the speed, every other.
 * Beside those there is the line round the set. Only what has no place on the
 * palette, a picture that traps or true colour, is told by its colours, and
 * there a step has to be taken at once.
 *
 * It is each point's own business, worked out from the fractal and not from
 * the pixels around: the antialiasing takes its samples of the lines as of
 * anything else, and only makes them smooth.
 *
 * The points around one are around its neighbours too. They are all taken from
 * a lattice of half the distance between the picture's own, and what was seen
 * there is kept, so that a picture takes the time of two or three and not of
 * nine. A zoom draws points off the lattice, which are looked around where they
 * stand, as far as the points it keeps were (edgepixel), until the view rests
 * and all are drawn again. */

/* What a layer paints at a place on the lattice, or between two, as it would
 * without edges; and whether that is inside. */
static int edge_paint(const struct plan_layer &l, number_t i, number_t j,
                       const struct palette &palette, number_t shift,
                       struct layer_paint *p)
{
    static thread_local struct orbit orbit;
    number_t x = lattice.x + i * lattice.dx, y = lattice.y + j * lattice.dy;
    rotateback(l.context, x, y);
    follow(plan.groups[l.group], x, y, orbit);
    paint(l, orbit, palette, p, shift,
          l.smooth);
    return orbit.inside;
}

/* What is seen there: a colour by how much there is of it, that, and whether it
 * is inside, sixteen bits a part, less one for the side; or, where the image
 * holds entries of a palette, the entry and the side. Then the place on the
 * palette it was read at, in 256ths of an entry, and no number where there is
 * none. */
struct edge_point {
    uint64_t colour;
    double place;
};
static struct edge_point edge_look(const struct plan_layer &l, number_t i,
                                   number_t j)
{
    struct layer_paint p;
    struct edge_point point;
    const int inside = edge_paint(l, i, j, l.palette, 0, &p);
    /* held to what a double tells apart, and what is no number to nought */
    point.place = !p.placed              ? NAN
                  : !(p.place == p.place) ? 0
                  : p.place > EDGE_VALUE  ? EDGE_VALUE
                  : p.place < -EDGE_VALUE ? -EDGE_VALUE
                                          : (double)p.place;
    if (!truecolour(&l.palette)) {
        point.colour = (uint64_t)p.pixel << 1 | (uint64_t)(inside != 0);
        return point;
    }
    const float a = p.alpha < 0 ? 0 : p.alpha > 1 ? 1 : p.alpha;
    float rgb[3] = {0, 0, 0};
    uint64_t colour = 0;
    if (a > 0)
        paint_rgb(l, p, rgb);
    for (int k = 0; k < 3; k++) {
        const float part = a * rgb[k];
        colour = colour << 16 |
                 (uint64_t)((part < 0 ? 0 : part > 1 ? 1 : part) * 65535 +
                            0.5f);
    }
    point.colour = colour << 16 | (uint64_t)(a * 32767 + 0.5f) << 1 |
                   (uint64_t)(inside != 0);
    return point;
}
static int edge_side(const struct edge_point &p) { return (int)(p.colour & 1); }
static void edge_parts(const struct edge_point &p, float seen[4])
{
    for (int k = 0; k < 3; k++)
        seen[k] = (float)(int)(p.colour >> (48 - 16 * k) & 65535) / 65535;
    seen[3] = (float)(int)(p.colour >> 1 & 32767) / 32767;
}

/* The same through what is kept. Any thread may be writing an entry while
 * another reads it: the parts then do not belong together, which the first,
 * being the place combined with the others, tells. */
static struct edge_point edge_seen(const struct plan_layer &l, int i, int j)
{
    const uint64_t place = (uint64_t)lattice.picture << 45 |
                           (uint64_t)l.id << 40 |
                           (uint64_t)(uint32_t)(i + 2 * EDGE_REACH) << 20 |
                           (uint64_t)(uint32_t)(j + 2 * EDGE_REACH);
    const auto together = [](uint64_t a, uint64_t b) {
        return a ^ (b << 21 | b >> 43);
    };
    /* the layers take turns at the rows; a place with no room of its own is
     * only worked out more than once */
    const int row = (int)((unsigned)j + (unsigned)l.id * 13) & (lattice.down - 1);
    struct edge_kept &kept =
        lattice.kept[(size_t)row * lattice.across + (i & (lattice.across - 1))];
    struct edge_point point;
    point.colour = kept.colour.load(std::memory_order_relaxed);
    uint64_t value = kept.place.load(std::memory_order_relaxed);
    if ((kept.check.load(std::memory_order_relaxed) ^
         together(point.colour, value)) != place) {
        point = edge_look(l, i, j);
        memcpy(&value, &point.place, sizeof(value));
        kept.colour.store(point.colour, std::memory_order_relaxed);
        kept.place.store(value, std::memory_order_relaxed);
        kept.check.store(place ^ together(point.colour, value),
                         std::memory_order_relaxed);
        return point;
    }
    memcpy(&point.place, &value, sizeof(value));
    return point;
}

/* Whether two points are apart: on two sides, one with a place on the palette
 * and one with none, or with an edge between their places. */
static int edge_apart(const struct plan_layer &l, const struct edge_point &a,
                      const struct edge_point &b)
{
    if (edge_side(a) != edge_side(b) ||
        std::isnan(a.place) != std::isnan(b.place))
        return 1;
    if (std::isnan(a.place) || a.place == b.place)
        return 0;
    const double step = l.least[edge_side(a)];
    /* any change at all, at nought; and a place that is meant to be at an edge
     * and misses it by its last digit is there */
    return !(step > 0) || std::floor(a.place / step + 1e-6) !=
                              std::floor(b.place / step + 1e-6);
}

/* Whether the place on the palette jumps between a point and one of those di
 * and dj off it on either side, and does not get there by degrees: a jump is
 * all in one half of the way, however short the way. */
static int edge_jumps(const struct plan_layer &l, number_t i, number_t j,
                      number_t di, number_t dj, struct edge_point from,
                      const struct edge_point side[2])
{
    for (int k = 0; k < 2; k++)
        if (edge_side(side[k]) != edge_side(from) ||
            std::isnan(side[k].place) || std::isnan(from.place))
            return 1;
    const double way[2] = {std::fabs(side[0].place - from.place),
                           std::fabs(side[1].place - from.place)};
    const int back = way[1] > way[0];
    /* flat on one side, or as steep on both */
    if (way[!back] == 0)
        return 1;
    if (way[back] < 1.25 * way[!back])
        return 0;
    struct edge_point to = side[back];
    if (back)
        di = -di, dj = -dj;
    for (int half = 0; half < EDGE_HALVES; half++) {
        di /= 2;
        dj /= 2;
        const struct edge_point middle = edge_look(l, i + di, j + dj);
        if (std::isnan(middle.place))
            return 1;
        if (std::fabs(middle.place - from.place) >
            std::fabs(to.place - middle.place))
            to = middle;
        else
            from = middle, i += di, j += dj;
    }
    return std::fabs(to.place - from.place) > way[back] / 2;
}

/* The same for what has only a colour: whether the step from one point to
 * another is taken at once. */
static float paint_step(const float a[4], const float b[4])
{
    float step = 0;
    for (int k = 0; k < 4; k++)
        step = std::fabs(a[k] - b[k]) > step ? std::fabs(a[k] - b[k]) : step;
    return step;
}
static int edge_steps(const struct plan_layer &l, number_t i, number_t j,
                      number_t di, number_t dj, const float from[4],
                      const float to[4])
{
    const float all = paint_step(from, to);
    float a[4], b[4], step = all;
    for (int k = 0; k < 4; k++)
        a[k] = from[k], b[k] = to[k];
    for (int half = 0; half < 3; half++) {
        float middle[4];
        di /= 2;
        dj /= 2;
        edge_parts(edge_look(l, i + di, j + dj), middle);
        const float first = paint_step(a, middle), last = paint_step(middle, b);
        step = first > last ? first : last;
        for (int k = 0; k < 4; k++)
            (first > last ? b : a)[k] = middle[k];
        if (!(first > last))
            i += di, j += dj;
    }
    return step * 255 * 2 >= EDGE_STEP && step >= 0.3f * all;
}

/* Whether there is an edge between a point and those di and dj off it on
 * either side. */
static int edge_between(const struct plan_layer &l, number_t i, number_t j,
                        number_t di, number_t dj, const struct edge_point &here,
                        const struct edge_point side[2])
{
    if (edge_apart(l, here, side[0]) || edge_apart(l, here, side[1]))
        return 1;
    if (!std::isnan(here.place))
        return 0;
    if (side[0].colour == here.colour && side[1].colour == here.colour)
        return 0;
    if (!truecolour(&l.palette))
        return 1;
    float middle[4], seen[2][4], step = 0;
    edge_parts(here, middle);
    edge_parts(side[0], seen[0]);
    edge_parts(side[1], seen[1]);
    for (int k = 0; k < 4; k++) {
        const float bend = std::fabs(seen[0][k] - 2 * middle[k] + seen[1][k]);
        step = bend > step ? bend : step;
    }
    if (step * 255 < EDGE_STEP)
        return 0;
    const int back = paint_step(middle, seen[1]) > paint_step(middle, seen[0]);
    return edge_steps(l, i, j, back ? -di : di, back ? -dj : dj, middle,
                      seen[back]);
}

/* The edges of a layer at a point, given as calculate_layered is, as far off
 * as those of its side are looked for. */
static void paint_edge(const struct plan_layer &l, number_t x, number_t y,
                       number_t reach, struct layer_paint *p, number_t shift)
{
    my_rotate(l.context, x, y);
    number_t i = (x - lattice.x) / lattice.dx;
    number_t j = (y - lattice.y) / lattice.dy;
    number_t slope = reach * nsqrt((number_t)0.5);
    /* A line as wide as the points are apart is as good as they can show it
     * along the axes; a wider one is to be as wide across a slope. */
    const int looks = nfloor(reach + (number_t)0.5) < 3 ? 2 : 4;
    if (!lattice.exact || lattice.scale != 1) {
        reach = nfloor(reach + (number_t)0.5);
        reach = reach < 1 ? (number_t)1 : reach;
        slope = nfloor(slope + (number_t)0.5);
    }
    if (lattice.exact) {
        reach *= lattice.scale;
        slope *= lattice.scale;
    } else {
        i = nfloor(i / 2 + (number_t)0.5) * 2;
        j = nfloor(j / 2 + (number_t)0.5) * 2;
        /* and the view may have run off the picture it began as */
        if (!(i > -EDGE_REACH && i < EDGE_FURTHEST && j > -EDGE_REACH &&
              j < EDGE_FURTHEST))
            i = j = 0;
    }
    const auto see = [&](number_t di, number_t dj) {
        return lattice.exact ? edge_look(l, i + di, j + dj)
                             : edge_seen(l, (int)(i + di), (int)(j + dj));
    };
    const struct edge_point here = see(0, 0);
    for (int look = 0; look < looks; look++) {
        const number_t di = look == 0 ? reach : look == 1 ? (number_t)0 : slope;
        const number_t dj = look == 0   ? (number_t)0
                            : look == 1 ? reach
                            : look == 2 ? slope
                                        : -slope;
        const struct edge_point side[2] = {see(di, dj), see(-di, -dj)};
        if (!edge_between(l, i, j, di, dj, here, side))
            continue;
        /* Where the colour got here by degrees it is the one there would be
         * without edges: where such lines close up it is the picture there
         * was. */
        if (!edge_jumps(l, i, j, di, dj, here, side)) {
            edge_paint(l, i, j, l.palette, shift, p);
            p->placed = 0;
            return;
        }
        /* One colour all the way across, the brighter of the two: half of a
         * line round the set would be as black as the set is. But not that of a
         * side painted whole, which would grow by it. */
        const struct edge_point *best = &here;
        int at = 0;
        float most[4], seen[4];
        edge_parts(here, most);
        for (int k = 0; k < 2; k++) {
            if (edge_side(side[k]) != edge_side(here) &&
                !(l.reach[edge_side(side[k])] > 0))
                continue;
            edge_parts(side[k], seen);
            if (truecolour(&l.palette)
                    ? seen[3] > most[3] ||
                          (seen[3] == most[3] && luma(seen) > luma(most))
                    : best->colour >> 1 == l.palette.pixels[0]) {
                best = &side[k];
                at = k ? -1 : 1;
                edge_parts(*best, most);
            }
        }
        if (shift != 0) {
            edge_paint(l, i + at * di, j + at * dj, l.palette, shift, p);
            return;
        }
        p->placed = 0;
        if (!truecolour(&l.palette)) {
            p->own = 0;
            p->alpha = 1;
            p->pixel = (unsigned int)(best->colour >> 1);
            return;
        }
        p->own = 1;
        p->pixel = l.palette.pixels[0];
        p->alpha = most[3];
        for (int k = 0; k < 3; k++)
            p->rgb[k] = most[3] > 0 ? most[k] / most[3] : 0;
        return;
    }
    p->pixel = l.palette.pixels[0];
    p->alpha = 0;
    p->own = 0;
}

void layers_exact(void) { lattice.exact = 1; }

/* --- the light ------------------------------------------------------------
 *
 * What a screen shows stops at black and at white, and a picture of layers
 * goes past both: two bright ones added are brighter than white, two dark ones
 * multiplied darker than the eight bits can tell from black. Cut there, what
 * they were is gone.
 *
 * So the colours are kept as film keeps them. A colour is what the screen
 * would show, from nought to one, and stands for an amount of light: the same
 * up to seven tenths, and from there on ever more light for ever less white,
 * without end. No way of laying one over another leaves that range, but for
 * adding, which adds the light. And only at the end is the light exposed --
 * multiplied -- and shown, in eight bits, once.
 *
 * With nothing to do the end undoes the beginning, and the picture is the one
 * the palettes have. */
#define FILM_KNEE 0.7f
/* What rounds to white has less than FILM_WHITE left to it, and what was white
 * to begin with exactly that: a little over three times the light of the knee.
 * Beyond it the film is of no concern to the screen, and gains its light by
 * the square, so that a thousand is still told from two in a float. */
#define FILM_WHITE_LIGHT 2.2578704f /* .7 + .3 ln(.3 * 600) */

float light_film(float light)
{
    if (!(light > FILM_KNEE))
        return light > 0 ? light : 0;
    if (light < FILM_WHITE_LIGHT)
        return 1 - (1 - FILM_KNEE) *
                       std::exp((FILM_KNEE - light) / (1 - FILM_KNEE));
    return 1 - FILM_WHITE * std::sqrt(FILM_WHITE_LIGHT / light);
}

float light_unfilm(float shown)
{
    if (!(shown > FILM_KNEE))
        return shown > 0 ? shown : 0;
    float left = 1 - shown;
    if (left > FILM_WHITE)
        return FILM_KNEE -
               (1 - FILM_KNEE) * std::log(left / (1 - FILM_KNEE));
    if (left < 1e-6f)
        left = 1e-6f;
    return FILM_WHITE_LIGHT * (FILM_WHITE / left) * (FILM_WHITE / left);
}

static float largest(const float rgb[3])
{
    const float m = rgb[0] > rgb[1] ? rgb[0] : rgb[1];
    return m > rgb[2] ? m : rgb[2];
}
static float smallest(const float rgb[3])
{
    const float m = rgb[0] < rgb[1] ? rgb[0] : rgb[1];
    return m < rgb[2] ? m : rgb[2];
}

/* How a colour without a tint remembers one: black is a thousandth of it,
 * white as many times it as makes the least of its three white, and a grey has it under half of one of the 256
 * steps a screen has, too little to be seen until it is asked for. The first is
 * REMEMBER_DARK, in layers.h. */
#define REMEMBER_VEIL 0.0018f

/* The entries go round. A pure black, white or grey among them has the tint of
 * the nearest colours either side, the nearer the more of it: a grey has none
 * of its own, and a palette without colours none to give. An entry all but
 * grey is a source only for want of a better: what eight bits left it of a
 * tint is mostly their rounding. */
void light_palette(const struct palette &palette, int remember, float *rgb)
{
    const int n = palette.size - 1;
    for (int i = 0; i <= n; i++)
        palette_rgb(palette, palette.pixels[i], rgb + 3 * i);
    std::vector<int> before, after;
    float enough = 7.5f / 255;
    if (remember && n > 0) {
        float most = 0;
        for (int i = 1; i <= n; i++) {
            const float *c = rgb + 3 * i;
            const float tint = largest(c) - smallest(c);
            most = tint > most ? tint : most;
        }
        if (most < enough)
            enough = most;
        if (most > 0) {
            before.assign((size_t)n, 0);
            after.assign((size_t)n, 0);
            /* twice round, to come back to the start knowing */
            for (int i = 0, last = -1; i < 2 * n; i++) {
                const float *c = rgb + 3 * (1 + i % n);
                if (largest(c) - smallest(c) >= enough)
                    last = i;
                if (i >= n)
                    before[(size_t)(i - n)] = i - last;
            }
            for (int i = 2 * n - 1, last = -1; i >= 0; i--) {
                const float *c = rgb + 3 * (1 + i % n);
                if (largest(c) - smallest(c) >= enough)
                    last = i;
                if (i < n)
                    after[(size_t)i] = last - i;
            }
        }
    }
    std::vector<float> tints(before.size() * 3);
    for (size_t i = 0; i < before.size(); i++) {
        const float *here = rgb + 3 * (1 + i);
        if (largest(here) > smallest(here))
            continue;
        const float *a = rgb + 3 * (1 + (i + 2 * (size_t)n -
                                         (size_t)before[i]) % (size_t)n);
        const float *b = rgb + 3 * (1 + (i + (size_t)after[i]) % (size_t)n);
        float *t = &tints[3 * i];
        for (int k = 0; k < 3; k++)
            t[k] = a[k] / largest(a) / (float)before[i] +
                   b[k] / largest(b) / (float)after[i];
        const float m = largest(t);
        for (int k = 0; k < 3; k++)
            t[k] /= m;
    }
    for (int i = 0; i <= n; i++) {
        float *c = rgb + 3 * i;
        if (i == 0 || before.empty() || largest(c) > smallest(c)) {
            light_colour(c, remember);
            continue;
        }
        const float *t = &tints[3 * (size_t)(i - 1)];
        const float grey = c[0], y = luma(t);
        /* a tint with next to nothing of one of them would need no end of
         * light: a twentieth it has */
        const float least = smallest(t) > 0.05f ? smallest(t) : 0.05f;
        for (int k = 0; k < 3; k++)
            if (grey <= 0)
                c[k] = t[k] * REMEMBER_DARK;
            else if (grey >= 1)
                c[k] = light_film((t[k] > least ? t[k] : least) *
                                  FILM_WHITE_LIGHT / least);
            else
                c[k] = grey + (t[k] - y) * REMEMBER_VEIL;
    }
}

void light_show(const struct layer_light &light, float rgb[3])
{
    const float gain = std::exp2((float)light.exposure);
    const float contrast = (float)(light.contrast / 100);
    const float saturation = (float)light.saturation;
    for (int k = 0; k < 3; k++)
        rgb[k] = light_unfilm(rgb[k]) * gain;
    const float most = largest(rgb);
    if (contrast != 1 && most > 0) {
        /* by the brightest of the three, so that the tint stays; about a half,
         * which stands still */
        const float by = std::pow(2 * most, contrast - 1);
        for (int k = 0; k < 3; k++)
            rgb[k] *= by;
    }
    for (int k = 0; k < 3; k++)
        rgb[k] = light_film(rgb[k]);
    if (saturation == 1)
        return;
    const float y = luma(rgb);
    float by = saturation;
    if (by > 1) {
        /* as far as the screen goes and no further: cut a channel at a time
         * the tint would turn */
        for (int k = 0; k < 3; k++) {
            const float d = rgb[k] - y;
            const float room = d > 0 ? (1 - y) / d : d < 0 ? -y / d : by;
            by = room < by ? room : by;
        }
        if (by < 1)
            by = 1;
    }
    for (int k = 0; k < 3; k++)
        rgb[k] = y + (rgb[k] - y) * by;
}

/* What the screen shows as black, or short of white by as much: a colour that
 * is kept as light is not nought or one to the last digit. */
#define NEXT_TO_NONE (0.5f / 255)

static float blended(int blend, float under, float over, int light)
{
    switch (blend) {
        case BLEND_MULTIPLY:
            return under * over;
        case BLEND_SCREEN:
            return under + over - under * over;
        case BLEND_OVERLAY:
            return under <= 0.5f ? 2 * under * over
                                 : 1 - 2 * (1 - under) * (1 - over);
        case BLEND_SUBTRACT:
            return 0.5f + (under - over) / 2;
        case BLEND_HARD_LIGHT:
            return blended(BLEND_OVERLAY, over, under, 0);
        case BLEND_SOFT_LIGHT: {
            if (over <= 0.5f)
                return under - (1 - 2 * over) * under * (1 - under);
            const float up = under <= 0.25f
                                 ? ((16 * under - 12) * under + 4) * under
                                 : std::sqrt(under);
            return under + (2 * over - 1) * (up - under);
        }
        case BLEND_PIN_LIGHT: {
            const float bound = over <= 0.5f ? 2 * over : 2 * over - 1;
            return (over <= 0.5f) == (under > bound) ? bound : under;
        }
        case BLEND_ADD:
            if (light)
                return light_film(light_unfilm(under) + light_unfilm(over));
            return under + over > 1 ? 1 : under + over;
        case BLEND_COLOR_DODGE:
            /* black stays, even under white */
            if (under <= NEXT_TO_NONE)
                return under;
            return under >= 1 - over ? 1 : under / (1 - over);
        case BLEND_COLOR_BURN:
            /* and white, even under black */
            if (under >= 1 - NEXT_TO_NONE)
                return under;
            return 1 - under >= over ? 0 : 1 - (1 - under) / over;
        case BLEND_EXCLUSION:
            return under + over - 2 * under * over;
        case BLEND_DIFFERENCE:
            return under > over ? under - over : over - under;
        case BLEND_LIGHTEN:
            return under > over ? under : over;
        case BLEND_DARKEN:
            return under < over ? under : over;
        default:
            return over;
    }
}

/* A colour as bright as asked for, its tint kept: as much of it as there is
 * room for between black and white, for none of the three to be cut. */
static void with_luma(const float rgb[3], float y, float out[3])
{
    const float was = luma(rgb);
    const float up = largest(rgb) - was, down = was - smallest(rgb);
    float by = 1;
    if (up > 0 && by * up > 1 - y)
        by = (1 - y) / up;
    if (down > 0 && by * down > y)
        by = y / down;
    for (int k = 0; k < 3; k++)
        out[k] = y + (rgb[k] - was) * by;
}

/* And one with as much tint as asked for, from none in its least to that in its
 * most. A grey has none to be made more of, nor one that only remembers it:
 * that is less than a step of the 256. */
static void with_tint(const float rgb[3], float tint, float out[3])
{
    const float least = smallest(rgb), has = largest(rgb) - least;
    const float by = has > 1.5f * NEXT_TO_NONE ? tint / has : 0;
    for (int k = 0; k < 3; k++)
        out[k] = (rgb[k] - least) * by;
}

/* The ways that need the three at once. */
static int blends_whole(int blend)
{
    return blend >= BLEND_HUE && blend <= BLEND_LUMINOSITY;
}
static void blended_whole(int blend, const float under[3], const float over[3],
                          float out[3])
{
    float tinted[3];
    switch (blend) {
        case BLEND_HUE:
            with_tint(over, largest(under) - smallest(under), tinted);
            with_luma(tinted, luma(under), out);
            break;
        case BLEND_SATURATION:
            with_tint(under, largest(over) - smallest(over), tinted);
            with_luma(tinted, luma(under), out);
            break;
        case BLEND_COLOR:
            with_luma(over, luma(under), out);
            break;
        default:
            with_luma(under, luma(over), out);
            break;
    }
}

void layer_blend(int blend, float alpha, const float above[3], float below[4],
                 int light)
{
    const float under = below[3];
    float whole[3];
    if (blends_whole(blend) && under > 0) {
        const float beneath[3] = {below[0] / under, below[1] / under,
                                  below[2] / under};
        blended_whole(blend, beneath, above, whole);
    }
    for (int k = 0; k < 3; k++) {
        float c = above[k];
        /* blended with what is under it for as much of that as there is, and
         * itself over nothing */
        if (blend != BLEND_NORMAL && under > 0)
            c = (1 - under) * c +
                under * (blends_whole(blend)
                             ? whole[k]
                             : blended(blend, below[k] / under, c, light));
        below[k] = alpha * c + (1 - alpha) * below[k];
    }
    below[3] = alpha + (1 - alpha) * under;
}

unsigned int calculate_layered(number_t x, number_t y)
{
    /* one a thread and not on the stack: with every trap they are some
     * kilobytes, and nothing in them is worth clearing between two pixels */
    static thread_local struct orbit orbits[LAYERS_MAX];
    struct layer_paint paints[LAYERS_MAX];
    unsigned int followed = 0;
    int lowest = plan.nlayers;

    const auto orbit_of = [&](const struct plan_layer &l) -> struct orbit & {
        if (!(followed & (1U << l.group))) {
            follow(plan.groups[l.group], x, y, orbits[l.group]);
            followed |= 1U << l.group;
        }
        return orbits[l.group];
    };

    /* A layer at the point: whole, or the edges of the side it is on. */
    const auto look = [&](const struct plan_layer &l, struct layer_paint *p,
                          number_t shift) {
        int side = 0;
        if (!(l.reach[0] > 0 && l.reach[1] > 0)) {
            const struct orbit &orbit = orbit_of(l);
            side = orbit.inside != 0;
            if (!(l.reach[side] > 0)) {
                paint(l, orbit, l.palette, p, shift, l.smooth);
                return;
            }
        } else if (l.reach[0] != l.reach[1])
            side = orbit_of(l).inside != 0;
        paint_edge(l, x, y, l.reach[side], p, shift);
    };

    /* First whoever moves a palette, for the others to be read at the place
     * they are moved to. */
    number_t moved[2][LAYERS_MAX];
    if (plan.nshifters) {
        for (int i = 0; i < LAYERS_MAX; i++)
            moved[0][i] = moved[1][i] = 0;
        for (int i = plan.nshifters - 1; i >= 0; i--) {
            const struct plan_shifter &s = plan.shifters[i];
            if (s.at < 0)
                continue;
            struct layer_paint p;
            float rgb[3];
            look(s.layer, &p, moved[0][i]);
            if (!(p.alpha > 0))
                continue;
            paint_rgb(s.layer, p, rgb);
            moved[s.painted][s.at] +=
                s.by * (number_t)((p.alpha > 1 ? 1 : p.alpha) *
                                  s.layer.opacity * luma(rgb));
        }
    }

    /* From the top down, as far as can be seen. */
    while (lowest > 0) {
        const struct plan_layer &l = plan.layers[--lowest];
        const number_t shift = plan.nshifters ? moved[1][lowest] : 0;
        look(l, &paints[lowest], shift);
        paints[lowest].alpha *= l.opacity;
        if (paints[lowest].alpha >= 1 && l.blend == BLEND_NORMAL)
            break;
    }

#ifdef USE_SFFE
    /* everything else goes by the picture's own */
    sffe_select(0);
#endif

    if (plan.nlayers == 0) {
        /* no layer to be seen: the background alone */
        lowest = 0;
    } else if (lowest == plan.nlayers - 1 && !paints[lowest].own &&
               (paints[lowest].alpha >= 1 ||
                !truecolour(&plan.layers[lowest].palette)))
        /* one colour and nothing over or under it: the pixel as it is */
        return paints[lowest].pixel;

    /* And up again, one over another, over nothing: the background is laid
     * under them at the end, so that the lowest is itself whatever way it is
     * blended. */
    const struct palette &format =
        plan.nlayers ? plan.layers[0].palette : cpalette;
    float seen[4] = {0, 0, 0, 0};
    for (int i = lowest; i < plan.nlayers; i++) {
        const struct layer_paint &p = paints[i];
        float rgb[3];
        if (!(p.alpha > 0))
            continue;
        paint_rgb(plan.layers[i], p, rgb);
        layer_blend(plan.layers[i].blend, p.alpha > 1 ? 1 : p.alpha, rgb, seen,
                    plan.light.on);
    }
    if (!plan.transparent)
        for (int k = 0; k < 3; k++)
            seen[k] += (1 - seen[3]) * plan.background[k];
    if (plan.light.on) {
        /* the colour, and not how much of it there is */
        const float there = plan.transparent ? seen[3] : 1;
        if (there > 0) {
            for (int k = 0; k < 3; k++)
                seen[k] /= there;
            light_show(plan.light, seen);
            for (int k = 0; k < 3; k++)
                seen[k] *= there;
        }
    }
    unsigned int pixel = palette_pixel(format, seen);
    const unsigned int spare = ~format.info.truec.allmask;
    if (plan.transparent && format.type == TRUECOLOR && spare != 0) {
        const float a = seen[3] <= 0 ? 0 : seen[3] >= 1 ? 1 : seen[3];
        /* spare is one byte of the four */
        pixel |= (unsigned int)(a * 255 + 0.5f) * (spare / 255);
        return pixel;
    }
    return pixel + format.info.truec.alpha;
}

int layered_palette_cell(number_t x, number_t y, const struct palette *served)
{
    static struct orbit orbit;
    struct layer_paint p;
    const struct plan_layer &l = plan.layers[0];
    follow(plan.groups[l.group], x, y, orbit);
#ifdef USE_SFFE
    sffe_select(0);
#endif
    const int trap = l.trap[orbit.inside];
    /* a colour of the picture of a trap is none of the palette's */
    if (trap >= 0 && plan.groups[l.group].traps[trap].image != NULL &&
        orbit.hits[trap].hit)
        return -1;
    paint(l, orbit, *served, &p, 0, l.smooth);
    return (int)p.pixel;
}
