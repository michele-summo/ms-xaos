/* The layers, the orbit traps and the transparency palette.
 *
 * All three go through calculate_layered, which follows the orbit by a loop of
 * its own and colours it afterwards. So the first thing to hold is that it
 * draws what the old loops draw: for every formula there is, under every
 * colouring there is, one opaque layer is the picture that was, to the bit.
 * After that the parts: a layer with its own calculation is the picture that
 * calculation makes; what is laid over what; what a trap catches, against the
 * orbit followed here by hand and against trap() of a user formula; whose
 * palette a layer that is not drawn moves, and how far; what is left of the
 * colours when they are kept as light, and what comes back of them; where on
 * the transparency palette a colour falls; and what a picture as a trap
 * brings.
 *
 * formulas.cpp is included rather than linked, since what colours is static
 * in it; the rest is the engine as it is.
 */
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <initializer_list>

#include "formulas.cpp"
#include "plane.h"
#include "juliaview.h"

struct taskinfo definfo;
int ethreads = 0;
int nthreads = 1;
void pth_function(void (*fn)(void *, struct taskinfo *, int, int), void *data,
                  int range)
{
    fn(data, &definfo, 0, range);
}
void pth_synchronize(void) {}
const char *qt_gettext(const char *, const char *t) { return t; }

static int failures = 0;
static char what[512];

static void check(int ok, const char *text)
{
    if (!ok) {
        printf("FAIL   %s\n", text);
        failures++;
    } else
        printf("ok     %s\n", text);
}

/* A picture of a file that is its own pixels: two sides and the bytes. And a
 * drawing, of two proportions after a nought: red above, blue below, at
 * whatever size it is asked for. */
static int drawings = 0;
static int decode(const unsigned char *bytes, size_t nbytes, int longest,
                  int *width, int *height, unsigned char **rgba)
{
    if (nbytes == 3 && bytes[0] == 0) {
        const int most = bytes[1] > bytes[2] ? bytes[1] : bytes[2];
        if (!longest)
            longest = most;
        *width = bytes[1] * longest / most;
        *height = bytes[2] * longest / most;
        *rgba = (unsigned char *)calloc((size_t)*width * *height, 4);
        for (int i = 0; i < *width * *height; i++) {
            (*rgba)[4 * i + (i < *width * *height / 2 ? 0 : 2)] = 255;
            (*rgba)[4 * i + 3] = 255;
        }
        drawings++;
        return 2;
    }
    if (nbytes < 2 || nbytes != 2 + (size_t)4 * bytes[0] * bytes[1])
        return 0;
    *width = bytes[0];
    *height = bytes[1];
    *rgba = (unsigned char *)malloc(nbytes);
    memcpy(*rgba, bytes + 2, nbytes - 2);
    return 1;
}

static unsigned int entries[3][249];
static struct palette palettes[3];
static struct image picture;

static void make_palettes(void)
{
    for (int p = 0; p < 3; p++) {
        struct palette *q = &palettes[p];
        q->type = TRUECOLOR;
        q->size = q->maxentries = 249;
        q->end = 248;
        q->pixels = entries[p];
        q->info.truec.rshift = 16;
        q->info.truec.gshift = 8;
        q->info.truec.rmask = 0xff0000;
        q->info.truec.gmask = 0xff00;
        q->info.truec.bmask = 0xff;
        q->info.truec.allmask = 0xffffff;
        q->info.truec.byteexact = 1;
        q->info.truec.alpha = (int)0xff000000;
        for (int i = 0; i < 249; i++)
            entries[p][i] =
                0xff000000 | (((unsigned int)i * 2654435761u + p * 77777) >> 8);
    }
    picture.width = 320;
    picture.height = 240;
    picture.samples = 1;
    picture.palette = &palettes[0];
}

static struct fractal_context *context(int formula)
{
    struct fractal_context *c = make_fractalc(formula, 4, 3);
    c->s = formulas[formula].v;
    c->mandelbrot = formulas[formula].mandelbrot;
    c->pre = formulas[formula].pre;
    c->pim = formulas[formula].pim;
    c->periodicity = 0;
    c->maxiter = 60;
    return c;
}

static void userformula(struct fractal_context *c, const char *formula,
                        const char *initial)
{
    if (sffe_parse(&c->userformula, formula) != 0 ||
        (initial[0] && sffe_parse(&c->userinitial, initial) != 0))
        check(0, "a formula of the test does not parse");
    sffe_setlocal(c);
}

/* What calculate() does with the loops there always were. */
static unsigned int plainly(number_t x, number_t y)
{
    if (cfractalc.plane)
        recalculate(cfractalc.plane, &x, &y);
    color_px = x;
    color_py = y;
    cmplxset(sffe_position, x, y);
    if (!cfractalc.mandelbrot)
        return cfractalc.calculate[0](x, y, cfractalc.pre, cfractalc.pim);
    if (cformula.flags & STARTZERO)
        return cfractalc.calculate[0](cfractalc.bre, cfractalc.bim, x, y);
    return cfractalc.calculate[0](x + cfractalc.bre, y + cfractalc.bim, x, y);
}

/* Points a side: every formula under every colouring is two thousand views, and
 * a pass at 113 bits costs thirty times one at 64. */
#ifdef USE_FLOAT128
#define SIDE 10
#else
#define SIDE 24
#endif
struct view {
    unsigned int at[SIDE * SIDE];
};
static number_t place(int i, number_t middle, number_t range)
{
    return middle + ((number_t)i + (number_t)0.37 - SIDE / 2) * range / SIDE;
}
template <class Pixel>
static struct view look(const struct fractal_context *c, Pixel pixel)
{
    struct view v;
    for (int j = 0; j < SIDE; j++)
        for (int i = 0; i < SIDE; i++)
            v.at[j * SIDE + i] =
                pixel(place(i, c->s.cr, c->s.rr), place(j, c->s.ci, c->s.ri));
    return v;
}
static struct view plain_view(struct fractal_context *c, struct palette *p)
{
    struct fractal_layers *layers = c->layers;
    c->layers = NULL;
    picture.palette = p;
    set_fractalc(c, &picture);
    c->layers = layers;
    return look(c, plainly);
}
/* As the picture is drawn: set_fractalc says whether it is layered. */
static struct view drawn_view(struct fractal_context *c, struct palette *p)
{
    picture.palette = p;
    set_fractalc(c, &picture);
    return cfractalc.layered ? look(c, calculate_layered) : look(c, plainly);
}
/* Through calculate_layered whether it needs it or not. */
static struct view layered_view(struct fractal_context *c, struct palette *p)
{
    picture.palette = p;
    set_fractalc(c, &picture);
    layers_prepare(c, &picture);
    return look(c, calculate_layered);
}
static int same(const struct view &a, const struct view &b)
{
    return !memcmp(a.at, b.at, sizeof(a.at));
}
static int differing(const struct view &a, const struct view &b)
{
    int n = 0;
    for (int i = 0; i < SIDE * SIDE; i++)
        n += a.at[i] != b.at[i];
    return n;
}

static struct fractal_layers *stack(int count, int active)
{
    static struct fractal_layers layers;
    memset(&layers, 0, sizeof(layers));
    layers.count = count;
    layers.active = active;
    for (int i = 0; i < count; i++) {
        layers.layer[i].visible = 1;
        layers.layer[i].opacity = 100;
    }
    return &layers;
}

static void set_colouring(struct fractal_context *c, int out, int in)
{
    c->coloringmode = (OutColormodeClass::OutColormode)out;
    c->incoloringmode = in;
}

/* --- one opaque layer is the picture that was ----------------------------- */

static void test_every_formula(void)
{
    int pictures = 0;
    for (int f = 0; f < nformulas; f++) {
        struct fractal_context *c = context(f);
        int wrong = 0;
        if (formulas[f].flags & SFFE_FRACTAL)
            userformula(c, "z^2+c*p2", "c/2");
        for (int julia = 0; julia < 2; julia++) {
            c->mandelbrot = !julia;
            if (julia)
                c->pre = (number_t)-0.6, c->pim = (number_t)0.42;
            /* every outside mode, each with an inside one, all of both */
            for (int m = 0; m < INCOLORING_TRAP; m++) {
                set_colouring(c, m % (OutColormodeClass::ColOut_tessell + 1),
                              m);
                c->intcolor = c->outtcolor = 1 + m % 10;
                c->bailoutmode = m % BAILOUTMODES;
                /* The unrolled loops look at the bailout every eighth pass,
                 * and so miss an orbit that leaves a strip and is back within
                 * the eight: the loop here sees it go. The three shapes that
                 * are strips are left to the formulas that are not unrolled. */
                if (f == 0 && c->bailoutmode >= BAILOUT_REAL &&
                    c->bailoutmode <= BAILOUT_BOTH)
                    c->bailoutmode = BAILOUT_CIRCLE;
                c->plane = m % 7;
                c->outfbmscaling = c->outtessellscaling = m % 3;
                struct view old = plain_view(c, &palettes[0]);
                struct view now = layered_view(c, &palettes[0]);
                pictures++;
                if (!same(old, now)) {
                    if (!wrong++)
                        printf("       %s, outside %d inside %d: %d of %d\n",
                               formulas[f].shortname, m % 24, m,
                               differing(old, now), SIDE * SIDE);
                }
            }
        }
        snprintf(what, sizeof(what), "%s: one opaque layer is the picture",
                 formulas[f].shortname);
        check(!wrong, what);
        free_fractalc(c);
    }
    printf("       (%d pictures)\n", pictures);
}

/* Smooth colouring with the Newton simulation, whose quantity is another. */
static void test_newton_simulation(void)
{
    int f = 0;
    while (!(formulas[f].flags & SFFE_FRACTAL))
        f++;
    struct fractal_context *c = context(f);
    c->newtonmodesffe = 1;
    userformula(c, "z-(z^3-1)/(3*z^2)", "");
    for (int m : {0, 3, 9, 10, 21}) {
        set_colouring(c, m, 1);
        snprintf(what, sizeof(what), "the Newton simulation, outside %d", m);
        check(same(plain_view(c, &palettes[0]), layered_view(c, &palettes[0])),
              what);
    }
    free_fractalc(c);
}

/* A period stops an orbit nobody reads the inside of, and only such a one. */
static void test_periods(void)
{
    struct fractal_context *c = context(0);
    c->maxiter = 3000;
    /* a period is looked for to within a pixel: small ones */
    picture.width = 1 << 20;
    set_colouring(c, 0, 0);
    struct view all = layered_view(c, &palettes[0]);
    c->periodicity = 1;
    struct view found = layered_view(c, &palettes[0]);
    check(same(all, found), "looking for periods leaves the flat inside alone");
    set_colouring(c, 0, 1);
    struct view inside = layered_view(c, &palettes[0]);
    c->periodicity = 0;
    check(same(inside, layered_view(c, &palettes[0])),
          "and is not done when the inside is coloured");
    picture.width = 320;
    free_fractalc(c);
}

/* --- when the old loops are left ------------------------------------------- */

static void test_needed(void)
{
    struct fractal_context *c = context(0);
    check(!layers_needed(c, &palettes[0]), "a plain picture has no layers");
    c->layers = stack(1, 0);
    check(!layers_needed(c, &palettes[0]), "nor has one with a single layer");
    c->layers->layer[0].opacity = 50;
    check(layers_needed(c, &palettes[0]), "a single layer half there has");
    c->layers = NULL;
    c->alphacount = 2;
    check(layers_needed(c, &palettes[0]), "a transparency palette needs them");
    c->alphacount = 0;
    c->coloringmode = OutColormodeType::ColOut_trap;
    check(layers_needed(c, &palettes[0]), "and so does a trap");
    free_fractalc(c);
}

/* --- calculations shared and not ------------------------------------------ */

static void test_calculations(void)
{
    struct fractal_context *low = context(0), *high = context(1);
    set_colouring(low, 0, 1);
    set_colouring(high, 9, 0);
    high->maxiter = 35;
    high->s = low->s; /* one view for all */
    struct view lowalone = plain_view(low, &palettes[0]);
    struct view highalone = plain_view(high, &palettes[1]);

    struct fractal_layers *l = stack(2, 1);
    l->layer[0].context = low;
    l->layer[0].palette = &palettes[0];
    l->layer[1].own = 1;
    high->layers = l;
    check(same(drawn_view(high, &palettes[1]), highalone),
          "a layer with its own calculation is that calculation's picture");
    l->layer[1].visible = 0;
    check(same(drawn_view(high, &palettes[1]), lowalone),
          "hidden, the one below is seen");

    /* shared: the colouring of the one over the calculation of the other */
    l->layer[1].visible = 1;
    l->layer[1].own = 0;
    l->active = 0;
    l->layer[1].context = high;
    l->layer[1].palette = &palettes[1];
    high->layers = NULL;
    low->layers = l;
    struct fractal_context *both = context(0);
    set_colouring(both, 9, 0);
    check(same(drawn_view(low, &palettes[0]), plain_view(both, &palettes[1])),
          "a layer that shares it is the shared calculation's picture");
    /* edited, the shared layer is where the shared calculation is kept */
    low->layers = NULL;
    high->layers = l;
    l->active = 1;
    l->layer[0].context = low;
    l->layer[0].palette = &palettes[0];
    check(same(drawn_view(high, &palettes[1]),
               plain_view(high, &palettes[1])),
          "and brings its calculation along while it is edited");
    l->layer[1].visible = 0;
    {
        set_colouring(high, 0, 1);
        struct view lowest = plain_view(high, &palettes[0]);
        check(same(drawn_view(high, &palettes[1]), lowest),
              "to the lowest layer as well");
    }
    free_fractalc(both);
    free_fractalc(low);
    free_fractalc(high);
}

/* Two user formulas in one pixel, each with its history of z. */
static void test_user_formulas(void)
{
    int f = 0;
    while (!(formulas[f].flags & SFFE_FRACTAL))
        f++;
    struct fractal_context *a = context(f), *b = context(f);
    a->mandelbrot = b->mandelbrot = 1;
    a->maxiter = b->maxiter = 25;
    set_colouring(a, 1, 1);
    set_colouring(b, 9, 2);
    userformula(b, "z^3+c-p3/4", "c");
    struct view second = plain_view(b, &palettes[1]);
    userformula(a, "z^2+c+p1/5", "c/3");
    struct view first = plain_view(a, &palettes[0]);
    check(!same(first, second), "two user formulas draw two pictures");

    b->sffeslot = 1;
    sffe_setlocal(b);
    struct fractal_layers *l = stack(2, 0);
    l->layer[1].own = 1;
    l->layer[1].context = b;
    l->layer[1].palette = &palettes[1];
    a->layers = l;
    check(same(drawn_view(a, &palettes[0]), second),
          "a layer's user formula is its own");
    /* half and half, both are followed at every pixel */
    l->layer[1].opacity = 50;
    struct view mixed = drawn_view(a, &palettes[0]);
    int off = 0;
    for (int i = 0; i < SIDE * SIDE; i++)
        for (int s = 0; s < 24; s += 8) {
            int x = (int)(first.at[i] >> s & 255);
            int y = (int)(second.at[i] >> s & 255);
            int z = (int)(mixed.at[i] >> s & 255);
            off += abs(2 * z - x - y) > 1;
        }
    check(!off, "and half of each is the two pictures' mean");
    a->layers = NULL;
    check(same(plain_view(a, &palettes[0]), first),
          "and the picture's own is as it was");
    b->sffeslot = 0;
    free_fractalc(a);
    free_fractalc(b);
}

/* --- what is laid over what ------------------------------------------------ */

static int near(float a, float b) { return fabsf(a - b) < 1e-5f; }

static void test_blending(void)
{
    /* by hand: 0.25 under 0.5 */
    static const float want[BLENDS] = {0.5f,   0.125f, 0.625f, 0.25f,
                                       0.75f,  0.25f,  0.5f,   0.25f,
                                       0.375f, 0.25f,  0.25f,  0.25f,
                                       0.5f,   0,      0.5f,   0.25f,
                                       0.25f,  0.25f,  0.5f,   0.5f,
                                       0.5f};
    int right = 0;
    for (int b = 0; b < BLENDS; b++) {
        float over[3] = {0.5f, 0.5f, 0.5f}, seen[4] = {0.25f, 0.25f, 0.25f, 1};
        layer_blend(b, 1, over, seen);
        right += near(seen[0], want[b]) && near(seen[3], 1);
    }
    check(right == BLENDS, "every way of blending, over an opaque colour");
    /* and what turns at a half or at a quarter, either side of it */
    static const struct {
        int way;
        float under, over, want;
    } more[] = {{BLEND_HARD_LIGHT, 0.6f, 0.8f, 0.84f},
                {BLEND_HARD_LIGHT, 0.9f, 0.1f, 0.18f},
                {BLEND_SOFT_LIGHT, 0.6f, 0.8f, 0.704758f},
                {BLEND_SOFT_LIGHT, 0.2f, 0.8f, 0.3488f},
                {BLEND_SOFT_LIGHT, 0.9f, 0.1f, 0.828f},
                {BLEND_PIN_LIGHT, 0.2f, 0.8f, 0.6f},
                {BLEND_PIN_LIGHT, 0.7f, 0.8f, 0.7f},
                {BLEND_PIN_LIGHT, 0.9f, 0.1f, 0.2f},
                {BLEND_PIN_LIGHT, 0.1f, 0.1f, 0.1f},
                {BLEND_COLOR_DODGE, 0.2f, 0.6f, 0.5f},
                {BLEND_COLOR_DODGE, 0, 1, 0},
                {BLEND_COLOR_DODGE, 0.1f, 1, 1},
                {BLEND_COLOR_BURN, 0.8f, 0.4f, 0.5f},
                {BLEND_COLOR_BURN, 1, 0, 1},
                {BLEND_COLOR_BURN, 0.9f, 0, 0},
                {BLEND_EXCLUSION, 0.2f, 0.8f, 0.68f},
                {BLEND_SUBTRACT, 0.2f, 0.8f, 0.2f},
                {BLEND_SUBTRACT, 0.8f, 0.2f, 0.8f},
                {BLEND_SUBTRACT, 0.3f, 0.3f, 0.5f}};
    right = 0;
    for (const auto &m : more) {
        float over[3] = {m.over, m.over, m.over};
        float seen[4] = {m.under, m.under, m.under, 1};
        layer_blend(m.way, 1, over, seen);
        right += near(seen[0], m.want) && near(seen[2], m.want);
    }
    check(right == (int)(sizeof(more) / sizeof(more[0])),
          "subtract, the lights, dodge, burn and exclusion, by hand");
    /* no way leaves the range a screen has */
    right = 1;
    for (int b = 0; b < BLENDS; b++)
        for (int u = 0; u <= 20; u++)
            for (int o = 0; o <= 20; o++)
                for (int light = 0; light < 2; light++) {
                    float over[3] = {o / 20.f, o / 20.f, o / 20.f};
                    float seen[4] = {u / 20.f, u / 20.f, u / 20.f, 1};
                    layer_blend(b, 1, over, seen, light);
                    right &= seen[0] >= -1e-6f && seen[0] <= 1 + 1e-6f;
                }
    check(right, "and no way goes under black or over white");
    right = 0;
    for (int b = 0; b < BLENDS; b++) {
        float over[3] = {0.5f, 0.25f, 1}, seen[4] = {0, 0, 0, 0};
        layer_blend(b, 0.5f, over, seen);
        right += near(seen[0], 0.25f) && near(seen[1], 0.125f) &&
                 near(seen[2], 0.5f) && near(seen[3], 0.5f);
    }
    check(right == BLENDS, "over nothing a colour is itself, however blended");
    float over[3] = {1, 1, 1}, seen[4] = {0.1f, 0.2f, 0.3f, 0.4f};
    layer_blend(BLEND_MULTIPLY, 0, over, seen);
    check(near(seen[0], 0.1f) && near(seen[3], 0.4f),
          "a colour that is not there changes nothing");
    check(near(0.5f, 0.5f) && layer_blends[BLENDS] == NULL &&
              layer_blends[BLENDS - 1] != NULL,
          "and every way has its name");
}

static void test_background(void)
{
    struct fractal_context *c = context(0);
    struct fractal_layers *l = stack(1, 0);
    c->layers = l;
    l->background[0] = 10;
    l->background[1] = 20;
    l->background[2] = 30;
    l->layer[0].blend = BLEND_MULTIPLY;
    check(same(drawn_view(c, &palettes[0]), plain_view(c, &palettes[0])),
          "one layer is itself whatever way it is blended");
    l->layer[0].visible = 0;
    struct view v = drawn_view(c, &palettes[0]);
    int all = 1;
    for (unsigned int p : v.at)
        all &= p == 0xff0a141e;
    check(all, "with every layer hidden the background is what is left");
    l->transparent = 1;
    v = drawn_view(c, &palettes[0]);
    all = 1;
    for (unsigned int p : v.at)
        all &= p == 0;
    check(all, "or nothing, when it is transparent");
    l->layer[0].visible = 1;
    struct view opaque = plain_view(c, &palettes[0]);
    check(same(drawn_view(c, &palettes[0]), opaque),
          "an opaque layer covers it all the same");
    l->layer[0].opacity = 50;
    v = drawn_view(c, &palettes[0]);
    int over = 0, half = 1;
    for (int i = 0; i < SIDE * SIDE; i++) {
        const unsigned int a = v.at[i] >> 24;
        half &= a == 128;
        for (int s = 0; s < 24; s += 8) {
            over += (v.at[i] >> s & 255) > a;
            half &= abs((int)(v.at[i] >> s & 255) * 2 -
                        (int)(opaque.at[i] >> s & 255)) <= 1;
        }
    }
    check(half && !over, "half a layer over nothing is half there, and its "
                         "colour with it");
    free_fractalc(c);
}

/* --- moving a palette ------------------------------------------------------- */

static float bright(const struct palette &p, unsigned int pixel)
{
    float c[3];
    palette_rgb(p, pixel, c);
    return 0.299f * c[0] + 0.587f * c[1] + 0.114f * c[2];
}

/* What the colouring of c draws, read further on by how bright the picture of
 * by is: the arithmetic of the engine, done here on two plain pictures. */
static struct view shifted_by_hand(struct fractal_context *c, int palette,
                                   const struct view &by, int bypalette,
                                   number_t turns)
{
    struct view v;
    struct fractal_layers *l = c->layers;
    c->layers = NULL;
    picture.palette = &palettes[palette];
    set_fractalc(c, &picture);
    for (int j = 0; j < SIDE; j++)
        for (int i = 0; i < SIDE; i++) {
            const int at = j * SIDE + i;
            const unsigned int as_it_is =
                plainly(place(i, c->s.cr, c->s.rr), place(j, c->s.ci, c->s.ri));
            v.at[at] =
                as_it_is == palettes[palette].pixels[0]
                    ? as_it_is /* the flat inside has no place to move from */
                    : color_at_place(
                          color_place +
                              turns * SHIFT_ENTRIES * 256 *
                                  (number_t)bright(palettes[bypalette],
                                                   by.at[at]),
                          palettes[palette]);
        }
    c->layers = l;
    picture.palette = &palettes[0];
    return v;
}

static void test_shifting(void)
{
    /* three layers of one calculation, the lowest edited */
    struct fractal_context *c = context(0), *m = context(0), *t = context(0);
    struct fractal_layers *l = stack(3, 0);
    set_colouring(c, 0, 0);
    set_colouring(m, OutColormodeType::ColOut_iter_plus_angle, 1);
    set_colouring(t, OutColormodeType::ColOut_smooth, 0);
    c->layers = l;
    l->layer[1].context = m;
    l->layer[1].palette = &palettes[1];
    l->layer[2].context = t;
    l->layer[2].palette = &palettes[2];
    l->layer[2].visible = 0;
    const struct view base = plain_view(c, &palettes[0]);
    const struct view by = plain_view(m, &palettes[1]);
    l->layer[1].blend = BLEND_SHIFT_UP;
    l->layer[1].multiplier = 0;
    check(same(drawn_view(c, &palettes[0]), base),
          "a layer that shifts by nought is not there");
    l->layer[1].multiplier = (number_t)0.3;
    const struct view up = drawn_view(c, &palettes[0]);
    check(same(up, shifted_by_hand(c, 0, by, 1, (number_t)0.3)) &&
              !same(up, base),
          "shifting up reads the palette below on by its brightness");
    l->layer[1].blend = BLEND_SHIFT_DOWN;
    const struct view down = drawn_view(c, &palettes[0]);
    check(same(down, shifted_by_hand(c, 0, by, 1, (number_t)-0.3)) &&
              !same(down, up),
          "shifting down reads it back");
    l->layer[1].multiplier = (number_t)-0.3;
    check(same(drawn_view(c, &palettes[0]), up),
          "down by less than nothing is up");
    l->layer[1].blend = BLEND_SHIFT_UP;
    l->layer[1].multiplier = (number_t)0.6;
    l->layer[1].opacity = 50;
    check(same(drawn_view(c, &palettes[0]), up),
          "half of it there moves half as far");
    l->layer[1].opacity = 100;
    l->layer[1].visible = 0;
    check(same(drawn_view(c, &palettes[0]), base), "hidden it moves nothing");

    /* which one it moves */
    l->layer[1].visible = l->layer[2].visible = 1;
    l->layer[1].multiplier = (number_t)0.3;
    l->layer[1].target = 3;
    const struct view top = plain_view(t, &palettes[2]);
    const struct view moved = drawn_view(c, &palettes[0]);
    check(same(moved, shifted_by_hand(t, 2, by, 1, (number_t)0.3)) &&
              !same(moved, top),
          "it moves the layer it names, one above it too");
    l->layer[2].opacity = 50;
    l->layer[1].target = 1;
    const struct view under = drawn_view(c, &palettes[0]);
    l->layer[1].target = 0;
    check(same(drawn_view(c, &palettes[0]), under),
          "the one below is the one it moves unless told");
    l->layer[1].target = 2;
    const struct view itself = drawn_view(c, &palettes[0]);
    l->layer[1].visible = 0;
    check(same(drawn_view(c, &palettes[0]), itself),
          "told to move itself it does nothing");
    l->layer[1].visible = 1;
    l->layer[1].target = 7;
    check(same(drawn_view(c, &palettes[0]), itself),
          "and nothing when there is no such layer");

    /* two of them on one: their distances add up; and one on the other */
    l->layer[2].opacity = 100;
    l->layer[2].context = context(0);
    set_colouring(l->layer[2].context, OutColormodeType::ColOut_iter_plus_angle,
                  1);
    l->layer[2].palette = &palettes[1];
    l->layer[1].target = l->layer[2].target = 1;
    l->layer[1].multiplier = (number_t)0.25;
    l->layer[2].multiplier = (number_t)0.5;
    l->layer[2].blend = BLEND_SHIFT_UP;
    check(same(drawn_view(c, &palettes[0]),
               shifted_by_hand(c, 0, by, 1, (number_t)0.75)),
          "two that move one layer move it by both");
    l->layer[2].target = 2;
    const struct view by_moved = shifted_by_hand(m, 1, by, 1, (number_t)0.5);
    check(same(drawn_view(c, &palettes[0]),
               shifted_by_hand(c, 0, by_moved, 1, (number_t)0.25)),
          "one may move another, which then moves by what it has become");
    l->layer[1].target = 3;
    const struct view round = drawn_view(c, &palettes[0]);
    check(same(round, base), "two that move each other come to an end");
    free_fractalc(l->layer[2].context);
    free_fractalc(c);
    free_fractalc(m);
    free_fractalc(t);
}

/* --- the colours as light --------------------------------------------------- */

static struct layer_light light_as_it_is(int remember)
{
    struct layer_light l;
    l.on = 1;
    l.exposure = 0;
    l.contrast = 100;
    l.saturation = 1;
    l.remember = remember;
    return l;
}

static int furthest(const struct view &a, const struct view &b)
{
    int most = 0;
    for (int i = 0; i < SIDE * SIDE; i++)
        for (int s = 0; s < 32; s += 8) {
            const int d = abs((int)(a.at[i] >> s & 255) -
                              (int)(b.at[i] >> s & 255));
            most = d > most ? d : most;
        }
    return most;
}

/* The ways that take a colour apart: what each has from the layer, and what
 * from under it. */
static float bright(const float c[3])
{
    return 0.299f * c[0] + 0.587f * c[1] + 0.114f * c[2];
}
static float tinted(const float c[3])
{
    return fmaxf(c[0], fmaxf(c[1], c[2])) - fminf(c[0], fminf(c[1], c[2]));
}
/* Whether two have the same hue: the same way off their greys. */
static int same_hue(const float a[3], const float b[3])
{
    float x[3], y[3], apart = 0;
    for (int k = 0; k < 3; k++) {
        x[k] = (a[k] - bright(a)) / tinted(a);
        y[k] = (b[k] - bright(b)) / tinted(b);
        apart = fmaxf(apart, fabsf(x[k] - y[k]));
    }
    return apart < 0.01f;
}
static void test_colour_blending(void)
{
    static const int ways[4] = {BLEND_HUE, BLEND_SATURATION, BLEND_COLOR,
                                BLEND_LUMINOSITY};
    static const char *const say[4] = {
        "hue has the layer's hue, and the rest from below",
        "saturation the layer's, and the hue and the brightness from below",
        "color the layer's hue and saturation, and the brightness from below",
        "luminosity the layer's brightness, and the colour from below"};
    int good[4] = {1, 1, 1, 1}, range = 1, met = 0;
    for (int n = 0; n < 15625; n++) {
        float c[6];
        for (int k = 0, m = n; k < 6; k++, m /= 5)
            c[k] = (m % 5) / 4.f;
        const float *over = c, *under = c + 3;
        for (int w = 0; w < 4; w++) {
            float seen[4] = {under[0], under[1], under[2], 1};
            layer_blend(ways[w], 1, over, seen);
            for (int k = 0; k < 3; k++)
                range &= seen[k] >= -1e-6f && seen[k] <= 1 + 1e-6f;
            const float *light = w == 3 ? over : under;
            const float *hue = w == 0 || w == 2 ? over : under;
            const float *tint = w == 1 || w == 2 ? over : under;
            good[w] &= fabsf(bright(seen) - bright(light)) < 1e-4f;
            if (tinted(hue) == 0 || tinted(tint) == 0) {
                /* a grey has no hue to give, nor any tint */
                good[w] &= tinted(seen) < 1e-4f;
                continue;
            }
            if (tinted(seen) < 0.01f)
                continue;
            good[w] &= same_hue(seen, hue);
            /* as much of the tint as fits, and all of it where it does */
            good[w] &= tinted(seen) <= tinted(tint) + 1e-4f;
            int fits = 1;
            for (int k = 0; k < 3; k++) {
                const float whole =
                    bright(light) + (hue[k] - bright(hue)) *
                                        (tinted(tint) / tinted(hue));
                fits &= whole >= 0 && whole <= 1;
            }
            met += fits;
            good[w] &= !fits || fabsf(tinted(seen) - tinted(tint)) < 1e-3f;
        }
    }
    for (int w = 0; w < 4; w++)
        check(good[w], say[w]);
    check(range && met > 1000, "and none of the four goes out of range");
    /* a grey that remembers a tint gives none before it is asked for */
    float grey[3] = {0.5f, 0.501f, 0.4995f}, seen[4] = {0.8f, 0.4f, 0.2f, 1};
    layer_blend(BLEND_HUE, 1, grey, seen);
    check(tinted(seen) < 1e-4f, "a grey that remembers a hue is a grey to them");
    /* by hand, red over a dark blue, half of it there and half of the layer */
    float red[3] = {1, 0, 0}, half[4] = {0, 0, 0.25f, 0.5f};
    layer_blend(BLEND_COLOR, 0.5f, red, half);
    const float y = 0.114f * 0.5f, r = y + 0.701f * (y / 0.299f);
    check(near(half[0], 0.5f * (0.5f + 0.5f * r)) && near(half[1], 0) &&
              near(half[2], 0.125f) && near(half[3], 0.75f),
          "color over what is half there, by hand");
}
static void test_film(void)
{
    int right = 1, back = 1;
    float last = -1;
    for (int i = 0; i <= 255; i++) {
        const float v = i == 255 ? 1 - 1.0f / 600 : i / 255.f;
        const float x = light_unfilm(v);
        right &= x > last && (int)(light_film(x) * 255 + 0.5f) == i;
        last = x;
    }
    check(right, "every one of the 256 steps comes back from the film, in order");
    for (float x = 0.001f; x < 2e5f; x *= 1.7f)
        back &= fabsf(light_unfilm(light_film(x)) / x - 1) < 0.02f;
    check(back, "and light from a thousandth to a hundred thousand does");
    check(light_unfilm(0.5f) == 0.5f && light_film(0.7f) == 0.7f &&
              light_film(1e9f) <= 1 && light_film(0) == 0 &&
              light_film(-1) == 0,
          "up to seven tenths light is what is shown, and nothing passes white");
}

/* The tint of a colour, wherever its light is: the three over the largest. */
static int same_tint(const float a[3], const float b[3], float within)
{
    float la = 0, lb = 0;
    for (int k = 0; k < 3; k++)
        la = a[k] > la ? a[k] : la, lb = b[k] > lb ? b[k] : lb;
    int ok = la > 0 && lb > 0;
    for (int k = 0; k < 3; k++)
        ok &= fabsf(a[k] / la - b[k] / lb) < within;
    return ok;
}

static void test_light(void)
{
    /* As it is, the picture that was: of one layer, and of three laid every
     * way that nothing cut before. */
    struct fractal_context *c = context(0), *b = context(0), *t = context(0);
    struct fractal_layers *l = stack(1, 0);
    set_colouring(c, OutColormodeType::ColOut_smooth, 1);
    c->layers = l;
    const struct view plain = plain_view(c, &palettes[0]);
    l->light = light_as_it_is(0);
    set_fractalc(c, &picture);
    check(cfractalc.layered, "one layer kept as light goes through the layers");
    int most = furthest(drawn_view(c, &palettes[0]), plain);
    l->light.remember = 1;
    const int remembering = furthest(drawn_view(c, &palettes[0]), plain);
    snprintf(what, sizeof(what),
             "as light and left alone it is the picture it was, to a step of "
             "256 (%i, %i)",
             most, remembering);
    check(most <= 1 && remembering <= 1, what);
    l->light.on = 0;
    check(same(drawn_view(c, &palettes[0]), plain),
          "off, whatever else is set, it is the old one to the bit");

    l = stack(3, 0);
    c->layers = l;
    set_colouring(b, OutColormodeType::ColOut_iter_plus_angle, 2);
    set_colouring(t, OutColormodeType::ColOut_iter_plus_log_mag, 3);
    l->layer[1].context = b;
    l->layer[1].palette = &palettes[1];
    l->layer[2].context = t;
    l->layer[2].palette = &palettes[2];
    /* Each layer brings under half a step, white being that short of one and
     * a black that remembers that much over nought, and a difference sums the
     * three of them: two steps at the most, but where the way itself is steep: overlay and the hard light double it at
     * each layer, and the soft light has four of it near black. */
    int worst = 0, steep = 0, divides = 0;
    for (int way = 0; way < BLENDS; way++) {
        if (way == BLEND_ADD)
            continue;
        const int doubles = way == BLEND_OVERLAY || way == BLEND_HARD_LIGHT ||
                            way == BLEND_SOFT_LIGHT || way == BLEND_PIN_LIGHT;
        l->layer[1].blend = l->layer[2].blend = way;
        l->layer[2].opacity = 70;
        l->light.on = 0;
        const struct view was = drawn_view(c, &palettes[0]);
        l->light = light_as_it_is(1);
        const int d = furthest(drawn_view(c, &palettes[0]), was);
        /* these divide by what may be next to nothing: the dodge and the burn
         * by how far the layer is from white or black, the hue by how much
         * tint it has */
        const int parts = way == BLEND_COLOR_DODGE || way == BLEND_COLOR_BURN ||
                          way == BLEND_HUE || way == BLEND_SATURATION;
        int &most_of = parts ? divides : doubles ? steep : worst;
        most_of = d > most_of ? d : most_of;
    }
    snprintf(what, sizeof(what),
             "and so are three layers, laid any way but added (%i, %i "
             "where the way is steep, %i where it divides)",
             worst, steep, divides);
    check(worst <= 2 && steep <= 4 && divides <= 16, what);
    /* nothing of it stays for a picture without layers drawn after it */
    c->coloringmode = OutColormodeType::ColOut_trap;
    c->layers = NULL;
    layers_prepare(context(0), &picture);
    const struct view alone = drawn_view(c, &palettes[0]);
    c->layers = l;
    l->light = light_as_it_is(1);
    l->light.exposure = -3;
    drawn_view(c, &palettes[0]);
    c->layers = NULL;
    check(same(drawn_view(c, &palettes[0]), alone),
          "and none of it is left for a picture without layers drawn next");

    free_fractalc(c);
    free_fractalc(b);
    free_fractalc(t);

    /* What adding cut and does no more. */
    float over[3] = {0.8f, 0.6f, 0.4f}, seen[4] = {0.9f, 0.5f, 0.3f, 1};
    float cut[4] = {0.9f, 0.5f, 0.3f, 1};
    layer_blend(BLEND_ADD, 1, over, cut);
    layer_blend(BLEND_ADD, 1, over, seen, 1);
    const float whole[3] = {light_unfilm(0.8f) + light_unfilm(0.9f),
                            light_unfilm(0.6f) + 0.5f, 0.7f};
    int right = cut[0] == 1 && cut[1] == 1;
    for (int k = 0; k < 3; k++)
        right &= fabsf(light_unfilm(seen[k]) / whole[k] - 1) < 0.001f &&
                 seen[k] < 1;
    check(right, "two bright colours added are the light of both, not white");
    struct layer_light half = light_as_it_is(0);
    half.exposure = -2;
    light_show(half, seen);
    check(seen[0] > seen[1] && seen[1] > seen[2] &&
              near(seen[2], 0.7f / 4) && near(seen[1], whole[1] / 4),
          "and at a quarter of the exposure their colour is there again");

    /* The exposure, against the eight bits. */
    float dark[4] = {0.02f, 0.01f, 0.004f, 1}, darker[3] = {0.02f, 0.05f, 0.1f};
    layer_blend(BLEND_MULTIPLY, 1, darker, dark, 1);
    struct layer_light up = light_as_it_is(0);
    up.exposure = 10;
    check((int)(dark[0] * 255 + 0.5f) == 0, "two dark ones multiplied are black");
    light_show(up, dark);
    check(near(dark[0], 0.0004f * 1024) && near(dark[1], 0.0005f * 1024) &&
              near(dark[2], 0.0004f * 1024),
          "and ten doublings later the colour they made");

    /* contrast: the tint stays, a half stands still, the ends come together */
    struct layer_light flat = light_as_it_is(0);
    flat.contrast = 50;
    float still[3] = {0.5f, 0.25f, 0.1f}, low[3] = {0.005f, 0.0025f, 0.001f};
    light_show(flat, still);
    light_show(flat, low);
    const float tint[3] = {0.5f, 0.25f, 0.1f};
    check(near(still[0], 0.5f) && near(still[1], 0.25f) &&
              near(low[0], 0.05f) && same_tint(low, tint, 0.001f),
          "half the contrast draws a hundredth up to a tenth, tint and all");

    /* saturation: none, more, and never past what there is */
    struct layer_light grey = light_as_it_is(0), vivid = grey;
    grey.saturation = 0;
    vivid.saturation = 1000;
    float a[3] = {0.6f, 0.4f, 0.2f}, v[3] = {0.5f, 0.501f, 0.4995f};
    const float y = 0.299f * a[0] + 0.587f * a[1] + 0.114f * a[2];
    light_show(grey, a);
    check(near(a[0], y) && near(a[1], y) && near(a[2], y),
          "no saturation is a grey as bright");
    light_show(vivid, v);
    check(v[1] > v[0] && v[0] > v[2] && v[0] >= -1e-6f && v[1] <= 1 + 1e-6f &&
              v[2] >= -1e-6f && v[1] - v[2] > 0.5f,
          "all of it is as far as the screen goes, the tint kept");
}

/* A palette of colours with a black, a white and a grey between each two. */
static void test_remembering(void)
{
    static const unsigned int of[13] = {0x000000, 0xc83c28, 0x000000, 0x000000,
                                        0x2850c8, 0xffffff, 0xffffff, 0x28b43c,
                                        0x808080, 0x808080, 0xc8a028, 0x000000,
                                        0xffffff};
    static unsigned int pixels[13];
    struct palette p = palettes[0];
    p.size = p.maxentries = 13;
    p.pixels = pixels;
    for (int i = 0; i < 13; i++)
        pixels[i] = 0xff000000 | of[i];
    float t[39], plain[39];
    light_palette(p, 1, t);
    light_palette(p, 0, plain);
    int unseen = 1, tinted = 1, without = 1;
    for (int i = 0; i < 13; i++) {
        float was[3];
        palette_rgb(p, pixels[i], was);
        for (int k = 0; k < 3; k++) {
            unseen &= abs((int)(t[3 * i + k] * 255 + 0.5f) -
                          (int)(was[k] * 255 + 0.5f)) == 0;
            without &= fabsf(plain[3 * i + k] - was[k]) <= 1.0f / 599;
        }
        if (i && was[0] == was[1] && was[1] == was[2])
            tinted &= t[3 * i] != t[3 * i + 1] || t[3 * i + 1] != t[3 * i + 2];
    }
    check(unseen, "a palette that remembers is the same palette to the eye");
    check(tinted && without, "every black, white and grey in it has a tint, and "
                             "none has unless asked");
    float red[3], blue[3];
    palette_rgb(p, 0xc83c28, red);
    palette_rgb(p, 0x2850c8, blue);
    /* the black next to the red, two from the blue: two thirds of the one */
    float mix[3];
    for (int k = 0; k < 3; k++)
        mix[k] = red[k] / red[0] + blue[k] / blue[2] / 2;
    struct layer_light up = light_as_it_is(1);
    up.exposure = 8;
    float black[3] = {t[6], t[7], t[8]};
    light_show(up, black);
    check(same_tint(black, mix, 0.002f) && black[0] > 0.2f,
          "black, exposed, has the tint of its neighbours, the nearer the more");
    float green[3], white[3] = {t[15], t[16], t[17]};
    palette_rgb(p, 0x28b43c, green);
    for (int k = 0; k < 3; k++)
        mix[k] = blue[k] / blue[2] + green[k] / green[1] / 2;
    up.exposure = -4;
    light_show(up, white);
    check(same_tint(white, mix, 0.02f) && white[2] > 0.3f && white[2] < 0.7f,
          "and white, held back, has it too");
    float gray[3] = {t[24], t[25], t[26]};
    up.exposure = 0;
    up.saturation = 300;
    light_show(up, gray);
    check(gray[1] > gray[0] && gray[1] > gray[2] && gray[1] - gray[2] > 0.2f,
          "and grey, by the saturation");

    /* nothing to remember */
    for (int i = 0; i < 13; i++)
        pixels[i] = 0xff000000 | (0x010101u * (unsigned int)(i * 21));
    pixels[1] = 0xff000000;
    light_palette(p, 1, t);
    int still = 1;
    for (int i = 0; i < 13; i++)
        still &= t[3 * i] == t[3 * i + 1] && t[3 * i + 1] == t[3 * i + 2];
    check(still && t[3] > 0, "a palette without colours has no tint to give");
}

/* --- the transparency palette ---------------------------------------------- */

static void test_transparency(void)
{
    struct fractal_context *c = context(0);
    const struct palette &p = palettes[0];
    check(alpha_at(*c, p, 12345) == 1, "no transparency palette, no holes");
    c->alphacount = 4;
    c->alphalength = 40;
    const unsigned char stops[4] = {100, 0, 50, 20};
    memcpy(c->alphastops, stops, 4);
    int right = 0;
    for (int k = 0; k < 4; k++)
        right += near(alpha_at(*c, p, (number_t)k * 10 * SMUL), stops[k] / 100.f);
    check(right == 4, "its stops stand evenly round its length");
    check(near(alpha_at(*c, p, 5 * SMUL), 0.5f) &&
              near(alpha_at(*c, p, 35 * SMUL), 0.6f),
          "straight lines join them, the last to the first");
    check(near(alpha_at(*c, p, (number_t)4000010 * SMUL), 0) &&
              near(alpha_at(*c, p, (number_t)-30 * SMUL), 0),
          "and it goes round, either way");
    c->alphashift = 10;
    check(near(alpha_at(*c, p, 0), 0), "the shift moves it on");
    c->alphashift = 0;
    check(near(alpha_at(*c, p, (number_t)NAN), 1),
          "a value that is no number is at the start");
    c->alphalength = 0;
    check(near(alpha_at(*c, p, (number_t)62 * SMUL), 0),
          "with no length it is as long as the palette");

    /* on a picture: iter over a background, a hole every other iteration */
    c->alphalength = 2;
    c->alphacount = 2;
    c->alphastops[0] = 100;
    c->alphastops[1] = 0;
    c->alphainside = 0;
    struct view v = drawn_view(c, &palettes[0]);
    struct view old = plain_view(c, &palettes[0]);
    set_colouring(c, 0, 0);
    int wrong = 0, seen = 0, holes = 0;
    for (int j = 0; j < SIDE; j++)
        for (int i = 0; i < SIDE; i++) {
            number_t cr = place(i, c->s.cr, c->s.rr),
                     ci = place(j, c->s.ci, c->s.ri);
            number_t x = cr, y = ci;
            unsigned int n = 0;
            while (n < c->maxiter && x * x + y * y < c->bailout) {
                number_t t = x * x - y * y + cr;
                y = 2 * x * y + ci;
                x = t;
                n++;
            }
            const int hole = n >= c->maxiter || (n & 1);
            const unsigned int at = v.at[j * SIDE + i];
            wrong += at != (hole ? 0xff000000 : old.at[j * SIDE + i]);
            seen += !hole;
            holes += hole;
        }
    check(!wrong && seen && holes,
          "over iter, every other iteration a hole and the inside another");
    free_fractalc(c);
}

/* --- the traps -------------------------------------------------------------- */

static struct trap_hit caught(const struct fractal_context *c, number_t cr,
                              number_t ci, int image)
{
    static struct orbit o;
    struct trap_set t;
    trap_prepare(c, image, &t);
    memset(&o, 0, sizeof(o));
    o.ntraps = 1;
    o.traps = &t;
    o.px = cr;
    o.py = ci;
    formulas[0].orbit(cr, ci, cr, ci, *c, o);
    return o.hits[0];
}

static number_t distance_by_hand(int shape, number_t x, number_t y, number_t s)
{
    number_t ax = nfabs(x), ay = nfabs(y);
    number_t of[TRAPSHAPES] = {nsqrt(x * x + y * y),
                               ay,
                               ax,
                               ax < ay ? ax : ay,
                               nfabs(nsqrt(x * x + y * y) - s),
                               nfabs((ax > ay ? ax : ay) - s),
                               nfabs(ax + ay - s)};
    return of[shape];
}

static void test_traps(void)
{
    struct fractal_context *c = context(0);
    c->trapx = (number_t)0.25;
    c->trapy = (number_t)-0.125;
    c->trapsize = (number_t)0.5;
    int wrong = 0, n = 0, hits[2] = {0, 0};
    for (int shape = 0; shape < TRAPSHAPES; shape++)
        for (int which = 0; which < TRAPWHICH; which++)
            for (int width = 0; width < 2; width++)
                for (int i = 0; i < 200; i++) {
                    number_t cr = (number_t)-2 + (number_t)(i % 20) / 7,
                             ci = (number_t)-1 + (number_t)(i / 20) / 5;
                    c->trapshape = shape;
                    c->trapwhich = which;
                    c->trapwidth = width ? (number_t)0.3 : 0;
                    c->trapskip = i % 3;
                    struct trap_hit h = caught(c, cr, ci, 0);
                    /* the orbit again, as the loop writes it */
                    number_t x = cr, y = ci, best = 0;
                    unsigned int at = 0;
                    int any = 0;
                    for (unsigned int k = 0; k <= c->maxiter; k++) {
                        if (k) {
                            if (!(x * x + y * y < c->bailout))
                                break;
                            number_t t = x * x - y * y + cr;
                            y = (y * x) * 2 + ci;
                            x = t;
                        }
                        if ((int)k < c->trapskip)
                            continue;
                        number_t d = distance_by_hand(shape, x - c->trapx,
                                                      y - c->trapy,
                                                      c->trapsize);
                        if (width && d > c->trapwidth)
                            continue;
                        if (!any || which == TRAP_LAST ||
                            (which == TRAP_CLOSEST && d < best))
                            best = d, at = k, any = 1;
                    }
                    n++;
                    wrong += h.hit != any || h.iter != at ||
                             (any && h.dist != best);
                    hits[any]++;
                }
    snprintf(what, sizeof(what),
             "every shape, pass and width, against the orbit by hand (%d, %d "
             "caught)",
             n, hits[1]);
    check(!wrong && hits[0] && hits[1], what);

    /* turned by a quarter a horizontal line is a vertical one */
    c->trapwidth = 0;
    c->trapskip = 0;
    c->trapwhich = TRAP_CLOSEST;
    int far = 0;
    for (int i = 0; i < 50; i++) {
        number_t cr = (number_t)-1.5 + (number_t)i / 25, ci = (number_t)0.31;
        c->trapshape = TRAP_HLINE;
        c->traprotation = 90;
        number_t a = caught(c, cr, ci, 0).dist;
        c->trapshape = TRAP_VLINE;
        c->traprotation = 0;
        far += !(nfabs(a - caught(c, cr, ci, 0).dist) < (number_t)1e-15);
    }
    check(!far, "a quarter turn makes a horizontal line a vertical one");
    free_fractalc(c);

    /* and what trap() of a user formula has always measured */
    int f = 0;
    while (!(formulas[f].flags & SFFE_FRACTAL))
        f++;
    c = context(f);
    c->mandelbrot = 1;
    c->maxiter = 40;
    wrong = n = 0;
    for (int shape = 0; shape < TRAPSHAPES; shape++) {
        char text[80];
        static struct orbit o;
        number_t dist[100];
        int in[100];
        struct trap_set t;
        c->trapshape = shape;
        c->trapsize = (number_t)0.5;
        c->trapx = (number_t)0.25;
        c->trapskip = 1; /* trap() sees what the formula gives */
        trap_prepare(c, 0, &t);
        userformula(c, "z^2+c", "");
        for (int i = 0; i < 100; i++) {
            number_t cr = (number_t)-1 + (number_t)(i % 10) / 8,
                     ci = (number_t)(i / 10) / 16;
            memset(&o, 0, sizeof(o));
            o.ntraps = 1;
            o.traps = &t;
            formulas[f].orbit(cr, ci, cr, ci, *c, o);
            in[i] = o.inside;
            dist[i] = o.hits[0].dist;
        }
        snprintf(text, sizeof(text), "trap(z^2+c,%d,{0.25,0},0.5)", shape);
        userformula(c, text, "");
        for (int i = 0; i < 100; i++) {
            number_t cr = (number_t)-1 + (number_t)(i % 10) / 8,
                     ci = (number_t)(i / 10) / 16;
            memset(&o, 0, sizeof(o));
            formulas[f].orbit(cr, ci, cr, ci, *c, o);
            if (!in[i])
                continue;
            n++;
            wrong += o.zre != dist[i];
        }
    }
    snprintf(what, sizeof(what), "and what trap() of a user formula catches "
                                 "inside (%d points)", n);
    check(!wrong && n > 100, what);
    free_fractalc(c);
}

static void test_trap_colours(void)
{
    struct fractal_context *c = context(0);
    set_colouring(c, OutColormodeType::ColOut_trap, INCOLORING_TRAP);
    c->outcolorspeed = 2;
    c->incolorspeed = 3;
    struct view v = drawn_view(c, &palettes[0]);
    int wrong = 0;
    for (int j = 0; j < SIDE; j++)
        for (int i = 0; i < SIDE; i++) {
            number_t cr = place(i, c->s.cr, c->s.rr),
                     ci = place(j, c->s.ci, c->s.ri);
            static struct orbit o;
            struct trap_hit h = caught(c, cr, ci, 0);
            memset(&o, 0, sizeof(o));
            formulas[0].orbit(cr, ci, cr, ci, *c, o);
            wrong += v.at[j * SIDE + i] !=
                     color_at_place(h.dist * 64 * (o.inside ? 3 : 2) * SMUL,
                                    palettes[0]);
        }
    check(!wrong, "the distance is sixty-four entries a unit, at each side's "
                  "speed");
    c->trapcolor = TRAP_ITERATION;
    c->trapwhich = TRAP_LAST;
    set_colouring(c, OutColormodeType::ColOut_trap, 0);
    c->outcolorspeed = 1;
    struct view iterations = drawn_view(c, &palettes[0]);
    set_colouring(c, 0, 0);
    check(same(iterations, plain_view(c, &palettes[0])),
          "the last pass outside, coloured by its number, is iter");
    c->trapcolor = TRAP_DISTANCE;
    c->trapwhich = TRAP_CLOSEST;
    c->trapwidth = (number_t)1e-9;
    c->trapx = 50;
    set_colouring(c, OutColormodeType::ColOut_trap, INCOLORING_TRAP);
    struct view missed = drawn_view(c, &palettes[0]);
    set_colouring(c, 0, 0);
    check(same(missed, plain_view(c, &palettes[0])),
          "a trap that catches nothing leaves the lowest layer its count");
    /* and a layer above it, nothing at all */
    struct fractal_context *low = context(0);
    set_colouring(low, 9, 1);
    struct view under = plain_view(low, &palettes[1]);
    struct fractal_layers *l = stack(2, 1);
    l->layer[0].context = low;
    l->layer[0].palette = &palettes[1];
    c->layers = l;
    set_colouring(c, OutColormodeType::ColOut_trap, INCOLORING_TRAP);
    check(same(drawn_view(c, &palettes[0]), under),
          "and a layer above it to the ones below");
    free_fractalc(low);
    free_fractalc(c);
}

/* --- a picture as a trap ----------------------------------------------------- */

static void test_images(void)
{
    /* red, green over blue, and a hole; premultiplied */
    static const unsigned char file[] = {2, 2,   255, 0, 0,   255, 0, 255, 0,
                                         255, 0, 0,   255, 255, 0, 0, 0, 0};
    const char *error = NULL;
    trapimage_decode = decode;
    const int number = trapimage_add(file, sizeof(file), "a b/c.png", &error);
    check(number > 0, "a picture is registered");
    check(trapimage_add(file, sizeof(file), "again", &error) == number,
          "once, however often it is loaded");
    check(!trapimage_add(file, 7, "broken", &error) && error != NULL,
          "one that cannot be read is not");
    const struct trapimage *t = trapimage_get(number);
    check(trapimage_find(t->hash) == number && !trapimage_find("nothing") &&
              trapimage_get(0) == NULL && trapimage_get(number + 1) == NULL,
          "it is found by its hash and its number, and no other is");
    check(!strcmp(t->name, "a_b_c.png"), "its name is made one a file can have");

    float s[4];
    trapimage_sample(t, 0.25, 0.25, s);
    const int red = near(s[0], 1) && near(s[1], 0) && near(s[3], 1);
    trapimage_sample(t, 0.5, 0.25, s);
    const int between = near(s[0], 0.5f) && near(s[1], 0.5f) && near(s[3], 1);
    trapimage_sample(t, 0.75, 0.75, s);
    const int hole = near(s[3], 0);
    trapimage_sample(t, -3, 0.5, s);
    check(red && between && hole && near(s[3], 0),
          "a pixel, half way between two, a hole, and outside");

    /* where the orbit starts, z = c, the picture lies on the plane */
    struct fractal_context *c = context(0);
    c->maxiter = 1;
    c->trapwhich = TRAP_FIRST;
    c->trapimage = number;
    c->trapsize = 2;
    set_colouring(c, OutColormodeType::ColOut_trap_image,
                  INCOLORING_TRAP_IMAGE);
    picture.palette = &palettes[0];
    set_fractalc(c, &picture);
    check((calculate_layered((number_t)-0.5, (number_t)0.5) & 0xffffff) ==
                  0xff0000 &&
              (calculate_layered((number_t)0.5, (number_t)0.5) & 0xffffff) ==
                  0x00ff00 &&
              (calculate_layered((number_t)-0.5, (number_t)-0.5) & 0xffffff) ==
                  0x0000ff,
          "the picture lies on the plane the right way up");
    c->trapwhich = TRAP_CLOSEST;
    c->trapskip = 1;
    c->trapy = 40;
    set_fractalc(c, &picture);
    check(calculate_layered((number_t)0.5, (number_t)-0.5) == entries[0][0],
          "where it catches nothing the lowest layer has its own colour");
    struct fractal_layers *alone = stack(1, 0);
    c->layers = alone;
    alone->transparent = 1;
    set_fractalc(c, &picture);
    check(calculate_layered((number_t)0.5, (number_t)-0.5) == 0 &&
              calculate_layered((number_t)3, (number_t)3) == 0,
          "and nothing at all, inside and out, without a background");
    set_colouring(c, OutColormodeType::ColOut_trap_image, 0);
    set_fractalc(c, &picture);
    check(calculate_layered((number_t)0.5, (number_t)-0.5) == entries[0][0] &&
              calculate_layered((number_t)3, (number_t)3) == 0,
          "but only on the side that has the trap");
    set_colouring(c, OutColormodeType::ColOut_trap, INCOLORING_TRAP);
    c->trapwidth = (number_t)0.01;
    set_fractalc(c, &picture);
    check(calculate_layered((number_t)0.5, (number_t)-0.5) == 0 &&
              calculate_layered((number_t)3, (number_t)3) == 0,
          "and so for a shape as for a picture");
    c->trapwidth = 0;
    set_colouring(c, OutColormodeType::ColOut_trap_image,
                  INCOLORING_TRAP_IMAGE);
    c->layers = NULL;
    c->trapwhich = TRAP_FIRST;
    c->trapskip = 0;
    c->trapy = 0;
    c->traprotation = 90;
    set_fractalc(c, &picture);
    check((calculate_layered((number_t)-0.5, (number_t)-0.5) & 0xffffff) ==
              0xff0000,
          "a quarter turn is anticlockwise");
    c->traprotation = 0;

    /* half the picture there: first and last lay the passes either way */
    static const unsigned char glass[] = {1, 1, 0, 0, 128, 128};
    c->trapimage = trapimage_add(glass, sizeof(glass), "glass", &error);
    c->maxiter = 2;
    c->trapsize = 8;
    float seen[3];
    for (int which = 0; which < TRAPWHICH; which++) {
        c->trapwhich = which;
        c->trapskip = 1;
        seen[which] = caught(c, 0, 0, 1).rgba[3];
    }
    const float a = 128 / 255.f;
    check(near(seen[TRAP_CLOSEST], a) &&
              near(seen[TRAP_FIRST], a + (1 - a) * a) &&
              near(seen[TRAP_LAST], a + (1 - a) * a),
          "through a picture half there the other passes are seen");
    c->trapimage = 0;
    check(!caught(c, 0, 0, 1).hit, "no picture catches nothing");
    free_fractalc(c);

    /* names and text */
    static const char *const good[] = {"a.png", "images/a.png", "a..b/c", "..a"};
    static const char *const bad[] = {"",        "/etc/passwd", "../a.png",
                                      "a/../../b", "a/..",      "C:/a.png",
                                      "\\\\host\\a", "a\\..\\b", "a\nb"};
    int right = 1;
    for (const char *p : good)
        right &= trapimage_path_safe(p);
    for (const char *p : bad)
        right &= !trapimage_path_safe(p);
    check(right, "a position names pictures beside it and nowhere else");
    /* the field of the dialog, with the picture registered above in use */
    const char *used = trapimage_get(1)->name;
    check(trapimage_asked(used, 1) == TRAPIMAGE_KEEP &&
              trapimage_asked("", 0) == TRAPIMAGE_KEEP,
          "a field left as it was keeps the picture there is, or none");
    check(trapimage_asked("", 1) == TRAPIMAGE_NONE,
          "a field emptied takes the picture away");
    check(trapimage_asked(used, 0) == TRAPIMAGE_OPEN &&
              trapimage_asked("/a/other.png", 1) == TRAPIMAGE_OPEN &&
              trapimage_asked("/a/other.png", 0) == TRAPIMAGE_OPEN,
          "anything else is a file to open");
    char name[8];
    trapimage_safe_name("very-long-name.png", name, sizeof(name));
    check(!strcmp(name, "ame.png"), "a long name keeps its end");
    int round = 1;
    for (size_t n = 0; n < 40; n++) {
        unsigned char bytes[40];
        for (size_t i = 0; i < n; i++)
            bytes[i] = (unsigned char)(i * 97 + n * 31);
        char *text = trapimage_base64(bytes, n);
        size_t m = 99;
        unsigned char *back = trapimage_unbase64(text, &m);
        round &= back != NULL && m == n && !memcmp(back, bytes, n);
        free(text);
        free(back);
    }
    check(round, "base64 there and back, of every length");
    char *man = trapimage_base64((const unsigned char *)"Man!", 4);
    check(!strcmp(man, "TWFuIQ=="), "as everybody else writes it");
    free(man);
    size_t m;
    check(!trapimage_unbase64("TWF", &m) && !trapimage_unbase64("T(Fu", &m) &&
              !trapimage_unbase64("TQ==TQ==", &m),
          "and what is not base64 is refused");
}

/* A drawing has pixels when it is looked at, as many as are asked for. */
static void test_drawings(void)
{
    static const unsigned char file[] = {0, 40, 20};
    static const unsigned char pixels[] = {1, 1, 9, 9, 9, 255};
    const char *error = NULL;
    const int number = trapimage_add(file, sizeof(file), "d.svg", &error);
    const int bitmap = trapimage_add(pixels, sizeof(pixels), "p.png", &error);
    check(number && trapimage_get(number)->drawing &&
              !trapimage_get(bitmap)->drawing,
          "a drawing is known from pixels");
    check(trapimage_pixels(bitmap, 512) == trapimage_get(bitmap) &&
              trapimage_pixels(0, 512) == NULL,
          "pixels are as many as they are");

    drawings = 0;
    const struct trapimage *t = trapimage_pixels(number, 300);
    check(t->width == 300 && t->height == 150,
          "its longest side is the one asked for");
    check(trapimage_pixels(number, 300) == t && drawings == 1,
          "and it is drawn once");
    check(trapimage_pixels(number, 1)->width == TRAPIMAGE_DRAWN_LEAST,
          "no smaller than the least");
    trapimage_scale = 2.5;
    check(trapimage_pixels(number, 300)->width == 750, "a render scales it");
    trapimage_scale = 1e-6;
    check(trapimage_pixels(number, 300)->width == TRAPIMAGE_DRAWN_LEAST,
          "down to the least");
    /* The most is a gigabyte here, so the bound is met from below. */
    trapimage_scale = 1;

    /* it stays through a turn of somebody else's, and then goes */
    trapimage_sweep();
    trapimage_sweep();
    drawings = 0;
    trapimage_pixels(number, 300);
    check(drawings == 0, "it is kept while it is looked at in turns");
    for (int i = 0; i < 3; i++)
        trapimage_sweep();
    trapimage_pixels(number, 300);
    check(drawings == 1, "and let go when nobody looks");

    struct fractal_context *c = context(0);
    check(c->trapresolution == TRAPIMAGE_DRAWN, "where the size starts");
    c->maxiter = 1;
    c->trapwhich = TRAP_FIRST;
    c->trapimage = number;
    c->trapsize = 2;
    set_colouring(c, OutColormodeType::ColOut_trap_image,
                  INCOLORING_TRAP_IMAGE);
    int still = 1;
    for (int size : {16, 100, 1000}) {
        c->trapresolution = size;
        picture.palette = &palettes[0];
        set_fractalc(c, &picture);
        still &= (calculate_layered((number_t)0.3, (number_t)0.25) &
                  0xffffff) == 0xff0000;
        still &= (calculate_layered((number_t)0.3, (number_t)-0.25) &
                  0xffffff) == 0x0000ff;
        still &= calculate_layered((number_t)0.1, (number_t)0.7) ==
                 entries[0][0];
    }
    check(still, "it lies on the same points at any size");
    free_fractalc(c);
}

/* --- the Julia set in its window -------------------------------------------- */

#define JULIA 24
static unsigned int seenjulia[2][JULIA * JULIA];
static struct image *julia_image(int which, struct palette *p)
{
    static struct image images[2];
    static unsigned char *lines[2][JULIA];
    struct image *image = &images[which];
    for (int y = 0; y < JULIA; y++)
        lines[which][y] = (unsigned char *)&seenjulia[which][y * JULIA];
    image->width = image->height = JULIA;
    image->pixelwidth = image->pixelheight = (float)0.01;
    image->samples = 1;
    image->bytesperpixel = 4;
    image->currlines = lines[which];
    image->palette = p;
    memset(seenjulia[which], 0, sizeof(seenjulia[which]));
    return image;
}
/* The same by the loops there always were, on a formula by itself. */
static void julia_plainly(const struct fractal_context *from, number_t pre,
                          number_t pim, struct image *image)
{
    struct fractal_context c = *from;
    c.layers = NULL;
    c.mandelbrot = 0;
    c.pre = pre;
    c.pim = pim;
    c.angle = 0;
    c.windowwidth = c.windowheight = 1;
    c.s = c.currentformula->v;
    if (c.currentformula->juliacentred)
        c.s.cr = c.s.ci = 0, c.s.rr = c.s.ri = 4;
    set_fractalc(&c, image);
    for (int y = 0; y < JULIA; y++)
        for (int x = 0; x < JULIA; x++)
            ((unsigned int *)image->currlines[y])[x] = plainly(
                cfractalc.rs.nc + (x + (number_t)0.5) *
                                      ((cfractalc.rs.mc - cfractalc.rs.nc) /
                                       JULIA),
                cfractalc.rs.ni + (y + (number_t)0.5) *
                                      ((cfractalc.rs.mi - cfractalc.rs.ni) /
                                       JULIA));
}
static int same_julia(void)
{
    return !memcmp(seenjulia[0], seenjulia[1], sizeof(seenjulia[0]));
}
static int colours_of_julia(void)
{
    int n = 0;
    for (int i = 1; i < JULIA * JULIA; i++)
        n += seenjulia[0][i] != seenjulia[0][i - 1];
    return n;
}

static void test_julia_window(void)
{
    const number_t re = (number_t)-0.6, im = (number_t)0.42;
    int user = 0;
    while (!(formulas[user].flags & SFFE_FRACTAL))
        user++;
    int wrong = 0;
    for (int f = 0; f < nformulas; f++) {
        struct fractal_context *c = context(f);
        if (f == user)
            userformula(c, "z^2+c", "");
        c->mandelbrot = 1;
        set_colouring(c, 9, 1);
        julia_draw(c, re, im, julia_image(0, &palettes[0]), 0, JULIA);
        julia_plainly(c, re, im, julia_image(1, &palettes[0]));
        if (!same_julia())
            printf("       %s\n", formulas[f].shortname), wrong++;
        free_fractalc(c);
    }
    check(!wrong, "the window has the Julia set of every formula");
    {
        struct fractal_context *c = context(0);
        set_colouring(c, 9, 1);
        julia_draw(c, re, im, julia_image(1, &palettes[0]), 0, JULIA);
        struct image *image = julia_image(0, &palettes[0]);
        for (int y = 0; y < JULIA; y += 5)
            julia_draw(c, re, im, image, y, y + 5);
        check(same_julia(), "drawn a few rows at a time it is the same");
        free_fractalc(c);
    }

    /* what a formula may name: the passes before, the point, the pass, what
     * it starts from, and the seed the history starts from */
    static const struct {
        const char *formula, *initial;
    } users[] = {{"z^2+c*p2", "c/2"},      {"z^2+c+p1/5", ""},
                 {"z^2+p/3+c", "x"},       {"z^3+c-p3/4", "c"},
                 {"z^2+c+p12/7", ""},      {"p2^2+c", ""},
                 {"z^2+c+x/8", "z"},       {"z^2+c/n", ""},
                 {"z*p1+c", "x/2"},        {"z^2+c+p40/9", "c"}};
    for (int newton = 0; newton < 2; newton++)
        for (int seeded = 0; seeded < 2; seeded++) {
            wrong = 0;
            int flat = 0;
            for (const auto &u : users) {
                struct fractal_context *c = context(user);
                c->newtonmodesffe = newton;
                c->pndefault = seeded;
                c->mandelbrot = 1;
                userformula(c, u.formula, u.initial);
                set_colouring(c, 1, 1);
                julia_draw(c, re, im, julia_image(0, &palettes[0]), 0, JULIA);
                julia_plainly(c, re, im, julia_image(1, &palettes[0]));
                if (!same_julia())
                    printf("       %s\n", u.formula), wrong++;
                flat += !colours_of_julia();
                free_fractalc(c);
            }
            snprintf(what, sizeof(what),
                     "and of user formulas with pn%s%s",
                     seeded ? ", from the seed" : "",
                     newton ? ", as Newton's" : "");
            /* as Newton's, one that settles on nothing is of one colour */
            check(!wrong && flat <= (newton ? 5 : 0), what);
        }

    /* The first of two layers, each its own formula and passes: whichever is
     * edited and whatever is over it. */
    struct fractal_context *low = context(user), *high = context(user);
    low->mandelbrot = high->mandelbrot = 1;
    set_colouring(low, 1, 1);
    set_colouring(high, 9, 2);
    userformula(high, "z^3+c-p3/4", "c");
    userformula(low, "z^2+c+p2/5", "c/3");
    julia_plainly(low, re, im, julia_image(1, &palettes[0]));
    userformula(high, "z^3+c-p3/4", "c");
    struct fractal_layers *l = stack(2, 1);
    low->sffeslot = 1;
    high->sffeslot = 2;
    sffe_setlocal(low);
    sffe_setlocal(high);
    l->layer[0].own = l->layer[1].own = 1;
    l->layer[0].context = low;
    l->layer[0].palette = &palettes[0];
    high->layers = l;
    julia_draw(high, re, im, julia_image(0, &palettes[0]), 0, JULIA);
    check(same_julia(), "of the layers only the first, with its own passes");
    check(sffe_slot == 0, "and the picture's formula is in use after");
    l->active = 0;
    l->layer[0].context = NULL;
    l->layer[1].context = high;
    l->layer[1].palette = &palettes[1];
    high->layers = NULL;
    low->layers = l;
    julia_draw(low, re, im, julia_image(0, &palettes[0]), 0, JULIA);
    check(same_julia(), "whichever is edited");
    l->layer[0].opacity = 30;
    l->layer[0].visible = 0;
    julia_draw(low, re, im, julia_image(0, &palettes[0]), 0, JULIA);
    check(same_julia(), "and however much of it there is");
    low->layers = NULL;
    free_fractalc(low);
    free_fractalc(high);
}

/* The thickness to ask for to have so many pixels of it in a picture of the
 * test's own size: what is asked for is what one of EDGE_FULL_SIZE has. */
static number_t edge_of(number_t pixels, int longer = 200)
{
    return pixels * EDGE_FULL_SIZE / longer;
}

/* The points a line is wide across the real axis at two, where the second
 * iteration of a count begins, in a picture of the finished one's pixels
 * given, 200 by 150 unless told, of as much of the plane across as is asked
 * for; nought if it is not one line or there is anything beside it. */
static int line_width(struct fractal_context *c, number_t range, int samples,
                      int across = 200, int down = 150)
{
    const int width = picture.width, height = picture.height;
    const int n = across * samples;
    picture.width = n;
    picture.height = down * samples;
    picture.samples = samples;
    c->s.cr = 2;
    c->s.ci = 0;
    c->s.rr = range;
    c->s.ri = range * down / across;
    set_fractalc(c, &picture);
    int first = -1, last = -1, there = 0;
    /* of a large one the middle */
    const int from = across > 200 ? n / 2 - 100 * samples : 0;
    for (int i = from; i < n - from; i++)
        if (calculate_layered(c->rs.nc + i * (c->rs.mc - c->rs.nc) / n, 0) !=
            0) {
            first = first < 0 ? i : first;
            last = i;
            there++;
        }
    picture.width = width;
    picture.height = height;
    picture.samples = 1;
    return there == last - first + 1 && abs(first + last - n) <= 2 ? there : 0;
}

static void test_edges(void)
{
    struct fractal_context *c = context(0);
    /* between two that are whole, a side at a time */
    set_colouring(c, OutColormodeType::ColOut_iter, 1);
    c->layers = stack(1, 0);
    c->layers->transparent = 1;
    const struct view whole = layered_view(c, &palettes[0]);
    /* the inside is all of the one colour that no count has */
    c->incoloringmode = 0;
    const struct view sides = layered_view(c, &palettes[0]);
    c->incoloringmode = 1;
    check(!layers_needed(c, &palettes[0]) && !(layers_edged(c, &picture) > 0),
          "without edges the picture is drawn as it was");
    int kept[3] = {0, 0, 0}, moved[3] = {0, 0, 0};
    for (int which = 0; which < 3; which++) {
        c->outedge = which != 1 ? 2 : 0;
        c->inedge = which != 0 ? 2 : 0;
        check(layers_needed(c, &palettes[0]) && layers_edged(c, &picture) > 0,
              "edges are drawn a point at a time");
        const struct view edges = layered_view(c, &palettes[0]);
        for (int j = 0; j < SIDE; j++)
            for (int i = 0; i < SIDE; i++) {
                const int at = j * SIDE + i;
                const int edged =
                    sides.at[at] == entries[0][0] ? which != 0 : which != 1;
                (edged ? moved : kept)[which] += edges.at[at] != whole.at[at];
            }
    }
    check(moved[0] && moved[1] && moved[2] && !kept[0] && !kept[1] && !kept[2],
          "the edges of a side leave the other as it was");

    /* the thickness: as asked for, however near and however many samples */
    set_colouring(c, OutColormodeType::ColOut_iter, 0);
    c->inedge = 0;
    int good = 1, more = 1, before = 0;
    for (int edge = 1; edge <= 16; edge *= 2) {
        c->outedge = edge_of(edge);
        for (int samples = 1; samples <= 4; samples *= 2)
            for (number_t range = 1; range > (number_t)1e-7; range /= 64) {
                const int w = line_width(c, range, samples);
                good &= abs(w - edge * samples) <= 1;
            }
        const int now = line_width(c, 1, 4);
        more &= now > before;
        before = now;
    }
    check(good, "an edge is as thick as asked for, at any size and sampling");
    check(more, "and thicker the more is asked for");
    c->outedge = edge_of((number_t)2.5);
    check(abs(line_width(c, 1, 4) - 10) <= 1, "in parts of a pixel too");
    /* the same picture at any size has the same lines */
    good = more = 1;
    static const int sizes[][2] = {{640, 480},   {1280, 720},  {1920, 1080},
                                   {1080, 1920}, {2560, 1440}, {3000, 3000},
                                   {3840, 2160}, {2160, 3840}, {7680, 4320}};
    for (const auto &size : sizes)
        for (int edge = 1; edge <= 4; edge *= 2)
            for (int samples = 1; samples <= 4; samples *= 2) {
                c->outedge = edge;
                const int longer = size[0] > size[1] ? size[0] : size[1];
                const int w = line_width(c, 1, samples, size[0], size[1]);
                const double as = edge * samples * (double)longer / 1920;
                if (as >= samples)
                    good &= fabs(w - as) <= 1.5;
                else
                    more &= abs(w - samples) <= 1;
            }
    check(good, "an edge is as thick for its picture at any resolution");
    check(more, "but never under a pixel for that");
    c->outedge = edge_of(4);
    /* the points a zoom adds: as thick as those it keeps */
    set_colouring(c, OutColormodeType::ColOut_iter, 0);
    good = 1;
    for (int times = 1; times <= 3; times++) {
        c->edgepixel = times * (number_t)1 / 400;
        good &= abs(line_width(c, 1, 2) - 4 * times) <= 1;
    }
    c->edgepixel = 0;
    check(good, "and as wide on the plane as the points a zoom keeps have it");

    /* looked for at the point itself, the line is where the lattice has it */
    set_colouring(c, OutColormodeType::ColOut_iter, 0);
    line_width(c, 1, 1);
    picture.width = 200;
    picture.height = 150;
    set_fractalc(c, &picture);
    const unsigned int on = calculate_layered(2, 0),
                       off = calculate_layered((number_t)2.1, 0);
    layers_exact();
    check(on != 0 && off == 0 && calculate_layered(2, 0) == on &&
              calculate_layered((number_t)2.1, 0) == off,
          "a sample between the points finds the same line");

    /* each layer has its own */
    c->layers = stack(2, 1);
    c->layers->transparent = 1;
    struct fractal_context *under = context(0);
    set_colouring(under, OutColormodeType::ColOut_iter, 0);
    c->layers->layer[0].context = under;
    c->layers->layer[0].palette = &palettes[1];
    c->layers->layer[1].visible = 0;
    set_fractalc(c, &picture);
    const unsigned int below = calculate_layered((number_t)2.1, 0);
    c->layers->layer[1].visible = 1;
    set_fractalc(c, &picture);
    check(calculate_layered(2, 0) == on && below != 0 &&
              calculate_layered((number_t)2.1, 0) == below,
          "between the edges of a layer is the one under it");
    c->outedge = 0;
    under->outedge = edge_of(4);
    check(layers_edged(c, &picture) > 0,
          "and one that is not the edited one has edges too");
    c->layers->layer[0].visible = 0;
    check(!(layers_edged(c, &picture) > 0), "but not while it is hidden");
    picture.width = 320;
    picture.height = 240;
    c->layers = NULL;
    free_fractalc(under);
    free_fractalc(c);
}

/* A small picture point by point: where there is paint. */
#ifdef USE_FLOAT128
#define ACROSS 80
#else
#define ACROSS 200
#endif
struct drawing {
    unsigned char on[ACROSS * ACROSS];
};
static struct drawing edges_drawn(struct fractal_context *c, struct palette *p,
                                  number_t cr, number_t ci, number_t range)
{
    static struct drawing d;
    const int width = picture.width, height = picture.height;
    picture.width = picture.height = ACROSS;
    picture.palette = p;
    c->s.cr = cr;
    c->s.ci = ci;
    c->s.rr = c->s.ri = range;
    set_fractalc(c, &picture);
    for (int j = 0; j < ACROSS; j++)
        for (int i = 0; i < ACROSS; i++)
            d.on[j * ACROSS + i] =
                calculate_layered(c->rs.nc + i * range / ACROSS,
                                  c->rs.ni + j * range / ACROSS) != 0;
    picture.width = width;
    picture.height = height;
    picture.palette = &palettes[0];
    return d;
}
static int drawn(const struct drawing &d)
{
    int n = 0;
    for (int k = 0; k < ACROSS * ACROSS; k++)
        n += d.on[k];
    return n;
}
/* How much of one is not in another. */
static int beyond(const struct drawing &d, const struct drawing &other)
{
    int n = 0;
    for (int k = 0; k < ACROSS * ACROSS; k++)
        n += d.on[k] && !other.on[k];
    return n;
}
/* Edges are told by how far along the palette the colours are. */
static void test_edge_values(void)
{
    struct fractal_context *c = context(0);
    c->layers = stack(1, 0);
    c->layers->transparent = 1;
    c->incoloringmode = 0;
    c->outedge = edge_of(4, ACROSS);
    const number_t cr = (number_t)-1.1, ci = (number_t)0.9, range = 1;

    /* at one, iter has all its bands */
    set_colouring(c, OutColormodeType::ColOut_iter, 0);
    const struct drawing counts = edges_drawn(c, &palettes[0], cr, ci, range);
    check(drawn(counts) > ACROSS && drawn(counts) < ACROSS * ACROSS / 2,
          "a picture of the edges of the counts");
    /* It is the palette that is measured, however the mode comes by it: twice
     * the speed is half the way from one line to the next, on either side. */
    for (int inset = 0; inset < 2; inset++)
        for (int m = 0; m <= (inset ? 30 : OutColormodeClass::ColOut_tessell_iter);
             m++) {
            if (!inset && m == OutColormodeClass::ColOut_True_color)
                continue;
            set_colouring(c, inset ? 0 : m, inset ? m : 0);
            c->outedge = inset ? 0 : 1;
            c->inedge = inset;
            number_t &least = inset ? c->inedgeleast : c->outedgeleast;
            auto &speed = inset ? c->incolorspeed : c->outcolorspeed;
            /* and half the speed twice the way, which is the same again */
            struct drawing d[4];
            const int all = m < 3 ? 4 : 2;
            for (int k = 0; k < all; k++) {
                speed = k == 1 ? 2 : k == 3 ? (number_t)0.5 : 1;
                least = k == 0 ? (number_t)0.5 : k == 2 ? 2 : 1;
                d[k] = edges_drawn(c, &palettes[0], inset ? (number_t)-0.4 : cr,
                                   inset ? (number_t)0.4 : ci, range);
            }
            speed = 1;
            least = 1;
            snprintf(what, sizeof(what),
                     "%s %d has its lines by the palette and its speed",
                     inset ? "inside" : "outside", m);
            check(!memcmp(&d[0], &d[1], sizeof(d[0])) &&
                      (all < 4 || !memcmp(&d[2], &d[3], sizeof(d[0]))),
                  what);
        }
    c->inedge = 0;
    c->outedge = edge_of(4, ACROSS);
    /* and where the colours all but stand still there are none, count or no
     * count */
    for (int m : {0, 7, 9, 11, 18}) {
        set_colouring(c, m, 0);
        c->outcolorspeed = (number_t)1e-6;
        snprintf(what, sizeof(what), "outside %d has none in a single colour",
                 m);
        check(!drawn(edges_drawn(c, &palettes[0], 2, 2, 2)), what);
        c->outcolorspeed = 1;
    }
    static unsigned int one[249];
    for (int i = 0; i < 249; i++)
        one[i] = 0xff808080;
    struct palette grey = palettes[0];
    grey.pixels = one;
    set_colouring(c, OutColormodeType::ColOut_iter, 0);
    const struct drawing same_colour = edges_drawn(c, &grey, cr, ci, range);
    check(!beyond(counts, same_colour) && !beyond(same_colour, counts),
          "nor when every colour is the same");

    /* There is one at every so much, though the colour gets there by degrees:
     * twice as many at half the step, those there were among them. */
    for (int m : {1, 2, 7, 9, 10, 12, 18, 19}) {
        set_colouring(c, m, 0);
        c->outedge = 1;
        /* this one spreads over as many entries as the palette has, which are
         * few here, but in 256ths of one */
        c->outcolorspeed =
            m == OutColormodeClass::ColOut_smooth_log ? 32 : 1;
        struct drawing before = edges_drawn(c, &palettes[0], -2, 2, 2);
        const int first = drawn(before);
        int within = 1;
        for (int k = 0; k < 3; k++) {
            c->outedgeleast /= 2;
            const struct drawing d = edges_drawn(c, &palettes[0], -2, 2, 2);
            within &= !beyond(before, d);
            before = d;
        }
        snprintf(what, sizeof(what),
                 "outside %d has more lines the finer the step", m);
        check(within && drawn(before) > first + ACROSS, what);
        c->outedgeleast = 1;
        c->outcolorspeed = 1;
    }
    /* and in the right place: iter+imag so far out that the orbit is over when
     * it begins, and what is coloured is the imag of the point itself */
    set_colouring(c, OutColormodeType::ColOut_iter_plus_imag, 0);
    c->outedgeleast = (number_t)0.25;
    int placed = 1, lines = 0;
    picture.width = picture.height = 200;
    c->s.cr = 3;
    c->s.ci = (number_t)1.0007;
    c->s.rr = c->s.ri = 1;
    set_fractalc(c, &picture);
    for (int j = 2; j < 198; j++) {
        const number_t half = (number_t)1 / 400;
        const number_t y = c->rs.ni + j * (number_t)1 / 200;
        const auto step = [&](number_t v) {
            return (int)nfloor(v * 4);
        };
        const int edge = step(y - half) != step(y + half) ||
                         step(y) != step(y - half);
        lines += edge;
        placed &= !edge || calculate_layered(3, y) != 0;
    }
    check(placed && lines > 1, "at every quarter of what is added");
    /* where they close up it is the picture there would be without them,
     * the way up to infinity and all */
    for (int m : {3, 4}) {
        set_colouring(c, m, 0);
        c->outedgeleast = 1;
        c->s.cr = 3;
        c->s.ci = (number_t)0.0007;
        c->s.rr = c->s.ri = (number_t)0.05;
        unsigned int with[200];
        int full = 1, near = 0;
        c->outedge = edge_of(4, ACROSS);
        set_fractalc(c, &picture);
        for (int j = 0; j < 200; j++)
            with[j] = calculate_layered(
                3, c->rs.ni + j * (number_t)0.05 / 200);
        c->outedge = 0;
        set_fractalc(c, &picture);
        layers_prepare(c, &picture);
        for (int j = 0; j < 200; j++) {
            const number_t y = c->rs.ni + j * (number_t)0.05 / 200;
            /* but for the one line where it changes sides */
            if (nfabs(y) < (number_t)0.05 / 60)
                continue;
            near += with[j] != 0;
            full &= with[j] == 0 || with[j] == calculate_layered(3, y);
        }
        snprintf(what, sizeof(what),
                 "outside %d has its own colours where the lines close up", m);
        check(full && near > 150, what);
    }
    /* any change at all is an edge at nought */
    set_colouring(c, OutColormodeType::ColOut_iter_plus_imag, 0);
    c->outedge = edge_of(4, ACROSS);
    c->outedgeleast = 0;
    check(drawn(edges_drawn(c, &palettes[0], 3, (number_t)1.0007, 1)) ==
              ACROSS * ACROSS,
          "at none the picture is whole");
    c->outedgeleast = 1;

    /* and a line beside a break keeps the colour it has: that is no running */
    set_colouring(c, OutColormodeType::ColOut_binary_decomposition, 0);
    picture.width = picture.height = 200;
    c->s.cr = 3;
    c->s.ci = 0;
    c->s.rr = c->s.ri = 1;
    c->outedge = 0;
    set_fractalc(c, &picture);
    layers_prepare(c, &picture);
    const unsigned int up = calculate_layered(3, (number_t)0.1),
                       down = calculate_layered(3, (number_t)-0.1);
    c->outedge = edge_of(4, ACROSS);
    set_fractalc(c, &picture);
    int kept = up != down;
    for (int j = -1; j <= 1; j++) {
        const unsigned int on = calculate_layered(3, (number_t)j / 200);
        kept &= on == up || on == down;
    }
    check(kept, "a line has the colour of one of its two sides");
    picture.width = 320;
    picture.height = 240;

    /* a step of more than one */
    set_colouring(c, OutColormodeType::ColOut_iter, 0);
    c->outedgeleast = 2;
    const struct drawing seconds =
        edges_drawn(c, &palettes[0], cr, ci, range);
    check(drawn(seconds) > ACROSS && !beyond(seconds, counts) &&
              drawn(seconds) < drawn(counts),
          "a step of two leaves out every other count");
    /* a little more than one leaves out one now and then, and not them all */
    c->outedgeleast = (number_t)1.1;
    const struct drawing most = edges_drawn(c, &palettes[0], cr, ci, range);
    check(!beyond(most, counts) && drawn(most) * 10 > drawn(counts) * 8,
          "and one a little over one, few");
    c->outedgeleast = 2;
    set_colouring(c, OutColormodeType::ColOut_binary_decomposition, 0);
    const struct drawing rays = edges_drawn(c, &palettes[0], 2, 0, 1);
    c->outedgeleast = 1;
    const struct drawing both = edges_drawn(c, &palettes[0], 2, 0, 1);
    check(drawn(rays) && drawn(rays) < drawn(both) && !beyond(rays, both),
          "but not the rays, which are more");
    c->outedgeleast = 1000;
    check(!drawn(edges_drawn(c, &palettes[0], 2, 0, 1)),
          "until more than they are is asked for");
    c->layers = NULL;
    free_fractalc(c);
}

/* The palette probe asks about the layer edited, whatever is over it. */
static void test_probe(void)
{
    struct fractal_context *c = context(0);
    int cell = -1, traced = -1;
    number_t x = (number_t)-0.9, y = (number_t)0.7;
    picture.palette = &palettes[0];
    fractal_palette_cell(c, &picture, x, y, &cell);
    c->layers = stack(2, 0);
    c->layers->layer[1].context = context(1);
    c->layers->layer[1].palette = &palettes[1];
    check(fractal_palette_cell(c, &picture, x, y, &traced) && cell == traced &&
              c->layers != NULL,
          "the palette probe answers for the layer edited");
    c->layers = NULL;
    c->alphacount = 1;
    traced = -1;
    check(fractal_palette_cell(c, &picture, x, y, &traced) && cell == traced,
          "and through a transparency palette");
}

int main(void)
{
    make_palettes();
    test_every_formula();
    test_newton_simulation();
    test_periods();
    test_needed();
    test_calculations();
    test_user_formulas();
    test_blending();
    test_background();
    test_shifting();
    test_colour_blending();
    test_film();
    test_light();
    test_remembering();
    test_transparency();
    test_traps();
    test_trap_colours();
    test_images();
    test_drawings();
    test_julia_window();
    test_edges();
    test_edge_values();
    test_probe();
    printf(failures ? "\n%d failed\n" : "\nall passed\n", failures);
    return failures != 0;
}
