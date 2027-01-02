#ifndef LAYERS_H
#define LAYERS_H

/* What one point's orbit leaves behind, and the layers coloured from it.
 *
 * The calculation loops hand back a colour: by the time one returns, the
 * orbit is gone. That is what makes them fast, and it leaves no room for two
 * colourings of one orbit, nor for a colouring that looks at every pass. So
 * docalc.h makes one loop more for every formula, which hands the orbit back
 * instead (struct orbit), watched on the way by the traps of whoever asks;
 * and orbit_color, in formulas.cpp, colours it by any context's settings.
 *
 * Nothing here is reached by a picture that has one layer, no trap and no
 * transparency: such a one goes through the loops there always were. */

#include "config.h"
#include "fractal.h"
#include "filter.h"
#include "trapimage.h"

/* How many layers a picture may have. */
#define LAYERS_MAX 16
#define LAYER_NAME_MAX 64
/* And how many traps an orbit may be watched by: one a side for each. */
#define TRAPS_MAX (2 * LAYERS_MAX)

/* How a layer's colour meets the ones under it: the names, which the panel
 * offers and a position saves, are layer_blends. */
#define BLEND_NORMAL 0
#define BLEND_MULTIPLY 1
#define BLEND_SCREEN 2
#define BLEND_OVERLAY 3
#define BLEND_ADD 4
#define BLEND_DIFFERENCE 5
#define BLEND_LIGHTEN 6
#define BLEND_DARKEN 7
/* half way between nothing and white where the two are the same, so that what
 * is under nought is still there to be seen */
#define BLEND_SUBTRACT 8
#define BLEND_HARD_LIGHT 9
#define BLEND_SOFT_LIGHT 10
#define BLEND_PIN_LIGHT 11
#define BLEND_COLOR_DODGE 12
#define BLEND_COLOR_BURN 13
#define BLEND_EXCLUSION 14
/* These take a colour apart, into its hue, how much of it there is and how
 * bright it is, and have what they are named after from the layer and the rest
 * from what is under it. */
#define BLEND_HUE 15
#define BLEND_SATURATION 16
#define BLEND_COLOR 17
#define BLEND_LUMINOSITY 18
/* Not painted at all: how bright the layer is moves another one along its
 * palette, on or back. */
#define BLEND_SHIFT_UP 19
#define BLEND_SHIFT_DOWN 20
#define BLENDS 21
static inline int blend_shifts(int blend)
{
    return blend == BLEND_SHIFT_UP || blend == BLEND_SHIFT_DOWN;
}
/* How far, where the layer is white, for a multiplier of one: as many entries
 * as a trap has to a unit of distance. Not a part of the palette's length: that
 * is tens of thousands of entries, most often a few colours over and over, and
 * a hundredth of it is already snow. */
#define SHIFT_ENTRIES 64
#define SHIFT_MULTIPLIER 1

/* One trap, as the loop reads it once a pass: prepared from a context's trap
 * settings by trap_prepare. */
struct trap_set {
    int shape, which;
    unsigned int skip;
    number_t x, y, size, width, cos, sin;
    /* the picture and half its sides on the plane, or NULL for a shape */
    const struct trapimage *image;
    number_t halfw, halfh;
};

/* What the trap caught. For a shape: how near the orbit came, where the point
 * stood seen from the middle of the trap, turned with it, and at which pass.
 * For a picture: its colour where the orbit fell on it, premultiplied, from
 * nought to one. */
struct trap_hit {
    int hit;
    unsigned int iter;
    number_t dist, re, im;
    float rgba[4];
};

/* What a point's orbit leaves for the colouring. */
struct orbit {
    /* asked for */
    int smooth;   /* the smooth count too */
    int periodic; /* stop at a period: every layer paints the inside flat */
    int ntraps;
    const struct trap_set *traps;
    /* where the pixel stands, the plane having mapped it */
    number_t px, py;
    /* left */
    int inside;
    int inperiod; /* stopped at a period, z worth nothing */
    /* the count the colouring reads, and the passes made: the same, but for
     * the magnets, which put theirs right after the last */
    unsigned int iter, passes;
    number_t zre, zim, pre, pim;
    int smoothed; /* there is a smooth count: these are worth something */
    number_t count, sre, sim, tau, degree;
    struct trap_hit hits[TRAPS_MAX];
};

/* What a layer paints a point, before it meets the others. */
struct layer_paint {
    /* from the palette or from true colour, as the image holds it */
    unsigned int pixel;
    /* how much of it there is, from nought to one: the transparency palette,
     * a trap that caught nothing, a hole in the picture of a trap */
    float alpha;
    /* a colour of its own, from the picture of a trap: rgb holds it, from
     * nought to one, and pixel nothing */
    int own;
    float rgb[3];
    /* What the colour was read by, in 256ths of an entry of the palette and as
     * many times round it as it went, if placed says there is such a value. */
    number_t place;
    int placed;
};

/* The orbit, painted by one layer's settings and palette. smooth says the
 * layer's outside is coloured by the smooth count (wants_smooth, and a
 * formula that has one), and the orbit was asked for it. bottom says there
 * is nothing under it but the background: where its trap caught nothing the
 * lowest layer paints what it would without one, and the others leave the
 * point to those below -- as the lowest does where there is no background
 * either, and the picture is to be transparent. */
/* shift is how far on along the palette the colour is read, in 256ths of an
 * entry; light, when the colours are kept as light, is what light_palette
 * made of the palette, and the paint is then always a colour of its own. */
void orbit_paint(const struct orbit &orbit, const struct trap_hit *hit,
                 const struct fractal_context &context,
                 const struct palette &palette, int smooth, int bottom,
                 struct layer_paint *paint, number_t shift = 0,
                 const struct light_table *light = NULL);

void trap_prepare(const struct fractal_context *context, int image,
                  struct trap_set *trap);

/* A layer as the program keeps it. The one being edited has no context or
 * palette here: they are the ones every command writes to. */
struct fractal_layer {
    char name[LAYER_NAME_MAX];
    /* A calculation of its own. The ones without share one, which each of
     * them holds and the lowest of them speaks for; and one layer by itself
     * is always one of these. */
    int own;
    int visible;
    int opacity; /* 0 to 100 */
    int blend;
    /* For the two ways that shift: the layer moved, counted from one, or
     * nought for the one below; and how far, in SHIFT_ENTRIES. */
    int target;
    number_t multiplier;
    struct fractal_context *context;
    struct palette *palette;
};

/* The colours kept as light, from the palette to the screen: laid one over
 * another without being cut at white, and only then exposed and turned into
 * what a screen can show; see "the light" in layers.cpp. Off, the layers are
 * laid as they always were and the rest is not read. */
#define LIGHT_EXPOSURE_MOST 16
struct layer_light {
    int on;
    number_t exposure;   /* in doublings: nought as it is */
    number_t contrast;   /* between dark and bright, in hundredths */
    number_t saturation; /* one as it is, nought none */
    int remember;        /* pure black, white and grey keep a tint */
};

struct fractal_layers {
    int count, active;
    struct layer_light light;
    unsigned char background[3];
    int transparent; /* no background: saved pictures keep the holes */
    struct fractal_layer layer[LAYERS_MAX];
};

extern const char *const layer_blends[];

/* Copies what a calculation reads, and nothing the colouring does. The user
 * formula's parsers are shared, not copied: the pointers are. */
void layer_copy_calc(struct fractal_context *to,
                     const struct fractal_context *from);
/* And where the picture looks. */
/* Layer i by itself, as a picture of it alone would have it: its colouring,
 * the calculation it goes by, wherever that is kept, and the view there is.
 * edited is the context of the picture, which is that of the layer edited. The
 * parsers are not copied, only named. */
void layer_context(const struct fractal_context *edited, int i,
                   struct fractal_context *context);
void layer_copy_view(struct fractal_context *to,
                     const struct fractal_context *from);

/* The thickest an edge can be. */
#define EDGE_MOST 1000
/* The longer side, in pixels, of the picture an edge is as many pixels thick in
 * as was asked for. In one of any other size it is thicker or thinner in
 * proportion: it is the same picture, and is to look the same. */
#define EDGE_FULL_SIZE 1920
/* The most of the palette that can be asked for from one to the next. */
#define EDGE_LEAST_MOST 1000000
/* How far apart, in steps of 255, the colours either side have to be, where
 * they are all there is to go by. */
#define EDGE_STEP 5
/* And where there is a place on the palette: how often the way across is halved
 * to tell a jump from a gradient, and how far along a place there can be. */
#define EDGE_HALVES 3
#define EDGE_VALUE 1e15
/* The side of a pixel of the finished picture on the plane, when a layer that
 * is seen draws edges: they are as thick as they were asked for only in a
 * picture whose points were all worked out at one size. Nought when none is,
 * and the points can be kept from one size to another. */
number_t layers_edged(const struct fractal_context *context,
                      const struct image *img);

/* After set_fractalc, for points that are not a picture's own: looks for the
 * edges around each where it stands, and not at the nearest place kept. */
void layers_exact(void);

/* Whether the picture needs calculate_layered at all. */
int layers_needed(const struct fractal_context *context,
                  const struct palette *palette);
/* Works out, once a picture, what calculate_layered goes by. */
void layers_prepare(struct fractal_context *context, struct image *img);
/* The place on the palette, as fractal_palette_cell has it, of a point of the
 * layer prepared last; -1 where its colour is none of the palette's. */
int layered_palette_cell(number_t x, number_t y, const struct palette *served);
/* One pixel, x and y being the plane's, turned but not yet mapped. */
unsigned int calculate_layered(number_t x, number_t y);

/* A pixel of the image as red, green and blue from nought to one; and back,
 * alpha going where the image has room for it when it has. */
static inline void palette_rgb(const struct palette &palette,
                               unsigned int pixel, float rgb[3])
{
    const struct truec &t = palette.info.truec;
    rgb[0] = (float)(((pixel & t.rmask) >> t.rshift) << t.rprec) / 255;
    rgb[1] = (float)(((pixel & t.gmask) >> t.gshift) << t.gprec) / 255;
    rgb[2] = (float)(((pixel & t.bmask) >> t.bshift) << t.bprec) / 255;
}
static inline unsigned int palette_pixel(const struct palette &palette,
                                         const float rgb[3])
{
    const struct truec &t = palette.info.truec;
    unsigned int c[3];
    for (int k = 0; k < 3; k++)
        c[k] = rgb[k] <= 0 ? 0 : rgb[k] >= 1 ? 255
                                             : (unsigned int)(rgb[k] * 255 +
                                                              0.5f);
    return ((c[0] >> t.rprec) << t.rshift) + ((c[1] >> t.gprec) << t.gshift) +
           ((c[2] >> t.bprec) << t.bshift);
}

/* One colour laid over the ones below, as blend and alpha say. Every
 * colour from nought to one; the one below premultiplied by its own alpha,
 * below[3], and so the result, which takes its place. */
void layer_blend(int blend, float alpha, const float above[3], float below[4],
                 int light = 0);

/* What a palette is as light: red, green and blue of the flat inside and then
 * of each entry, all under one. */
struct light_table {
    const float *rgb;
    int remember;
};
void light_palette(const struct palette &palette, int remember, float *rgb);
/* A colour that comes from no palette, made the same: white is as much light
 * as FILM_WHITE leaves short of one, and a black that remembers, having no tint, is
 * so dark a grey that what it is laid over or under is not lost in it. */
#define FILM_WHITE (1.0f / 600)
#define REMEMBER_DARK 0.001f
static inline void light_colour(float rgb[3], int remember)
{
    if (remember && rgb[0] <= 0 && rgb[1] <= 0 && rgb[2] <= 0)
        rgb[0] = rgb[1] = rgb[2] = REMEMBER_DARK;
    for (int k = 0; k < 3; k++)
        if (rgb[k] > 1 - FILM_WHITE)
            rgb[k] = 1 - FILM_WHITE;
}
/* From light to what the screen shows and back: the same up to seven tenths,
 * then ever nearer to white. */
float light_film(float light);
float light_unfilm(float shown);
/* The end of it: exposed, the dark and the bright drawn together, coloured. */
void light_show(const struct layer_light &light, float rgb[3]);

#endif /* LAYERS_H */
