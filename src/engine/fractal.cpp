/*
 *     XaoS, a fast portable realtime fractal zoomer
 *                  Copyright (C) 1996,1997 by
 *
 *      Jan Hubicka          (hubicka@paru.cas.cz)
 *      Thomas Marsh         (tmarsh@austin.ibm.com)
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
 */
/*#define STATISTICS */
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <climits>
#include <cassert>
#include <cmath>
#include "config.h"
#include "number_math.h"
#include "filter.h"
#include "layers.h"
#include "cmplx.h"
#include "plane.h"
#include "timers.h"
#include "phist.h"
#include "xerror.h"

struct symmetryinfo2 cursymmetry;
struct palette cpalette;
struct image cimage;
struct fractal_context cfractalc;
struct formula cformula;

static symmetry2 sym_lines[100];

static void precalculate_rotation(fractal_context *c)
{
    nsincosdeg(c->angle, &c->sin, &c->cos);
}

static void recalc_view(fractal_context *c)
{
    number_t xs = c->s.rr, ys = c->s.ri * c->windowwidth / c->windowheight,
             xc = c->s.cr, yc = c->s.ci, size;
    precalculate_rotation(c);
    my_rotate(*c, xc, yc);
    /*assert(c->s.rr >= 0);
       assert(c->s.ri >= 0); */

    xs = myabs(xs); /*do not crash in overflowing cases */
    ys = myabs(ys);
    if (xs > ys)
        size = xs;
    else
        size = ys;
    c->rs.nc = xc - size / 2;
    c->rs.mc = xc + size / 2;
    c->rs.ni = yc - size * c->windowheight / c->windowwidth / 2;
    c->rs.mi = yc + size * c->windowheight / c->windowwidth / 2;
    if (c->rs.nc > c->rs.mc)
        xc = c->rs.nc, c->rs.nc = c->rs.mc, c->rs.mc = xc;
    if (c->rs.ni > c->rs.mi)
        xc = c->rs.ni, c->rs.ni = c->rs.mi, c->rs.mi = xc;
}

static void set_view(fractal_context *c, const vinfo *s)
{
    c->s = *s;
    recalc_view(c);
}

/* Which row of a formula's symmetry table describes a colouring mode, if any
 * does. See INCOLORING_DESCRIBED for why a mode without one must not borrow
 * the row at its index. */
static const struct symmetryinfo nosymmetry = {(number_t)INT_MAX,
                                               (number_t)INT_MAX, 0, NULL};

static const struct symmetryinfo *insymmetry(const struct formula *f, int mode)
{
    if (mode < INCOLORING_DESCRIBED)
        return f->in + mode;
    if (mode == INCOLORING_TRUECOLOR)
        return f->in + INCOLORING_DESCRIBED;
    return &nosymmetry;
}

static const struct symmetryinfo *outsymmetry(const struct formula *f, int mode)
{
    if (mode < OUTCOLORING_DESCRIBED)
        return f->out + mode;
    if (mode == OutColormodeClass::ColOut_True_color)
        return f->out + OUTCOLORING_DESCRIBED;
    return &nosymmetry;
}

/*FIXME most of this code is obsolete */
static void /*inline */
combine_methods(void)
{
    int angle = (int)cfractalc.angle;
    const struct symmetryinfo *s1 = outsymmetry(cfractalc.currentformula,
                                                cfractalc.coloringmode.AsInt());
    const struct symmetryinfo *s2 =
        insymmetry(cfractalc.currentformula, cfractalc.incoloringmode);
    /* A decomposition with its settings moved -- sectors turned, a number
     * the half-planes are not, the angle of z-c -- is no longer what its row
     * of the table describes, and the mirror it promises would draw the wrong
     * half. None is always safe. */
    if (!decomp_plain(&cfractalc, 0) &&
        (cfractalc.coloringmode ==
             OutColormodeType::ColOut_binary_decomposition ||
         cfractalc.coloringmode ==
             OutColormodeType::ColOut_color_decomposition))
        s1 = &nosymmetry;
    if (!decomp_plain(&cfractalc, 1) && cfractalc.incoloringmode == 2)
        s2 = &nosymmetry;
    /* The layers are each symmetric about something else, if about anything,
     * and so is a trap. */
    if (cfractalc.layered)
        s1 = s2 = &nosymmetry;
    if (angle < 0) {
        angle = 360 - ((-angle) % 360);
    } else
        angle %= 360;
    if (cfractalc.mandelbrot != cfractalc.currentformula->mandelbrot ||
        cfractalc.bre || cfractalc.bim) {
        cursymmetry.xsym = (number_t)INT_MAX;
        cursymmetry.ysym = (number_t)INT_MAX;
        cursymmetry.nsymmetries = 0;
        return;
    }
    if (s1->xsym == s2->xsym)
        cursymmetry.xsym = s1->xsym;
    else
        cursymmetry.xsym = (number_t)INT_MAX;
    if (s1->ysym == s2->ysym)
        cursymmetry.ysym = s1->ysym;
    else
        cursymmetry.ysym = (number_t)INT_MAX;
    switch (cfractalc.plane) {
        case P_PARABOL:
            cursymmetry.xsym = (number_t)INT_MAX;
            break;
        case P_LAMBDA:
            if (cursymmetry.xsym == 0 && cursymmetry.ysym == 0)
                cursymmetry.xsym = (number_t)1;
            else
                cursymmetry.xsym = (number_t)INT_MAX;
            break;
        case P_INVLAMBDA:
            cursymmetry.xsym = (number_t)INT_MAX;
            break;
        case P_TRANLAMBDA:
            if (cursymmetry.xsym != 0 || cursymmetry.ysym != 0)
                cursymmetry.xsym = (number_t)INT_MAX;
            break;
        case P_MEREBERG:
            cursymmetry.xsym = (number_t)INT_MAX;
            break;
    }
    cursymmetry.symmetry = sym_lines;
    cursymmetry.nsymmetries = 0;
    if ((number_t)angle == cfractalc.angle) {
        switch (angle) {
            case 0:
                break;
            case 180:
                cursymmetry.xsym = -cursymmetry.xsym;
                cursymmetry.ysym = -cursymmetry.ysym;
                break;
            case 90: {
                number_t tmp = cursymmetry.xsym;
                cursymmetry.xsym = -cursymmetry.ysym;
                cursymmetry.ysym = tmp;
            } break;
            case 210: {
                number_t tmp = cursymmetry.xsym;
                cursymmetry.xsym = cursymmetry.ysym;
                cursymmetry.ysym = -tmp;
            } break;
            default:
                cursymmetry.xsym = (number_t)INT_MAX;
                cursymmetry.ysym = (number_t)INT_MAX;
        }
    } else {
        cursymmetry.xsym = (number_t)INT_MAX;
        cursymmetry.ysym = (number_t)INT_MAX;
    }
    if (cursymmetry.xsym == -(number_t)INT_MAX)
        cursymmetry.xsym = (number_t)INT_MAX;
    if (cursymmetry.ysym == -(number_t)INT_MAX)
        cursymmetry.ysym = (number_t)INT_MAX;
}

void update_view(fractal_context *context) { set_view(context, &context->s); }

/* The bailout polygon, worked out here so the inner loop does not have to.
 * The apothem is the square root of the bailout, which puts a polygon's sides
 * where the circle of the same bailout would be. */
void prepare_bailout(fractal_context *c)
{
    int sides = 0;
    number_t turn = 0;
    switch (c->bailoutmode) {
        case BAILOUT_TRIANGLE0: sides = 3; turn = 0; break;
        case BAILOUT_TRIANGLE90: sides = 3; turn = N_PI / 2; break;
        case BAILOUT_TRIANGLEM90: sides = 3; turn = -N_PI / 2; break;
        case BAILOUT_TRIANGLE180: sides = 3; turn = N_PI; break;
        case BAILOUT_HEXAGON0: sides = 6; turn = 0; break;
        case BAILOUT_HEXAGON90: sides = 6; turn = N_PI / 2; break;
        case BAILOUT_OCTAGON: sides = 8; turn = 0; break;
        default: break;
    }
    c->bailoutsides = sides;
    c->bailoutapothem = nsqrt(c->bailout);
    c->bailoutloglogof = c->bailout;
    c->bailoutloglog = c->bailout > 1 ? nlog(nlog(c->bailout)) : 0;
    for (int k = 0; k < sides; k++) {
        number_t t = turn + (number_t)k * 2 * N_PI / (number_t)sides;
        c->bailoutnx[k] = ncos(t);
        c->bailoutny[k] = nsin(t);
    }
}

/* Whether a period may be looked for, and how near is one: about a pixel. */
void prepare_periodicity(fractal_context *c, struct image *img)
{
    if (!c->periodicity)
        return;
    if (!c->currentformula->hasperiodicity || c->incoloringmode ||
        !c->mandelbrot)
        c->periodicity = 0;
    else if (!c->plane)
        c->periodicity_limit = (c->rs.mc - c->rs.nc) / (double)img->width;
    else {
        int x, y;
        number_t xstep = ((c->rs.mc - c->rs.nc) / (double)img->width);
        number_t ystep = ((c->rs.mc - c->rs.nc) / (double)img->height);
        number_t xstep2 = ((c->rs.mc - c->rs.nc) / 5);
        number_t ystep2 = ((c->rs.mc - c->rs.nc) / 5);

        for (x = 0; x < 5; x++)
            for (y = 0; y < 5; y++) {
                number_t x1 = c->rs.mc + xstep2 * x;
                number_t y1 = c->rs.mi + ystep2 * y;
                number_t x2 = c->rs.mc + xstep2 * x + xstep;
                number_t y2 = c->rs.mi + ystep2 * y + ystep;

                recalculate(c->plane, &x1, &y1);
                recalculate(c->plane, &x2, &y2);

                x1 = myabs(x2 - x1);
                y1 = myabs(y2 - y1);

                if (x == y && x == 0)
                    c->periodicity_limit = x1;
                if (c->periodicity > x1)
                    c->periodicity_limit = x1;
                if (c->periodicity > y1)
                    c->periodicity_limit = y1;
            }
    }
}

void set_fractalc(fractal_context *context, struct image *img)
{
    update_view(context);
    precalculate_rotation(context);
    cfractalc = *context; /*its better to copy often accessed data into fixed
                             memory locations */
    cpalette = *img->palette;
    cimage = *img;
    cformula = *context->currentformula;

    if (cfractalc.maxiter < 1)
        cfractalc.maxiter = 1;

    if (cfractalc.bailout < 0)
        cfractalc.bailout = 0;

    /* What the speed change after ITER makes of the count -- its stretches,
     * corners and how sharply the smooth ones turn -- worked out here, once a
     * picture, rather than once a pixel. */
    color_change_prepare(&cfractalc);
    prepare_bailout(&cfractalc);
    prepare_periodicity(&cfractalc, img);

    /* Several layers, a trap or a transparency palette: every pixel goes
     * through calculate_layered. Nothing else ever does. */
    cfractalc.layered = layers_needed(context, img->palette);
    if (cfractalc.layered)
        layers_prepare(context, img);
    /* A thin line can cross an area without touching the points it would be
     * guessed from. */
    if (layers_edged(context, img) > 0)
        cfractalc.range = 0;

    combine_methods();

    if (cursymmetry.xsym == (number_t)INT_MAX)
        cursymmetry.xsym = cfractalc.rs.mc + INT_MAX;

    if (cursymmetry.ysym == (number_t)INT_MAX)
        cursymmetry.ysym = cfractalc.rs.mi + INT_MAX;

    if (wants_smooth(&cfractalc, &cpalette) &&
        cformula.smooth_calculate != NULL) {
        cfractalc.calculate[0] = cformula.smooth_calculate;
        if (cformula.smooth_calculate_periodicity && cfractalc.periodicity)
            cfractalc.calculate[1] = cformula.smooth_calculate_periodicity;
        else
            cfractalc.calculate[1] = cformula.smooth_calculate;
    } else {
        cfractalc.calculate[0] = cformula.calculate;
        if (cformula.calculate_periodicity && cfractalc.periodicity)
            cfractalc.calculate[1] = cformula.calculate_periodicity;
        else
            cfractalc.calculate[1] = cformula.calculate;
    }
}

/* Where in the palette one point of the plane lands.
 *
 * The picture is drawn from a place in the palette -- a cell, and how far past
 * it -- which the colouring turns into a colour and then forgets. Reading the
 * colour back off the screen will not recover it: a palette may hold the same
 * colour in two cells, and a truecolour picture blends two neighbouring cells
 * together, so a colour names no cell of its own.
 *
 * So the point is worked out again, with a palette of service whose cells are
 * their own numbers. color_output leaves through
 *
 *     if ((cpalette.type & (C256 | SMALLITER)) || !(iter & 255))
 *         return cpalette.pixels[1 + (iter >> 8)];
 *
 * so a SMALLITER palette hands the cell back instead of a colour. Measured
 * over a picture of 25600 points, against the same picture drawn with the real
 * palette: every point either landed on its cell exactly or on the segment
 * between that cell and the next, and none anywhere else -- with the count
 * colouring, with real added to it, with smoothing, and with an inside
 * colouring.
 *
 * The palette of service has to be the same size as the real one. The
 * colouring reduces modulo the size, so a palette of another length would be
 * answering about a different picture.
 *
 * What comes back is the cell, an integer, and not the eight bits of fraction
 * the truecolour blend also uses: the branch above returns before the blend.
 * A cell is an eighth of the way between two of the palette editor's colours,
 * which is finer than the tenth anyone reads off it.
 *
 * Zero means the inside colour, cpalette.pixels[0], which no place in the
 * palette maps to -- cells start at one -- so it is not a place but the
 * absence of one.
 *
 * The rotation is not applied here. uih_getcoord ends in rotateback and hands
 * over a coordinate of the fractal, where calculate() in calculate.h starts
 * from a coordinate of the screen and turns it itself. Doing it here as well
 * would turn the point twice.
 *
 * The globals it sets are the ones the drawing threads read, so this must not
 * run while a frame is being computed. It does not: the frame is computed
 * inside one turn of the main loop and the pointer is read between two.
 */
int fractal_palette_cell(fractal_context *context, struct image *img,
                         number_t x, number_t y, int *cell)
{
    static unsigned int *service = NULL;
    static int serviced = 0;

    if (context == NULL || img == NULL || img->palette == NULL)
        return 0;
    int size = img->palette->size;
    if (size < 2)
        return 0;

    if (serviced < size) {
        unsigned int *grown =
            (unsigned int *)realloc(service, sizeof(*service) * (size_t)size);
        if (grown == NULL)
            return 0;
        service = grown;
        for (int i = serviced; i < size; i++)
            service[i] = (unsigned int)i;
        serviced = size;
    }

    /* The layer being edited, by itself: it is its palette that is probed. */
    struct fractal_layers *layers = context->layers;
    context->layers = NULL;
    set_fractalc(context, img);
    context->layers = layers;
    if (cfractalc.layered) {
        struct palette served = *img->palette;
        served.type = SMALLITER;
        served.pixels = service;
        *cell = layered_palette_cell(x, y, &served);
        return *cell >= 0;
    }
    struct palette real = cpalette;
    cpalette.type = SMALLITER;
    cpalette.pixels = service;

    if (cfractalc.plane)
        recalculate(cfractalc.plane, &x, &y);
    /* Where the pixel is, which calculate() writes for the drawing and this
     * has to write for itself: the colouring modes that read it would
     * otherwise answer about the last pixel drawn. */
    color_px = x;
    color_py = y;
#ifdef USE_SFFE
    cmplxset(sffe_position, x, y);
#endif

    /* Periodicity off. It answers "inside" by handing back the inside colour
     * without going through the inside colouring at all, which would turn a
     * point that has a place in the palette into one that has none. */
    unsigned int got;
    if (cfractalc.mandelbrot) {
        if (cformula.flags & STARTZERO)
            got = cfractalc.calculate[0](cfractalc.bre, cfractalc.bim, x, y);
        else
            got = cfractalc.calculate[0](x + cfractalc.bre, y + cfractalc.bim,
                                         x, y);
    } else
        got = cfractalc.calculate[0](x, y, cfractalc.pre, cfractalc.pim);

    cpalette = real;
    *cell = (int)got;
    return 1;
}

void set_formula(fractal_context *c, int num)
{
    assert(num < nformulas);
    assert(num >= 0);
    if (num >= nformulas)
        num = 0;
    if (c->currentformula != formulas + num) {
        c->currentformula = formulas + num;
        c->version++;
    }
    if (c->mandelbrot != c->currentformula->mandelbrot) {
        c->mandelbrot = c->currentformula->mandelbrot;
        c->version++;
    }
    if (c->currentformula->pre != c->pre) {
        c->pre = c->currentformula->pre;
        if (!c->mandelbrot)
            c->version++;
    }
    if (c->currentformula->pim != c->pim) {
        c->pim = c->currentformula->pim;
        if (!c->mandelbrot)
            c->version++;
    }
    if (c->angle) {
        c->angle = 0;
        c->version++;
    }
    if (c->s.cr != c->currentformula->v.cr ||
        c->s.ci != c->currentformula->v.ci ||
        c->s.rr != c->currentformula->v.rr ||
        c->s.ri != c->currentformula->v.ri) {
        c->s = c->currentformula->v;
        c->version++;
    }
    if (c->bre && c->bim) {
        c->bre = c->bim = 0;
        if (c->mandelbrot)
            c->version++;
    }
}

void fractalc_resize_to(fractal_context *c, float wi, float he)
{
    c->windowwidth = wi;
    c->windowheight = he;
    recalc_view(c);
    return;
}

fractal_context *make_fractalc(const int formula, float wi, float he)
{
    fractal_context *new_ctxt;
    new_ctxt = (fractal_context *)calloc(1, sizeof(fractal_context));
    if (new_ctxt == NULL)
        return 0;
    new_ctxt->windowwidth = wi;
    new_ctxt->periodicity = 1;
    new_ctxt->windowheight = he;
    new_ctxt->maxiter = DEFAULT_MAX_ITER;
    new_ctxt->bailout = DEFAULT_BAILOUT;
    new_ctxt->bailoutmode = 0; /* the circle, as it always was */
    new_ctxt->coloringmode = OutColormodeType::ColOut_iter;
    new_ctxt->intcolor = 0;
    new_ctxt->outtcolor = 0;
    new_ctxt->incolorfun = 0;
    new_ctxt->incolorspeed = 1.0f;
    new_ctxt->incolorshift = 0;
    new_ctxt->incolorfrequency = 1;
    new_ctxt->inedgeleast = new_ctxt->outedgeleast = 1;
    new_ctxt->incolorperiodicfun = 0;
    /* The decompositions' cut at nought, as calloc leaves it, and their walk
     * along the palette at one, right, one: where they start. */
    new_ctxt->indecomprepeats = new_ctxt->outdecomprepeats = 1;
    new_ctxt->indecompspeed = new_ctxt->outdecompspeed = 1;
    new_ctxt->outcolorfun = 0;
    new_ctxt->outcolorspeed = 1.0f;
    new_ctxt->outcolorshift = 0;
    /* The speed change after ITER is off, so that a picture draws as it
     * always did; the numbers are what it offers when it is turned on. */
    new_ctxt->incolorfuninitial = new_ctxt->outcolorfuninitial = 1;
    new_ctxt->incolorfuninitialspeed = new_ctxt->outcolorfuninitialspeed = 1;
    new_ctxt->incolorfunspeed = new_ctxt->outcolorfunspeed = 1;
    new_ctxt->incolorfun2speed = new_ctxt->outcolorfun2speed = 1;
    new_ctxt->incolorfuniter = new_ctxt->outcolorfuniter = COLORFUN_ITER;
    new_ctxt->incolorfunexp = new_ctxt->outcolorfunexp = COLORFUN_EXP;
    new_ctxt->incolorfunmode = new_ctxt->outcolorfunmode = 0;
    new_ctxt->incolorfunradius = new_ctxt->outcolorfunradius = COLORFUN_RADIUS;
    new_ctxt->incolorfun2iter = new_ctxt->outcolorfun2iter = COLORFUN2_ITER;
    new_ctxt->incolorfun2exp = new_ctxt->outcolorfun2exp = COLORFUN2_EXP;
    new_ctxt->incolorfun2mode = new_ctxt->outcolorfun2mode = 0;
    new_ctxt->incolorfun2radius = new_ctxt->outcolorfun2radius =
        COLORFUN2_RADIUS;
    color_change_prepare(new_ctxt);
    /* What the fbm modes start from. Four bands of movement at eight cells to
     * a unit reads as marks over the first view; a half is the plain motion,
     * and four octaves are all it can spend there. */
    new_ctxt->infbmintensity = new_ctxt->outfbmintensity = 4;
    new_ctxt->infbmfrequency = new_ctxt->outfbmfrequency = 8;
    new_ctxt->infbmroughness = new_ctxt->outfbmroughness = (number_t)1 / 2;
    new_ctxt->infbmoctaves = new_ctxt->outfbmoctaves = 4;
    new_ctxt->infbmseed = new_ctxt->outfbmseed = 1;
    new_ctxt->outfbmscaling = FBM_SCALE_FIXED;
    new_ctxt->outfbmfactor = 1;
    new_ctxt->intessellation = 3;
    new_ctxt->intessellcolor = TESSELL_ANGLE;
    new_ctxt->intessellfill = TESSELL_TURNED;
    new_ctxt->intessellintensity = 1;
    new_ctxt->outtessellation = 3;
    new_ctxt->outtessellcolor = TESSELL_ANGLE;
    new_ctxt->outtessellfill = TESSELL_TURNED;
    new_ctxt->outtessellintensity = 1;
    new_ctxt->outtessellfrequency = 8;
    new_ctxt->outtessellscaling = FBM_SCALE_FIXED;
    new_ctxt->outtessellfactor = 1;
    /* An orbit trap about the origin, which is where most orbits pass; the
     * transparency palette off, and as long as the palette editor's when it
     * is turned on, so that a stop stands over a colour. */
    new_ctxt->trapshape = TRAP_POINT;
    new_ctxt->trapx = new_ctxt->trapy = 0;
    new_ctxt->trapsize = TRAP_SIZE;
    new_ctxt->traprotation = 0;
    new_ctxt->trapwhich = TRAP_CLOSEST;
    new_ctxt->trapwidth = 0;
    new_ctxt->trapskip = 0;
    new_ctxt->trapcolor = TRAP_DISTANCE;
    new_ctxt->trapimage = 0;
    new_ctxt->trapresolution = TRAPIMAGE_DRAWN;
    new_ctxt->alphacount = 0;
    new_ctxt->alphalength = ALPHA_LENGTH;
    new_ctxt->alphashift = 0;
    new_ctxt->alphainside = 100;
    new_ctxt->pndefault = 0;
    new_ctxt->newtonmodesffe = 0;
    new_ctxt->newtonconvergence = 1E-6;
    new_ctxt->slowmode = 0;
    new_ctxt->range = 3;
    new_ctxt->angle = 0;
#ifdef USE_SFFE
    // These parsers don't actually calculate anything; they're just
    // here to validate the formula before it's sent to the thread
    // local parsers, so the variables are just set to a dummy location
    // to make them legal for the parser
    static cmplx sffe_dummy;
    new_ctxt->userformula = sffe_alloc();
    /* p, p1, p2 ... are asked for as the formula names them rather than
     * registered beforehand; the place is real, it is simply never read. */
    new_ctxt->userformula->resolve = sffe_resolve_p;
    sffe_regvar(&new_ctxt->userformula, &sffe_dummy, "z");
    sffe_regvar(&new_ctxt->userformula, &sffe_dummy, "c");
    sffe_regvar(&new_ctxt->userformula, &sffe_dummy, "n");

    sffe_regvar(&new_ctxt->userformula, &sffe_dummy, "x");

    new_ctxt->userinitial = sffe_alloc();
    new_ctxt->userinitial->resolve = sffe_resolve_p;
    sffe_regvar(&new_ctxt->userinitial, &sffe_dummy, "z");
    sffe_regvar(&new_ctxt->userinitial, &sffe_dummy, "c");
    sffe_regvar(&new_ctxt->userinitial, &sffe_dummy, "n");

    sffe_regvar(&new_ctxt->userinitial, &sffe_dummy, "x");
#endif
    set_formula(new_ctxt, formula);
    return (new_ctxt);
}

void free_fractalc(fractal_context *c)
{
#ifdef USE_SFFE
    sffe_free(&c->userformula);
    sffe_free(&c->userinitial);
#endif
    free(c);
}

void speed_test(fractal_context *c, struct image *img)
{
    // unsigned int sum;
    tl_timer *t;
    int time;
    unsigned int i;
    set_fractalc(c, img);
    t = tl_create_timer();
    cfractalc.maxiter = 100;
    (void)cfractalc.currentformula->calculate(0.0, 0.0, 0.0, 0.0);
    if (cfractalc.currentformula->calculate_periodicity != NULL)
        (void)cfractalc.currentformula->calculate_periodicity(0.0, 0.0, 0.0,
                                                              0.0);
    if (cfractalc.currentformula->smooth_calculate != NULL)
        (void)cfractalc.currentformula->smooth_calculate(0.0, 0.0, 0.0, 0.0);
    if (cfractalc.currentformula->smooth_calculate_periodicity != NULL)
        (void)cfractalc.currentformula->smooth_calculate_periodicity(0.0, 0.0,
                                                                     0.0, 0.0);
    cfractalc.maxiter = 20000000;

    tl_update_time();
    tl_reset_timer(t);
    /*sum = rdtsc (); */
    i = cfractalc.currentformula->calculate(0.0, 0.0, 0.0, 0.0);
    /*sum -= rdtsc ();
       printf ("%f\n", (double) (-sum) / cfractalc.maxiter); */
    tl_update_time();
    time = tl_lookup_timer(t);
    x_message("Result:%i Formulaname:%s Time:%i Mloops per sec:%.2f", (int)i,
              cfractalc.currentformula->name[0], time,
              cfractalc.maxiter / (double)time);

    if (cfractalc.currentformula->smooth_calculate != NULL) {
        tl_update_time();
        tl_reset_timer(t);
        i = cfractalc.currentformula->smooth_calculate(0.0, 0.0, 0.0, 0.0);
        tl_update_time();
        time = tl_lookup_timer(t);
        x_message("Result:%i Formulaname:%s Time:%i Mloops per sec:%.2f",
                  (int)i, cfractalc.currentformula->name[0], time,
                  cfractalc.maxiter / (double)time);
    }
    tl_free_timer(t);
}
