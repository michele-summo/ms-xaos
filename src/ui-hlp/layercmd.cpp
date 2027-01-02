/* The layers, the traps and the transparency palette as the commands and the
 * panel change them. What draws them is src/engine/layers.cpp.
 *
 * The layer being edited lives where a picture's one fractal always has, in
 * uih->fcontext and the palette in use, so that every command there is works
 * on it and knows of no others. The others wait in uih->layers, each with a
 * context of its own and its palette; changing over is exchanging what the
 * two contexts hold. */

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <utility>

#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QString>

#include "config.h"
#include "filter.h"
#include "fractal.h"
#include "formulas.h"
#include "ui_helper.h"
#include "layers.h"
#include "trapimage.h"
#include "xerror.h"
#include "i18n.h"
#ifdef USE_SFFE
#include "sffe.h"
#endif

/* --- one layer ------------------------------------------------------------ */

static struct fractal_context *context_of(const uih_context *c, int i)
{
    return i == c->layers->active ? c->fcontext : c->layers->layer[i].context;
}

/* The lowest layer that shares its calculation, or -1. */
static int lowest_shared(const struct fractal_layers *l)
{
    for (int i = 0; i < l->count; i++)
        if (!l->layer[i].own)
            return i;
    return -1;
}

#ifdef USE_SFFE
static void copy_expression(sffe **to, const sffe *from)
{
    const char *now = (*to)->expression ? (*to)->expression : "";
    const char *then = from->expression ? from->expression : "";
    if (strcmp(now, then))
        sffe_parse(to, then);
}
#endif

/* The calculation, and the user formula by its text: each context has parsers
 * of its own. */
static void copy_calculation(struct fractal_context *to,
                             const struct fractal_context *from)
{
    if (to == from)
        return;
#ifdef USE_SFFE
    sffe *formula = to->userformula, *initial = to->userinitial;
#endif
    layer_copy_calc(to, from);
#ifdef USE_SFFE
    to->userformula = formula;
    to->userinitial = initial;
    copy_expression(&to->userformula, from->userformula);
    copy_expression(&to->userinitial, from->userinitial);
#endif
}

static struct fractal_context *copy_context(const struct fractal_context *from)
{
    struct fractal_context *made =
        make_fractalc(0, from->windowwidth, from->windowheight);
    if (made == NULL)
        return NULL;
#ifdef USE_SFFE
    sffe *formula = made->userformula, *initial = made->userinitial;
#endif
    *made = *from;
#ifdef USE_SFFE
    made->userformula = formula;
    made->userinitial = initial;
    copy_expression(&made->userformula, from->userformula);
    copy_expression(&made->userinitial, from->userinitial);
#endif
    made->layers = NULL;
    made->palette = NULL;
    return made;
}

/* The shared calculation is written to one layer, the edited one: before
 * anything about the layers moves, every other that shares it is given it. */
static void share(uih_context *c)
{
    const struct fractal_layers *l = c->layers;
    const int keeper =
        l->layer[l->active].own ? lowest_shared(l) : l->active;
    if (keeper < 0)
        return;
    for (int i = 0; i < l->count; i++)
        if (!l->layer[i].own)
            copy_calculation(context_of(c, i), context_of(c, keeper));
}

void uih_getrecipe(uih_context *c, struct paletterecipe *r)
{
    r->type = c->palettetype;
    r->seed = c->paletteseed;
    r->shift = c->paletteshift;
    r->manualshift = c->manualpaletteshift;
    r->custom = c->palettepickerenabled;
    if (c->savedrecipe != NULL)
        memcpy(r->colors, c->savedrecipe->colors, sizeof(r->colors));
    else
        getDEFSEGMENTColor(r->colors);
}

static void put_recipe(uih_context *c, const struct paletterecipe *r)
{
    c->palettetype = r->type;
    c->paletteseed = r->seed;
    c->paletteshift = r->shift;
    c->manualpaletteshift = r->manualshift;
    c->palettepickerenabled = r->custom;
    c->palettechanged = 1;
    if (c->zengine->fractalc->palette != NULL)
        mkrecipepalette(c->zengine->fractalc->palette, r);
}

/* Makes layer n the edited one. The calculation has been shared out. */
static void change_over(uih_context *c, int n)
{
    struct fractal_layers *l = c->layers;
    const int from = l->active;
    if (n == from)
        return;
    struct fractal_context *here = c->fcontext, *there = l->layer[n].context;
    uih_getrecipe(c, &c->recipes[from]);
    l->layer[from].palette =
        newrecipepalette(c->image->palette, &c->recipes[from]);

    std::swap(*here, *there);
    /* what is the picture's, whichever layer is edited */
    here->palette = there->palette;
    here->layers = there->layers;
    here->version = there->version + 1;
    layer_copy_view(here, there);
    there->palette = NULL;
    there->layers = NULL;

    l->layer[from].context = there;
    l->layer[n].context = NULL;
    if (l->layer[n].palette != NULL)
        destroypalette(l->layer[n].palette);
    l->layer[n].palette = NULL;
    l->active = n;
    put_recipe(c, &c->recipes[n]);
}

void uih_layers_resync(uih_context *c)
{
    const struct fractal_layers *l = c->layers;
    for (int i = 0; i < l->count; i++)
        context_of(c, i)->sffeslot =
            l->layer[i].own && l->count > 1 ? i + 1 : 0;
#ifdef USE_SFFE
    const int shared = lowest_shared(l);
    if (l->count == 1 || !l->layer[l->active].own)
        sffe_setlocal(c->fcontext);
    else if (shared >= 0)
        sffe_setlocal(context_of(c, shared));
    if (l->count > 1)
        for (int i = 0; i < l->count; i++)
            if (l->layer[i].own)
                sffe_setlocal(context_of(c, i));
#endif
}

/* After any of it. */
static void changed(uih_context *c, int structure)
{
    if (structure)
        uih_layers_resync(c);
    c->layersversion++;
    c->fcontext->version++;
    uih_newimage(c);
    uih_updatemenus(c, "layers");
}

static void set_defaults(struct fractal_layer *layer)
{
    layer->name[0] = 0;
    layer->own = 0;
    layer->visible = 1;
    layer->opacity = 100;
    layer->blend = BLEND_NORMAL;
    layer->target = 0;
    layer->multiplier = SHIFT_MULTIPLIER;
}

static void light_defaults(struct layer_light *light)
{
    light->on = 0;
    light->exposure = 0;
    light->contrast = 100;
    light->saturation = 1;
    light->remember = 0;
}

static void set_name(struct fractal_layer *layer, const char *name)
{
    size_t n = 0;
    for (; *name && n < LAYER_NAME_MAX - 1; name++) {
        /* what the reader of a position would take for something else */
        const char ch = *name;
        layer->name[n++] = ch == '"'    ? '\''
                           : ch == '\\' ? '/'
                           : ch > 0 && ch < 32 ? ' '
                                               : ch;
    }
    if (*name)
        /* not in the middle of a letter of more than one byte */
        while (n > 0 && ((unsigned char)*name & 0xc0) == 0x80)
            name--, n--;
    layer->name[n] = 0;
}

/* From the commands' number, counted from one, to the place; -1 and said if
 * there is no such layer. */
static int place(uih_context *c, int n)
{
    if (n >= 1 && n <= c->layers->count)
        return n - 1;
    uih_error(c, TR("Error", "There is no such layer"));
    return -1;
}

/* --- all of them ---------------------------------------------------------- */

void uih_layers_init(uih_context *c)
{
    c->layers = (struct fractal_layers *)calloc(1, sizeof(*c->layers));
    if (c->layers == NULL)
        x_fatalerror("%s", TR("Error", "Out of memory"));
    c->layers->count = 1;
    set_defaults(&c->layers->layer[0]);
    light_defaults(&c->layers->light);
    c->fcontext->layers = c->layers;
}

static void free_layer(struct fractal_layer *layer)
{
    if (layer->context != NULL)
        free_fractalc(layer->context);
    if (layer->palette != NULL)
        destroypalette(layer->palette);
    layer->context = NULL;
    layer->palette = NULL;
}

void uih_layers_free(uih_context *c)
{
    for (int i = 0; i < c->layers->count; i++)
        free_layer(&c->layers->layer[i]);
    free(c->layers);
    free(c->saveimagedir);
    c->layers = c->fcontext->layers = NULL;
}

int uih_layershift_used(const struct fractal_layer *f)
{
    return f->target != 0 || f->multiplier != (number_t)SHIFT_MULTIPLIER;
}

int uih_layerlight_used(const struct layer_light *light)
{
    return light->on || light->exposure != 0 || light->contrast != 100 ||
           light->saturation != 1 || light->remember;
}

int uih_layers_used(const uih_context *c)
{
    const struct fractal_layers *l = c->layers;
    const struct fractal_layer *f = &l->layer[0];
    return l->count > 1 || f->own || !f->visible || f->opacity != 100 ||
           f->blend != BLEND_NORMAL || f->name[0] || l->transparent ||
           l->background[0] || l->background[1] || l->background[2] ||
           uih_layershift_used(f) || uih_layerlight_used(&l->light);
}

int uih_layers_holdview(const uih_context *c)
{
    if (c->layers == NULL || c->layers->count < 2)
        return 0;
    for (int i = 0; i < c->layers->count; i++)
        if (c->layers->layer[i].own)
            return 1;
    return 0;
}

void uih_layer_context(const uih_context *c, int i,
                       struct fractal_context *context)
{
    layer_context(c->fcontext, i, context);
}

void uih_layerreset(uih_context *c)
{
    struct fractal_layers *l = c->layers;
    const int used = uih_layers_used(c);
    for (int i = 0; i < l->count; i++)
        free_layer(&l->layer[i]);
    l->count = 1;
    l->active = 0;
    set_defaults(&l->layer[0]);
    memset(l->background, 0, sizeof(l->background));
    l->transparent = 0;
    light_defaults(&l->light);
    if (used)
        changed(c, 1);
}

void uih_layeradd(uih_context *c, const char *name, int own)
{
    struct fractal_layers *l = c->layers;
    if (l->count >= LAYERS_MAX) {
        uih_error(c, TR("Error", "There are as many layers as there can be"));
        return;
    }
    struct fractal_context *made = copy_context(c->fcontext);
    if (made == NULL) {
        uih_error(c, TR("Error", "Out of memory"));
        return;
    }
    uih_cycling_stop(c);
    share(c);
    const int shared = lowest_shared(l), n = l->active + 1;
    if (!own && shared >= 0)
        copy_calculation(made, context_of(c, shared));
    memmove(&l->layer[n + 1], &l->layer[n],
            (l->count - n) * sizeof(l->layer[0]));
    memmove(&c->recipes[n + 1], &c->recipes[n],
            (l->count - n) * sizeof(c->recipes[0]));
    l->count++;
    /* whoever moves the palette of one that went up a place goes after it */
    for (int i = 0; i < l->count; i++)
        if (l->layer[i].target > n)
            l->layer[i].target++;
    set_defaults(&l->layer[n]);
    set_name(&l->layer[n], name);
    l->layer[n].own = own != 0;
    l->layer[n].context = made;
    l->layer[n].palette = NULL;
    uih_getrecipe(c, &c->recipes[n]);
    change_over(c, n);
    changed(c, 1);
    uih_cycling_continue(c);
}

void uih_layerselect(uih_context *c, int number)
{
    const int n = place(c, number);
    if (n < 0 || n == c->layers->active)
        return;
    uih_cycling_stop(c);
    share(c);
    change_over(c, n);
    changed(c, 1);
    uih_cycling_continue(c);
}

void uih_layerdelete(uih_context *c, int number)
{
    struct fractal_layers *l = c->layers;
    const int n = place(c, number);
    if (n < 0)
        return;
    if (l->count == 1) {
        uih_error(c, TR("Error", "The only layer cannot be deleted"));
        return;
    }
    uih_cycling_stop(c);
    share(c);
    if (n == l->active)
        change_over(c, n > 0 ? n - 1 : 1);
    free_layer(&l->layer[n]);
    memmove(&l->layer[n], &l->layer[n + 1],
            (l->count - n - 1) * sizeof(l->layer[0]));
    memmove(&c->recipes[n], &c->recipes[n + 1],
            (l->count - n - 1) * sizeof(c->recipes[0]));
    l->count--;
    for (int i = 0; i < l->count; i++)
        if (l->layer[i].target == n + 1)
            l->layer[i].target = 0;
        else if (l->layer[i].target > n + 1)
            l->layer[i].target--;
    if (l->active > n)
        l->active--;
    if (l->count == 1)
        l->layer[0].own = 0;
    /* the place left at the end belongs to nobody */
    l->layer[l->count].context = NULL;
    l->layer[l->count].palette = NULL;
    changed(c, 1);
    uih_cycling_continue(c);
}

void uih_layermove(uih_context *c, int number, int target)
{
    struct fractal_layers *l = c->layers;
    const int n = place(c, number), to = n < 0 ? -1 : place(c, target);
    if (to < 0 || n == to)
        return;
    share(c);
    const int step = to > n ? 1 : -1;
    for (int i = n; i != to; i += step) {
        std::swap(l->layer[i], l->layer[i + step]);
        std::swap(c->recipes[i], c->recipes[i + step]);
        if (l->active == i)
            l->active = i + step;
        else if (l->active == i + step)
            l->active = i;
        for (int k = 0; k < l->count; k++)
            if (l->layer[k].target == i + 1)
                l->layer[k].target = i + step + 1;
            else if (l->layer[k].target == i + step + 1)
                l->layer[k].target = i + 1;
    }
    changed(c, 1);
}

void uih_layerset(uih_context *c, int number, const char *name, int visible,
                  int opacity, int blend)
{
    const int n = place(c, number);
    if (n < 0)
        return;
    struct fractal_layer *f = &c->layers->layer[n];
    set_name(f, name);
    f->visible = visible != 0;
    f->opacity = opacity < 0 ? 0 : opacity > 100 ? 100 : opacity;
    f->blend = blend < 0 || blend >= BLENDS ? BLEND_NORMAL : blend;
    changed(c, 0);
}

void uih_layerown(uih_context *c, int number, int own)
{
    const int n = place(c, number);
    if (n < 0 || c->layers->layer[n].own == (own != 0))
        return;
    share(c);
    const int shared = lowest_shared(c->layers);
    /* back among those that share, it goes by their calculation */
    if (!own && shared >= 0)
        copy_calculation(context_of(c, n), context_of(c, shared));
    c->layers->layer[n].own = own != 0;
    changed(c, 1);
}

static number_t finite(number_t n, number_t otherwise)
{
    return n - n == 0 ? n : otherwise;
}
static number_t between(number_t n, number_t least, number_t most)
{
    return n < least ? least : n > most ? most : n;
}

void uih_layershift(uih_context *c, int number, int target, number_t multiplier)
{
    const int n = place(c, number);
    if (n < 0 || (target != 0 && place(c, target) < 0))
        return;
    struct fractal_layer *f = &c->layers->layer[n];
    f->target = target == number ? 0 : target;
    f->multiplier = finite(multiplier, SHIFT_MULTIPLIER);
    changed(c, 0);
}

void uih_layerlight(uih_context *c, int on, number_t exposure,
                    number_t contrast, number_t saturation, int remember)
{
    struct layer_light *light = &c->layers->light;
    light->on = on != 0;
    light->exposure = between(finite(exposure, 0), -LIGHT_EXPOSURE_MOST,
                              LIGHT_EXPOSURE_MOST);
    light->contrast = between(finite(contrast, 100), 1, 400);
    light->saturation = between(finite(saturation, 1), 0, 1000);
    light->remember = remember != 0;
    changed(c, 0);
}

static unsigned char byte(int n)
{
    return (unsigned char)(n < 0 ? 0 : n > 255 ? 255 : n);
}

void uih_layerbackground(uih_context *c, int r, int g, int b)
{
    c->layers->background[0] = byte(r);
    c->layers->background[1] = byte(g);
    c->layers->background[2] = byte(b);
    changed(c, 0);
}

void uih_layertransparent(uih_context *c, int transparent)
{
    c->layers->transparent = transparent != 0;
    changed(c, 0);
}

/* --- the traps and the transparency palette -------------------------------- */

static int within(int n, int count) { return n < 0 || n >= count ? 0 : n; }

void uih_setorbittrap(uih_context *c, int shape, number_t x, number_t y,
                      number_t size, number_t rotation, int which,
                      number_t width, int skip, int color)
{
    struct fractal_context *f = c->fcontext;
    shape = within(shape, TRAPSHAPES);
    which = within(which, TRAPWHICH);
    color = within(color, TRAPCOLORS);
    x = finite(x, 0);
    y = finite(y, 0);
    size = finite(size, TRAP_SIZE);
    if (size < 0)
        size = -size;
    rotation = finite(rotation, 0);
    width = finite(width, 0);
    if (width < 0)
        width = 0;
    if (skip < 0)
        skip = 0;
    if (f->trapshape == shape && f->trapx == x && f->trapy == y &&
        f->trapsize == size && f->traprotation == rotation &&
        f->trapwhich == which && f->trapwidth == width &&
        f->trapskip == skip && f->trapcolor == color)
        return;
    f->trapshape = shape;
    f->trapx = x;
    f->trapy = y;
    f->trapsize = size;
    f->traprotation = rotation;
    f->trapwhich = which;
    f->trapwidth = width;
    f->trapskip = skip;
    f->trapcolor = color;
    f->version++;
    uih_newimage(c);
}

void uih_settrapimage(uih_context *c, int number)
{
    if (trapimage_get(number) == NULL)
        number = 0;
    if (c->fcontext->trapimage == number)
        return;
    c->fcontext->trapimage = number;
    c->fcontext->version++;
    uih_newimage(c);
}

/* What a drawing is drawn at; see trapresolution. */
void uih_settrapresolution(uih_context *c, int longest)
{
    longest = longest < TRAPIMAGE_DRAWN_LEAST  ? TRAPIMAGE_DRAWN_LEAST
              : longest > TRAPIMAGE_DRAWN_MOST ? TRAPIMAGE_DRAWN_MOST
                                               : longest;
    if (c->fcontext->trapresolution == longest)
        return;
    c->fcontext->trapresolution = longest;
    c->fcontext->version++;
    uih_newimage(c);
}

void uih_setalphapalette(uih_context *c, const char *text, number_t length,
                         number_t shift, int inside)
{
    struct fractal_context *f = c->fcontext;
    unsigned char stops[ALPHA_MAXSTOPS];
    int count = 0;
    memset(stops, 0, sizeof(stops));
    while (*text && count < ALPHA_MAXSTOPS) {
        if (*text < '0' || *text > '9') {
            text++;
            continue;
        }
        int n = 0;
        for (; *text >= '0' && *text <= '9'; text++)
            if (n <= 100)
                n = 10 * n + (*text - '0');
        stops[count++] = (unsigned char)(n > 100 ? 100 : n);
    }
    length = finite(length, ALPHA_LENGTH);
    if (!(length > 0))
        length = ALPHA_LENGTH;
    shift = finite(shift, 0);
    inside = inside < 0 ? 0 : inside > 100 ? 100 : inside;
    if (f->alphacount == count && f->alphalength == length &&
        f->alphashift == shift && f->alphainside == inside &&
        !memcmp(f->alphastops, stops, sizeof(stops)))
        return;
    f->alphacount = count;
    memcpy(f->alphastops, stops, sizeof(stops));
    f->alphalength = length;
    f->alphashift = shift;
    f->alphainside = inside;
    f->version++;
    uih_newimage(c);
}

const char *uih_alphastops(const struct fractal_context *f)
{
    static char text[4 * ALPHA_MAXSTOPS + 1];
    char *t = text;
    *t = 0;
    for (int i = 0; i < f->alphacount; i++)
        t += sprintf(t, i ? " %i" : "%i", f->alphastops[i]);
    return text;
}

/* --- the pictures of the traps ---------------------------------------------- */

int uih_embedimages = 0;

void uih_nextimages(uih_context *c, int images, xio_constpath filename)
{
    free(c->saveimagedir);
    c->saveimagedir = filename != NULL ? xio_getdirectory(filename) : NULL;
    c->saveimages = images;
}

const char *uih_writetrapimage(const char *directory,
                               const struct trapimage *image)
{
    static char path[sizeof(UIH_IMAGES_DIRECTORY) + 1 + sizeof(image->hash) +
                     sizeof(image->name)];
    /* the hash before the name: two pictures of one name are two files, and
     * the file that is there is the one that would be written */
    snprintf(path, sizeof(path), UIH_IMAGES_DIRECTORY "/%s-%s", image->hash,
             image->name);
    const QDir dir(directory != NULL && *directory
                       ? QString::fromUtf8(directory)
                       : QString("."));
    QFile file(dir.filePath(QString::fromUtf8(path)));
    if (file.exists() && (size_t)file.size() == image->nbytes)
        return path;
    if (!dir.mkpath(UIH_IMAGES_DIRECTORY) ||
        !file.open(QIODevice::WriteOnly) ||
        file.write((const char *)image->bytes, (qint64)image->nbytes) !=
            (qint64)image->nbytes ||
        !file.flush())
        return NULL;
    return path;
}

int uih_loadtrapimage(uih_context *c, xio_constpath filename)
{
    const char *error = NULL;
    const QString path = QString::fromUtf8(filename);
    QFile file(path);
    if (!file.open(QIODevice::ReadOnly)) {
        uih_error(c, TR("Error", "The image of the trap could not be opened"));
        return 0;
    }
    /* one byte more than is taken, to be told a file that is too long */
    const QByteArray bytes = file.read((qint64)TRAPIMAGE_FILE_LARGEST + 1);
    QString name = QFileInfo(path).fileName();
    /* written beside a position by uih_writetrapimage: the hash goes, or the
     * name would grow by one each time it is saved */
    if (QFileInfo(path).dir().dirName() == UIH_IMAGES_DIRECTORY &&
        name.length() > 17 && name[16] == '-')
        name = name.mid(17);
    const int number =
        trapimage_add((const unsigned char *)bytes.constData(),
                      (size_t)bytes.size(), name.toUtf8().constData(), &error);
    if (!number) {
        uih_error(c, TR("Error", error));
        return 0;
    }
    uih_settrapimage(c, number);
    return 1;
}

void uih_playtrapimage(uih_context *c, const char *path)
{
    /* Not under the position, and not looked at: a position may come from
     * anyone. */
    if (!trapimage_path_safe(path)) {
        uih_error(c, TR("Error", "The image of a trap has to be in the "
                                 "position's own directory or below it"));
        return;
    }
    const QDir dir(c->playc != NULL && c->playc->directory != NULL &&
                           *c->playc->directory
                       ? QString::fromUtf8(c->playc->directory)
                       : QString("."));
    uih_settrapimage(c, 0);
    uih_loadtrapimage(
        c, dir.filePath(QString::fromUtf8(path)).toUtf8().constData());
}

void uih_playtrapimagedata(uih_context *c, const char *name, const char *data)
{
    const char *error = NULL;
    size_t nbytes = 0;
    unsigned char *bytes = trapimage_unbase64(data, &nbytes);
    int number = 0;
    if (bytes != NULL)
        number = trapimage_add(bytes, nbytes, name, &error);
    free(bytes);
    if (!number)
        uih_error(c, error != NULL
                         ? TR("Error", error)
                         : TR("Error", "The image of the trap is damaged"));
    uih_settrapimage(c, number);
}

void uih_playtrapimagekept(uih_context *c, const char *hash)
{
    const int number = trapimage_find(hash);
    if (!number && *hash)
        uih_error(c, TR("Error", "The image of the trap is not there any "
                                 "more"));
    uih_settrapimage(c, number);
}
