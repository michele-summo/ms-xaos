#ifndef UI_HELPER_H
#define UI_HELPER_H
#include "timers.h"
#include "xio.h"
#include "fractal.h"
#include "undo.h"
#include "filter.h"
#include "layers.h"

#define MAXFILTERS 20
#define AVRGSIZE 50
#define NMESSAGES 5
#define BGCOLOR(uih) uih->palette->index[0]
#define FGCOLOR(uih) uih->palette->index[1]
#define SELCOLOR(uih) uih->palette->index[2]
#define NONTRANSPARENTW 1

struct uih_message {
    char *message[NMESSAGES];
    tl_timer *messagetimer[NMESSAGES];
    int messagetype[NMESSAGES];
    struct uih_window *w[NMESSAGES];
    int pid[NMESSAGES];
};
struct uih_line {
    int key;
    int morph;
    int color;
    int posmode;
    number_t x1, y1, x2, y2;
    int mposmode;
    number_t mx1, my1, mx2, my2;
    struct uih_line *next, *prev;
    struct uih_window *w;
};
struct uih_lines {
    struct uih_line *first;
    int morphing;
    int currkey;
};

struct uih_savedcontext {
    xio_file file;
    int mode;
    number_t speedup, maxstep;
    number_t xcenter, ycenter;
    tl_timer *timer;
    tl_timer *synctimer;
    struct fractal_context *fcontext;
    int clearscreen;
    int fastmode, fastrotate, autorotate;
    number_t rotationspeed;
    int firsttime;
    int filter[MAXFILTERS];
    int pressed;
    int rotatepressed;
    int cycling;
    int shifted;
    int manualpaletteshift;
    /* the layers as last written; see layersversion */
    int layersversion;
    /* Where the pictures of the traps go, one of UIH_IMAGES_; the directory
     * of the file, for the ones beside it; and the ones embedded so far, which
     * are not embedded twice. */
    int images;
    char *imagedir;
    int embedded[LAYERS_MAX], nembedded;
    int direction;
    int cyclingspeed;
    int zoomactive;
    int xtextpos, ytextpos;
    int writefailed;
    int nonfractalscreen;
    int color;
};
#define MAXLEVEL 10 /*Maximal include level */
struct uih_playcontext {
    xio_file file;
    xio_file prevfiles[MAXLEVEL + 1];
    int level;
    xio_path directory;
    tl_timer *timer;
    int waittime;
    int playframe;
    int timerin;
    int frametime, starttime;
    int morph;
    int morphtimes[2];
    int morphjulia;
    int morphjuliatimes[2];
    int morphangle;
    int morphangletimes[2];
    vinfo destination;
    vinfo source;
    number_t srcangle, destangle;
    number_t sr, si, dr, di;
    int readfailed;
    int line;
    struct uih_lines lines;
    int morphlinetimes[2];
};
#define SQR(val) (((double)(val)) * (val))
#define MORPHVALUE(time, len, starttime, endtime)                              \
    (time) < 0                                                                 \
        ? 0.0                                                                  \
        : (time) >= (len)                                                      \
              ? 1.0                                                            \
              : (time) < (starttime) && (starttime)                            \
                    ? (SQR((time) / (double)(starttime)) / 2 * (starttime) /   \
                       ((len) - (starttime) / 2 - (endtime) / 2))              \
                    : ((len) - (time) < (endtime)) && (endtime)                \
                          ? 1 - (SQR(((len) - (time)) / (double)(endtime)) /   \
                                 2 * (endtime) /                               \
                                 ((len) - (starttime) / 2 - (endtime) / 2))    \
                          : ((time) - (starttime) / 2) /                       \
                                ((double)(len) - (starttime) / 2 -             \
                                 (endtime) / 2)
#define DOMORPH(time, len, starttime, endtime, startval, endval)               \
    ((startval) +                                                              \
     ((endval) - (startval)) * MORPHVALUE(time, len, starttime, endtime))

struct uih_undocontext {
    struct undo_history history;
    /* A press of the mouse whose step ends only where the view comes to
     * rest; see uih_update. */
    int pending;
};
struct uih_context {
    void (*updatemenus)(struct uih_context *, const char *);
    /*stuff that should be visible from outside */
    number_t speedup, maxstep; /*zooming speed */

    /* Information provided to the user interface: */
    const char *menuroot;
    int display;       /*1 when ui wants to display something */
    int save;          /*1 if save animation is enabled */
    int play;          /*1 if animation replay is active */
    int cycling;       /*1 if cycling is enabled */
    int incalculation; /*1 if calulcation is currently in process */
    int flags;
    int interrupt; /*set to interrupt current calculation */

    /*server's callbacks */
    int (*passfunc)(struct uih_context *, int, const char *, float);
    void (*longwait)(struct uih_context *);

    struct uih_undocontext undo;
    /*Filter system state */
    struct image *image;
    struct palette *palette;
    struct fractal_context *fcontext; /*fractal information */
    struct queue *queue;
    struct filter *uifilter; /*user interface layer */
    struct filter *rotatef;  /* Special filters handler by ui_helper: */
    struct filter *zengine;
    struct filter *fixedcolor;
    struct filter *filter[MAXFILTERS];

    /*General status variables */
    double mul;             /*speed of last iteration */
    int rotatemode;         /*ROTATE_NONE, ROTATE_CONTINUOUS or ROTATE_NONE */
    number_t rotationspeed; /*speed of continuous rotation */
    int fastmode;           /*when draw in fast mode */
    int juliamode; /* the window with the Julia set is wanted */
    int fastrotate;
    int incomplete; /*1 if image is not completely calculated or in animation */
    int dirty;      /*1 if image is inexact */
    int inanimation;              /*1 if uih_update wants to be called soon */
    /* the calculation the image on the screen began with, and the size its
     * pixels had then, for the edges of a layer: see layers_edged. A zoom draws
     * the points it adds for that size too, until it is half what it was or
     * half as much again, and then all of them for the one there is */
    int edgeversion;
    number_t edgesize;
    int fastanimation;            /*1 if animation needs to be fast */
    int palettetype, paletteseed; /*0 for default palette,1,2 for random */
    int clearscreen;              /*1 when ui want to clear screen */
    int indofractal;              /*1 when caluclation is in the process */
    int xtextpos, ytextpos;       /*positioning of text */
    int color;                    /*Color of text */
    int recalculatemode;          /*information for user interface */
    int stoppedtimers;            /*1 when timers are stopped */
    int nletters;                 /*Number of letters displayed at screen */
    int letterspersec; /*Number of letters per second user should read */
    char *text[3];     /*Currently displayed text information: */
    struct uih_window *textwindow[3], *cscreenwindow;
    int textpos[3], textcolor[3];
    const char *errstring; /*String of last unprocessed error */

    void *font; /*Font used by UI */
    struct uih_window *wtop;
    int wflipped;
    int wdisplayed;

    /*Save variables */
    int todisplayletters;
    struct uih_savedcontext *savec;
    int viewchanged;    /*When to generate setview commands */
    int palettechanged; /*When to generate setpalette commands */
    int displaytext;    /*When text was displayed in this frame */
    int palettepickerenabled; /*If palette picker is used */
    int nonfractalscreen;
    /*waiting variables */
    void (*complettehandler)(
        void *); /*Handler to be activated when calculation is complete */
    void *handlerdata;
    /*replay variables */
    struct uih_playcontext *playc;
    int playpos;
    const char *playstring;

    /*For constant framerate */
    struct timeemulator *emulator;
    int emulatedframetime;
    int aliasnum;
    int fixedstep;

    /*zoom/unzoom */
    number_t speed, step;
    number_t xcenter, ycenter;
    int xcenterm, ycenterm;
    int zoomactive;

    /*drag&drop move */
    int pressed;
    number_t oldx, oldy;
    int moved;

    /*drag&drop rotate */
    int rotatepressed;
    number_t oldangle;

    int ddatalost;
    int tbreak;

    int autopilot; /*for uih side of autopilot */
    int autopilotx, autopiloty, autopilotbuttons;

    /*calculation time variables */
    int interruptiblemode;
    int starttime, endtime;
    int maxtime;

    /*dynamical timeout measuring */
    int times[2][AVRGSIZE]; /*for statistics */
    int timespos, count[2];
    double lastspeed, lasttime;

    /*number_t xsize, ysize; */
    tl_timer *maintimer, *cyclingtimer, *autopilottimer, *calculatetimer,
        *doittimer;
    tl_group *autopilotgroup;

    /*color cycling values */
    int direction;
    int cyclingdirection;
    int stopped;
    int cyclingspeed;

    /*autopilot internal values */
    int x1, y1, c1;
    number_t minsize;
    number_t maxsize;
    int autopilotversion;
    int autime;
    int minlong;
    int interlevel;

    /*saved palettes */
    struct palette *palette2;

    int paletteshift;
    int manualpaletteshift;

    /* The layers. The one edited is fcontext and the palette in use, and has
     * neither among them (see layers.h); recipes holds what the others'
     * palettes are made from. The version moves with whatever a layer is
     * besides what is drawn in it. */
    struct fractal_layers *layers;
    struct paletterecipe recipes[LAYERS_MAX];
    int layersversion;
    /* While a layer that is not the edited one is being saved, the recipe of
     * its palette. */
    const struct paletterecipe *savedrecipe;
    /* How the next position saves the pictures of its traps, and where; and
     * whether the user wants them in the positions rather than beside. */
    int saveimages;
    char *saveimagedir;

    struct uih_message messg;

    /*Used by uih_update to figure out when save undo */
    int lastbuttons;

    int encoding;

    /* performers really don't want text echoed to the screen */
    int inhibittextoutput;

    /* user data */
    void *data;
};

typedef void (*uih_getposfunc)(struct uih_context *c, int *x, int *y,
                               int *width, int *height, void *data);
typedef void (*uih_drawfunc)(struct uih_context *c, void *data);
struct uih_window {
    int x, y, width, height;
    uih_getposfunc getpos;
    uih_drawfunc draw;
    struct uih_window *next;
    struct uih_window *previous;
    int savedline, savedpos;
    char *saveddata;
    /* Bytes saveddata was allocated for, and whether it holds the area under
     * the window as of the current frame. The area is saved and restored once
     * per frame, so the buffer is kept between frames and only grown rather
     * than allocated and released each time; the flag is what tells a restore
     * that there is something current to put back, a job that cannot be given
     * to savedline because windows drawn without a getpos keep a colour in
     * that field. */
    int savedsize, savedvalid;
#ifdef XAOS_TRACE_DIAG
    /* Diagnostic build only: what the covered area hashed to when it was
     * saved, so that the restore can be checked against it. */
    unsigned long long diaghash;
#endif
    void *data;
    int flags;
};
typedef struct uih_context uih_context;

#define UIH_SAVEALL 2
#define UIH_SAVEANIMATION 1
#define UIH_SAVEPOS 0

#define UIH_PALETTEDRAW -2
#define UIH_FILTERANIMATION -1
#define UIH_INTERRUPTIBLE 0
#define UIH_ANIMATION 1
#define UIH_NEW_IMAGE 2
#define UIH_UNINTERRUPTIBLE 3
#define FRAMETIME (1000000 / FRAMERATE)

#define UIH_TEXTTOP 0
#define UIH_TEXTMIDDLE 1
#define UIH_TEXTBOTTOM 2

#define UIH_TEXTLEFT 0
#define UIH_TEXTCENTER 1
#define UIH_TEXTRIGHT 2

// use the same order here as for language1 and language2
#define UIH_LANG_SYS_DEFAULT 0
#define UIH_LANG_CS 1
#define UIH_LANG_EN 2
#define UIH_LANG_FR 3
#define UIH_LANG_DE 4
#define UIH_LANG_HE 5
#define UIH_LANG_HI 6
#define UIH_LANG_HU 7
#define UIH_LANG_IS 8
#define UIH_LANG_IT 9
#define UIH_LANG_PT 10
#define UIH_LANG_RO 11
#define UIH_LANG_RU 12
#define UIH_LANG_RS 13
#define UIH_LANG_ES 14
#define UIH_LANG_SV 15
#define UIH_LANG_TR 16
#define UIH_LANG_VI 17

#define RANDOM_PALETTE_SIZE 1
#define FULLSCREEN 2
#define UPDATE_AFTER_PALETTE 4
#define UPDATE_AFTER_RESIZE 8
#define PALETTE_ROTATION 16
#define ASYNC_PALETTE 32
#define ROTATE_INSIDE_CALCULATION 64
#define PALETTE_REDISPLAYS 128
#define SCREENSIZE 256
#define PIXELSIZE 512
#define RESOLUTION 1024

#define BUTTON1 256
#define BUTTON2 512
#define BUTTON3 1024

#define ROTATE_NONE 0
#define ROTATE_MOUSE 1
#define ROTATE_CONTINUOUS 2

#define uih_needrecalculate(context) ((context)->recalculatemode)
#define uih_needdisplay(context) ((context)->display)
#define GETMAX(a, b) ((a) > (b) ? (a) : (b))
#define uih_newimage(c)                                                        \
    ((c)->display = 1,                                                         \
     ((c)->recalculatemode = GETMAX((c)->recalculatemode, UIH_NEW_IMAGE)))
#define uih_animate_image(c)                                                   \
    ((c)->display = 1,                                                         \
     (c)->recalculatemode = GETMAX((c)->recalculatemode, UIH_ANIMATION))

#define uih_updatemenus(uih, c)                                                \
    if (uih->updatemenus != NULL)                                              \
        uih->updatemenus(uih, c);

extern const struct filteraction *const uih_filters[MAXFILTERS];
extern const int uih_nfilters;

extern const char *const xtextposnames[];
extern const char *const ytextposnames[];

extern int defthreads;

struct uih_context *
uih_mkcontext(int flags, struct image *image,
              int (*passfunc)(struct uih_context *, int, const char *, float),
              void (*longwait)(struct uih_context *),
              void (*updatemenus)(struct uih_context *c, const char *));
int uih_updateimage(uih_context *c, struct image *img);
void uih_freecontext(uih_context *c);

void uih_callcomplette(uih_context *c);
/*palette functions */
void uih_mkdefaultpalette(uih_context *c);
void uih_mkpalette(uih_context *c);
void uih_savepalette(uih_context *c);
void uih_restorepalette(uih_context *c);

/*autopilot handling */
void uih_autopilot_on(uih_context *c);
void uih_autopilot_off(uih_context *c);

/*misc functions */
int uih_update(uih_context *c, int mousex, int mousey, int mousebuttons);
const char *uih_save(struct uih_context *c, xio_constpath filename, xio_file xpf_data);
void uih_tbreak(uih_context *c);
double uih_displayed(uih_context *c);
void uih_do_fractal(uih_context *c);
void uih_prepare_image(uih_context *c);
void uih_interrupt(uih_context *c);
void uih_setspeedup(uih_context *c, number_t speed);
void uih_setmaxstep(uih_context *c, number_t speed);
void uih_setcomplettehandler(uih_context *c, void(h)(void *), void *d);
void uih_recalculate(struct uih_context *c);
void uih_initstate(struct uih_context *uih);
void uih_screentofractalcoord(uih_context *c, int mousex, int mousey,
                              number_t *re, number_t *im);

/*cycling functions */
void uih_cycling_off(struct uih_context *c);
void uih_cycling_stop(struct uih_context *c);
void uih_cycling_continue(struct uih_context *c);
void uih_setcycling(struct uih_context *c, int speed);
int uih_cycling_on(struct uih_context *c);

/*fractal context manipulation routines */
void uih_setformula(uih_context *c, int formula);
void uih_changeformula(uih_context *c, int formula);
void uih_setperbutation(uih_context *c, number_t re, number_t im);
void uih_setmaxiter(uih_context *c, int maxiter);
void uih_setbailout(uih_context *c, number_t bailout);
void uih_setincoloringmode(uih_context *c, int mode);
#ifdef XAOS_TRACE_DIAG
void uih_diag_note_bailout(int mode);
#endif
void uih_setbailoutmode(uih_context *c, int mode);
int uih_selectedbailoutmode(uih_context *c, int mode);
void uih_setoutcoloringmode(uih_context *c, int mode);
void uih_setintcolor(uih_context *c, int mode);
void uih_setouttcolor(uih_context *c, int mode);
void uih_setincolorspeed(uih_context *c, number_t speed);
void uih_setincolorfun(uih_context *c, int func);
void uih_setincolorshift(uih_context *c, int shift);
void uih_setincolorfrequency(uih_context *c, number_t frequency);
void uih_setedge(uih_context *c, int inset, number_t thickness);
void uih_setedgeleast(uih_context *c, int inset, number_t least);
void uih_setincolorperiodicfun(uih_context *c, int func);
void uih_setdecomposition(uih_context *c, int inset, int sectors,
                          number_t rotation, int of, int radial,
                          number_t repeats, int way, number_t speed);
void uih_setoutcolorspeed(uih_context *c, number_t speed);
void uih_setoutcolorfun(uih_context *c, int func);
void uih_setoutcolorshift(uih_context *c, int shift);
/* inset is 1 for the inside, 0 for the outside */
void uih_setcolorfunafter(uih_context *c, int inset, number_t iter,
                          number_t exponent, int mode);
void uih_setcolorfunchange(uih_context *c, int inset, number_t initial,
                           number_t iter, number_t exponent, int mode,
                           number_t radius, number_t iter2,
                           number_t exponent2, int mode2, number_t radius2);
void uih_setcolorfunspeeds(uih_context *c, int inset, number_t initial,
                           number_t speed, number_t speed2);
/* Both groups in the four modes positions before the radius name -- off,
 * jump, continuous, smooth -- read into the three there are */
void uih_setcolorfunlegacy(uih_context *c, int inset, number_t initial,
                           number_t iter, number_t exponent, int mode,
                           number_t iter2, number_t exponent2, int mode2);
void uih_setfbmparams(uih_context *c, int inset, number_t intensity,
                      number_t frequency, int octaves, number_t roughness,
                      int seed);
void uih_setfbmscaling(uih_context *c, int scaling, number_t factor);
void uih_settessellation(uih_context *c, int tiling);
void uih_settessellationstyle(uih_context *c, int colour, int fill);
void uih_settessellationintensity(uih_context *c, number_t intensity);
void uih_setouttessellation(uih_context *c, int tiling, int colour, int fill,
                            number_t intensity, number_t frequency,
                            int scaling, number_t factor);
void uih_setorbittrap(uih_context *c, int shape, number_t x, number_t y,
                      number_t size, number_t rotation, int which,
                      number_t width, int skip, int color);
void uih_settrapimage(uih_context *c, int number);
void uih_settrapresolution(uih_context *c, int longest);
/* stops, as numbers from nought to a hundred with anything between them; an
 * empty text turns the transparency palette off */
void uih_setalphapalette(uih_context *c, const char *stops, number_t length,
                         number_t shift, int inside);
/* and the stops back as that text, in a buffer of the function's own */
const char *uih_alphastops(const struct fractal_context *f);
void uih_setpndefault(uih_context *c, int periodicity);
void uih_setnewtonmodesffe(uih_context *c, int periodicity);
void uih_setnewtonconvergence(uih_context *c, number_t periodicity);
void uih_setplane(uih_context *c, int mode);
void uih_setmandelbrot(uih_context *c, int mode, int mousex, int mousey);
void uih_setfastmode(uih_context *c, int mode);
void uih_setguessing(uih_context *c, int range);
void uih_setperiodicity(uih_context *c, int periodicity);
void uih_display(uih_context *c);
void uih_disablejulia(uih_context *c);
void uih_enablejulia(uih_context *c);
/* The point of the plane under a pixel of the image. */
void uih_pointat(uih_context *c, int x, int y, number_t *re, number_t *im);
void uih_setjuliaseed(uih_context *c, number_t zre, number_t zim);

/* The layers, counted from one as the commands count them, the lowest first.
 * Whatever changes them redraws the picture. */
void uih_layers_init(uih_context *c);
void uih_layers_free(uih_context *c);
/* Back to one layer, the one edited, as it is. */
void uih_layerreset(uih_context *c);
/* A new layer over the edited one, which it starts as a copy of and takes the
 * place of; own gives it a calculation of its own. */
void uih_layeradd(uih_context *c, const char *name, int own);
void uih_layerselect(uih_context *c, int n);
void uih_layerdelete(uih_context *c, int n);
void uih_layermove(uih_context *c, int n, int to);
void uih_layerset(uih_context *c, int n, const char *name, int visible,
                  int opacity, int blend);
void uih_layerown(uih_context *c, int n, int own);
void uih_layerbackground(uih_context *c, int r, int g, int b);
void uih_layertransparent(uih_context *c, int transparent);
/* What a layer blended by shifting the palette moves, the layer below it for
 * a target of nought, and how far; see fractal_layer. */
void uih_layershift(uih_context *c, int n, int target, number_t multiplier);
/* The colours kept as light; see layer_light. */
void uih_layerlight(uih_context *c, int on, number_t exposure,
                    number_t contrast, number_t saturation, int remember);
/* Whether either is not where it starts, and so is saved. */
int uih_layershift_used(const struct fractal_layer *layer);
int uih_layerlight_used(const struct layer_light *light);
/* Hands every layer's user formula to the threads again, for when somebody
 * else has used them. */
void uih_layers_resync(uih_context *c);
/* Whether the layers are more than the one, opaque, there always was. */
int uih_layers_used(const uih_context *c);
/* Whether a change of formula leaves the view where it is: it does while a
 * layer looks through the same view at a calculation of its own. */
int uih_layers_holdview(const uih_context *c);
/* A layer as a context by itself, with the calculation it shares and the view
 * of the picture: the user formula's parsers are somebody's, and it is only
 * to be read. */
void uih_layer_context(const uih_context *c, int i,
                       struct fractal_context *context);
/* The recipe of the palette in use. */
void uih_getrecipe(uih_context *c, struct paletterecipe *recipe);

/* The pictures of the traps, in a position: by the hash they are registered
 * under, which only this run of the program knows, for the undo history; as
 * files beside it; or whole in it. */
#define UIH_IMAGES_KEPT 0
#define UIH_IMAGES_BESIDE 1
#define UIH_IMAGES_EMBEDDED 2
/* The directory of the files, inside the one of the position. */
#define UIH_IMAGES_DIRECTORY "xaos-images"
extern int uih_embedimages;
extern const char *const layer_kinds[];
/* Has the next position saved keep its pictures so; filename is where it is
 * going, and may be NULL when they do not go beside it. */
void uih_nextimages(uih_context *c, int images, xio_constpath filename);
/* Writes a picture beside a position and gives its path relative to it, in a
 * buffer of the function's own, or NULL when it cannot. */
const char *uih_writetrapimage(const char *directory,
                               const struct trapimage *image);
int uih_loadtrapimage(uih_context *c, xio_constpath filename);
void uih_playtrapimage(uih_context *c, const char *path);
void uih_playtrapimagedata(uih_context *c, const char *name, const char *data);
void uih_playtrapimagekept(uih_context *c, const char *hash);

/*filter manipulation */
int uih_enablefilter(uih_context *c, int n);
void uih_disablefilter(uih_context *c, int n);

/*Animation save routines */
int uih_save_enable(struct uih_context *uih, xio_file f, int mode);
void uih_save_disable(struct uih_context *uih);
void uih_saveframe(struct uih_context *uih);
void uih_save_position(struct uih_context *uih, xio_file f, int mode);

void uih_load(struct uih_context *uih, xio_file f, xio_constpath name);
void uih_loadstr(struct uih_context *uih, const char *data);
void uih_playstr(struct uih_context *uih, const char *data);
void uih_playupdate(struct uih_context *uih);
void uih_replaydisable(struct uih_context *uih);
void uih_skipframe(struct uih_context *uih);
int uih_replayenable(struct uih_context *uih, xio_file f,
                     xio_constpath filename, int animroot);
void uih_command(struct uih_context *uih, const char *command);
void uih_playtutorial(struct uih_context *c, const char *name);

/* Easy to use functions for handling save/load*/
void uih_loadfile(struct uih_context *uih, xio_constpath d);
void uih_playfile(struct uih_context *c, xio_constpath d);
void uih_loadexample(struct uih_context *c);
void uih_loadpngfile(struct uih_context *c, xio_constpath d);
void uih_savepngfile(struct uih_context *c, xio_constpath d);
void uih_saveposfile(struct uih_context *c, xio_constpath d);
void uih_copyposurl(struct uih_context *c);
char *uih_savepostostr(struct uih_context *c);
void uih_savecfg(struct uih_context *c);
void uih_saveanimfile(struct uih_context *c, xio_constpath d);
void uih_update_lines(uih_context *c);

/*timer functions */
void uih_stoptimers(uih_context *c);
void uih_resumetimers(uih_context *c);
void uih_slowdowntimers(uih_context *c, int time);

/*text output functions */
void uih_clearscreen(uih_context *c);
void uih_settextpos(uih_context *c, int x, int y);
void uih_text(uih_context *c, const char *text);
void uih_letterspersec(uih_context *c, int n);

/*image rotation functions */
int uih_fastrotate(uih_context *c, int mode);
int uih_fastrotateenable(uih_context *c);
void uih_fastrotatedisable(uih_context *c);
void uih_angle(uih_context *c, number_t angle);
void uih_rotatemode(uih_context *c, int mode);
void uih_rotate(uih_context *c, int mode);
void uih_rotationspeed(uih_context *c, number_t speed);

/*Catalog functions */
int uih_loadcatalog(uih_context *c, const char *name);
void uih_freecatalog(uih_context *c);

void uih_registermenus(void);
void uih_registermenus_i18n(void);
void uih_registermenudialogs_i18n(void);
void uih_unregistermenus(void);

/*Windows :)*/
struct uih_window *uih_registerw(struct uih_context *uih, uih_getposfunc getpos,
                                 uih_drawfunc draw, void *data, int flags);
void uih_removew(struct uih_context *uih, struct uih_window *w);
void uih_clearwindows(struct uih_context *uih);
void uih_drawwindows(struct uih_context *uih);
void uih_setline(struct uih_context *uih, struct uih_window *w, int color,
                 int x1, int y1, int x2, int y2);
struct uih_window *uih_registerline(struct uih_context *uih, int color, int x1,
                                    int y1, int x2, int y2);

/*Messages*/
void uih_scrollup(uih_context *c);
void uih_clearmessages(uih_context *c);
int uih_message(uih_context *c, const char *message);
int uih_error(uih_context *c, const char *error);
void uih_rmmessage(uih_context *c, int pid);
void uih_printmessages(uih_context *c);

/*Constant framerate functions*/
void uih_emulatetimers(uih_context *c);
void uih_constantframetime(uih_context *c, int time);
void uih_noconstantframetime(uih_context *c);

/*undo and redo*/
void uih_saveundo(uih_context *c);
void uih_resetundo(uih_context *c);
void uih_scaleview(uih_context *c, number_t factor);
void uih_zoomrectangle(uih_context *c, int x1, int y1, int x2, int y2);
void uih_zoomin2(uih_context *c);
void uih_zoomin10(uih_context *c);
void uih_zoomout2(uih_context *c);
void uih_zoomout10(uih_context *c);
void uih_selectionzoom(uih_context *c);
int uih_selectionzoom_active(uih_context *c);
int uih_selectionzoomenabled(uih_context *c);
extern int uih_selectionzoom_mode;

/* The palette probe: a click says where in the palette that point was drawn
 * from, as a number rather than as a colour. See ui_helper.cpp. */
void uih_palettepick(uih_context *c);
int uih_palettepick_active(uih_context *c);
int uih_palettepickenabled(uih_context *c);
void uih_palettepick_at(uih_context *c, int x, int y);
extern int uih_palettepick_mode;
void uih_undo(uih_context *c);
void uih_redo(uih_context *c);

void uih_setfont(uih_context *c);

/*animation rendering*/
int uih_renderanimation(struct uih_context *gc, const char *basename,
                        const char *extension,
                        const xio_constpath animation, int width, int height,
                        float pixelwidth, float pixelheight, int frametime,
                        int type, int antialiasing, int adaptive,
                        int slowmode, int letterspersec, const char *catalog);

void uih_initmessages(uih_context *c);
void uih_destroymessages(uih_context *c);
void uih_inittext(uih_context *c);
void uih_destroytext(uih_context *c);

void uih_inhibittextsw(uih_context *c);
int uih_inhibittextselected(uih_context *c);

void uih_updatestatus(uih_context *uih);
void uih_status(uih_context *uih);
int uih_statusenabled(uih_context *uih);
/* The row the messages start at, under the status and the ministatus. */
int uih_messagestart(uih_context *uih);
int uih_ministatusenabled(uih_context *uih);
void uih_ministatus(uih_context *uih);
int uih_cartesiangridenabled(uih_context *uih);
void uih_linearaa(uih_context *uih);
int uih_linearaaenabled(uih_context *uih);
void uih_cartesiangrid(uih_context *uih);
void uih_sffeset(uih_context *c, sffe *parser, const char *formula);

#endif
