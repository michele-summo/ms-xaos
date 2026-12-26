
/* Hello reader!

 * Are you sure you want read this? Its very cryptic and strange code. YOU
 * HAVE BEEN WARNED! Its purpose is to generate as fast as possible
 * calculation loops for various formulas/algorithms. It uses lots of
 * coprocesor magic. It is included from formulas.c
 */

#ifndef VARIABLES /*supply defaultd values */
#define VARIABLES
#endif
#ifndef PRETEST
#define PRETEST 0
#endif
#ifndef INIT
#define INIT
#endif
#ifndef POSTCALC
#define POSTCALC
#endif
#ifndef PRESMOOTH
/* The quantity smooth colouring interpolates on, after the step that escaped.
 * It is the one the bailout shape tests, not the modulus: those agree for the
 * circle and part company for every other shape, and interpolating on the
 * wrong one leaves seams along the sides. A formula whose bailout test is its
 * own gives its own here instead. */
#define PRESMOOTH zre = bailout_measure(zre, zim, rp, ip)
/* With the circle that quantity is the squared modulus, which the orbit all
 * but squares from one pass to the next once it is out: the count can be
 * carried on past the bailout, which smooth colouring does; see SMOOTHOUTPUT.
 * A formula with a quantity of its own says so itself where it can, and one
 * whose orbit does not grow as a power says SMOOTHNEAR. */
#if !defined(SMOOTHFAR) && !defined(SMOOTHNEAR)
#define SMOOTHFAR (cfractalc.bailoutmode == BAILOUT_CIRCLE)
#define SMOOTHFARMEASURE (rp + ip)
#endif
#endif
#ifndef SMOOTHTHRESHOLD
/* What that quantity is compared against; see PRESMOOTH. */
#define SMOOTHTHRESHOLD bailout_threshold()
#endif
/* The orbit carried on past the bailout until the quantity passes
 * SMOOTH_FAR, and the count worked out there; see SMOOTHOUTPUT. iter goes
 * down with the passes, as some formulas read it, and is put back after:
 * these are not passes the escape is counted in. */
#ifndef SMOOTHBEYOND
#ifdef SMOOTHFAR
#define SMOOTHBEYOND(beyond, smoothed)                                         \
    if (SMOOTHFAR) {                                                           \
        const number_t far_t = SMOOTHTHRESHOLD;                                \
        const number_t far_b = far_t > SMOOTH_FAR ? far_t : SMOOTH_FAR;        \
        const number_t far_s0 = szmag, far_m0 = SMOOTHFARMEASURE;              \
        number_t far_s = far_s0, far_m = far_m0;                               \
        unsigned int far_k = 0;                                                \
        while (far_m < far_b && far_k < 64) {                                  \
            iter--;                                                            \
            FORMULA;                                                           \
            far_k++;                                                           \
            far_s = far_m;                                                     \
            far_m = SMOOTHFARMEASURE;                                          \
            /* well out and not squaring: no power to count by */              \
            if (far_s > SMOOTH_POWER && far_m * far_m < far_s * far_s * far_s) \
                break;                                                         \
        }                                                                      \
        iter += far_k;                                                         \
        beyond = far_m >= far_b &&                                             \
                 smooth_count_far(cfractalc.maxiter - iter + far_k, far_s,     \
                                  far_m, far_t, smoothed, cfractalc);          \
        if (!beyond && far_k) {                                                \
            smoothed = smooth_count_near(cfractalc.maxiter - iter, far_s0,     \
                                         far_m0, far_t);                       \
            beyond = 1;                                                        \
        }                                                                      \
    }
#else
#define SMOOTHBEYOND(beyond, smoothed)
#endif
#endif
#ifndef UFORMULA
#define UFORMULA FORMULA
#endif
#ifndef UEND
#define UEND
#endif
#ifndef SAVE
#define SAVE
#endif
#ifndef SAVEVARIABLES
#define SAVEVARIABLES
#endif
#ifndef RESTORE
#define RESTORE
#endif
#ifndef RANGE
#define RANGE 2
#endif

/* Prepare main loop */
#ifndef NSFORMULALOOP
#define NSFORMULALOOP(iter)                                                    \
    do { /*try first 8 iterations */                                           \
        FORMULA;                                                               \
        iter--;                                                                \
    } while (BTEST && iter)
#endif
#ifndef SFORMULALOOP
#define SFORMULALOOP(iter)                                                     \
    do { /*try first 8 iterations */                                           \
        SAVEZMAG;                                                              \
        FORMULA;                                                               \
        iter--;                                                                \
    } while (BTEST && iter)
#endif
#ifndef FORMULALOOP
#ifdef SMOOTHMODE
#define FORMULALOOP SFORMULALOOP
#else
#define FORMULALOOP NSFORMULALOOP
#endif
#endif

#ifdef SMOOTHMODE
#ifdef CUSTOMSAVEZMAG
#define SAVEZMAG CUSTOMSAVEZMAG;
#else
/* the same quantity, one pass earlier */
#define SAVEZMAG szmag = bailout_measure(zre, zim, rp, ip);
#endif
#else
#define SAVEZMAG
#endif

#ifdef UNCOMPRESS
/*uncompressed version of loop */
#ifdef SMOOTHMODE
static unsigned int SCALC(number_t zre, number_t zim, number_t pre,
                          number_t pim);

static unsigned int SCALC(number_t zre, number_t zim, number_t pre,
                          number_t pim)
#else
static unsigned int CALC(number_t zre, number_t zim, number_t pre,
                         number_t pim);

static unsigned CALC(number_t zre, number_t zim, number_t pre, number_t pim)
#endif
{
    unsigned int iter = cfractalc.maxiter;
    number_t szre = 0, szim = 0;
#ifdef RPIP
    number_t rp = 0, ip;
#endif
#ifdef SMOOTHMODE
    number_t szmag = 0;
#endif
    SAVEVARIABLES VARIABLES;
    INIT;
    if (PRETEST)
        iter = 0;
    else {
#ifdef RPIP
        rp = zre * zre;
        ip = zim * zim;
#endif
        if (iter < 16) {

            /*try first 8 iterations */
            if (BTEST && iter) {
                FORMULALOOP(iter);
            }
            /*
               while (BTEST && iter)
               {
               SAVEZMAG;
               FORMULA;
               iter--;
               } */
        } else {
            iter = 8 + (cfractalc.maxiter & 7);

            /*try first 8 iterations */
            if (BTEST && iter) {
                FORMULALOOP(iter);
            }
            /*
               while (BTEST && iter)
               {
               SAVEZMAG;
               FORMULA;
               iter--;
               } */
            if (BTEST) {
                iter = (cfractalc.maxiter - 8) & (~7);
                iter >>= 3;
                /*do next 8 iteration w/o out of bounds checking */
                do {
                    /*hmm..we are probably in some deep area. */
                    szre = zre; /*save current position */
                    szim = zim;
                    SAVE;
                    UFORMULA;
                    UFORMULA;
                    UFORMULA;
                    UFORMULA;
                    UFORMULA;
                    UFORMULA;
                    UFORMULA;
                    UFORMULA;
                    UEND;
                    iter--;
                } while (BTEST && iter);
                if (!(BTEST)) { /*we got out of bounds */
                    iter <<= 3;
                    iter += 8; /*restore saved position */
                    RESTORE;
                    zre = szre;
                    zim = szim;
#ifdef RPIP
                    rp = zre * zre;
                    ip = zim * zim;
#endif
                    FORMULALOOP(iter);
                    /*
                       do
                       {
                       SAVEZMAG
                       FORMULA;
                       iter--;
                       }
                       while (BTEST && iter); */
                }
            } else
                iter += cfractalc.maxiter - 8 - (cfractalc.maxiter & 7);
        }
    }
#ifdef SMOOTHMODE
    if (iter)
        SMOOTHOUTPUT();
    POSTCALC;
    iter = cfractalc.maxiter - iter;
    INOUTPUT();
#else
    POSTCALC;
    iter = cfractalc.maxiter - iter;
    OUTPUT();
#endif
}
#else
#ifdef SMOOTHMODE
static unsigned int SCALC(number_t zre, number_t zim, number_t pre,
                          number_t pim);

static unsigned int SCALC(number_t zre, number_t zim, number_t pre,
                          number_t pim)
#else
static unsigned int CALC(number_t zre, number_t zim, number_t pre,
                         number_t pim);

static unsigned int CALC(number_t zre, number_t zim, number_t pre, number_t pim)
#endif
{
    unsigned int iter = cfractalc.maxiter /*& (~(int) 3) */;
#ifdef RPIP
    number_t rp, ip;
#endif
#ifdef SMOOTHMODE
    number_t szmag = 0;
#endif
    VARIABLES;
    INIT;
    if (PRETEST)
        iter = 0;
    else {
#ifdef RPIP
        rp = zre * zre;
        ip = zim * zim;
#endif
        if (BTEST && iter) {
            FORMULALOOP(iter);
        }
        /*
           while (BTEST && iter)
           {
           SAVEZMAG
           FORMULA;
           iter--;

           } */
    }
#ifdef SMOOTHMODE
    if (iter)
        SMOOTHOUTPUT();
    POSTCALC;
    iter = cfractalc.maxiter - iter;
    INOUTPUT();
#else
    POSTCALC;
    iter = cfractalc.maxiter - iter;
    OUTPUT();
#endif
}
#endif

/*F. : Periodicity checking routines.          (16-02-97)
   All comments preceded by F. are mine (Fabrice Premel premelfa@etu.utc.fr).
   Tried to make code as efficient as possible.
   Next to do is convert lim in a variable that would be updated sometimes
   I'll try to make here a short explanation on periodicity checking :
   first, we'll define 2 variables : whentosave and whenincsave, which are,
   respectively, a measure of when we have to update saved values to be checked,
   and when to increase interval between 2 updates, as if they're too close,
   we'll miss large periods. We save Z at the beginning, and then we compare
   each new iteration with this Z, and if naerly equal, we declare the suite to
   be periodic. When ( iter mod whentosave ) == 0, we store a new value, and we
   repeat.

   UNCOMPRESSed form is just an extension, with careful that if we only check
   whentosave all 8 iterations, number of iterations must be well set at the
   beginning.This is done by adding a (iter&7) in the while statement preceding
   then uncompressed calculation. */

/*F. : This is from then lim factor that depends all periodicity check spped :
   the bigger it is, the faster we can detect periodicity, but the bigger it is,
   the more we can introduce errors. I suggest a value of
   (maxx-minx)/(double)getmaxx for a classic Mandelbrot Set, and maybe a lesser
   value for an extra power Mandelbrot. But this should be calculated outer
   from here (ie each frame, for example), to avoid new calculus */
#ifdef PERI
#define PCHECK                                                                 \
    (abs_less_than(r1 - zre, cfractalc.periodicity_limit) &&                   \
     abs_less_than(s1 - zim, cfractalc.periodicity_limit))

#ifndef UNCOMPRESS

#ifdef SMOOTHMODE
static unsigned int SPERI(number_t zre, number_t zim, number_t pre,
                          number_t pim);

static unsigned int SPERI(number_t zre, number_t zim, number_t pre,
                          number_t pim)
#else
static unsigned int PERI(number_t zre, number_t zim, number_t pre,
                         number_t pim);

static unsigned int PERI(number_t zre, number_t zim, number_t pre, number_t pim)
#endif
{
    unsigned int iter = cfractalc.maxiter /*& (~(int) 3) */, iter1 = 8;
    number_t r1, s1;
    int whensavenew, whenincsave;
#ifdef RPIP
    number_t rp, ip;
#endif
#ifdef SMOOTHMODE
    number_t szmag = 0;
#endif
    VARIABLES;
    INIT;
    if (PRETEST)
        iter = 0;
    else {
#ifdef RPIP
        rp = zre * zre;
        ip = zim * zim;
#endif
        if (iter < iter1)
            iter1 = iter, iter = 8;

        /*H. : do first few iterations w/o checking */
        if (BTEST && iter1) {
            FORMULALOOP(iter1);
        }
        /*
           while (BTEST && iter1)
           {
           SAVEZMAG;
           FORMULA;
           iter1--;
           } */
        if (iter1) {
            if (iter >= 8)
                iter -= 8 - iter1;
            goto end;
        }
        if (iter <= 8) {
            iter = iter1;
        } else {
            iter -= 8;
            r1 = zre;
            s1 = zim;
            whensavenew = 3; /*You should adapt these values */
            /*F. : We should always define whensavenew as 2^N-1, so we could use
             * a AND instead of % */

            whenincsave = 10;
            /*F. : problem is that after deep zooming, peiodicity is never
               detected early, cause is is quite slow before going in a periodic
               loop. So, we should start checking periodicity only after some
               times */
            while (BTEST && iter) {
                SAVEZMAG;
                FORMULA;
                if ((iter & whensavenew) == 0) { /*F. : changed % to & */
                    r1 = zre;
                    s1 = zim;
                    whenincsave--;
                    if (!whenincsave) {
                        whensavenew =
                            ((whensavenew + 1) << 1) -
                            1; /*F. : Changed to define a new AND mask */
                        whenincsave = 10;
                    }
                } else {
                    if (PCHECK) {
                        PERIINOUTPUT();
                    }
                }
                iter--;
            }
        }
    }
end:
#ifdef SMOOTHMODE
    if (iter)
        SMOOTHOUTPUT();
    POSTCALC;
    iter = cfractalc.maxiter - iter;
    INOUTPUT();
#else
    POSTCALC;
    iter = cfractalc.maxiter - iter;
    OUTPUT();
#endif
}

#else

/*F. : UNCOMPRESSed version. Note that whensavenew+1 should be a multiple of 8,
   else periodicity won't be able to detect anything. */
/*F. : this macros definitions are really strange, but after a while, it's good
 */

#ifdef SMOOTHMODE
static unsigned int SPERI(number_t zre, number_t zim, number_t pre,
                          number_t pim);

static unsigned int SPERI(number_t zre, number_t zim, number_t pre,
                          number_t pim)
#else
static unsigned int PERI(number_t zre, number_t zim, number_t pre,
                         number_t pim);

static unsigned int PERI(number_t zre, number_t zim, number_t pre, number_t pim)
#endif
{
    unsigned int iter = cfractalc.maxiter /*& (~(int) 3) */;
    number_t r1 = zre, s1 = zim;
    number_t szre = 0,
             szim =
                 0; /*F. : Didn't declared register, cause they are few used */
    unsigned int whensavenew, whenincsave;
#ifdef RPIP
    number_t rp = 0, ip;
#endif
#ifdef SMOOTHMODE
    number_t szmag = 0;
#endif
    SAVEVARIABLES VARIABLES;
    INIT;
    if (PRETEST)
        iter = 0;
    else {
        if (cfractalc.maxiter <= 16) {
#ifdef RPIP
            rp = zre * zre;
            ip = zim * zim;
#endif
            /*F. : Added iter&7 to be sure we'll be on a 8 multiple */
            if (BTEST && iter) {
                FORMULALOOP(iter);
            }
            /*
               while (BTEST && iter)
               {
               SAVEZMAG
               FORMULA;
               iter--;
               } */
        } else {
            whensavenew = 7; /*You should adapt these values */
            /*F. : We should always define whensavenew as 2^N-1, so we could use
             * a AND instead of % */

            whenincsave = 10;
#ifdef RPIP
            rp = zre * zre;
            ip = zim * zim;
#endif
            /*F. : problem is that after deep zooming, peiodicity is never
               detected early, cause is is quite slow before going in a periodic
               loop. So, we should start checking periodicity only after some
               times */
            iter = 8 + (cfractalc.maxiter & 7);
            while (BTEST && iter) { /*F. : Added iter&7 to be sure we'll be on a
                                       8 multiple */
                SAVEZMAG FORMULA;
                iter--;
            }
            if (BTEST) { /*F. : BTEST is calculed two times here, isn't it ? */
                /*H. : No gcc is clever and adds test to the end :) */
                iter = (cfractalc.maxiter - 8) & (~7);
                do {
                    szre = zre, szim = zim;
                    SAVE;
                    SAVEZMAG
                    FORMULA; /*F. : Calculate one time */
                    if (PCHECK)
                        goto periodicity;
                    FORMULA;
                    if (PCHECK)
                        goto periodicity;
                    FORMULA;
                    if (PCHECK)
                        goto periodicity;
                    FORMULA;
                    if (PCHECK)
                        goto periodicity;
                    FORMULA;
                    if (PCHECK)
                        goto periodicity;
                    FORMULA;
                    if (PCHECK)
                        goto periodicity;
                    FORMULA;
                    if (PCHECK)
                        goto periodicity;
                    FORMULA;
                    if (PCHECK)
                        goto periodicity;
                    iter -= 8;
                    /*F. : We only test this now, as it can't be true before */
                    if ((iter & whensavenew) == 0) { /*F. : changed % to & */
                        r1 = zre, s1 = zim;          /*F. : Save new values */
                        whenincsave--;
                        if (!whenincsave) {
                            whensavenew =
                                ((whensavenew + 1) << 1) -
                                1; /*F. : Changed to define a new AND mask */
                            whenincsave = 10; /*F. : Start back */
                        }
                    }
                } while (BTEST && iter);
                if (!BTEST) {  /*we got out of bounds */
                    iter += 8; /*restore saved position */
                    RESTORE;
                    zre = szre;
                    zim = szim;
#ifdef RPIP
                    rp = zre * zre;
                    ip = zim * zim;
#endif
                    FORMULALOOP(iter);
                    /*
                       do
                       {
                       SAVEZMAG
                       FORMULA;
                       iter--;
                       }
                       while (BTEST && iter); */
                }
            } else
                iter += cfractalc.maxiter - 8 - (cfractalc.maxiter & 7);
        }
    }
#ifdef SMOOTHMODE
    if (iter)
        SMOOTHOUTPUT();
    POSTCALC;
    iter = cfractalc.maxiter - iter;
    INOUTPUT();
#else
    POSTCALC;
    iter = cfractalc.maxiter - iter;
    OUTPUT();
#endif
periodicity:
    PERIINOUTPUT();
}

/*else uncompress */
#endif

/*endif PERI */
#undef PCHECK
#endif


#ifndef SMOOTHMODE
/* The same calculation handing back the orbit instead of a colour, for the
 * layers and the orbit traps; see layers.h. It goes by the context it is given
 * and not by the picture's, since a layer may have a calculation of its own:
 * cfractalc in here, and in every macro above, is that one.
 *
 * One loop with the questions asked inside it, not the four unrolled ones
 * above: what is asked for does not change within a pixel, so the answers are
 * predicted, and beside a trap they cost nothing. */
#define ORBIT_NAME2(calc) calc##_orbit
#define ORBIT_NAME(calc) ORBIT_NAME2(calc)
#ifdef SMOOTH
#ifdef CUSTOMSAVEZMAG
#define ORBITSAVE CUSTOMSAVEZMAG
#else
#define ORBITSAVE szmag = bailout_measure(zre, zim, rp, ip)
#endif
#endif
static void ORBIT_NAME(CALC)(number_t zre, number_t zim, number_t pre,
                             number_t pim,
                             const struct fractal_context &cfractalc,
                             struct orbit &orbit)
{
    const unsigned int passes = cfractalc.maxiter;
    unsigned int iter = passes;
    /* where the orbit was span passes ago, to tell a period by */
    number_t r1 = INFINITY, s1 = INFINITY;
    unsigned int span = 8, left = 8;
#ifdef RPIP
    number_t rp = 0, ip = 0;
#endif
#ifdef SMOOTH
    number_t szmag = 0;
    const int smooth = orbit.smooth;
#endif
    const int periodic = orbit.periodic, ntraps = orbit.ntraps;
    orbit.inperiod = orbit.smoothed = 0;
    for (int k = 0; k < ntraps; k++)
        trap_clear(orbit.hits[k]);
    VARIABLES;
    INIT;
    /* Where the orbit starts is a point of it, as long as it is the pixel's:
     * most formulas start there, one pass on from the nought the books start
     * from. One that starts from the same place for every pixel has nothing
     * to say by it. */
    if (ntraps && (zre == orbit.px ||
                   (cfractalc.mandelbrot && zre == orbit.px + cfractalc.bre)) &&
        (zim == orbit.py ||
         (cfractalc.mandelbrot && zim == orbit.py + cfractalc.bim)))
        for (int k = 0; k < ntraps; k++)
            trap_see(orbit.traps[k], orbit.hits[k], 0, zre, zim);
    if (PRETEST)
        iter = 0;
    else {
#ifdef RPIP
        rp = zre * zre;
        ip = zim * zim;
#endif
        if (BTEST && iter) {
            do {
#ifdef SMOOTH
                if (smooth) {
                    ORBITSAVE;
                }
#endif
                FORMULA;
                iter--;
                for (int k = 0; k < ntraps; k++)
                    trap_see(orbit.traps[k], orbit.hits[k], passes - iter,
                             zre, zim);
                if (periodic) {
                    if (abs_less_than(r1 - zre, cfractalc.periodicity_limit) &&
                        abs_less_than(s1 - zim, cfractalc.periodicity_limit)) {
                        orbit.inperiod = 1;
                        iter = 0;
                        break;
                    }
                    if (!--left) {
                        r1 = zre;
                        s1 = zim;
                        left = span *= 2;
                    }
                }
            } while (BTEST && iter);
        }
    }
    const number_t endre = zre, endim = zim;
    const unsigned int end = iter;
    orbit.pre = pre;
    orbit.pim = pim;
    orbit.inside = !end;
    POSTCALC;
    orbit.zre = zre;
    orbit.zim = zim;
    orbit.iter = passes - iter;
    orbit.sre = endre;
    orbit.sim = endim;
#ifdef SMOOTH
    /* the smooth count, as SMOOTHOUTPUT works it out */
    if (smooth && end) {
        number_t smoothed = 0;
        int beyond = 0;
        zre = endre;
        zim = endim;
        iter = end;
        smooth_tau = -1;
        SMOOTHBEYOND(beyond, smoothed);
        orbit.sre = zre;
        if (!beyond) {
            PRESMOOTH;
            smoothed = smooth_count_near(passes - iter, szmag, zre,
                                         SMOOTHTHRESHOLD);
            smooth_tau_near(szmag, zre, SMOOTHTHRESHOLD);
        }
        orbit.sim = zim;
        orbit.count = smoothed;
        orbit.tau = smooth_tau;
        orbit.degree = smooth_degree;
        orbit.smoothed = 1;
    }
#endif
    orbit.passes = passes - end;
}
#undef ORBIT_NAME
#undef ORBIT_NAME2
#undef ORBITSAVE
#endif

#undef FORMULALOOP
#undef PCHECK
#undef SAVEZMAG
#ifndef SMOOTHMODE
#ifdef SMOOTH
#define SMOOTHMODE
#include "docalc.h"
#endif
#endif

/*cleanup for next formula */
#undef NSFORMULALOOP
#undef SFORMULALOOP
#undef PRESMOOTH
/* Left defined, this followed the formula that set it into the next one that
 * asked for smooth colouring, where the variables it names are out of scope --
 * which is why the user formula could not have a smooth variant at all. */
#undef CUSTOMSAVEZMAG
#undef SMOOTHTHRESHOLD
#undef SMOOTHFAR
#undef SMOOTHFARMEASURE
#undef SMOOTHNEAR
#undef SMOOTHBEYOND
#undef SMOOTH
#undef SMOOTHMODE
#undef RANGE
#undef PERI
#undef SPERI
#undef INIT
#undef VARIABLES
#undef PRETEST
#undef BTEST
#undef FORMULA
#undef CALC
#undef SCALC
#undef RPIP
#undef POSTCALC
#undef UNCOMPRESS
#undef SAVE
#undef SAVEVARIABLES
#undef RESTORE
#undef UFORMULA
#undef UEND
