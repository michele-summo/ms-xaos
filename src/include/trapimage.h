#ifndef TRAPIMAGE_H
#define TRAPIMAGE_H

/* The pictures an orbit can be trapped by.
 *
 * Kept in a register and named by a number, which is what a fractal_context
 * holds, so that contexts can be copied about without a picture being copied
 * with them. A picture is known by what is in it: the same file loaded twice
 * is one entry. Entries stay until the program ends, since a step of the undo
 * history may name any of them; they are few.
 *
 * No Qt here: what a file holds is decoded by the user interface, which hands
 * the pixels over (see trapimage_decoder). */

#include <cstddef>

/* The longest side a picture is kept at. */
#define TRAPIMAGE_LARGEST 4096
/* The most bytes a picture's file may have. */
#define TRAPIMAGE_FILE_LARGEST (32 * 1024 * 1024)
/* A drawing (an SVG) has no pixels until it is drawn, and can be drawn at any
 * size: what its longest side starts at, and what it can be. */
#define TRAPIMAGE_DRAWN 2048
#define TRAPIMAGE_DRAWN_LEAST 16
#define TRAPIMAGE_DRAWN_MOST 16384

struct trapimage {
    int width, height;
    /* the proportions, which are those of its pixels but for a drawing: that
     * keeps its own, and lies on the same points whatever size it is drawn */
    int across, down;
    int drawing;
    /* premultiplied, r g b a, rows from the top */
    unsigned char *rgba;
    /* the file it came from, as it was, to be written beside a position or in
     * it; and its name with no directory */
    unsigned char *bytes;
    size_t nbytes;
    char name[128];
    char hash[17]; /* 16 hexadecimal digits and the end */
};

/* Decodes a picture's file into malloc'ed premultiplied r g b a, no side
 * longer than TRAPIMAGE_LARGEST. Returns 0 when it cannot, 1 for a picture
 * that is pixels, and 2 for a drawing, whose longest side is as asked for, or
 * its own if longest is nought. */
typedef int (*trapimage_decoder)(const unsigned char *bytes, size_t nbytes,
                                 int longest, int *width, int *height,
                                 unsigned char **rgba);
extern trapimage_decoder trapimage_decode;

/* Registers what bytes hold and returns its number, from one, or 0 and why. */
int trapimage_add(const unsigned char *bytes, size_t nbytes, const char *name,
                  const char **error);
/* By number, or NULL; and the number of the one with that hash, or 0. */
const struct trapimage *trapimage_get(int number);
int trapimage_find(const char *hash);

/* The picture to look at while drawing: by number, and a drawing with its
 * longest side of so many pixels, times trapimage_scale. That is one but where
 * a render asks for another. The pixels of a drawing stay until a sweep finds
 * that nobody has asked for them since the two before: between two sweeps
 * whoever draws asks for all it looks at, and the picture and the window with
 * its Julia set take turns. */
const struct trapimage *trapimage_pixels(int number, int longest);
void trapimage_sweep(void);
extern double trapimage_scale;

/* Whether path stays under the directory it is relative to: not absolute, no
 * drive, no "..", so that a position from someone else cannot name a file
 * elsewhere. */
int trapimage_path_safe(const char *path);
/* A name with only letters, digits, '.', '-' and '_', at most room - 1 long,
 * for a file or a position to carry. */
void trapimage_safe_name(const char *name, char *safe, size_t room);

/* What the field for the picture asks for, once text is what it holds and
 * current the number of the picture in use. The field shows that picture by
 * its name, having no path to show, so the name left as it was keeps it;
 * nothing at all takes it away; anything else is a file to open. */
#define TRAPIMAGE_KEEP 0
#define TRAPIMAGE_NONE 1
#define TRAPIMAGE_OPEN 2
int trapimage_asked(const char *text, int current);

/* Base64, of a malloc'ed string; and back, malloc'ed, NULL if it is not. */
char *trapimage_base64(const unsigned char *bytes, size_t nbytes);
unsigned char *trapimage_unbase64(const char *text, size_t *nbytes);

/* The picture at (u, v), nought to one across and down from its top left
 * corner: between the four pixels around, premultiplied, nought to one.
 * Outside, or between a pixel and the edge, it fades into nothing over half
 * a pixel, so that the edge is not a step. */
static inline void trapimage_sample(const struct trapimage *t, double u,
                                    double v, float out[4])
{
    const double x = u * t->width - 0.5, y = v * t->height - 0.5;
    out[0] = out[1] = out[2] = out[3] = 0;
    if (!(x > -1 && y > -1 && x < t->width && y < t->height))
        return;
    const int x0 = (int)(x + 1) - 1, y0 = (int)(y + 1) - 1;
    const float fx = (float)(x - x0), fy = (float)(y - y0);
    for (int j = 0; j < 2; j++)
        for (int i = 0; i < 2; i++) {
            const int px = x0 + i, py = y0 + j;
            if (px < 0 || py < 0 || px >= t->width || py >= t->height)
                continue;
            const float w = (i ? fx : 1 - fx) * (j ? fy : 1 - fy) / 255;
            const unsigned char *p =
                t->rgba + 4 * ((size_t)py * t->width + px);
            for (int c = 0; c < 4; c++)
                out[c] += w * p[c];
        }
}

#endif /* TRAPIMAGE_H */
