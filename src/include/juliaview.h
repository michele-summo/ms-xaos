#ifndef JULIAVIEW_H
#define JULIAVIEW_H

#include "fractal.h"

struct image;

/* Draws into image, which is truecolor with four bytes a pixel and has the
 * palette to use, the rows from first up to end of the whole Julia set of the
 * point (pre, pim). edited is the
 * context of the picture; where that has layers it is the first of them, with
 * its formula and its colouring, whichever is edited. Not while the picture is
 * being calculated: the two go by the same globals. */
void julia_draw(const struct fractal_context *edited, number_t pre,
                number_t pim, struct image *image, int first, int end);

#endif /* JULIAVIEW_H */
