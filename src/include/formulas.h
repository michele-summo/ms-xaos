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
#ifndef FORMULAS_H
#define FORMULAS_H

#include "config.h"
#include "fractal.h"

#define MAX_LAMBDA 2

#define FORMULAMAGIC 1121

extern const char *const incolorname[];
extern const char *const decomp_of[];
extern const char *const decomp_ways[];
extern const char *const fbm_scalings[];
extern const char *const tessell_colors[];
extern const char *const tessell_fills[];
extern const char *const tessell_tilings[];
extern const struct formula formulas[];
extern const char *const outcolorname[];
extern const char *const tcolorname[];
extern const char *const colorfun[];
/* The orbit trap's: the shapes, which pass counts, what the palette is read
 * by; a position saves them by these names. */
extern const char *const trap_shapes[];
extern const char *const trap_whiches[];
extern const char *const trap_colors[];
/* The modes of the speed change after ITER, by the number fractal_context
 * holds: the names the dialog offers and a position saves. */
extern const char *const colorfun_modes[];
/* The four 1.8.0 had, which a position from then names. */
extern const char *const colorfun_after_modes[];
extern const int nformulas;
extern const int nmformulas;

#endif /* FORMULAS_H */
