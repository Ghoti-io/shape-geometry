/*
 * SPDX-License-Identifier: LGPL-3.0-only
 *
 * Copyright (C) 2026 Corey Pennycuff
 *
 * This file is part of Ghoti.io Shape Geometry.
 *
 * Ghoti.io Shape Geometry is free software: you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 3 as
 * published by the Free Software Foundation.
 *
 * Ghoti.io Shape Geometry is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 * or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public
 * License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

/**
 * @file
 *
 * The floating-point filter of the 2D orientation predicate (internal), for
 * ::gshgeom_orient2d and for the stroker's hulls, which take the sign of most
 * triples from it without the call.
 */

#ifndef GHOTI_IO_GSHGEOM_ORIENT_FILTER_INTERNAL_H
#define GHOTI_IO_GSHGEOM_ORIENT_FILTER_INTERNAL_H

#include <ghoti.io/shape-geometry/macros.h>
#include <ghoti.io/shape-geometry/orient.h>

static inline double absolute(double v) {
  return v < 0.0 ? -v : v;
}

/* The filter's static error bounds are Shewchuk's published ones, for round to
 * nearest with eps = 2^-53 (half an ulp of 1):
 *   orient2d  (3 + 16 eps) eps  times |detleft| + |detright|
 *   orient3d  (7 + 56 eps) eps  times the permanent of the 3x3 of differences
 * They hold while nothing overflows or underflows.  The filter is therefore
 * used only for coordinates up to 2^100 (differences and products are far
 * below the overflow threshold) and when the quantity the bound scales is at
 * least 2^-900 (an underflowed product then adds an absolute error of 2^-1074,
 * which is 2^-174 times smaller than the bound), and everything else goes to
 * the exact path. */
#define EPS 0x1p-53
#define CCW_ERR_BOUND ((3.0 + 16.0 * EPS) * EPS)
#define O3D_ERR_BOUND ((7.0 + 56.0 * EPS) * EPS)
#define FILTER_COORD_LIMIT 0x1p100
#define FILTER_MIN 0x1p-900

static inline int small_enough(double v) {
  return v <= FILTER_COORD_LIMIT && v >= -FILTER_COORD_LIMIT;
}

/** Whether every coordinate is within the filter's limit (which no NaN and no infinity is). */
static inline int all_small2(GSHGEOM_Point a, GSHGEOM_Point b, GSHGEOM_Point c) {
  return small_enough(a.x) & small_enough(a.y) & small_enough(b.x) & small_enough(b.y) &
      small_enough(c.x) & small_enough(c.y);
}

/** 1 and *sign set if the filter decides, for coordinates that are all within the limit. */
static inline int filter2_small(GSHGEOM_Point a, GSHGEOM_Point b, GSHGEOM_Point c, int * sign) {
  double detleft = (a.x - c.x) * (b.y - c.y);
  double detright = (a.y - c.y) * (b.x - c.x);
  double det = detleft - detright;
  double detsum = absolute(detleft) + absolute(detright);
  double errbound = CCW_ERR_BOUND * detsum;
  if (detsum >= FILTER_MIN && (det >= errbound || -det >= errbound)) {
    *sign = det > 0.0 ? 1 : -1;
    return 1;
  }
  return 0;
}

#endif
