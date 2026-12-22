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
 * Strokes along circles, ellipses and rounded rectangles against areas and points computed from closed forms: dashed ones
 * (stroke.h, SG21 to SG25), whose cuts may fall within a rounding of a vertex.
 *
 * The area of a dash of length `l` whose half width `h` is under the least radius of curvature is `2 h l` (the tube formula).
 */

#include "../test_helpers.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {

/** The default tolerance, in pixels: how far a boundary may be from the region's. */
constexpr double kTau = 4.0 / 64.0;

GSHGEOM_Point P(double x, double y) {
  return GSHGEOM_Point{x, y, 0.0};
}

struct Path {
  GSHGEOM_Path * p = nullptr;
  Path() { EXPECT_EQ(gshgeom_path_create(nullptr, nullptr, 2, &p), GSHGEOM_OK); }
  ~Path() { gshgeom_path_destroy(p); }
  Path(const Path &) = delete;
  Path & operator=(const Path &) = delete;
  double length() const {
    GSHGEOM_Measured * m = nullptr;
    EXPECT_EQ(gshgeom_measured_create(nullptr, nullptr, p, 0, &m), GSHGEOM_OK);
    const double l = gshgeom_measured_length(m);
    gshgeom_measured_destroy(m);
    return l;
  }
};

/** A rounded rectangle: an ellipse when the radii are half the sides. */
void add_round(Path & path, double x, double y, double w, double h, double rx, double ry) {
  const GSHGEOM_Corner c{rx, ry};
  const GSHGEOM_Corner r[4] = {c, c, c, c};
  ASSERT_EQ(gshgeom_path_add_rounded_rect(path.p, x, y, w, h, r, 0, 0), GSHGEOM_OK);
}

struct Line {
  double x0, y0, x1, y1;
  int dir;
};

/** A stroke's body as directed edges in pixels. */
struct Shape {
  GSHGEOM_Result result = GSHGEOM_ERR_INTERNAL;
  std::vector<Line> edges;

  void add(const GSHGEOM_Flat_Path * f) {
    const GSHGEOM_Device_Point * v = gshgeom_flat_path_points(f);
    for (size_t i = 0; i < gshgeom_flat_path_subpath_count(f); i++) {
      GSHGEOM_Flat_Subpath s;
      ASSERT_EQ(gshgeom_flat_path_subpath(f, i, &s), GSHGEOM_OK);
      for (size_t k = 0; k < s.count; k++) {
        const GSHGEOM_Device_Point a = v[s.first + k], b = v[s.first + (k + 1) % s.count];
        if (a.y != b.y) {
          const Line up{a.x / 64.0, a.y / 64.0, b.x / 64.0, b.y / 64.0, 1};
          const Line down{b.x / 64.0, b.y / 64.0, a.x / 64.0, a.y / 64.0, -1};
          edges.push_back(a.y < b.y ? up : down);
        }
      }
    }
  }

  int winding(double x, double y) const {
    int w = 0;
    for (const Line & e : edges) {
      if (e.y0 <= y && y < e.y1 && e.x0 + (y - e.y0) * (e.x1 - e.x0) / (e.y1 - e.y0) < x) {
        w += e.dir;
      }
    }
    return w;
  }

  /** The area of the nonzero fill: exact along rows @p step apart, each off the lattice the vertices are on. */
  double area(double step) const {
    if (edges.empty()) {
      return 0.0;
    }
    double lo = edges[0].y0, hi = edges[0].y1;
    for (const Line & e : edges) {
      lo = std::min(lo, e.y0);
      hi = std::max(hi, e.y1);
    }
    const double first = lo + step / 2.0 + 1.0 / 128.0;
    std::vector<std::vector<std::pair<double, int>>> rows((size_t)((hi - lo) / step) + 1);
    for (const Line & e : edges) {
      for (size_t k = (size_t)std::max(0.0, std::ceil((e.y0 - first) / step)); k < rows.size() && first + (double)k * step < e.y1; k++) {
        const double y = first + (double)k * step;
        rows[k].push_back({e.x0 + (y - e.y0) * (e.x1 - e.x0) / (e.y1 - e.y0), e.dir});
      }
    }
    double sum = 0.0;
    for (auto & row : rows) {
      std::sort(row.begin(), row.end());
      int w = 0;
      for (size_t i = 0; i < row.size(); i++) {
        w += row[i].second;
        if (w != 0) {
          sum += (row[i + 1].first - row[i].first) * step;
        }
      }
    }
    return sum;
  }
};

/** The stroke as polygons under the default limits. */
Shape polygons(const Path & path, const GSHGEOM_Stroke & st) {
  Shape s;
  GSHGEOM_Map id;
  EXPECT_EQ(gshgeom_map_identity(2, &id), GSHGEOM_OK);
  GSHGEOM_Stroke_Outline * o = nullptr;
  s.result = gshgeom_stroke_expand(path.p, &st, &id, nullptr, nullptr, &o);
  if (s.result == GSHGEOM_OK) {
    s.add(gshgeom_stroke_outline_body(o));
  }
  gshgeom_stroke_outline_destroy(o);
  return s;
}

/** The stroke as curves, flattened. */
Shape curves(const Path & path, const GSHGEOM_Stroke & st) {
  Shape s;
  GSHGEOM_Map id;
  EXPECT_EQ(gshgeom_map_identity(2, &id), GSHGEOM_OK);
  GSHGEOM_Stroke_Curves * o = nullptr;
  s.result = gshgeom_stroke_curves_expand(path.p, &st, &id, 0x1p-6, GSHGEOM_STROKE_CURVES_RATIONAL, nullptr, nullptr, &o);
  if (s.result == GSHGEOM_OK) {
    GSHGEOM_Flat_Path * f = nullptr;
    EXPECT_EQ(gshgeom_path_flatten(gshgeom_stroke_curves_body(o), &id, nullptr, nullptr, &f), GSHGEOM_OK);
    s.add(f);
    gshgeom_flat_path_destroy(f);
  }
  gshgeom_stroke_curves_destroy(o);
  return s;
}

GSHGEOM_Stroke butt(double width, const double dashes[2], double offset) {
  GSHGEOM_Stroke st;
  gshgeom_stroke_init(&st);
  st.width = width;
  st.cap = GSHGEOM_STROKE_CAP_BUTT;
  if (dashes) {
    st.dashes = dashes;
    st.dash_count = 2;
    st.dash_offset = offset;
  }
  return st;
}

struct Ring {
  double w, h, rx, ry;
  double least_radius; ///< the least radius of curvature
};

Ring ellipse(double w, double h) {
  const double a = std::max(w, h) / 2.0, b = std::min(w, h) / 2.0;
  return {w, h, w / 2.0, h / 2.0, b * b / a};
}

} // namespace

TEST(StrokeRings, ACutWithinARoundingOfAVertexIsDrawn) {
  // Eight dashes on a circle of radius 40: the third starts where the first quarter ends, a rounding before it, and its first
  // piece is an ulp of the coordinate long.  The expansion was refused at every limit.
  Path c;
  add_round(c, 18, 18, 80, 80, 40, 40);
  const double period = c.length() / 8.0;
  const double d[2] = {20.0, period - 20.0};
  const GSHGEOM_Stroke st = butt(10.0, d, 0.0);
  for (const Shape & s : {polygons(c, st), curves(c, st)}) {
    ASSERT_EQ(s.result, GSHGEOM_OK);
    EXPECT_NEAR(s.area(0.125), 8 * 20.0 * 10.0, 8 * 60.0 * kTau);
  }
}

TEST(StrokeRings, DashesOnRoundShapesHaveTheAreaOfTheirLengths) {
  const Ring rings[] = {ellipse(24, 24), ellipse(40, 40), ellipse(52, 52), ellipse(80, 80), ellipse(148, 148), ellipse(200, 200),
      ellipse(60, 90), ellipse(200, 120), {120, 70, 20, 20, 20}, {90, 90, 30, 15, 7.5}, {100, 60, 30, 30, 30}};
  const double widths[] = {1, 3, 5, 10, 20};
  // dash and gap in widths: the ones CSS fits, and two others
  const double patterns[][2] = {{2, 1}, {1, 1}, {3, 2}, {0.5, 1.5}};
  int cases = 0;
  double worst = 0.0;
  for (const Ring & r : rings) {
    for (const double at : {0.0, 18.0}) {
      Path p;
      add_round(p, at, at, r.w, r.h, r.rx, r.ry);
      const double len = p.length();
      for (const double w : widths) {
        if (w / 2.0 > 0.95 * r.least_radius) {
          continue;
        }
        for (const auto & pat : patterns) {
          const double n = std::max(2.0, std::floor(len / ((pat[0] + pat[1]) * w) + 0.5));
          const double d[2] = {pat[0] * w, len / n - pat[0] * w};
          if (d[1] < 1.0) {
            continue;
          }
          // eighths of the period, and the phases that put the first dash's start or end a few roundings about a quarter turn
          std::vector<double> phases;
          for (int k = 0; k < 8; k++) {
            phases.push_back(len / n * k / 8.0);
          }
          for (const double e : {-1e-9, -1e-12, -3e-14, 3e-14, 1e-12, 1e-9}) {
            phases.push_back(len / n - std::fmod(len / 4.0, len / n) + e * len);
          }
          for (const double phase : phases) {
            const Shape s = polygons(p, butt(w, d, phase));
            ASSERT_EQ(s.result, GSHGEOM_OK) << r.w << "x" << r.h << " at " << at << " width " << w << " dash " << d[0] << " phase " << phase;
            const double want = n * d[0] * w, edge = n * 2.0 * (d[0] + w);
            const double err = std::fabs(s.area(0.25) - want) / edge;
            worst = std::max(worst, err);
            ASSERT_LE(err, kTau) << r.w << "x" << r.h << " at " << at << " width " << w << " dash " << d[0] << " phase " << phase;
            cases++;
          }
        }
      }
    }
  }
  RecordProperty("cases", cases);
  RecordProperty("worst_px", std::to_string(worst));
  EXPECT_GT(cases, 3000);
}

TEST(StrokeRings, AShortPieceBesideAVertexIsCutAlongTheCurve) {
  // A circle of two arcs that meet at 0.7 of a radian, and a dash that ends (or starts) from 1e-15 to 1e-3 past the meeting
  // point: its end is square to the circle there, whatever the rounding of the points a piece that short is cut to.
  const double r = 300.0, h = 60.0, cx = 1000.0, cy = 700.0, at = 0.7;
  Path p;
  const auto on = [&](double t) { return P(cx + r * std::cos(t), cy + r * std::sin(t)); };
  const auto arc = [&](double t0, double t1) {
    const double m = (t0 + t1) / 2.0, k = std::cos((t1 - t0) / 2.0);
    const double w[3] = {1.0, k, 1.0};
    ASSERT_EQ(gshgeom_path_rational_quadratic_to(p.p, P(cx + r / k * std::cos(m), cy + r / k * std::sin(m)), on(t1), w), GSHGEOM_OK);
  };
  ASSERT_EQ(gshgeom_path_move_to(p.p, on(0.0)), GSHGEOM_OK);
  arc(0.0, at);
  arc(at, 1.5);
  for (int e = -15; e <= -3; e++) {
    for (const double side : {-1.0, 1.0}) {
      for (const bool starts : {false, true}) {
        const double cut = r * at + side * std::pow(10.0, e);
        const double d[2] = {starts ? r : cut, r * 10};
        const double offset = starts ? r * 11 - cut : 0.0;
        const Shape s = polygons(p, butt(2 * h, d, offset));
        ASSERT_EQ(s.result, GSHGEOM_OK) << e;
        for (int k = -9; k <= 9; k++) {
          const double rho = r + h * k / 10.0, away = 0.075 / rho; // past the tolerance
          const double in = starts ? at + away : at - away, out = starts ? at - away : at + away;
          EXPECT_NE(s.winding(cx + rho * std::cos(in), cy + rho * std::sin(in)), 0) << e << " " << side << " " << starts << " " << k;
          EXPECT_EQ(s.winding(cx + rho * std::cos(out), cy + rho * std::sin(out)), 0) << e << " " << side << " " << starts << " " << k;
        }
      }
    }
  }
}

TEST(StrokeRings, ADashOverAHandleOfNoLengthKeepsTheCurvesEnd) {
  // The last two control points coincide, so the curve ends along the line from the second; a dash cut before the end keeps
  // that, and the end cap's edge is square to it.
  Path p;
  const GSHGEOM_Point a = P(100.1, 200.3), b = P(230.7, 90.9), e = P(410.3, 260.7);
  ASSERT_EQ(gshgeom_path_move_to(p.p, a), GSHGEOM_OK);
  ASSERT_EQ(gshgeom_path_cubic_to(p.p, b, e, e), GSHGEOM_OK);
  const double len = p.length(), h = 20.0;
  const double dx = e.x - b.x, dy = e.y - b.y, n = std::hypot(dx, dy), ux = dx / n, uy = dy / n;
  for (int k = 1; k < 40; k++) {
    const double d[2] = {len, len};
    const Shape s = polygons(p, butt(2 * h, d, 2 * len - len * k / 40.0)); // on from len k / 40 to the end
    ASSERT_EQ(s.result, GSHGEOM_OK);
    for (int j = -9; j <= 9; j++) {
      const double x = e.x - uy * h * j / 10.0, y = e.y + ux * h * j / 10.0;
      EXPECT_EQ(s.winding(x + ux * 0.075, y + uy * 0.075), 0) << k << " " << j;
      EXPECT_NE(s.winding(x - ux * 0.075, y - uy * 0.075), 0) << k << " " << j;
    }
  }
}

int main(int argc, char ** argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
