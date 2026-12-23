# Ghoti.io Shape Geometry

The geometry behind 2D drawing, without the drawing. Build paths out of lines,
curves and arcs, then ask about them: how big, how long, is this point inside,
what outline does a dashed 3-pixel line have. The answers are the same, bit for
bit, on every machine.

It is written in C17, works from C++, and is part of the
[Ghoti.io suite](https://github.com/Ghoti-io/suite).

**Contents:** [Which shape library do I need?](#which-shape-library-do-i-need) · [A first look](#a-first-look) · [Get it](#get-it) · [What's in the box](#whats-in-the-box) · [More examples](#more-examples) · [Good to know](#good-to-know) · [Learn more](#learn-more) · [Platforms](#platforms-and-status) · [Working on Shape Geometry](#working-on-shape-geometry)

## Which shape library do I need?

Shape Geometry describes shapes.
[Shape Scene](https://github.com/Ghoti-io/shape-scene) puts them together with
colors, strokes, clips and layers into a picture. An output then draws that
picture: [Shape CPU](https://github.com/Ghoti-io/shape-cpu) into pixels, or
[Shape DXF](https://github.com/Ghoti-io/shape-dxf) into a CAD file.

Use this library alone to measure or test shapes. To see something on a screen,
you need all three layers. Start at Shape CPU, which has a complete program.

## A first look

This program, `circle.c`, builds a circle and measures it:

```c
#include <ghoti.io/shape-geometry/shape-geometry.h>
#include <stdio.h>

int main(void) {
  GSHGEOM_Path * circle = NULL;
  GSHGEOM_Measured * measured = NULL;
  GSHGEOM_Bounds box;
  GSHGEOM_Measured_Frame quarter;

  // A 2D path holding a circle of radius 20 around (50, 30).
  GSHGEOM_Result r = gshgeom_path_create(NULL, NULL, 2, &circle);
  if (r == GSHGEOM_OK) {
    r = gshgeom_path_add_ellipse(circle, 50, 30, 20, 20, 0, 0);
  }
  if (r == GSHGEOM_OK) {
    r = gshgeom_path_bounds(circle, &box);
  }
  if (r == GSHGEOM_OK) {
    r = gshgeom_measured_create(NULL, NULL, circle, 0.0, &measured);
  }
  if (r == GSHGEOM_OK) {
    double length = gshgeom_measured_length(measured);
    printf("from (%g, %g) to (%g, %g)\n", box.min.x, box.min.y, box.max.x,
        box.max.y);
    printf("%.3f around\n", length);

    // Where is a point that has gone a quarter of the way?
    r = gshgeom_measured_at(measured, length / 4, &quarter);
  }
  if (r == GSHGEOM_OK) {
    printf("a quarter of the way: (%.3f, %.3f)\n", quarter.point.x,
        quarter.point.y);
  }
  else {
    fprintf(stderr, "%s\n", gshgeom_result_string(r));
  }

  gshgeom_measured_destroy(measured);
  gshgeom_path_destroy(circle);
  return r == GSHGEOM_OK ? 0 : 1;
}
```

It prints:

```
from (30, 10) to (70, 50)
125.664 around
a quarter of the way: (50.000, 50.000)
```

## Get it

Shape Geometry comes with the Ghoti.io suite. Follow the
[suite's instructions](https://github.com/Ghoti-io/suite) to build and install
the libraries, then compile your program with:

```bash
cc -o circle circle.c $(pkg-config --cflags --libs ghoti.io-shape-geometry-0)
```

The suite's "Use a library in your program" section covers the setup this
command needs.

## What's in the box

### Build and move shapes

| I want to... | Header | Start with |
| --- | --- | --- |
| Build a path from lines and curves | [`path.h`](include/ghoti.io/shape-geometry/path.h) | `gshgeom_path_create()`, `gshgeom_path_line_to()`, `gshgeom_path_cubic_to()` |
| Add a rectangle, rounded rectangle or ellipse | [`shapes.h`](include/ghoti.io/shape-geometry/shapes.h) | `gshgeom_path_add_rect()`, `gshgeom_path_add_ellipse()` |
| Add an arc, the way SVG, Canvas or DXF states one | [`arc.h`](include/ghoti.io/shape-geometry/arc.h) | `gshgeom_path_arc_endpoint_to()`, `gshgeom_path_arc_center_to()` |
| Move, scale, rotate or flip | [`map.h`](include/ghoti.io/shape-geometry/map.h) | `gshgeom_map_scale()`, `gshgeom_map_compose()` |

### Ask about shapes

| I want to... | Header | Start with |
| --- | --- | --- |
| Find the bounding box | [`path.h`](include/ghoti.io/shape-geometry/path.h) | `gshgeom_path_bounds()` |
| Measure a path, or place things along it | [`along.h`](include/ghoti.io/shape-geometry/along.h) | `gshgeom_measured_create()`, `gshgeom_measured_at()` |
| Know whether a point is inside | [`hit.h`](include/ghoti.io/shape-geometry/hit.h) | `gshgeom_flat_path_hit()` |
| Find the corners and their directions, for arrowheads | [`vertices.h`](include/ghoti.io/shape-geometry/vertices.h) | `gshgeom_path_vertices()` |

### Turn one shape into another

| I want to... | Header | Start with |
| --- | --- | --- |
| Turn curves into short straight lines | [`flatten.h`](include/ghoti.io/shape-geometry/flatten.h) | `gshgeom_path_flatten()` |
| Get the outline of a thick or dashed line | [`stroke.h`](include/ghoti.io/shape-geometry/stroke.h) | `gshgeom_stroke_init()`, `gshgeom_stroke_expand()` |
| Get that outline as curves, for an SVG or a plotter | [`stroke_curves.h`](include/ghoti.io/shape-geometry/stroke_curves.h) | `gshgeom_stroke_curves_expand()` |
| Fill a shape with hatch lines | [`hatch.h`](include/ghoti.io/shape-geometry/hatch.h) | `gshgeom_hatch_pieces()` |
| Cut a shape to a four-sided window | [`clip.h`](include/ghoti.io/shape-geometry/clip.h) | `gshgeom_flat_path_clip_convex()` |
| Find which copies of a repeating tile are visible | [`lattice.h`](include/ghoti.io/shape-geometry/lattice.h) | `gshgeom_lattice_each()` |

[`shape-geometry.h`](include/ghoti.io/shape-geometry/shape-geometry.h) includes
them all.

## More examples

### Is this point inside the shape?

Hit testing works on a flattened path, in 1/64 of a pixel. This shape is a
square with a square hole in it.

```c
#include <ghoti.io/shape-geometry/shape-geometry.h>
#include <stdio.h>

int main(void) {
  GSHGEOM_Path * frame = NULL;
  GSHGEOM_Flat_Path * flat = NULL;
  GSHGEOM_Map place;

  GSHGEOM_Result r = gshgeom_path_create(NULL, NULL, 2, &frame);
  if (r == GSHGEOM_OK) {
    r = gshgeom_path_add_rect(frame, 0, 0, 100, 100, 0, 0);
  }
  if (r == GSHGEOM_OK) {
    r = gshgeom_path_add_rect(frame, 25, 25, 50, 50, 0, 0);
  }
  if (r == GSHGEOM_OK) {
    r = gshgeom_map_identity(2, &place);  // Draw it where it is.
  }
  if (r == GSHGEOM_OK) {
    r = gshgeom_path_flatten(frame, &place, NULL, NULL, &flat);
  }

  const double points[][2] = {{10, 10}, {50, 50}, {0, 40}};
  for (size_t i = 0; r == GSHGEOM_OK && i < 3; i++) {
    GSHGEOM_Point p = {points[i][0], points[i][1], 0};
    GSHGEOM_Device_Point pixel;
    GSHGEOM_Hit hit;
    r = gshgeom_device_point(&place, p, &pixel);
    if (r == GSHGEOM_OK) {
      // The even-odd rule is what makes the inner square a hole.
      r = gshgeom_flat_path_hit(flat, pixel, GSHGEOM_FILL_EVEN_ODD, &hit);
    }
    if (r == GSHGEOM_OK) {
      printf("(%g, %g): %s\n", p.x, p.y, gshgeom_hit_string(hit));
    }
  }
  if (r != GSHGEOM_OK) {
    fprintf(stderr, "%s\n", gshgeom_result_string(r));
  }

  gshgeom_flat_path_destroy(flat);
  gshgeom_path_destroy(frame);
  return r == GSHGEOM_OK ? 0 : 1;
}
```

It prints:

```
(10, 10): inside
(50, 50): outside
(0, 40): boundary
```

The programs in [`examples/`](examples) show [arcs](examples/arc.c),
[strokes](examples/stroke.c), [a stroke written as SVG](examples/stroke_curves.c),
[hatching](examples/hatch.c) and [placing a path](examples/path.c).

## Good to know

- **y points down**, as on a screen. A positive rotation looks clockwise.
- **There are three kinds of path.** A `GSHGEOM_Path` holds your exact shape in
  `double`. A `GSHGEOM_Device_Path` is that shape placed on a grid of 1/64 of a
  pixel. A `GSHGEOM_Flat_Path` has only straight lines left, and is the kind you hit-test.
- **To hit-test a thick line,** expand its stroke first, then test the outline
  with `GSHGEOM_FILL_NONZERO`.
- **Flattening is accurate to 1/16 of a pixel** unless you ask for something
  else. Scale the shape up with the map before you flatten, not after.
- **Paths start with a move.** Drawing a line with no current point is an error.
  Numbers that are not finite are refused, and a failed call leaves the path as
  it was.
- **Maps combine right to left.** `gshgeom_map_compose(&move, &turn, &both)`
  turns the shape, then moves it.
- **`NULL` means the defaults** for the allocator and the limits. Free each object
  with its own `..._destroy()`, which accepts `NULL`.
- **Use a path from one thread at a time.** A measured path can be asked questions
  from several threads at once.

## Learn more

[Design](documentation/design.md) gives the exact rules: rounding, flattening,
strokes, dashes, arcs, hatches and hit testing. For the full reference, run
`make docs` and open `docs/html/index.html`.

## Platforms and status

Shape Geometry has not had its first release, so its API can still change.
Everything listed above works. Not implemented:

- combining shapes (union, intersection, difference) and offset curves
- the distance from a point to a path
- perspective, and NURBS curves

| Platform | State |
| --- | --- |
| Linux | The main platform, tested with every change. Also tested on 64-bit Arm. |
| Windows | Built with MinGW, and its results compared with Linux under Wine, not on Windows itself |
| macOS | Has build support, but no confirmed test results |

## Working on Shape Geometry

Shape Geometry needs [CUtil](https://github.com/Ghoti-io/cutil) (memory
allocation) and [Math](https://github.com/Ghoti-io/math) (functions that give the
same bits on every machine). The suite installs them for you. The tests also
need [GoogleTest](https://github.com/google/googletest), and the fuzzers need
Clang.

From the directory that holds `suite/` and `libs/`, after a local install:

```bash
export PKG_CONFIG_PATH="$PWD/.local/share/pkgconfig"
make -C libs/shape-geometry test PREFIX="$PWD/.local"
```

| Command | What it does |
| --- | --- |
| `make test` | Runs the tests and the build checks |
| `make test-asan` | Runs them with memory and undefined-behavior checks |
| `make run-examples` | Builds and runs the example programs |
| `make check-corpus-hash` | Checks that results still match the stored ones, bit for bit |
| `make fuzz` | Builds and runs the fuzzers |
| `make help` | Lists everything else |

## License

LGPL-3.0-only. See [COPYING.LESSER](COPYING.LESSER) for the license, and
[COPYING](COPYING) for the GPL text it is written as additional permissions
on top of.

Contributions are not being accepted at this time; see
[CONTRIBUTING.md](CONTRIBUTING.md) for what is useful instead.
