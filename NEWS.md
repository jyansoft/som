# som 0.4-0 (2026-12-22)

- Expanded `plot.som()` with profile, radar, class-composition, boxplot, and
  custom glyph views, plus count, property, quality, and neighbor-distance
  cell fills.
- Added shared or per-panel scaling for radar glyphs and component-plane
  small multiples.
- Preserved matrix dimnames in `normalize()` so named variables remain
  available after preprocessing.
- Added reproducible yeast profile and radar examples and a labeled Iris pie
  example to the `plot.som()` help page.

# som 0.3-6 (2026-12-21)

- Updated the maintainer email address.
- Converted package help files to roxygen2 documentation.
- Added testthat coverage for the public R interface and data preparation.

# som 0.3-5 (2010-04-08)

- Fixed a compilation error on Solaris by removing `#include <math.h>` (thanks to Brian Ripley).

# som 0.3-4 (2004-09-18)

- Fixed a compilation error with GCC 3.4.2.

# som 0.3-2 (2004-05-04)

- Added `Depends: R (>= 1.9.0)` for `stats`.

# som 0.3-1 (2004-04-20)

- Added a namespace.

# som 0.2-7 (2003-11-20)

- Fixed a mismatch between code and documentation for `plot.som()`.

# som 0.2-6 (2003-09-27)

- Changed the package name from GeneSOM to som.
- Fixed a mismatch between code and documentation for the yeast data.

# som 0.2-4 (2002-04-18)

- Fixed linear initialization using `prcomp()` (thanks to Michael Meyer).
- Assigned the first principal component to the larger map dimension; now either `xdim` or `ydim` may be 1.

# som 0.2-1 (2001-12-19)

### New features

- Added `som.train()` for interactive training with user-supplied code matrices and training parameters.
- Added `som.update()` to continue training a `som` object with updated parameters.
- Added `som.project()` to project new data onto a map.

### Implementation

- Replaced the underlying C++ matrix classes from LAPACK++ with TNT.
- Replaced the `.C` interface with `.Call`.
