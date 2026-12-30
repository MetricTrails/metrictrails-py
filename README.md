# metrictrails (Python)

Python port of the R package [metrictrails](https://github.com/raimun2/metrictrails) (CRAN), from the [Metric Trails](https://metrictrails.com) lab: tools to read, clean and standardise GNSS streams recorded by sports watches, with a focus on trail and mountain running.

The R package is the source of truth. This port follows its CRAN releases (`R_VERSION`) and is tested against R on every function: the parity workflow runs the CRAN release on golden cases and requires this port to reproduce them (57 cases; differences are at floating-point level, see below).

```python
import metrictrails as mt

stream = mt.uniform_stream(mt.read_stream(mt.extdata("gpx_activity.gpx")))
stream = mt.sanitize_stream(stream)            # Kalman smoothing + red flags
stream = mt.resample_stream(stream)            # Nyquist resolution
stream = mt.ele_correction(stream, dem=mt.extdata("test_dem.tif"))
mt.summarise_stream(stream)
```

Function and argument names are those of the R package (`lambda` in `match_stream()` is `lambda_`, a reserved word in Python). Streams are pandas DataFrames; what R stores with `attr()` is in `DataFrame.attrs` (`sanitize_report`, `res`, `epsg`, `match_report`, `diagnosis`). Row numbers returned by `detect_stream()` and `match_stream()` are 1-based, as in R. DEM functions need `pip install metrictrails[dem]` (rasterio).

## Differences with R

* Results match R within 1e-6 (coordinates, distances, speeds) and usually within 1e-12.
* `resample_dem(method = "bilinear")`: terra computes in 32-bit floats; differences up to 0.1 mm.
* `read_stream()` reads GPX, TCX, KML, KMZ and FIT; `read_stream_bytes(content, name=...)` does the same on the content of a file.
* `read_stream()` parses GPX directly instead of going through GDAL; it has been checked on the package's example files only.
* `ele_correction()` without a DEM gives the same elevations as R. `get_dem()` makes the grid of 1 m with GDAL through rasterio, like terra.

## Methods

See the R documentation and references: Sanchez and Villena (2020), Sanchez et al. (2024, 2025), Martinez, Sanchez and Diaz (2026).

## Rules for this port

This code is a translation of the R package, not a reimplementation.

- Translate the R code line by line. Same function names, same argument names
  and defaults, same column names and column order in the outputs, same error
  and warning messages. Do not "improve" methods here: improvements go to R first.
- Reproduce R's numerics, not the closest library function. R's quantile type 7,
  approx() tie rules, findInterval(), stats::filter(), loess(surface = "direct"),
  optimize() and optim("Nelder-Mead") are reimplemented in the stats module for
  that reason; reuse them.
- sf::st_nearest_feature breaks exact ties through the GEOS STRtree. The strtree
  module reproduces GEOS 3.12 packing (libstdc++ std::sort, node capacity 10) and
  its priority queue. Use it for every 2D nearest point or nearest segment search.
- A change is done when the parity workflow passes: every golden case made by
  parity/make_golden.R (R repo) from the CRAN release matches this port. When R
  adds a function or an argument, also add golden cases to make_golden.R in the
  R repo.
- `main` follows CRAN releases only. R_VERSION holds the R version this port
  reproduces; the port's own version is the same number.
- `dev` may carry a function already in the R `dev` branch, before its CRAN
  release (decision of 23 Dec 2026, for the multi-format reader). It is merged
  into `main` when R reaches CRAN. CHANGELOG.md says what it carries.
- Australian English in documentation and comments.

Test: pytest -q tests/test_parity.py (with METRICTRAILS_GOLDEN=golden)

Readers and writers (no golden cases needed): pytest -q tests/test_readers.py tests/test_write.py
