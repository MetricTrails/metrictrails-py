# Changelog

## Development version

* `get_dem()` and `ele_correction()` read the Copernicus DEM GLO-30, from the Microsoft Planetary Computer, instead of the AWS Terrain Tiles, whose void cells next to water gave elevations of thousands of metres below the sea. Open sea is missing. New argument `smooth`, a Gaussian smoothing of the cells in metres (30 by default, 0 for none); `z` is deprecated and ignored, and `max_tiles` counts files of 1 by 1 degree. The standard resolution is 1 m, cells of the UTM zone with their edges on whole metres: the default of `get_dem()`, and what `ele_correction()` reads without a DEM. `ele_correction()` without a DEM also fits the elevation along the track (`pos_error`, 10 m by default, 0 for none), which removes the false climb of paths across steep hillsides. Same elevations as R (`tests/test_dem.py`).
* From R metrictrails 1.0.0.9000 (`dev`, commit e839683), not yet on CRAN: `read_stream()` also reads TCX, KML, KMZ and FIT. New `read_stream_bytes()`, for the content of a file. Checked against R on every format (`tests/test_readers.py`).
* `summarise_stream()` gains `sinuosity_local` (arguments `window` and `closed_tol`), and `sinuosity` is missing for closed paths. With this, the port has everything in the R `dev` branch.
* `write_stream()` also writes TCX and KML, keeps heart rate, cadence, temperature and power, and gains `desc`; times keep their milliseconds and the name is escaped. `write_stream_text()` gains `format`. `read_stream()` reads those sensors back from a KML track. The files are the same as R's (`tests/test_write.py`).

## 1.0.0

* First port, from R metrictrails 1.0.0 (CRAN, commit ac1c9ee). Parity with R on 57 golden cases.
