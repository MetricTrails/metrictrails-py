# Changelog

## Development version

* From R metrictrails 1.0.0.9000 (`dev`, commit e839683), not yet on CRAN: `read_stream()` also reads TCX, KML, KMZ and FIT. New `read_stream_bytes()`, for the content of a file. Checked against R on every format (`tests/test_readers.py`).
* `get_dem()`: the voids of the terrain tiles, declared by the file or not (-32768), and the cells next to water that hold a mix of a void and terrain, are missing; they gave spikes of hundreds or thousands of metres. A cell is dropped below -500 m, or when it falls from a neighbouring cell by more than 10 m per metre of cell below sea level, 60 above it. The port ignored the declared voids too; R did not.
* `summarise_stream()` gains `sinuosity_local` (arguments `window` and `closed_tol`), and `sinuosity` is missing for closed paths. With this, the port has everything in the R `dev` branch.

## 1.0.0

* First port, from R metrictrails 1.0.0 (CRAN, commit ac1c9ee). Parity with R on 57 golden cases.
