# Changelog

## Development version

* From R metrictrails 1.0.0.9000 (`dev`, commit e839683), not yet on CRAN: `read_stream()` also reads TCX, KML, KMZ and FIT. New `read_stream_bytes()`, for the content of a file. Checked against R on every format (`tests/test_readers.py`).
* `summarise_stream()` gains `sinuosity_local` (arguments `window` and `closed_tol`), and `sinuosity` is missing for closed paths. With this, the port has everything in the R `dev` branch.
* `write_stream()` also writes TCX and KML, keeps heart rate, cadence, temperature and power, and gains `desc`; times keep their milliseconds and the name is escaped. `write_stream_text()` gains `format`. `read_stream()` reads those sensors back from a KML track. The files are the same as R's (`tests/test_write.py`).
* `get_dem()`: the voids of the terrain tiles, declared by the file or not (-32768), are missing, and no longer mix with their neighbours as spikes. The port ignored the declared ones too; R did not.

## 1.0.0

* First port, from R metrictrails 1.0.0 (CRAN, commit ac1c9ee). Parity with R on 57 golden cases.
