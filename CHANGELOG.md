# Changelog

## Development version

* From R metrictrails 1.0.0.9000 (`dev`, commit e839683), not yet on CRAN: `read_stream()` also reads TCX, KML, KMZ and FIT. New `read_stream_bytes()`, for the content of a file. Checked against R on every format (`tests/test_readers.py`).
* The other changes in the R `dev` branch (`summarise_stream()`) are not ported yet.

## 1.0.0

* First port, from R metrictrails 1.0.0 (CRAN, commit ac1c9ee). Parity with R on 57 golden cases.
