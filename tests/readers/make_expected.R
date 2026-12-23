# Expected results of the reader tests of both ports, from the R package.
# Run from the R repo: Rscript make_expected.R <folder of the port's readers>
# Cases: the example files of the package and the files in this folder.
invisible(lapply(list.files("R", full.names = TRUE), source))
folder = commandArgs(trailingOnly = TRUE)[1]
files = c(list.files("inst/extdata", pattern = "\\.(gpx|tcx|kml|kmz|fit)$", full.names = TRUE),
          list.files(folder, pattern = "\\.(gpx|tcx|kml|kmz|fit)$", full.names = TRUE))
cases = lapply(files, function(f) {
  s = suppressWarnings(read_stream(f))
  lapply(s, function(v) {
    v = as.numeric(v)
    list(n = length(v), missing = sum(is.na(v)), first = v[1], last = v[length(v)],
         sum = sum(v - v[which(!is.na(v))[1]], na.rm = TRUE))
  })
})
names(cases) = basename(files)
writeLines(jsonlite::toJSON(cases, auto_unbox = TRUE, digits = NA, na = "null", pretty = TRUE),
           file.path(folder, "expected.json"))
