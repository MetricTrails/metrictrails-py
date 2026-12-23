# Expected results of the reader and summary tests of both ports, from the R package.
# Run from the R repo: Rscript make_expected.R <folder of the port's readers>
# Cases: the example files of the package and the files in this folder.
invisible(lapply(list.files("R", full.names = TRUE), source))
folder = commandArgs(trailingOnly = TRUE)[1]

# written.gpx, .tcx and .kml: write_stream() on 60 readings of the example
# activity with a pause, sensors, missing values and a name to escape; the ports
# must write the same text (test of write_stream) and read it back as R does
s = read_stream("inst/extdata/gpx_activity.gpx")[1:60, ]
s$segment = rep(1:2, each = 30)
s$timestamp = s$timestamp + 0.25
s$power = 200 + seq_len(60)
s$hr[5] = NA
s$ele[7] = NA
for (format in c("gpx", "tcx", "kml")) {
  write_stream(s, file.path(folder, paste0("written.", format)), name = "Loop <1> & back", desc = "MT-5")
}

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

# summarise_stream() on the same files: the whole stream, the first half (an
# open path), cut in segments, with another window and tolerance, and too short
summaries = lapply(files, function(f) {
  s = suppressWarnings(uniform_stream(read_stream(f)))
  half = s[seq_len(ceiling(nrow(s) / 2)), ]
  parts = s
  parts$segment = (seq_len(nrow(s)) - 1) %/% max(2, nrow(s) %/% 3)
  lapply(list(whole = summarise_stream(s), half = summarise_stream(half), parts = summarise_stream(parts),
              arguments = summarise_stream(s, window = 30, closed_tol = 0), short = summarise_stream(s[1:2, ])),
         as.list)
})
names(summaries) = basename(files)
writeLines(jsonlite::toJSON(summaries, auto_unbox = TRUE, digits = NA, na = "null", pretty = TRUE),
           file.path(folder, "expected_summary.json"))
