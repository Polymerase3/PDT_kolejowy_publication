# run_all.R — the whole analysis: cleaned data, models, figures and tables.
#
# Usage: Rscript run_all.R [input.xlsx]
#   without an argument: demo data, results in results/demo/
#   with an input file (format: data/README.md): full analysis, results in results/full/
# Every script runs in its own R process, in the order of the numbers; the first error stops the run.
# N_WORKERS (environment variable, default 4): parallel processes; it does not change the results.

input   <- commandArgs(trailingOnly = TRUE)
if (length(input) > 1) stop("Only one argument: the input workbook.")
scripts <- sort(list.files("R", pattern = "^[0-9]{2}_.*[.]R$", full.names = TRUE))
if (!length(scripts)) stop("Run this script from the main folder of the repository.")
rscript <- file.path(R.home("bin"), "Rscript")
start   <- Sys.time()
for (s in scripts) {
  message("== ", s)
  t0     <- Sys.time()
  status <- system2(rscript, c(shQuote(s), if (s == scripts[1]) shQuote(input)))
  if (status != 0) stop(s, " failed")
  message(sprintf("   %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
mode <- readLines("data/processed/mode.txt")
message(sprintf("Done in %.0f min: results/%s/", as.numeric(difftime(Sys.time(), start, units = "mins")), mode))
