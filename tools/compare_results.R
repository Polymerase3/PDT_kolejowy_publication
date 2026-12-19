# compare_results.R — are the results the same as the stored ones?
#
# Usage: Rscript tools/compare_results.R [--exact | --write] [new] [expected]
#   new: results/demo, expected: expected/demo
#   (no option)  every number of the *_values.csv files within its tolerance: for any system
#   --exact      the files are identical (SHA-256), figures and tables included: for the container
#   --write      store the values and the checksums of `new` in `expected`
#
# Tolerances, by how a number is obtained (column `type`); fixed before the first comparison between systems:
#   exact        1e-6, relative for numbers above 1
#   optimiser    1e-3, relative for numbers above 1 (iterative fits stop at a tolerance)
#   monte_carlo  5 Monte Carlo standard errors of the difference (column `mcse` of both runs)

args   <- commandArgs(trailingOnly = TRUE)
option <- args[startsWith(args, "--")]
dirs   <- c(args[!startsWith(args, "--")], c("results/demo", "expected/demo")[seq_len(2) > sum(!startsWith(args, "--"))])
new <- dirs[1]; old <- dirs[2]

# the XML of a Word file instead of the file: it also holds the time of writing
checksum <- function(file) {
  if (!endsWith(file, ".docx")) return(unname(tools::sha256sum(file)))
  tmp <- tempfile(); on.exit(unlink(tmp, recursive = TRUE))
  unname(tools::sha256sum(utils::unzip(file, files = "word/document.xml", exdir = tmp)))
}
sums <- function(dir) {
  files <- sort(list.files(dir, pattern = "[.](csv|png|tif|docx)$"), method = "radix")
  if (!length(files)) stop("No results in ", dir)
  data.frame(file = files, sha256 = vapply(file.path(dir, files), checksum, "", USE.NAMES = FALSE))
}

if ("--write" %in% option) {
  dir.create(old, recursive = TRUE, showWarnings = FALSE)
  unlink(list.files(old, full.names = TRUE))
  file.copy(list.files(new, pattern = "_values[.]csv$", full.names = TRUE), old)
  write.csv(sums(new), file.path(old, "sha256.csv"), row.names = FALSE, quote = FALSE)
  message("stored in ", old)
} else if ("--exact" %in% option) {
  x <- merge(read.csv(file.path(old, "sha256.csv")), sums(new), by = "file", all = TRUE, suffixes = c("_expected", "_new"))
  same <- !is.na(x$sha256_expected) & !is.na(x$sha256_new) & x$sha256_expected == x$sha256_new
  message(sprintf("%d of %d files identical", sum(same), nrow(x)))
  if (!all(same)) { print(x[!same, "file"]); quit(status = 1) }
} else {
  files <- list.files(old, pattern = "_values[.]csv$")
  extra <- setdiff(list.files(new, pattern = "_values[.]csv$"), files)
  if (length(extra)) stop("not in ", old, ": ", paste(extra, collapse = ", "))
  res <- do.call(rbind, lapply(files, function(f) {
    read <- function(d) read.csv(file.path(d, f), colClasses = c(panel = "character", label = "character"), encoding = "UTF-8")
    e <- read(old); n <- read(new)
    key <- c("panel", "label", "statistic", "type")
    if (!identical(e[key], n[key])) stop(f, ": the rows are not the same numbers")
    size <- pmax(1, abs(e$value))
    tol  <- ifelse(e$type == "exact", 1e-6 * size, ifelse(e$type == "optimiser", 1e-3 * size, 5 * sqrt(e$mcse^2 + n$mcse^2) + 1e-6 * size))
    dif  <- ifelse(is.na(e$value) & is.na(n$value), 0, abs(e$value - n$value))
    data.frame(file = f, e[key], expected = e$value, new = n$value, difference = dif, tolerance = tol, ok = !is.na(dif) & !is.na(tol) & dif <= tol)
  }))
  for (t in c("exact", "optimiser", "monte_carlo")) { x <- res[res$type == t, ]
    message(sprintf("%-12s %5d numbers, %d outside the tolerance, largest difference / tolerance %.2g", t, nrow(x), sum(!x$ok), max(x$difference / x$tolerance))) }
  if (!all(res$ok)) { print(res[!res$ok, -1], row.names = FALSE, digits = 5); quit(status = 1) }
}
