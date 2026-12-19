# check_leaks.R — run locally before every commit that changes files: does any file contain values of the real
# workbook? Compares the files git would commit with names, IDs and measured values of the input file.
# It prints file names, line numbers and counts only, never values. FAIL: do not commit. LOOK: read the line.
#
# Usage: Rscript tools/check_leaks.R /path/to/real_input.xlsx

input <- commandArgs(trailingOnly = TRUE)
if (length(input) != 1 || !file.exists(input)) stop("Usage: Rscript tools/check_leaks.R /path/to/real_input.xlsx")
read_sheet <- function(f) as.matrix(suppressMessages(readxl::read_excel(f, sheet = "Arkusz1", col_names = FALSE, col_types = "text", .name_repair = "minimal")))
real  <- read_sheet(input)[-1, ]
files <- system2("git", c("-c", "core.quotepath=off", "ls-files", "--cached", "--others", "--exclude-standard"), stdout = TRUE)
files <- files[file.exists(files)]
bad   <- FALSE
report <- function(n, what) { message(if (n) "FAIL " else "ok   ", what, if (n) sprintf(": %d", n)); if (n) bad <<- TRUE }

# ---- names and IDs in any text file -------------------------------------------------------------------------------
names_ids <- unique(unlist(strsplit(trimws(tolower(c(real[, 1:3]))), "[[:space:]]+")))
names_ids <- names_ids[!is.na(names_ids) & nchar(names_ids) >= 4]
binary    <- grepl("[.](otf|xlsx)$", files)
# words that are a first name or surname in the data and an ordinary word or package here are listed by file only
for (f in files[!binary]) {
  words <- unique(tolower(unlist(regmatches(x <- readLines(f, warn = FALSE, encoding = "UTF-8"), gregexpr("[[:alnum:]_]+", x)))))
  hit   <- sum(names_ids %in% words)
  if (hit) report(hit, paste("names or IDs in", f))
}
report(0, sprintf("names and IDs searched in %d text files", sum(!binary)))

# ---- measured values ------------------------------------------------------------------------------------------------
num  <- function(m) suppressWarnings(as.numeric(m))
demo <- read_sheet("data/demo/demo_input.xlsx")[-1, ]
start  <- c(7, 29, 51, 73, 95)
values <- c(5, setdiff(unlist(lapply(start, function(s) s + 0:20)), c(start, start + 4)))      # without the chart lines and the SRF codes
report(sum(num(demo[, values]) %in% na.omit(num(real[, 5:ncol(real)]))), "demo values equal to any number of the real sheet")
report(sum(tolower(demo[, 1:3]) %in% tolower(c(real[, 1:3]))), "demo names or IDs equal to real ones")
# sequences of chart lines and SRF codes of a whole eye
course <- function(m, at) { s <- apply(m[, start + at], 1, function(r) if (anyNA(r)) NA else paste(num(r), r)[1:5] |> paste(collapse = "|")); s[!is.na(s)] }
both   <- intersect(course(cbind(demo), 0), course(real, 0))
message("note  chart lines are codes (0.1 to 1.0); demo eyes whose five lines also occur in a real eye: ", length(both))
# three or more measured values with at least three digits in one line of a text file; look at the lines: sizes and
# limits in the code can be such numbers by chance
keep <- unique(na.omit(num(real[, values])))
keep <- keep[nchar(gsub("[^0-9]", "", format(keep, trim = TRUE, digits = 10, drop0trailing = TRUE))) >= 3]
for (f in setdiff(files[!binary], "renv.lock")) {
  x <- readLines(f, warn = FALSE, encoding = "UTF-8")
  n <- which(vapply(regmatches(x, gregexpr("[0-9]+([.][0-9]+)?", x)), function(v) sum(num(v) %in% keep) >= 3, TRUE))
  if (length(n)) message(sprintf("LOOK  three or more measured values in one line: %s, line %s", f, paste(n, collapse = ", ")))
}
if (bad) quit(status = 1)
